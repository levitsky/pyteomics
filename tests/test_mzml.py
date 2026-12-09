import os
import shutil
import subprocess
import sys
import tempfile
import warnings
import pyteomics
from io import BytesIO
from pathlib import Path
from lxml import etree
pyteomics.__path__ = [os.path.abspath(os.path.join(os.path.dirname(__file__), os.path.pardir, 'pyteomics'))]
from itertools import product
import unittest
from unittest import mock
from pyteomics.mzml import MzML, PreIndexedMzML, read, chain
from pyteomics import auxiliary as aux, xml
from data import mzml_spectra
import numpy as np
import pickle
import operator as op
import pynumpress
import base64
import zlib
from copy import copy
from psims.controlled_vocabulary.controlled_vocabulary import obo_cache


CACHE_PATH = os.environ.get('OBO_CACHE_PATH')
if CACHE_PATH:
    obo_cache.cache_path = CACHE_PATH

obo_cache.enabled = bool(os.environ.get("OBO_CACHE_ENABLED", True))


class MzmlTest(unittest.TestCase):
    maxDiff = None
    path = 'test.mzML'

    def test_read(self):
        for rs, it, ui in product([True, False], repeat=3):
            if rs:
                continue  # temporarily disable retrieval of schema
            for func in [MzML, read, chain, lambda x, **kw: chain.from_iterable([x], **kw), PreIndexedMzML]:
                with func(self.path, read_schema=rs, iterative=it, use_index=ui) as r:
                    # http://stackoverflow.com/q/14246983/1258041
                    self.assertEqual(mzml_spectra, list(r))

    def test_map_read(self):
        key = op.itemgetter('index')
        with MzML(self.path) as f:
            for method in ['p', 't']:
                with self.subTest(method=method):
                    self.assertEqual(sorted(mzml_spectra, key=key), sorted(list(f.map(method=method)), key=key))

    def test_map_chain(self):
        key = op.itemgetter('index')
        with chain(self.path, self.path) as f:
            for method in ['p', 't']:
                with self.subTest(method=method):
                    self.assertEqual(sorted(mzml_spectra * 2, key=key), sorted(list(f.map(method=method)), key=key))

    def test_mp_requires_index(self):
        with MzML(self.path, use_index=False) as r:
            self.assertRaises(aux.PyteomicsError, r.map)

    def test_map_qsize(self):
        key = op.itemgetter('index')
        with MzML(self.path, queue_size=1000) as f:
            self.assertEqual(f._queue_size, 1000)
            self.assertEqual(sorted(mzml_spectra, key=key), sorted(list(f.map()), key=key))

    def test_read_pathlib_path(self):
        # A Path is a filename too, so automatic reader selection should not
        # inspect it as though it were an already-open stream.
        for ui in [None, True, False]:
            with self.subTest(use_index=ui):
                with warnings.catch_warnings():
                    warnings.simplefilter('error')
                    with read(Path(self.path), use_index=ui) as reader:
                        self.assertEqual(mzml_spectra, list(reader))

    def test_read_custom_pathlike(self):
        # Any os.PathLike object must be treated as a file name, not a stream.
        class CustomPath(object):
            def __init__(self, path):
                self.path = path

            def __fspath__(self):
                return self.path

        for ui in [None, True, False]:
            with self.subTest(use_index=ui):
                with warnings.catch_warnings():
                    warnings.simplefilter('error')
                    with read(CustomPath(self.path), use_index=ui) as reader:
                        self.assertEqual(mzml_spectra, list(reader))

    def test_decoding(self):
        with MzML(self.path, decode_binary=True) as reader:
            spectrum = next(reader)
            self.assertIsNotNone(spectrum['m/z array'])
        validation = spectrum['m/z array']
        with MzML(self.path) as reader:
            spectrum = next(reader)
            self.assertIsNotNone(spectrum['m/z array'])
            self.assertTrue(np.allclose(spectrum['m/z array'], validation))
        with MzML(self.path, decode_binary=False) as reader:
            spectrum = next(reader)
            record = spectrum['m/z array']
            self.assertEqual(record.compression, "no compression")
            self.assertEqual(record.dtype, np.float64)
            array = record.decode()
            self.assertTrue(np.allclose(validation, array))
            record = spectrum['intensity array']
            self.assertEqual(record.dtype, np.float32)
            self.assertEqual(record.compression, "no compression")

            spectrum = next(reader)
            record = spectrum['intensity array']
            self.assertEqual(record.compression, "zlib compression")
            self.assertEqual(mzml_spectra[1]['intensity array'], record.decode())

    def test_read_dtype(self):
        dtypes = {'m/z array': np.float32, 'intensity array': np.int32}
        with read(self.path, dtype=dtypes) as f:
            for spec in f:
                for k, v in dtypes.items():
                    self.assertEqual(spec[k].dtype, v)

    def test_has_built_index(self):
        with read(self.path, use_index=True) as f:
            self.assertGreater(len(f._offset_index), 0)
        with read(self.path, use_index=False) as f:
            self.assertEqual(f._offset_index, None)

    def test_prebuild_index(self):
        test_dir = tempfile.mkdtemp()
        work_path = os.path.join(test_dir, self.path)
        with open(work_path, 'w') as dest, open(self.path) as source:
            dest.write(source.read())
        assert dest.closed
        with MzML(work_path, use_index=False) as inst:
            self.assertRaises(IOError, inst._read_byte_offsets)
            with open(inst._byte_offset_filename, 'wt') as fh:
                fh.write("{}")
            self.assertRaises(TypeError, inst._read_byte_offsets)
            os.remove(inst._byte_offset_filename)
        with MzML(work_path, use_index=True) as inst:
            offsets_exist = os.path.exists(inst._byte_offset_filename)
            self.assertEqual(offsets_exist, inst._check_has_byte_offset_file())
            self.assertTrue(isinstance(inst._offset_index, xml.HierarchicalOffsetIndex))
        self.assertTrue(inst._source.closed)
        MzML.prebuild_byte_offset_file(work_path)
        with open(inst._byte_offset_filename, 'rt') as fh:
            index = MzML._index_class.load(fh)
            assert inst._offset_index['spectrum'] == index['spectrum']
        with MzML(work_path, use_index=True) as inst:
            offsets_exist = os.path.exists(inst._byte_offset_filename)
            self.assertTrue(offsets_exist)
            self.assertEqual(offsets_exist, inst._check_has_byte_offset_file())
            self.assertTrue(isinstance(inst._offset_index, xml.HierarchicalOffsetIndex))
        self.assertTrue(inst._source.closed)
        os.remove(inst._byte_offset_filename)
        with MzML(work_path, use_index=True) as inst:
            offsets_exist = os.path.exists(inst._byte_offset_filename)
            self.assertEqual(offsets_exist, inst._check_has_byte_offset_file())
            self.assertTrue(isinstance(inst._offset_index, xml.HierarchicalOffsetIndex))
        self.assertTrue(inst._source.closed)
        shutil.rmtree(test_dir, True)

    def test_unit_extract(self):
        with MzML(self.path) as handle:
            for scan in handle:
                scan_inst = scan['scanList']['scan'][0]
                scan_time = scan_inst['scan start time']
                scan_window_lower_limit = scan_inst['scanWindowList']['scanWindow'][0]['scan window lower limit']
                self.assertEqual(scan_time.unit_info, 'minute')
                self.assertEqual(scan_window_lower_limit.unit_info, 'm/z')

    def test_cv_query(self):
        with MzML(self.path) as handle:
            scan = next(handle)
            index = aux.cvquery(scan)
            self.assertEqual(index['MS:1000511'], 1)
            self.assertEqual(aux.cvquery(scan, "MS:1000511"), 1)

            # test deep traversal
            self.assertEqual(index['MS:1000016'], 0.004935)
            self.assertEqual(aux.cvquery(scan, 'MS:1000016'), 0.004935)

    def test_retrieve_refs(self):
        with MzML(self.path) as reader:
            derefed = list(reader.iterfind("instrumentConfiguration", retrieve_refs=True))
            reader.reset()
            raw = list(reader.iterfind("instrumentConfiguration", retrieve_refs=False))
            self.assertEqual(raw[0].get("softwareRef"),
                             {'ref': 'Xcalibur'})
            self.assertNotIn("ref", derefed[0]['softwareRef'])
            self.assertEqual(derefed[0].get('softwareRef'), {
                             'version': '1.1 Beta 7', 'Xcalibur': ''})

    def test_in_memory_buffer(self):
        with open(self.path, 'rb') as fh:
            data_buffer = BytesIO(fh.read())
        with MzML(data_buffer) as reader:
            spectrum = next(reader)
            self.assertEqual(spectrum['id'], 'controllerType=0 controllerNumber=1 scan=1')
        data_buffer.seek(0)
        with MzML(data_buffer, use_index=True) as reader:
            spectrum = next(reader)
            self.assertEqual(spectrum['id'], 'controllerType=0 controllerNumber=1 scan=1')

    def test_picklable(self):
        with MzML(self.path) as reader:
            expected_data = next(reader)
            spec = pickle.dumps(reader)
        with pickle.loads(spec) as reader:
            self.assertEqual(next(reader)['id'], expected_data['id'])

    def test_indexing(self):
        with MzML(self.path) as reader:
            self.assertEqual(mzml_spectra[0], reader[0])
            self.assertEqual(mzml_spectra[0], reader['controllerType=0 controllerNumber=1 scan=1'])
            self.assertEqual(mzml_spectra, reader[0:2])
            self.assertEqual(mzml_spectra,
                [reader['controllerType=0 controllerNumber=1 scan=1'],
                 reader['controllerType=0 controllerNumber=1 scan=2']])
            self.assertEqual(mzml_spectra, reader[[0, 1]])
            self.assertEqual(mzml_spectra, reader[
                ['controllerType=0 controllerNumber=1 scan=1', 'controllerType=0 controllerNumber=1 scan=2']])
            self.assertEqual(mzml_spectra, reader[
                'controllerType=0 controllerNumber=1 scan=2':'controllerType=0 controllerNumber=1 scan=1'])

    def test_get_by_id_seeks_offset(self):
        with MzML(self.path) as reader, mock.patch.object(
                reader, '_find_by_id_reset', side_effect=AssertionError('parsed from the start of the file')):
            self.assertEqual(mzml_spectra, [reader.get_by_id(spectrum['id']) for spectrum in mzml_spectra])

    def test_embedded_index_is_complete(self):
        # The index embedded in test.mzML is outdated, so write a copy with a correct one
        with MzML(self.path) as reader:
            index = {name: dict(offsets) for name, offsets in reader.index.items()}
        with open(self.path, 'rb') as fh:
            head = fh.read().split(b'<indexList')[0]
        entries = ''.join('<index name="{}">{}</index>'.format(name, ''.join(
            '<offset idRef="{}">{}</offset>'.format(key, offset) for key, offset in offsets.items()))
            for name, offsets in index.items())
        tail = '<indexList count="{}">{}</indexList>\n<indexListOffset>{}</indexListOffset>\n</indexedmzML>\n'.format(
            len(index), entries, len(head))
        test_dir = tempfile.mkdtemp()
        work_path = os.path.join(test_dir, self.path)
        with open(work_path, 'wb') as fh:
            fh.write(head + tail.encode())
        with PreIndexedMzML(work_path) as reader:
            self.assertEqual(index, {name: dict(offsets) for name, offsets in reader._find_index_list().items()})
        shutil.rmtree(test_dir, True)

    def test_time_locator(self):
        with MzML(self.path) as reader:
            self.assertEqual(mzml_spectra[0], reader.time[0])
            self.assertEqual(mzml_spectra[1], reader.time[0.1])
            self.assertEqual(mzml_spectra, reader.time[0:0.1])

    def test_lookups_with_numpy_scalars(self):
        with MzML(self.path) as reader:
            first = reader[0]
            self.assertEqual(reader[np.int64(0)]['id'], first['id'])
            self.assertEqual(reader.time[np.float32(0.0)]['id'], first['id'])
            self.assertEqual(reader.time[np.int64(0)]['id'], first['id'])

    def test_numpress_slof(self):
        data = mzml_spectra[0]['intensity array']
        encoded = base64.b64encode(pynumpress.encode_slof(data, pynumpress.optimal_slof_fixed_point(data)).tobytes()).decode('ascii')
        record = aux.BinaryDataArrayTransformer()._make_record(encoded, 'MS-Numpress short logged float compression', data.dtype)
        self.assertTrue(np.allclose(data, record.decode(), rtol=0.001))

    def test_numpress_slof_zlib(self):
        data = mzml_spectra[0]['intensity array']
        encoded = base64.b64encode(zlib.compress(pynumpress.encode_slof(data, pynumpress.optimal_slof_fixed_point(data)).tobytes())).decode('ascii')
        record = aux.BinaryDataArrayTransformer()._make_record(encoded, 'MS-Numpress short logged float compression followed by zlib compression', data.dtype)
        self.assertTrue(np.allclose(data, record.decode(), rtol=0.001))

    def test_numpress_linear(self):
        data = mzml_spectra[0]['intensity array']
        encoded = base64.b64encode(pynumpress.encode_linear(data, pynumpress.optimal_linear_fixed_point(data)).tobytes()).decode('ascii')
        record = aux.BinaryDataArrayTransformer()._make_record(encoded, 'MS-Numpress linear prediction compression', data.dtype)
        self.assertTrue(np.allclose(data, record.decode(), rtol=0.001))

    def test_numpress_linear_zlib(self):
        data = mzml_spectra[0]['intensity array']
        encoded = base64.b64encode(zlib.compress(pynumpress.encode_linear(data, pynumpress.optimal_linear_fixed_point(data)).tobytes())).decode('ascii')
        record = aux.BinaryDataArrayTransformer()._make_record(encoded, 'MS-Numpress linear prediction compression followed by zlib compression', data.dtype)
        self.assertTrue(np.allclose(data, record.decode(), rtol=0.001))

    def test_numpress_pic(self):
        data = mzml_spectra[0]['intensity array']
        encoded = base64.b64encode(pynumpress.encode_pic(data).tobytes()).decode('ascii')
        record = aux.BinaryDataArrayTransformer()._make_record(encoded, 'MS-Numpress positive integer compression', data.dtype)
        self.assertTrue(np.allclose(data, record.decode(), atol=0.6))

    def test_numpress_pic_zlib(self):
        data = mzml_spectra[0]['intensity array']
        encoded = base64.b64encode(zlib.compress(pynumpress.encode_pic(data).tobytes())).decode('ascii')
        record = aux.BinaryDataArrayTransformer()._make_record(encoded, 'MS-Numpress positive integer compression followed by zlib compression', data.dtype)
        self.assertTrue(np.allclose(data, record.decode(), atol=0.6))

    def test_numpress_without_pynumpress(self):
        # Without pynumpress, numpress arrays must fail loudly instead of being read as raw floats.
        # This 72-byte payload (a multiple of 8) used to decode silently into garbage.
        code = """if True:
            import sys
            sys.modules['pynumpress'] = None
            sys.path.insert(0, {root!r})
            import numpy as np
            from pyteomics import auxiliary as aux
            encoded = 'QWqxfWAAAABnivVTxv//fyDBrmqUaLEYc/MhqZkLU8a9MryaZaLxPxIsFLYkioK6pZe6p/QbukCP5ylHLKIjtUEncGsqjMIt'
            for name in ['MS-Numpress linear prediction compression',
                         'MS-Numpress positive integer compression',
                         'MS-Numpress short logged float compression',
                         'MS-Numpress linear prediction compression followed by zlib compression',
                         'MS-Numpress positive integer compression followed by zlib compression',
                         'MS-Numpress short logged float compression followed by zlib compression']:
                record = aux.BinaryDataArrayTransformer()._make_record(encoded, name, np.float64)
                try:
                    record.decode()
                except aux.PyteomicsError as e:
                    assert 'pynumpress' in str(e)
                else:
                    sys.exit('decoded without pynumpress: ' + name)
            """.format(root=os.path.abspath(os.path.join(os.path.dirname(__file__), os.path.pardir)))
        result = subprocess.run([sys.executable, '-c', code], capture_output=True, text=True)
        self.assertEqual(result.returncode, 0, result.stdout + result.stderr)

    def test_userparam_units(self):
        xml_str = '<userParam name="some quantity" value="42" unitName="cats"/>'
        parser = etree.XMLParser()
        parser.feed(xml_str)
        element = parser.close()

        with MzML(self.path) as reader:
            param = reader._handle_param(element)
            self.assertEqual(param.value.unit_info, 'cats')

    def test_cvparam_unitname_lookup(self):
        # uniName omitted
        xml_str = '<cvParam cvRef="MS" accession="MS:1000504" name="base peak m/z" value="810.415283203125" unitCvRef="MS" unitAccession="MS:1000040"/>'
        parser = etree.XMLParser()
        parser.feed(xml_str)
        element = parser.close()

        with MzML(self.path) as reader:
            param = reader._handle_param(element)
            self.assertEqual(param.value.unit_info, 'm/z')

    def test_cvparam_missing_from_cv(self):
        # a file can use terms that are newer than the loaded CV
        xml_str = ('<cvParam cvRef="MS" accession="MS:9999999" name="some new term" value="5.0" '
                   'unitCvRef="UO" unitAccession="UO:9999999"/>')
        parser = etree.XMLParser()
        parser.feed(xml_str)
        element = parser.close()

        with MzML(self.path) as reader:
            param = reader._handle_param(element)
            self.assertEqual(param.name, 'some new term')
            self.assertEqual(param.value, 5.0)
            self.assertEqual(param.value.unit_info, 'UO:9999999')

    def test_copy_behavior(self):
        with MzML(self.path) as reader:
            creader = copy(reader)
            self.assertTrue(isinstance(creader, MzML))
            self.assertIs(creader.index, reader.index)
            self.assertIsNot(creader._source, reader._source)
            self.assertNotEqual(creader._source.fileno(), reader._source.fileno())
            creader.close()


if __name__ == '__main__':
    unittest.main()
