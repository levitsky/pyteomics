import os
import numpy as np
import pyteomics
pyteomics.__path__ = [os.path.abspath(os.path.join(os.path.dirname(__file__), os.path.pardir, 'pyteomics'))]
import unittest
import pickle
import tempfile
from pyteomics.ms1 import read, read_header, MS1, IndexedMS1, chain
import data

class MS1Test(unittest.TestCase):
    maxDiff = None
    def setUp(self):
        self.path = 'test.ms1'
        self.header = read_header(self.path)
        with read(self.path) as reader:
            self.spectra = list(reader)
        self.ns = len(self.spectra)

    def test_read(self):
        # http://stackoverflow.com/q/14246983/1258041
        r = read(self.path)
        self.assertEqual(data.ms1_spectra, list(r))
        r.close()
        for reader in [read, MS1, IndexedMS1, chain]:
            with reader(self.path) as reader:
                self.assertEqual(data.ms1_spectra, list(reader))

    def test_read_array_conversion(self):
        with read(self.path, convert_arrays=False) as reader:
            self.assertEqual(data.ms1_spectra_lists, list(reader))
        with read(self.path, convert_arrays=True) as reader:
            s = next(reader)
            self.assertTrue(isinstance(s['m/z array'], np.ndarray))

    def test_header(self):
        self.assertEqual(self.header, data.ms1_header)

    def test_read_dtype(self):
        dtypes = {'m/z array': np.float32, 'intensity array': np.int32}
        with read(self.path, dtype=dtypes) as f:
            for spec in f:
                for k, v in dtypes.items():
                    self.assertEqual(spec[k].dtype, v)

    def test_indexedms1_picklable(self):
        with IndexedMS1(self.path, block_size=12345, dtype=np.float32) as reader:
            spec = pickle.dumps(reader)
        with pickle.loads(spec) as reader:
            self.assertEqual(reader.block_size, 12345)
            self.assertEqual(reader._dtype_dict['m/z array'], np.float32)
            self.assertEqual(data.ms1_spectra, list(reader))

        with IndexedMS1(self.path, use_header=True) as reader:
            spec = pickle.dumps(reader)
        with pickle.loads(spec) as reader:
            self.assertEqual(data.ms1_header, reader.header)

    def test_ms1_picklable(self):
        with MS1(self.path, convert_arrays=0) as reader:
            spec = pickle.dumps(reader)
        with pickle.loads(spec) as reader:
            self.assertEqual(reader._convert_arrays, 0)
            self.assertEqual(data.ms1_spectra_lists, list(reader))

    def test_last_spectrum_with_one_peak(self):
        from io import StringIO
        scans = [s['params']['scan'] for s in MS1(StringIO('S\t1\t1\n100 1\nS\t2\t2\n200 2\n'))]
        self.assertEqual(scans, [('1', '1'), ('2', '2')])
        self.assertEqual(len(list(MS1(StringIO('S\t1\t1\n100 1\n')))), 1)

    def test_mz_only_peak_lines(self):
        # a peak line without intensity must not shift later intensities onto the wrong m/z
        text = 'H\tExtractor\tnone\nS\t1\t1\n100 1\n150\n200 3\n'
        with tempfile.NamedTemporaryFile('w', suffix='.ms1') as f:
            f.write(text)
            for cls in (MS1, IndexedMS1):
                f.seek(0)
                with self.subTest(cls=cls.__name__), cls(f.name) as reader:
                    spectrum = next(reader)
                    np.testing.assert_array_equal(spectrum['m/z array'], [100., 150., 200.])
                    np.testing.assert_array_equal(spectrum['intensity array'], [1., np.nan, 3.])


if __name__ == "__main__":
    unittest.main()
