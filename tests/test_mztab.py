from os import path
import unittest
import warnings
import pyteomics
pyteomics.__path__ = [path.abspath(path.join(path.dirname(__file__), path.pardir, 'pyteomics'))]
from pyteomics import mztab


class MzTabTest(unittest.TestCase):

    path_mztab1 = 'test.mztab'
    path_mztab2 = 'test_mztab2.mztab'

    def test_metadata_mztab1(self):
        reader_mztab1 = mztab.MzTab(self.path_mztab1)
        self.assertEqual(len(reader_mztab1.metadata), 208)
        value_from_mztab1 = reader_mztab1.metadata['fixed_mod[1]']
        self.assertEqual(value_from_mztab1, 'CHEMMOD:57.0214637236')
        reader_mztab1.file.close()

    def test_metadata_mztab2(self):
        reader_mztab2 = mztab.MzTab(self.path_mztab2)
        self.assertEqual(len(reader_mztab2.metadata), 61)
        value_from_mztab2 = reader_mztab2.metadata['sample_processing[1]']
        self.assertEqual(value_from_mztab2, 'high performance liquid chromatography')
        reader_mztab2.file.close()

    def test_metadata_variant_P(self):
        reader_mztab1 = mztab.MzTab(self.path_mztab1)
        self.assertEqual(reader_mztab1.variant, 'P')
        reader_mztab1.file.close()

    def test_metadata_variant_M(self):
        reader_mztab2 = mztab.MzTab(self.path_mztab2)
        self.assertEqual(reader_mztab2.variant, 'M')
        reader_mztab2.file.close()

    def test_iter_mztab1(self):
        reader_mztab1 = mztab.MzTab(self.path_mztab1)
        tables = list(reader_mztab1)
        self.assertEqual(len(tables), 4)
        [self.assertEqual(len(t), 2) for t in tables]
        reader_mztab1.file.close()

    def test_iter_mztab2(self):
        reader_mztab2 = mztab.MzTab(self.path_mztab2)
        tables = list(reader_mztab2)
        self.assertEqual(len(tables), 3)
        [self.assertEqual(len(t), 2) for t in tables]
        reader_mztab2.file.close()

    def test_getitem_mztab1(self):
        reader_mztab1 = mztab.MzTab(self.path_mztab1)
        table = reader_mztab1['psm']
        self.assertIsInstance(table, mztab.pd.DataFrame)
        reader_mztab1.file.close()

    def test_getitem_mztab2(self):
        reader_mztab2 = mztab.MzTab(self.path_mztab2)
        table = reader_mztab2['sme']
        self.assertIsInstance(table, mztab.pd.DataFrame)
        reader_mztab2.file.close()

    def test_keys_values_items(self):
        reader_mztab2 = mztab.MzTab(self.path_mztab2, table_format='dict')
        keys = list(reader_mztab2.keys())
        self.assertEqual(keys, [k for k, v in reader_mztab2])
        values = list(reader_mztab2.values())
        self.assertEqual(values, [v for k, v in reader_mztab2])
        items = list(reader_mztab2.items())
        self.assertEqual(items, list(reader_mztab2))
        reader_mztab2.file.close()

    def test_generated_accessors(self):
        reader = mztab.MzTab(self.path_mztab1)
        self.assertEqual(reader.mode, 'Complete')
        self.assertEqual(reader.version, '1.0.0')
        self.assertEqual(reader.software, {1: ('MaxQuant', '1.6.3.4')})
        ms_runs = reader.ms_runs
        self.assertEqual(len(ms_runs), 63)
        self.assertEqual(
            sorted(ms_runs[1].items()),
            [
                ('format', 'Andromeda:apl file format'),
                ('id_format', 'scan number only nativeID format'),
                ('location', 'file://c:/users/jklein/projects/msv000080527_abelin2017/combined/andromeda/allspectra.hcd.ftms.secpep.sil0_0.apl'),
             ])
        reader.file.close()

    def test_custom_column_with_index(self):
        from io import StringIO
        reader = mztab.MzTab(StringIO('MTD\tmzTab-version\t1.0.0\nPSH\tPSM_ID\topt_assay[1]_score\nPSM\t1\t0.5\n'),
                             table_format=lambda table: table)
        self.assertEqual(dict(reader.spectrum_match_table[0]), {'PSM_ID': 1, 'opt_assay[1]_score': 0.5})

    def test_nested_path_keys(self):
        gathered = mztab.MzTab._collapse_collections(None, {'a[1]_b[2]_c[3]': 'x', 'ms_run[1]': 'y'})
        self.assertEqual(gathered.get_path('a[1]_b[2]_c[3]'), 'x')
        self.assertEqual(gathered['ms_run'][1], 'y')
        self.assertEqual(list(gathered['a'][1]), ['b'])

    def test_missing_version(self):
        class OverridingMzTab(mztab.MzTab):
            def _parse(self):
                super(OverridingMzTab, self)._parse()
                self.metadata.pop("mzTab-version", None)
        with warnings.catch_warnings(record=True) as w:
            reader = OverridingMzTab(self.path_mztab1)
            assert reader.variant == 'P'
            assert reader.version == '1.0.0'
            reader.file.close()
        assert len(w) > 0

    def test_empty_cells_at_end_of_line(self):
        from io import StringIO
        reader = mztab.MzTab(StringIO('MTD\tmzTab-version\t1.0.0\nMTD\tdescription\t\nCOM\n'
                                      'PSH\tPSM_ID\tsequence\nPSM\t1\t\n'), table_format='dict')
        self.assertEqual(reader.metadata['description'], '')
        self.assertEqual(reader.comments, [''])
        self.assertEqual(reader.spectrum_match_table['rows'], [{'PSM_ID': 1, 'sequence': ''}])

    def test_override(self):
        class OverridingMzTab(mztab.MzTab):
            def mode(self):
                return super(OverridingMzTab, self).mode
        reader = OverridingMzTab(self.path_mztab1)
        self.assertEqual(reader.mode(), 'Complete')
        reader.file.close()


if __name__ == '__main__':
    unittest.main()
