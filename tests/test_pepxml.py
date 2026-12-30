from os import path
import pyteomics
pyteomics.__path__ = [path.abspath(path.join(path.dirname(__file__), path.pardir, 'pyteomics'))]
from itertools import product
import unittest
from pyteomics.pepxml import PepXML, read, chain, filter, filter_df
from data import pepxml_results


class PepxmlTest(unittest.TestCase):
    maxDiff = None
    path = 'test.pep.xml'

    _kw = {'full_output': False, 'fdr': 1,
        'key': lambda x: min(
            sh['search_score'].get('expect', 1)
            for sh in x['search_hit'])
    }

    def testReadPSM(self):
        for rs, it in product([True, False], repeat=2):
            for func in [PepXML, read, chain,
                    lambda x, **kw: chain.from_iterable([x], **kw),
                    lambda x, **kw: filter(x, **PepxmlTest._kw),
                    lambda x, **kw: filter.chain(x, **PepxmlTest._kw),
                    lambda x, **kw: filter.chain.from_iterable([x], **PepxmlTest._kw)]:
                with func(self.path, read_schema=rs, iterative=it) as r:
                    self.assertEqual(list(r), pepxml_results)

    def test_index(self):
        with PepXML(self.path) as reader:
            self.assertEqual(list(reader.index), ['spectrum_query'])
            specs = [item['spectrum'] for item in reader]
            self.assertEqual(list(reader.index['spectrum_query']), specs)
            self.assertEqual(reader[specs[-1]], pepxml_results[-1])

    def test_filter_df_sep(self):
        import pandas as pd
        for sep in [',', ';']:
            df = pd.DataFrame({'expect': [0.001, 0.002],
                'protein': ['DECOY_A' + sep + 'B', 'DECOY_C' + sep + 'DECOY_D']})
            fdf = filter_df(df, fdr=1, sep=sep, remove_decoy=False)
            self.assertEqual(list(fdf['is decoy']), [False, True])


if __name__ == '__main__':
    unittest.main()
