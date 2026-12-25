import warnings
import unittest
import io
import string
from itertools import count
import operator as op
import numpy as np
import pandas as pd
import tempfile
import os
import pyteomics
pyteomics.__path__ = [os.path.abspath(os.path.join(os.path.dirname(__file__), os.path.pardir, 'pyteomics'))]
from pyteomics import auxiliary as aux
from pyteomics import tandem
from pyteomics import version

psms = list(zip(count(), string.ascii_uppercase + string.ascii_lowercase,
            np.arange(0.01, 0.062, 0.001)))


class QvalueTest(unittest.TestCase):
    key = staticmethod(op.itemgetter(0))
    key_df = staticmethod(op.itemgetter('score'))
    is_decoy = staticmethod(lambda x: x[1].islower())
    is_decoy_df = staticmethod(lambda x: x['label'].islower())
    pep = staticmethod(op.itemgetter(2))
    pep_df = staticmethod(op.itemgetter('pep'))

    def setUp(self):
        np.random.shuffle(psms)
        self.psms = iter(psms)

    def _run_check(self, q, formula):
        self.assertTrue(np.allclose(q['q'][:26], 0))
        if formula == 2:
            self.assertTrue(np.allclose(q['q'][26:], 2 * np.arange(1., 27.) / (26 + np.arange(1, 27))))
        else:
            self.assertTrue(np.allclose(q['q'][26:], np.arange(1., 27.) / 26))
        self.assertTrue(np.allclose(q['is decoy'][:26], 0))
        self.assertTrue(np.allclose(q['is decoy'][26:], 1))
        self.assertTrue(np.allclose(q['score'], np.arange(52)))
        self.setUp()
        spsms = sorted(self.psms, key=self.key)
        self.assertTrue(np.allclose([self.is_decoy(x) for x in spsms], q['is decoy']))
        self.assertTrue(np.allclose([self.key(x) for x in spsms], q['score']))
        self.setUp()

    def _run_check_pep(self, q):
        self.assertTrue(np.allclose(q['q'], np.arange(0.01, 0.036, 0.0005)))
        self.setUp()

    def test_qvalues(self):
        q = aux.qvalues(self.psms, key=self.key, is_decoy=self.is_decoy, remove_decoy=True)
        self.assertTrue(np.allclose(q['q'], 0))
        self.assertTrue(np.allclose(q['is decoy'], 0))
        self.assertTrue(np.allclose(q['score'], np.arange(26)))

    def test_qvalues_finite_sample_correction(self):
        psms = np.array([(1, False), (2, False), (3, True), (4, False)],
                        dtype=[('xcorr', 'f8'), ('decoy', '?')])
        q = aux.qvalues(psms, key='xcorr', is_decoy='decoy',
                        correction=2, remove_decoy=True)
        # Truncated negative binomial means at the reported thresholds.
        np.testing.assert_allclose(q['q'], [2 / 7, 2 / 7, 16 / 39], rtol=1e-14, atol=0)

    def test_qvalues_pep(self):
        q = aux.qvalues(self.psms, pep=self.pep)
        self._run_check_pep(q)
        q = aux.qvalues(self.psms, pep=self.pep, key=self.key)
        self._run_check_pep(q)

    def test_qvalues_with_decoy(self):
        q = aux.qvalues(self.psms, key=self.key, is_decoy=self.is_decoy, remove_decoy=False)
        self._run_check(q, 2)
        q = aux.qvalues(self.psms, key=self.key, is_decoy=self.is_decoy, remove_decoy=False, formula=1)
        self._run_check(q, 1)

    def test_qvalues_full_output(self):
        q = aux.qvalues(self.psms, key=self.key, is_decoy=self.is_decoy, remove_decoy=False, full_output=True)
        self._run_check(q, 2)

    def test_qvalues_pep_full_output(self):
        q = aux.qvalues(self.psms, pep=self.pep, full_output=True)
        self._run_check_pep(q)
        q = aux.qvalues(self.psms, key=self.key, pep=self.pep, full_output=True)
        self._run_check_pep(q)

    def test_qvalues_from_numpy(self):
        dtype = [('score', np.int8), ('label', np.str_, 1), ('pep', np.float64)]
        psms = np.array(list(self.psms), dtype=dtype)
        q = aux.qvalues(psms, key=self.key, is_decoy=self.is_decoy, remove_decoy=False, formula=1)
        self._run_check(q, 1)
        q = aux.qvalues(psms, key=self.key, is_decoy=self.is_decoy, remove_decoy=False, formula=1, full_output=True)
        self._run_check(q, 1)
        self.assertTrue(q['psm'].dtype == dtype)

    def test_qvalues_pep_from_numpy(self):
        dtype = [('score', np.int8), ('label', np.str_, 1), ('pep', np.float64)]
        psms = np.array(list(self.psms), dtype=dtype)
        q = aux.qvalues(psms, pep=self.pep)
        self._run_check_pep(q)
        q = aux.qvalues(psms, key=self.key, pep=self.pep, full_output=True)
        self._run_check_pep(q)
        self.assertTrue(q['psm'].dtype == dtype)

    def test_qvalues_from_dataframe(self):
        dtype = [('score', np.int8), ('label', np.str_, 1), ('pep', np.float64)]
        psms = pd.DataFrame(np.array(list(self.psms), dtype=dtype))
        q = aux.qvalues(psms, key=self.key_df, is_decoy=self.is_decoy_df, remove_decoy=False, formula=1)
        self._run_check(q, 1)
        q = aux.qvalues(psms, key=self.key_df, is_decoy=self.is_decoy_df, remove_decoy=False, formula=1, full_output=True)
        self._run_check(q, 1)

    def test_qvalues_empty_dataframe(self):
        dtype = [('score', np.int8), ('label', np.str_, 1), ('pep', np.float64)]
        psms = pd.DataFrame(np.array([], dtype=dtype))
        q = aux.qvalues(psms, key=self.key_df, is_decoy=self.is_decoy_df, remove_decoy=False, formula=1)
        self.assertEqual(q.shape[0], 0)
        q = aux.qvalues(psms, key=self.key_df, is_decoy=self.is_decoy_df, remove_decoy=False, formula=1, full_output=True)
        self.assertEqual(q.shape[0], 0)

    def test_qvalues_pep_from_dataframe(self):
        dtype = [('score', np.int8), ('label', np.str_, 1), ('pep', np.float64)]
        psms = pd.DataFrame(np.array(list(self.psms), dtype=dtype))
        q = aux.qvalues(psms, pep=self.pep_df)
        self._run_check_pep(q)
        q = aux.qvalues(psms, pep=self.pep_df, full_output=True)
        self._run_check_pep(q)

    def test_qvalues_from_numpy_string_key(self):
        dtype = [('score', np.int8), ('label', np.str_, 1), ('pep', np.float64)]
        psms = np.array(list(self.psms), dtype=dtype)
        q = aux.qvalues(psms, key='score', is_decoy=self.is_decoy, remove_decoy=False, formula=1)
        self._run_check(q, 1)
        q = aux.qvalues(psms, key='score', is_decoy=self.is_decoy, remove_decoy=False, formula=1, full_output=True)
        self._run_check(q, 1)
        self.assertTrue(q['psm'].dtype == dtype)

    def test_qvalues_pep_from_numpy_string_pep(self):
        dtype = [('score', np.int8), ('label', np.str_, 1), ('pep', np.float64)]
        psms = np.array(list(self.psms), dtype=dtype)
        q = aux.qvalues(psms, pep='pep')
        self._run_check_pep(q)
        q = aux.qvalues(psms, key='score', pep='pep')
        self._run_check_pep(q)
        q = aux.qvalues(psms, key='score', pep='pep', full_output=True)
        self._run_check_pep(q)

    def test_qvalues_from_dataframe_string_key(self):
        dtype = [('score', np.int8), ('label', np.str_, 1), ('pep', np.float64)]
        psms = pd.DataFrame(np.array(list(self.psms), dtype=dtype))
        q = aux.qvalues(psms, key='score', is_decoy=self.is_decoy_df, remove_decoy=False, formula=1)
        self._run_check(q, 1)
        q = aux.qvalues(psms, key='score', is_decoy=self.is_decoy_df, remove_decoy=False, formula=1, full_output=True)
        self._run_check(q, 1)

    def test_qvalues_pep_from_dataframe_string_pep(self):
        dtype = [('score', np.int8), ('label', np.str_, 1), ('pep', np.float64)]
        psms = pd.DataFrame(np.array(list(self.psms), dtype=dtype))
        q = aux.qvalues(psms, key=self.key_df, pep='pep')
        self._run_check_pep(q)
        q = aux.qvalues(psms, pep='pep')
        self._run_check_pep(q)
        q = aux.qvalues(psms, key='score', pep='pep', full_output=True)
        self._run_check_pep(q)

    def test_qvalues_from_dataframe_string_key_and_is_decoy(self):
        dtype = [('score', np.int8), ('label', np.str_, 1), ('pep', np.float64)]
        psms = pd.DataFrame(np.array(list(self.psms), dtype=dtype))
        psms['is decoy'] = [self.is_decoy_df(row) for _, row in psms.iterrows()]
        q = aux.qvalues(psms, key='score', is_decoy='is decoy', remove_decoy=False, formula=1)
        self._run_check(q, 1)
        q = aux.qvalues(psms, key='score', is_decoy='is decoy', remove_decoy=False, formula=1, full_output=True)
        self._run_check(q, 1)

    def test_qvalues_pep_from_dataframe_string_key_and_pep(self):
        dtype = [('score', np.int8), ('label', np.str_, 1), ('pep', np.float64)]
        psms = pd.DataFrame(np.array(list(self.psms), dtype=dtype))
        q = aux.qvalues(psms, key='score', pep='pep')
        self._run_check_pep(q)
        q = aux.qvalues(psms, key='score', pep='pep', full_output=True)
        self._run_check_pep(q)

    def test_qvalues_pep_exceptions(self):
        self.assertRaises(aux.PyteomicsError, aux.qvalues, self.psms, pep='pep', is_decoy=self.is_decoy)
        self.assertRaises(aux.PyteomicsError, aux.qvalues, self.psms, pep='pep', remove_decoy=False)
        self.assertRaises(aux.PyteomicsError, aux.qvalues, self.psms, pep='pep', correction=0)

    def test_qvalues_from_tandem(self):
        psms = tandem.TandemXML('test.t.xml')
        q0 = aux.qvalues(psms, key=op.itemgetter('expect'), is_decoy=tandem.is_decoy)
        with tandem.TandemXML('test.t.xml') as psms:
            q1 = aux.qvalues(psms, key=op.itemgetter('expect'), is_decoy=tandem.is_decoy)
        self.assertTrue(np.allclose(q0['q'], q1['q']))

    def test_qvalues_do_not_mutate_input_list(self):
        for kwargs in [dict(key=self.key, is_decoy=self.is_decoy, remove_decoy=True),
                       dict(key=self.key, is_decoy=self.is_decoy, remove_decoy=False, formula=1),
                       dict(key=self.key, is_decoy=self.is_decoy, remove_decoy=False, formula=1,
                            full_output=True),
                       dict(pep=self.pep),
                       dict(pep=self.pep, full_output=True)]:
            np.random.shuffle(psms)
            before = psms[:]
            aux.qvalues(psms, **kwargs)
            self.assertEqual(psms, before)

    def test_qvalues_do_not_mutate_input_array(self):
        dtype = [('score', np.int8), ('label', np.str_, 1), ('pep', np.float64)]
        psm_array = np.array(psms, dtype=dtype)
        for kwargs in [dict(key=self.key, is_decoy=self.is_decoy, remove_decoy=True),
                       dict(key=self.key, is_decoy=self.is_decoy, remove_decoy=False, formula=1),
                       dict(key=self.key, is_decoy=self.is_decoy, remove_decoy=False, formula=1,
                            full_output=True),
                       dict(pep=self.pep),
                       dict(pep=self.pep, full_output=True)]:
            before = psm_array.copy()
            aux.qvalues(psm_array, **kwargs)
            self.assertTrue(np.array_equal(psm_array, before))

    def test_qvalues_do_not_mutate_input_dataframe(self):
        dtype = [('score', np.int8), ('label', np.str_, 1), ('pep', np.float64)]
        for kwargs in [dict(key=self.key_df, is_decoy=self.is_decoy_df, remove_decoy=True),
                       dict(key=self.key_df, is_decoy=self.is_decoy_df, remove_decoy=False,
                            formula=1),
                       dict(key=self.key_df, is_decoy=self.is_decoy_df, remove_decoy=False,
                            formula=1, full_output=True),
                       dict(pep=self.pep_df),
                       dict(pep=self.pep_df, full_output=True)]:
            np.random.shuffle(psms)
            arr = np.array(psms, dtype=dtype)
            for index in [pd.RangeIndex(52), ['x', 'y'] * 26]:  # unique and duplicate labels
                frame = pd.DataFrame(arr, index=index)
                before = frame.copy(deep=True)
                aux.qvalues(frame, **kwargs)
                pd.testing.assert_frame_equal(frame, before)


class FilterTest(unittest.TestCase):
    key = staticmethod(op.itemgetter(0))
    key_df = staticmethod(op.itemgetter('score'))
    is_decoy = staticmethod(lambda x: x[1].islower())
    is_decoy_df = staticmethod(lambda x: x['label'].islower())
    pep = staticmethod(op.itemgetter(2))
    pep_df = staticmethod(op.itemgetter('pep'))

    def setUp(self):
        self.psms = psms
        np.random.shuffle(self.psms)

    # Expected PSM identities for each filter configuration, derived from the
    # synthetic data: score equals the original input index, labels 'A'-'Z' are
    # targets and 'a'-'z' are decoys, so score order differs from input order.
    _target_labels = set(string.ascii_uppercase)
    _f11_expected = _target_labels  # remove_decoy=True (any formula)
    _f21_expected = _target_labels | set(string.ascii_lowercase[:13])  # formula=1
    _f22_expected = _target_labels | set(string.ascii_lowercase[:8])  # formula=2
    _pep_expected = set(string.ascii_uppercase[:21])  # pep <= 0.03

    @staticmethod
    def _psm_label(psm, is_df):
        return psm['label'] if is_df else psm[1]

    @staticmethod
    def _psm_pep(psm, is_df):
        return psm['pep'] if is_df else psm[2]

    @classmethod
    def _result_labels(cls, res, is_df):
        """Extract PSM labels from a full_output=True filter result."""
        if isinstance(res, pd.DataFrame):
            return set(res['label'])
        if res.dtype == object:  # array of PSM objects
            return {cls._psm_label(p, is_df) for p in res}
        if 'label' in (res.dtype.names or ()):
            return set(res['label'])
        return {cls._psm_label(p, is_df) for p in res['psm']}

    def _psms_by_label(self, args, expected, is_df, pep_mode=False):
        """Input PSMs selected by identity, preserving input order."""
        out = []
        for arg in args:
            for psm in (arg.itertuples() if is_df else arg):
                psm = psm._asdict() if is_df else psm
                if (self._psm_pep(psm, is_df) <= 0.03 + 1e-12 if pep_mode
                        else self._psm_label(psm, is_df) in expected):
                    out.append(psm)
        return out

    def _check_stream_matches_full(self, *args, **kwargs):
        """The streaming result must yield exactly the PSMs reported by
        full_output=True: same set, in input order."""
        is_df = isinstance(args[0], pd.DataFrame)
        kwargs.pop('full_output', None)
        full = aux.filter(*args, full_output=True, **kwargs)
        full_set = self._result_labels(full, is_df)
        with aux.filter(*args, full_output=False, **kwargs) as f:
            stream = list(f)
        stream_labels = [self._psm_label(p, is_df) for p in stream]
        self.assertCountEqual(stream_labels, full_set,
                              'streaming mode returned wrong PSMs: ' +
                              ''.join(sorted(stream_labels)))

    def _run_check(self, *args, **kwargs):
        key = kwargs.get('key')
        if key is None:
            key = self.key_df if isinstance(args[0], pd.DataFrame) else self.key
        is_decoy = kwargs.get('is_decoy')
        if is_decoy is None:
            is_decoy = self.is_decoy_df if isinstance(args[0], pd.DataFrame) else self.is_decoy
        is_df = isinstance(args[0], pd.DataFrame)
        f11 = aux.filter(*args, key=key, is_decoy=is_decoy, fdr=0.5)
        f12 = aux.filter(*args, key=key, is_decoy=is_decoy, fdr=0.5, formula=2)
        f21 = aux.filter(*args, key=key, is_decoy=is_decoy, fdr=0.5, remove_decoy=False, formula=1)
        f22 = aux.filter(*args, key=key, is_decoy=is_decoy, fdr=0.5, remove_decoy=False)

        self.assertEqual(f11.shape[0], 26)
        self.assertEqual(f12.shape[0], 26)
        self.assertEqual(f21.shape[0], 39)
        self.assertEqual(f22.shape[0], 34)

        # full_output=True must return exactly the expected PSM identities
        for res, expected in [(f11, self._f11_expected), (f12, self._f11_expected),
                              (f21, self._f21_expected), (f22, self._f22_expected)]:
            labels = self._result_labels(res, is_df)
            self.assertEqual(labels, expected,
                             'wrong PSMs returned: ' + ''.join(sorted(labels)))

        configs = [
            dict(key=key, is_decoy=is_decoy, fdr=0.5),
            dict(key=key, is_decoy=is_decoy, fdr=0.5, formula=2),
            dict(key=key, is_decoy=is_decoy, fdr=0.5, remove_decoy=False, formula=1),
            dict(key=key, is_decoy=is_decoy, fdr=0.5, remove_decoy=False),
        ]
        expected = [self._f11_expected, self._f11_expected,
                    self._f21_expected, self._f22_expected]
        for kw, exp in zip(configs, expected):
            # streaming must yield exactly the expected PSMs, in input order
            with aux.filter(*args, full_output=False, **kw) as f:
                stream = list(f)
            self.assertEqual([self._psm_label(p, is_df) for p in stream],
                             [self._psm_label(p, is_df)
                              for p in self._psms_by_label(args, exp, is_df)])
            # streaming and full_output=True must agree on PSM identities
            self._check_stream_matches_full(*args, **dict(kw))

    def _run_check_pep(self, *args, **kwargs):
        key = kwargs.pop('key', None)
        if key is None:
            key = self.key_df if isinstance(args[0], pd.DataFrame) else self.key
        is_df = isinstance(args[0], pd.DataFrame)
        f11 = aux.filter(*args, key=key, fdr=0.02, **kwargs)
        f12 = aux.filter(*args, fdr=0.02, **kwargs)

        self.assertEqual(f11.shape[0], 21)
        self.assertEqual(f12.shape[0], 21)

        for res in (f11, f12):
            labels = self._result_labels(res, is_df)
            self.assertEqual(labels, self._pep_expected,
                             'wrong PSMs returned: ' + ''.join(sorted(labels)))

        for kw in [dict(key=key, fdr=0.02, **kwargs), dict(fdr=0.02, **kwargs)]:
            with aux.filter(*args, full_output=False, **kw) as f:
                stream = list(f)
            self.assertEqual([self._psm_label(p, is_df) for p in stream],
                             [self._psm_label(p, is_df)
                              for p in self._psms_by_label(args, None, is_df, pep_mode=True)])
            self._check_stream_matches_full(*args, **dict(kw))

    def test_filter(self):
        self._run_check(self.psms)

    def test_filter_pep(self):
        self._run_check_pep(self.psms, pep=self.pep)

    def test_filter_does_not_mutate_input_list(self):
        for kwargs in [dict(key=self.key, is_decoy=self.is_decoy, fdr=0.5),
                       dict(key=self.key, is_decoy=self.is_decoy, fdr=0.5, formula=2),
                       dict(key=self.key, is_decoy=self.is_decoy, fdr=0.5,
                            remove_decoy=False, formula=1),
                       dict(key=self.key, is_decoy=self.is_decoy, fdr=0.5, remove_decoy=False),
                       dict(key=self.key, is_decoy=self.is_decoy, fdr=0.5, full_output=True),
                       dict(pep=self.pep, fdr=0.02),
                       dict(pep=self.pep, fdr=0.02, full_output=True)]:
            np.random.shuffle(psms)
            before = psms[:]
            if kwargs.get('full_output', False):
                aux.filter(psms, **kwargs)
            else:
                with aux.filter(psms, full_output=False, **kwargs) as f:
                    list(f)
            self.assertEqual(psms, before)

    def test_filter_does_not_mutate_input_array(self):
        dtype = [('score', np.int8), ('label', np.str_, 1), ('pep', np.float64)]
        psms = np.array(list(self.psms), dtype=dtype)
        for kwargs in [dict(key='score', is_decoy=self.is_decoy, fdr=0.5),
                       dict(key=self.key, is_decoy=self.is_decoy, fdr=0.5, full_output=True),
                       dict(key='score', pep=self.pep, fdr=0.02),
                       dict(key='score', pep='pep', fdr=0.02, full_output=True)]:

            before = psms.copy()
            if kwargs.pop('full_output', False):
                aux.filter(psms, **kwargs)
            else:
                with aux.filter(psms, full_output=False, **kwargs) as f:
                    list(f)
            self.assertTrue(np.array_equal(psms, before))

    def test_filter_does_not_mutate_input_dataframe(self):
        dtype = [('score', np.int8), ('label', np.str_, 1), ('pep', np.float64),
                 ('is decoy', np.bool_)]
        for kwargs in [dict(key='score', is_decoy='is decoy', fdr=0.5, full_output=False),
                       dict(key='score', is_decoy='is decoy', fdr=0.5, full_output=True),
                       dict(key='score', pep='pep', fdr=0.02, full_output=False),
                       dict(key='score', pep='pep', fdr=0.02, full_output=True)]:
            for index in [pd.RangeIndex(52), ['x', 'y'] * 26]:  # unique and duplicate labels
                psms = pd.DataFrame(
                    np.array([(s, l, p, self.is_decoy((s, l, p)))
                              for s, l, p in self.psms], dtype=dtype),
                    index=index)
                before = psms.copy(deep=True)
                if kwargs['full_output']:
                    aux.filter(psms, **kwargs)
                else:
                    with aux.filter(psms, **kwargs) as f:
                        list(f)
                pd.testing.assert_frame_equal(psms, before)

    def test_filter_chain(self):
        f = aux.filter.chain(self.psms, self.psms, key=self.key, is_decoy=self.is_decoy, fdr=0.5)
        self.assertEqual(f.shape[0], 52)

    def test_filter_chain_pep(self):
        f = aux.filter.chain(self.psms, self.psms, pep=self.pep, fdr=0.02)
        self.assertEqual(f.shape[0], 42)

    def test_filter_chain_with(self):
        with aux.filter.chain(self.psms, self.psms, key=self.key, is_decoy=self.is_decoy,
                              fdr=0.5, full_output=False) as f:
            f1 = list(f)
        self.assertEqual(len(f1), 52)

    def test_filter_pep_chain_with(self):
        with aux.filter.chain(self.psms, self.psms, pep=self.pep,
                              fdr=0.02, full_output=False) as f:
            f1 = list(f)
        self.assertEqual(len(f1), 42)

    def test_filter_chain_arr_str_key(self):
        dtype = [('score', np.int8), ('label', np.str_, 1), ('pep', np.float64)]
        psms = np.array(self.psms, dtype=dtype)
        f11 = aux.filter.chain(psms, psms, key='score', is_decoy=self.is_decoy, fdr=0.5)
        self.assertEqual(f11.shape[0], 52)

    def test_filter_pep_chain_arr_str_key(self):
        dtype = [('score', np.int8), ('label', np.str_, 1), ('pep', np.float64)]
        psms = np.array(self.psms, dtype=dtype)
        f = aux.filter.chain(psms, psms, key='score', pep=self.pep, fdr=0.02)
        self.assertEqual(f.shape[0], 42)

    def test_filter_chain_arr_str_key_with(self):
        dtype = [('score', np.int8), ('label', np.str_, 1), ('pep', np.float64)]
        psms = np.array(self.psms, dtype=dtype)
        with aux.filter.chain(psms, psms, key='score', is_decoy=self.is_decoy, fdr=0.5, full_output=False) as f:
            f1 = list(f)
        self.assertEqual(len(f1), 52)

    def test_filter_pep_chain_arr_str_key_with(self):
        dtype = [('score', np.int8), ('label', np.str_, 1), ('pep', np.float64)]
        psms = np.array(self.psms, dtype=dtype)
        with aux.filter.chain(psms, psms, key='score', pep=self.pep, fdr=0.02, full_output=False) as f:
            f1 = list(f)
        self.assertEqual(len(f1), 42)

    def test_filter_chain_from_iterable(self):
        f11 = aux.filter.chain.from_iterable([self.psms, self.psms], key=self.key, is_decoy=self.is_decoy, fdr=0.5)
        self.assertEqual(f11.shape[0], 52)

    def test_filter_pep_chain_from_iterable(self):
        f = aux.filter.chain.from_iterable([self.psms, self.psms], pep=self.pep, fdr=0.02)
        self.assertEqual(f.shape[0], 42)

    def test_filter_chain_from_iterable_with(self):
        with aux.filter.chain.from_iterable([self.psms, self.psms], key=self.key, is_decoy=self.is_decoy, fdr=0.5, full_output=False) as f:
            f11 = list(f)
        self.assertEqual(len(f11), 52)

    def test_filter_pep_chain_from_iterable_with(self):
        with aux.filter.chain.from_iterable([self.psms, self.psms], key=self.key, pep=self.pep, fdr=0.02, full_output=False) as f:
            f1 = list(f)
        self.assertEqual(len(f1), 42)

    def test_filter_array(self):
        dtype = [('score', np.int8), ('label', np.str_, 1), ('pep', np.float64)]
        psms = np.array(self.psms, dtype=dtype)
        self._run_check(psms)

    def test_filter_pep_array(self):
        dtype = [('score', np.int8), ('label', np.str_, 1), ('pep', np.float64)]
        psms = np.array(self.psms, dtype=dtype)
        self._run_check_pep(psms, pep=self.pep)

    def test_filter_array_str_is_decoy(self):
        dtype = [('score', np.int8), ('label', np.str_, 1), ('pep', np.float64), ('is decoy', np.bool_)]
        psms = np.array([(s, l, p, self.is_decoy((s, l, p))) for s, l, p in self.psms], dtype=dtype)
        self._run_check(psms, is_decoy='is decoy')

    def test_filter_pep_array_str_pep(self):
        dtype = [('score', np.int8), ('label', np.str_, 1), ('pep', np.float64), ('is decoy', np.bool_)]
        psms = np.array([(s, l, p, self.is_decoy((s, l, p))) for s, l, p in self.psms], dtype=dtype)
        self._run_check_pep(psms, pep='pep')

    def test_filter_array_str_is_decoy_str_key(self):
        dtype = [('score', np.int8), ('label', np.str_, 1), ('pep', np.float64), ('is decoy', np.bool_)]
        psms = np.array([(s, l, p, self.is_decoy((s, l, p))) for s, l, p in self.psms], dtype=dtype)
        self._run_check(psms, is_decoy='is decoy', key='score')

    def test_filter_pep_array_str_pep_str_key(self):
        dtype = [('score', np.int8), ('label', np.str_, 1), ('pep', np.float64), ('is decoy', np.bool_)]
        psms = np.array([(s, l, p, self.is_decoy((s, l, p))) for s, l, p in self.psms], dtype=dtype)
        self._run_check_pep(psms, pep='pep', key='score')

    def test_filter_array_list_key(self):
        dtype = [('score', np.int8), ('label', np.str_, 1), ('pep', np.float64)]
        psms = np.array(self.psms, dtype=dtype)
        key = [self.key(psm) for psm in psms]
        self._run_check(psms, key=key)

    def test_filter_pep_array_list_key(self):
        dtype = [('score', np.int8), ('label', np.str_, 1), ('pep', np.float64)]
        psms = np.array(self.psms, dtype=dtype)
        key = [self.key(psm) for psm in psms]
        self._run_check_pep(psms, key=key, pep=self.pep)

    def test_filter_pep_array_list_pep_key(self):
        dtype = [('score', np.int8), ('label', np.str_, 1), ('pep', np.float64)]
        psms = np.array(self.psms, dtype=dtype)
        pep = [self.pep(psm) for psm in psms]
        self._run_check_pep(psms, pep=pep)

    def test_filter_array_gen_key(self):
        dtype = [('score', np.int8), ('label', np.str_, 1), ('pep', np.float64)]
        psms = np.array(self.psms, dtype=dtype)
        key = (self.key(psm) for psm in psms)
        f = aux.filter(psms, key=key, is_decoy=self.is_decoy, fdr=0.5)
        self.assertEqual(f.shape[0], 26)
        key = (self.key(psm) for psm in psms)
        with aux.filter(psms, key=key, is_decoy=self.is_decoy, fdr=0.5, full_output=False) as f:
            f1 = list(f)
        self.assertEqual(len(f1), 26)

    def test_filter_pep_array_gen_key(self):
        dtype = [('score', np.int8), ('label', np.str_, 1), ('pep', np.float64)]
        psms = np.array(self.psms, dtype=dtype)
        key = (self.key(psm) for psm in psms)
        f = aux.filter(psms, key=key, pep=self.pep, fdr=0.02)
        self.assertEqual(f.shape[0], 21)
        key = (self.key(psm) for psm in psms)
        with aux.filter(psms, key=key, pep=self.pep, fdr=0.02, full_output=False) as f:
            f11 = list(f)
        self.assertEqual(len(f11), 21)

    def test_filter_array_iter_key_str_is_decoy(self):
        dtype = [('score', np.int8), ('label', np.str_, 1), ('pep', np.float64), ('is decoy', np.bool_)]
        psms = np.array([(s, l, p, self.is_decoy((s, l, p))) for s, l, p in self.psms], dtype=dtype)
        key = iter([self.key(psm) for psm in psms])
        f11 = aux.filter(psms, key=key, is_decoy='is decoy', fdr=0.5)
        self.assertEqual(f11.shape[0], 26)
        key = iter(self.key(psm) for psm in psms)
        with aux.filter(psms, key=key, is_decoy='is decoy', fdr=0.5, full_output=False) as f:
            f11 = list(f)
        self.assertEqual(len(f11), 26)

    def test_filter_pep_array_iter_key_str_is_decoy(self):
        dtype = [('score', np.int8), ('label', np.str_, 1), ('pep', np.float64), ('is decoy', np.bool_)]
        psms = np.array([(s, l, p, self.is_decoy((s, l, p))) for s, l, p in self.psms], dtype=dtype)
        key = iter([self.key(psm) for psm in psms])
        f = aux.filter(psms, key=key, pep='pep', fdr=0.02)
        self.assertEqual(f.shape[0], 21)
        key = iter(self.key(psm) for psm in psms)
        with aux.filter(psms, key=key, pep='pep', fdr=0.02, full_output=False) as f:
            f1 = list(f)
        self.assertEqual(len(f1), 21)

    def test_filter_array_arr_is_decoy(self):
        dtype = [('score', np.int8), ('label', np.str_, 1), ('pep', np.float64)]
        psms = np.array(self.psms, dtype=dtype)
        is_decoy = np.array([self.is_decoy(psm) for psm in self.psms])
        self._run_check(psms, is_decoy=is_decoy)

    def test_filter_pep_array_arr_is_decoy(self):
        dtype = [('score', np.int8), ('label', np.str_, 1), ('pep', np.float64)]
        psms = np.array(self.psms, dtype=dtype)
        pep = np.array([self.pep(psm) for psm in self.psms])
        self._run_check_pep(psms, pep=pep)

    def test_filter_dataframe(self):
        dtype = [('score', np.int8), ('label', np.str_, 1), ('pep', np.float64)]
        psms = pd.DataFrame(np.array(self.psms, dtype=dtype))
        self._run_check(psms)

    def test_filter_empty_dataframe(self):
        dtype = [('score', np.int8), ('label', np.str_, 1), ('pep', np.float64)]
        psms = pd.DataFrame(np.array([], dtype=dtype))
        f = aux.filter(psms, key=self.key_df, is_decoy=self.is_decoy_df, remove_decoy=False, formula=1, fdr=0.1)
        self.assertEqual(f.shape[0], 0)
        f = aux.qvalues(psms, key=self.key_df, is_decoy=self.is_decoy_df, remove_decoy=False, formula=1, full_output=True, fdr=0.1)
        self.assertEqual(f.shape[0], 0)

    def test_filter_pep_dataframe(self):
        dtype = [('score', np.int8), ('label', np.str_, 1), ('pep', np.float64)]
        psms = pd.DataFrame(np.array(self.psms, dtype=dtype))
        self._run_check_pep(psms, pep=self.pep_df)

    def test_filter_dataframe_str_key(self):
        dtype = [('score', np.int8), ('label', np.str_, 1), ('pep', np.float64)]
        psms = pd.DataFrame(np.array(self.psms, dtype=dtype))
        self._run_check(psms, key='score')

    def test_filter_pep_dataframe_str_key(self):
        dtype = [('score', np.int8), ('label', np.str_, 1), ('pep', np.float64)]
        psms = pd.DataFrame(np.array(self.psms, dtype=dtype))
        self._run_check_pep(psms, key='score', pep=self.pep_df)

    def test_filter_dataframe_str_is_decoy(self):
        dtype = [('score', np.int8), ('label', np.str_, 1), ('pep', np.float64), ('is decoy', np.bool_)]
        psms = np.array([(s, l, p, self.is_decoy((s, l, p))) for s, l, p in self.psms], dtype=dtype)
        psms = pd.DataFrame(psms)
        self._run_check(psms, is_decoy='is decoy')

    def test_filter_pep_dataframe_str_pep(self):
        dtype = [('score', np.int8), ('label', np.str_, 1), ('pep', np.float64), ('is decoy', np.bool_)]
        psms = np.array([(s, l, p, self.is_decoy((s, l, p))) for s, l, p in self.psms], dtype=dtype)
        psms = pd.DataFrame(psms)
        self._run_check(psms, pep='pep', key=self.key_df)

    def test_filter_dataframe_str_key_str_is_decoy(self):
        dtype = [('score', np.int8), ('label', np.str_, 1), ('pep', np.float64), ('is decoy', np.bool_)]
        psms = np.array([(s, l, p, self.is_decoy((s, l, p))) for s, l, p in self.psms], dtype=dtype)
        psms = pd.DataFrame(psms)
        self._run_check(psms, key='score', is_decoy='is decoy')

    def test_filter_empty_dataframe_str_key_str_is_decoy(self):
        # dtype = [('score', np.int8), ('label', np.str_, 1), ('pep', np.float64), ('is decoy', np.bool_)]
        psms = pd.DataFrame({'score': [], 'is decoy': []})
        f = aux.filter(psms, key='score', is_decoy='is decoy', fdr=0.1)
        self.assertEqual(f.shape[0], 0)
        f = aux.qvalues(psms, key='score', is_decoy='is decoy', remove_decoy=False, formula=1, full_output=True, fdr=0.01)
        self.assertEqual(f.shape[0], 0)

    def test_filter_pep_dataframe_str_key_str_pep(self):
        dtype = [('score', np.int8), ('label', np.str_, 1), ('pep', np.float64), ('is decoy', np.bool_)]
        psms = np.array([(s, l, p, self.is_decoy((s, l, p))) for s, l, p in self.psms], dtype=dtype)
        psms = pd.DataFrame(psms)
        self._run_check_pep(psms, key='score', pep='pep')

    def test_filter_dataframe_arr_key_str_is_decoy(self):
        dtype = [('score', np.int8), ('label', np.str_, 1), ('pep', np.float64), ('is decoy', np.bool_)]
        psms = np.array([(s, l, p, self.is_decoy((s, l, p))) for s, l, p in self.psms], dtype=dtype)
        key = psms['score']
        psms = pd.DataFrame(psms)
        self._run_check(psms, key=key, is_decoy='is decoy')

    def test_filter_pep_dataframe_arr_key_str_is_decoy(self):
        dtype = [('score', np.int8), ('label', np.str_, 1), ('pep', np.float64), ('is decoy', np.bool_)]
        psms = np.array([(s, l, p, self.is_decoy((s, l, p))) for s, l, p in self.psms], dtype=dtype)
        key = psms['score']
        psms = pd.DataFrame(psms)
        self._run_check(psms, key=key, pep='pep')

    def test_filter_dataframe_arr_key(self):
        dtype = [('score', np.int8), ('label', np.str_, 1), ('pep', np.float64), ('is decoy', np.bool_)]
        psms = np.array([(s, l, p, self.is_decoy((s, l, p))) for s, l, p in self.psms], dtype=dtype)
        key = psms['score']
        psms = pd.DataFrame(psms)
        self._run_check(psms, key=key)

    def test_filter_pep_dataframe_arr_key(self):
        dtype = [('score', np.int8), ('label', np.str_, 1), ('pep', np.float64), ('is decoy', np.bool_)]
        psms = np.array([(s, l, p, self.is_decoy((s, l, p))) for s, l, p in self.psms], dtype=dtype)
        key = psms['score']
        psms = pd.DataFrame(psms)
        self._run_check_pep(psms, key=key, pep=self.pep_df)

    def test_filter_dataframe_list_key_list_is_decoy(self):
        dtype = [('score', np.int8), ('label', np.str_, 1), ('pep', np.float64), ('is decoy', np.bool_)]
        psms = np.array([(s, l, p, self.is_decoy((s, l, p))) for s, l, p in self.psms], dtype=dtype)
        key = list(psms['score'])
        is_decoy = list(psms['is decoy'])
        psms = pd.DataFrame(psms)
        self._run_check(psms, key=key, is_decoy=is_decoy)

    def test_filter_pep_dataframe_list_key_list_pep(self):
        dtype = [('score', np.int8), ('label', np.str_, 1), ('pep', np.float64), ('is decoy', np.bool_)]
        psms = np.array([(s, l, p, self.is_decoy((s, l, p))) for s, l, p in self.psms], dtype=dtype)
        key = list(psms['score'])
        pep = list(psms['pep'])
        psms = pd.DataFrame(psms)
        self._run_check(psms, key=key, pep=pep)

    def test_filter_two_lists(self):
        i = np.random.randint(1, len(self.psms)-1)
        psms1 = self.psms[:i]
        psms2 = self.psms[i:]
        self._run_check(psms1, psms2)

    def test_filter_pep_two_lists(self):
        i = np.random.randint(1, len(self.psms)-1)
        psms1 = self.psms[:i]
        psms2 = self.psms[i:]
        self._run_check_pep(psms1, psms2, pep=self.pep)

    def test_filter_two_arrays(self):
        i = np.random.randint(1, len(self.psms)-1)
        dtype = [('score', np.int8), ('label', np.str_, 1), ('pep', np.float64)]
        psms1 = np.array(self.psms[:i], dtype=dtype)
        psms2 = np.array(self.psms[i:], dtype=dtype)
        self._run_check(psms1, psms2)

    def test_filter_pep_two_arrays(self):
        i = np.random.randint(1, len(self.psms)-1)
        dtype = [('score', np.int8), ('label', np.str_, 1), ('pep', np.float64)]
        psms1 = np.array(self.psms[:i], dtype=dtype)
        psms2 = np.array(self.psms[i:], dtype=dtype)
        self._run_check_pep(psms1, psms2, pep=self.pep)

    def test_filter_two_dataframes(self):
        i = np.random.randint(1, len(self.psms)-1)
        dtype = [('score', np.int8), ('label', np.str_, 1), ('pep', np.float64)]
        psms1 = pd.DataFrame(np.array(self.psms[:i], dtype=dtype))
        psms2 = pd.DataFrame(np.array(self.psms[i:], dtype=dtype))
        self._run_check(psms1, psms2)

    def test_filter_pep_two_dataframes(self):
        i = np.random.randint(1, len(self.psms)-1)
        dtype = [('score', np.int8), ('label', np.str_, 1), ('pep', np.float64)]
        psms1 = pd.DataFrame(np.array(self.psms[:i], dtype=dtype))
        psms2 = pd.DataFrame(np.array(self.psms[i:], dtype=dtype))
        self._run_check_pep(psms1, psms2, pep=self.pep_df)

    def test_filter_two_iters(self):
        i = np.random.randint(1, len(self.psms)-1)
        psms1 = iter(self.psms[:i])
        psms2 = iter(self.psms[i:])
        f11 = aux.filter(psms1, psms2, key=self.key, is_decoy=self.is_decoy, fdr=0.5)
        self.assertEqual(f11.shape[0], 26)
        psms1 = iter(self.psms[:i])
        psms2 = iter(self.psms[i:])
        with aux.filter(psms1, psms2, key=self.key, is_decoy=self.is_decoy, fdr=0.5, full_output=False) as f:
            f11 = list(f)
        self.assertEqual(len(f11), 26)

    def test_filter_pep_two_iters(self):
        i = np.random.randint(1, len(self.psms)-1)
        psms1 = iter(self.psms[:i])
        psms2 = iter(self.psms[i:])
        f = aux.filter(psms1, psms2, key=self.key, pep=self.pep, fdr=0.02)
        self.assertEqual(f.shape[0], 21)
        psms1 = iter(self.psms[:i])
        psms2 = iter(self.psms[i:])
        with aux.filter(psms1, psms2, key=self.key, pep=self.pep, fdr=0.02, full_output=False) as f:
            f1 = list(f)
        self.assertEqual(len(f1), 21)

    def test_filter_iter(self):
        psms = iter(self.psms)
        f = aux.filter(psms, key=self.key, is_decoy=self.is_decoy, fdr=0.5)
        self.assertEqual(f.shape[0], 26)
        psms = iter(self.psms)
        with aux.filter(psms, key=self.key, is_decoy=self.is_decoy, fdr=0.5, full_output=False) as f:
            f1 = list(f)
        self.assertEqual(len(f1), 26)

    def test_filter_pep_iter(self):
        psms = iter(self.psms)
        f = aux.filter(psms, key=self.key, pep=self.pep, fdr=0.02)
        self.assertEqual(f.shape[0], 21)
        psms = iter(self.psms)
        with aux.filter(psms, key=self.key, pep=self.pep, fdr=0.02, full_output=False) as f:
            f1 = list(f)
        self.assertEqual(len(f1), 21)

    def test_filter_two_iters_iter_key_iter_is_decoy(self):
        i = np.random.randint(1, len(self.psms)-1)
        psms1 = iter(self.psms[:i])
        psms2 = iter(self.psms[i:])
        key = iter(self.key(p) for p in self.psms)
        is_decoy = iter(self.is_decoy(p) for p in self.psms)
        f11 = aux.filter(psms1, psms2, key=key, is_decoy=is_decoy, fdr=0.5)
        self.assertEqual(f11.shape[0], 26)
        psms1 = iter(self.psms[:i])
        psms2 = iter(self.psms[i:])
        key = iter(self.key(p) for p in self.psms)
        is_decoy = iter(self.is_decoy(p) for p in self.psms)
        with aux.filter(psms1, psms2, key=key, is_decoy=is_decoy, fdr=0.5, full_output=False) as f:
            f11 = list(f)
        self.assertEqual(len(f11), 26)

    def test_filter_pep_two_iters_iter_key_iter_is_decoy(self):
        i = np.random.randint(1, len(self.psms)-1)
        psms1 = iter(self.psms[:i])
        psms2 = iter(self.psms[i:])
        key = iter(self.key(p) for p in self.psms)
        pep = iter(self.pep(p) for p in self.psms)
        f = aux.filter(psms1, psms2, key=key, pep=pep, fdr=0.02)
        self.assertEqual(f.shape[0], 21)
        psms1 = iter(self.psms[:i])
        psms2 = iter(self.psms[i:])
        key = iter(self.key(p) for p in self.psms)
        pep = iter(self.pep(p) for p in self.psms)
        with aux.filter(psms1, psms2, key=key, pep=pep, fdr=0.02, full_output=False) as f:
            f1 = list(f)
        self.assertEqual(len(f1), 21)

    def test_filter_two_arrays_str_key(self):
        i = np.random.randint(1, len(self.psms)-1)
        dtype = [('score', np.int8), ('label', np.str_, 1), ('pep', np.float64)]
        psms1 = np.array(self.psms[:i], dtype=dtype)
        psms2 = np.array(self.psms[i:], dtype=dtype)
        self._run_check(psms1, psms2, key='score')

    def test_filter_pep_two_arrays_str_key_str_pep(self):
        i = np.random.randint(1, len(self.psms)-1)
        dtype = [('score', np.int8), ('label', np.str_, 1), ('pep', np.float64)]
        psms1 = np.array(self.psms[:i], dtype=dtype)
        psms2 = np.array(self.psms[i:], dtype=dtype)
        self._run_check_pep(psms1, psms2, key='score', pep='pep')

    def test_filter_two_dataframes_str_key(self):
        i = np.random.randint(1, len(self.psms)-1)
        dtype = [('score', np.int8), ('label', np.str_, 1), ('pep', np.float64)]
        psms1 = pd.DataFrame(np.array(self.psms[:i], dtype=dtype))
        psms2 = pd.DataFrame(np.array(self.psms[i:], dtype=dtype))
        self._run_check(psms1, psms2, key='score')

    def test_filter_pep_two_dataframes_str_key(self):
        i = np.random.randint(1, len(self.psms)-1)
        dtype = [('score', np.int8), ('label', np.str_, 1), ('pep', np.float64)]
        psms1 = pd.DataFrame(np.array(self.psms[:i], dtype=dtype))
        psms2 = pd.DataFrame(np.array(self.psms[i:], dtype=dtype))
        self._run_check_pep(psms1, psms2, key='score', pep=self.pep_df)

    def test_filter_two_arrays_str_key_arr_is_decoy(self):
        i = np.random.randint(1, len(self.psms)-1)
        dtype = [('score', np.int8), ('label', np.str_, 1), ('pep', np.float64)]
        psms1 = np.array(self.psms[:i], dtype=dtype)
        psms2 = np.array(self.psms[i:], dtype=dtype)
        is_decoy = np.array([self.is_decoy(p) for p in self.psms])
        self._run_check(psms1, psms2, key='score', is_decoy=is_decoy)

    def test_filter_pep_two_arrays_str_key_arr_pep(self):
        i = np.random.randint(1, len(self.psms)-1)
        dtype = [('score', np.int8), ('label', np.str_, 1), ('pep', np.float64)]
        psms1 = np.array(self.psms[:i], dtype=dtype)
        psms2 = np.array(self.psms[i:], dtype=dtype)
        pep = np.array([self.pep(p) for p in self.psms])
        self._run_check_pep(psms1, psms2, key='score', pep=pep)

    def test_filter_two_dataframes_str_key_str_is_decoy(self):
        i = np.random.randint(1, len(self.psms)-1)
        dtype = [('score', np.int8), ('label', np.str_, 1), ('pep', np.float64), ('is decoy', np.bool_)]
        psms = np.array([(s, l, p, self.is_decoy((s, l, p))) for s, l, p in self.psms], dtype=dtype)
        psms1 = pd.DataFrame(psms[:i])
        psms2 = pd.DataFrame(psms[i:])
        self._run_check(psms1, psms2, key='score', is_decoy='is decoy')

    def test_filter_pep_two_dataframes_str_key_str_pep(self):
        i = np.random.randint(1, len(self.psms)-1)
        dtype = [('score', np.int8), ('label', np.str_, 1), ('pep', np.float64), ('is decoy', np.bool_)]
        psms = np.array([(s, l, p, self.is_decoy((s, l, p))) for s, l, p in self.psms], dtype=dtype)
        psms1 = pd.DataFrame(psms[:i])
        psms2 = pd.DataFrame(psms[i:])
        self._run_check_pep(psms1, psms2, key='score', pep='pep')

    def test_filter_two_dataframes_str_key_arr_is_decoy(self):
        i = np.random.randint(1, len(self.psms)-1)
        dtype = [('score', np.int8), ('label', np.str_, 1), ('pep', np.float64), ('is decoy', np.bool_)]
        psms = np.array([(s, l, p, self.is_decoy((s, l, p))) for s, l, p in self.psms], dtype=dtype)
        is_decoy = psms['is decoy']
        psms1 = pd.DataFrame(psms[:i])
        psms2 = pd.DataFrame(psms[i:])
        self._run_check(psms1, psms2, key='score', is_decoy=is_decoy)

    def test_filter_pep_two_dataframes_str_key_arr_pep(self):
        i = np.random.randint(1, len(self.psms)-1)
        dtype = [('score', np.int8), ('label', np.str_, 1), ('pep', np.float64), ('is decoy', np.bool_)]
        psms = np.array([(s, l, p, self.is_decoy((s, l, p))) for s, l, p in self.psms], dtype=dtype)
        pep = psms['pep']
        psms1 = pd.DataFrame(psms[:i])
        psms2 = pd.DataFrame(psms[i:])
        self._run_check_pep(psms1, psms2, key='score', pep=pep)

    def test_filter_two_dataframes_str_key_iter_is_decoy(self):
        i = np.random.randint(1, len(self.psms)-1)
        dtype = [('score', np.int8), ('label', np.str_, 1), ('pep', np.float64), ('is decoy', np.bool_)]
        psms = np.array([(s, l, p, self.is_decoy((s, l, p))) for s, l, p in self.psms], dtype=dtype)
        is_decoy = iter(psms['is decoy'])
        psms1 = pd.DataFrame(psms[:i])
        psms2 = pd.DataFrame(psms[i:])
        f11 = aux.filter(psms1, psms2, key='score', is_decoy=is_decoy, fdr=0.5)
        self.assertEqual(f11.shape[0], 26)
        is_decoy = iter(psms['is decoy'])
        with aux.filter(psms1, psms2, key='score', is_decoy=is_decoy, fdr=0.5, full_output=False) as f:
            f11 = list(f)
        self.assertEqual(len(f11), 26)

    def test_filter_pep_two_dataframes_str_key_iter_pep(self):
        i = np.random.randint(1, len(self.psms)-1)
        dtype = [('score', np.int8), ('label', np.str_, 1), ('pep', np.float64), ('is decoy', np.bool_)]
        psms = np.array([(s, l, p, self.is_decoy((s, l, p))) for s, l, p in self.psms], dtype=dtype)
        pep = iter(psms['pep'])
        psms1 = pd.DataFrame(psms[:i])
        psms2 = pd.DataFrame(psms[i:])
        f = aux.filter(psms1, psms2, key='score', pep=pep, fdr=0.02)
        self.assertEqual(f.shape[0], 21)
        pep = iter(psms['pep'])
        with aux.filter(psms1, psms2, key='score', pep=pep, fdr=0.02, full_output=False) as f:
            f1 = list(f)
        self.assertEqual(len(f1), 21)


class FDRTest(unittest.TestCase):
    is_decoy = staticmethod(lambda x: x[1].islower())
    pep = staticmethod(op.itemgetter(2))

    def _run_check(self, psms, **kwargs):
        is_decoy = kwargs.pop('is_decoy', self.is_decoy)
        pep = kwargs.pop('pep', self.pep)
        self.assertAlmostEqual(aux.fdr(psms, is_decoy=is_decoy, formula=1), 1.0)
        self.assertAlmostEqual(aux.fdr(psms, is_decoy=is_decoy, formula=2), 1.0)
        self.assertAlmostEqual(aux.fdr(psms, pep=pep), 0.0355)

    def test_fdr(self):
        self._run_check(psms)

    def test_fdr_iter(self):
        self.assertAlmostEqual(aux.fdr(iter(psms), is_decoy=self.is_decoy), 1.0)
        self.assertAlmostEqual(aux.fdr(iter(psms), pep=self.pep), 0.0355)
        isd = [self.is_decoy((s, l, p)) for s, l, p in psms]
        pep = [self.pep((s, l, p)) for s, l, p in psms]
        self.assertAlmostEqual(aux.fdr(iter(psms), is_decoy=iter(isd)), 1.0)
        self.assertAlmostEqual(aux.fdr(iter(psms), pep=iter(pep)), 0.0355)

    def test_fdr_array_str(self):
        dtype = [('score', np.int8), ('label', np.str_, 1), ('pep', np.float64), ('is decoy', np.bool_)]
        psms_ = np.array([(s, l, p, self.is_decoy((s, l, p))) for s, l, p in psms], dtype=dtype)
        self._run_check(psms_, is_decoy='is decoy', pep='pep')

    def test_fdr_df_str(self):
        dtype = [('score', np.int8), ('label', np.str_, 1), ('pep', np.float64), ('is decoy', np.bool_)]
        psms_ = np.array([(s, l, p, self.is_decoy((s, l, p))) for s, l, p in psms], dtype=dtype)
        psms1 = pd.DataFrame(psms_)
        self._run_check(psms1, is_decoy='is decoy', pep='pep')

    def test_fdr_no_psms(self):
        isd = [self.is_decoy((s, l, p)) for s, l, p in psms]
        pep = [self.pep((s, l, p)) for s, l, p in psms]
        self._run_check(None, is_decoy=isd, pep=pep)

    def test_fdr_list(self):
        isd = [self.is_decoy((s, l, p)) for s, l, p in psms]
        pep = [self.pep((s, l, p)) for s, l, p in psms]
        self._run_check(psms, is_decoy=isd, pep=pep)

    def test_fdr_correction2_no_decoys(self):
        isd = [False] * 20
        self.assertAlmostEqual(aux.fdr(is_decoy=isd, correction=2), 0.05, places=5)
        self.assertAlmostEqual(aux.fdr(is_decoy=isd, correction=2, formula=2), 0.05, places=5)

    def test_sigma_T(self):
        self.assertAlmostEqual(aux.sigma_T(psms, is_decoy=self.is_decoy), 7.348469228)

    def test_sigma_fdr(self):
        self.assertAlmostEqual(aux.sigma_fdr(psms, is_decoy=self.is_decoy), 0.28263343)


class RegressionTest(unittest.TestCase):
    x = [1, 2, 3]
    y = [3, 5, 7]
    a = 2
    b = 1
    r = 1
    stderr = 0

    def _test_linreg(self, result):
        a, b, r, stderr = result
        self.assertAlmostEqual(a, self.a)
        self.assertAlmostEqual(b, self.b)
        self.assertAlmostEqual(r, self.r)
        self.assertAlmostEqual(stderr, self.stderr)

    def test_linear_regression_simple(self):
        result = aux.linear_regression(self.x, self.y)
        self._test_linreg(result)

    def test_linear_regression_simple_vertical(self):
        result = aux.linear_regression_vertical(self.x, self.y)
        self._test_linreg(result)

    def test_linear_regression_simple_perpendicular(self):
        result = aux.linear_regression_perpendicular(self.x, self.y)
        self._test_linreg(result)

    def test_fixed_intercept_integer_inputs(self):
        x = np.array([100, 150, 300], dtype=np.int16)
        y = 2 * x + 1
        result = aux.linear_regression_vertical(x, y, b=1)
        self._test_linreg(result)

    def test_linear_regression_fixed_b(self):
        a, b, r, stderr = aux.linear_regression([1, 2, 3, 4], [3, 5, 7, 9.5], b=0.0)
        self.assertAlmostEqual(a, 2.4)
        self.assertEqual(b, 0.0)

    def test_linear_regression_no_y_list(self):
        x = list(zip(self.x, self.y))
        result = aux.linear_regression(x)
        self._test_linreg(result)

    def test_linear_regression_no_y_list_vertical(self):
        x = list(zip(self.x, self.y))
        result = aux.linear_regression_vertical(x)
        self._test_linreg(result)

    def test_linear_regression_no_y_list_perpendicular(self):
        x = list(zip(self.x, self.y))
        result = aux.linear_regression_perpendicular(x)
        self._test_linreg(result)

    def test_linear_regression_no_y_arr(self):
        x = np.array(list(zip(self.x, self.y)))
        result = aux.linear_regression(x)
        self._test_linreg(result)

    def test_linear_regression_no_y_arr_vertical(self):
        x = np.array(list(zip(self.x, self.y)))
        result = aux.linear_regression_vertical(x)
        self._test_linreg(result)

    def test_linear_regression_no_y_arr_perpendicular(self):
        x = np.array(list(zip(self.x, self.y)))
        result = aux.linear_regression_perpendicular(x)
        self._test_linreg(result)

    def test_linear_regression_shape_exception_vertical(self):
        with self.assertRaises(aux.PyteomicsError):
            aux.linear_regression_vertical(self.x)

    def test_linear_regression_shape_exception_perpendicular(self):
        with self.assertRaises(aux.PyteomicsError):
            aux.linear_regression_perpendicular(self.x)


class OffsetIndexTest(unittest.TestCase):
    def setUp(self):
        self.sequence = [(str(i), i) for i in range(10)]
        self.index = aux.OffsetIndex(self.sequence)

    def test_index_sequence(self):
        self.assertEqual(self.index.index_sequence, tuple(self.sequence))

    def test_find(self):
        self.assertEqual(self.index.find('3'), 3)

    def test_from_index(self):
        self.assertEqual(self.index.from_index(3), '3')
        self.assertEqual(self.index.from_index(4, True), ('4', 4))

    def test_from_slice(self):
        self.assertEqual(self.index.from_slice(slice(1, 3)), ['1', '2'])
        self.assertEqual(self.index.from_slice(slice(1, 3), True), self.sequence[1:3])

    def test_between(self):
        self.assertEqual(self.index.between('1', '3'), ['1', '2', '3'])
        self.assertEqual(self.index.between('1', '3', True), [('1', 1), ('2', 2), ('3', 3)])
        self.assertEqual(self.index.between('3', '1'), ['1', '2', '3'])
        self.assertEqual(self.index.between(None, '3'), ['0', '1', '2', '3'])
        self.assertEqual(self.index.between('8', None), ['8', '9'])


class MaskedArrayConversionTest(unittest.TestCase):
    def test_ensure_masked_array_from_list(self):
        converter = aux.MaskedArrayConversionMixin()
        array = converter._ensure_masked_array('charge array', [0, 2])
        self.assertEqual(array.tolist(), [None, 2])


class KeepStateTest(unittest.TestCase):
    def test_restores_position_after_error(self):
        stream = io.BytesIO(b'abcdef')
        stream.seek(3)

        @aux._keepstate
        def fail_after_reading(handle):
            handle.read(1)
            raise RuntimeError('parse failed')

        with self.assertRaises(RuntimeError):
            fail_after_reading(stream)
        self.assertEqual(stream.tell(), 3)


class UseIndexTest(unittest.TestCase):
    class MockFile:
        def __init__(self, seekable, mode):
            if mode is not None:
                self.mode = mode
            if seekable is not None:
                self._seekable = seekable

        def seekable(self):
            return getattr(self, '_seekable', None)

    def _check_file_object(self, fo, value):
        with warnings.catch_warnings(record=True) as w:
            warnings.simplefilter('always')
            result = aux._check_use_index(fo, None, None)
            self.assertEqual(len(w), 0)
        self.assertEqual(result, value)

    def test_str_name(self):
        for ui in [False, True]:
            for default in [False, True]:
                self.assertEqual(aux._check_use_index('test.mgf', ui, default), ui)

    def test_textfile(self):
        with open('test.fasta') as f:
            self._check_file_object(f, False)

    def test_binfile(self):
        with open('test.mgf', 'rb') as f:
            self._check_file_object(f, True)

    def test_tmpfile_text(self):
        with tempfile.TemporaryFile(mode='r') as f:
            self._check_file_object(f, False)

    def test_tmpfile_bin(self):
        with tempfile.TemporaryFile(mode='wb') as f:
            self._check_file_object(f, True)

    def test_stringio(self):
        try:
            from io import StringIO
        except ImportError:
            from StringIO import StringIO
        with StringIO(u'test') as f:
            with warnings.catch_warnings(record=True) as w:
                warnings.simplefilter('always')
                aux._check_use_index(f, None, None)
                self.assertEqual(len(w), 1)
                self.assertIs(w[0].category, UserWarning)

    def test_error_not_seekable(self):
        source = UseIndexTest.MockFile(False, 'rb')
        self.assertRaises(aux.PyteomicsError, aux._check_use_index, source, None, None)

    def test_warning_not_seekable(self):
        source = UseIndexTest.MockFile(False, 'r')
        with warnings.catch_warnings(record=True) as w:
            warnings.simplefilter('always')
            aux._check_use_index(source, True, None)
            self.assertEqual(len(w), 1)
            self.assertIs(w[0].category, UserWarning)
            self.assertIn('is not seekable', str(w[0].message))

    def test_warning_wrong_mode(self):
        for m in ['rb', 'r']:
            source = UseIndexTest.MockFile(True, m)
            with warnings.catch_warnings(record=True) as w:
                warnings.simplefilter('always')
                aux._check_use_index(source, 'b' not in m, None)
                self.assertEqual(len(w), 1)
                self.assertIs(w[0].category, UserWarning)
                self.assertIn('Setting `use_index` to {}'.format('b' in m), str(w[0].message))

    def test_warning_no_mode(self):
        source = UseIndexTest.MockFile(None, None)
        with warnings.catch_warnings(record=True) as w:
            warnings.simplefilter('always')
            aux._check_use_index(source, None, None)
            self.assertEqual(len(w), 1)
            self.assertIs(w[0].category, UserWarning)
            self.assertIn('Could not check mode', str(w[0].message))


class VersionTest(unittest.TestCase):

    def test_short_version(self):
        self.assertEqual(version.VersionInfo('1.2'), ('1', '2', None, None, None))

    def test_longer_version(self):
        self.assertEqual(version.VersionInfo('1.2.3'), ('1', '2', '3', None, None))

    def test_short_dev_version(self):
        self.assertEqual(version.VersionInfo('1.2dev3'), ('1', '2', None, 'dev', '3'))

    def test_longer_dev_version(self):
        self.assertEqual(version.VersionInfo('1.2.3dev4'), ('1', '2', '3', 'dev', '4'))


if __name__ == '__main__':
    with warnings.catch_warnings():
        warnings.simplefilter('error')
        unittest.main()
