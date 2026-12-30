import numpy as np

from pyteomics.auxiliary.structures import PyteomicsError
from pyteomics.auxiliary.target_decoy import _calculate_qvalues, _make_fdr, _sigma_T


def test_validate_decoy_ratio():
    fdr = _make_fdr(None, None)
    flags = np.array([False, False, True])
    scores = np.arange(3.)
    for ratio in (-1, 0, np.inf, np.nan):
        with np.testing.assert_raises(PyteomicsError):
            _calculate_qvalues(scores, flags, ratio=ratio)
        with np.testing.assert_raises(PyteomicsError):
            fdr(is_decoy=flags, ratio=ratio)
        with np.testing.assert_raises(PyteomicsError):
            _sigma_T(1, ratio)
    assert fdr(is_decoy=flags, ratio=2) == 0.25
