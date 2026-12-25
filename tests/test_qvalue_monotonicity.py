import numpy as np

from pyteomics.auxiliary.target_decoy import _calculate_qvalues


def test_qvalues_with_ties_and_missing_peps():
    for scores, values, peps in [
        ([1, 1, 1, 2, 3, 3], [False, False, True, False, False, True], False),
        ([1, 2, 2, 3], [0.2, 0.1, 0.5, 0.1], True),
        ([1, 2, 3], [0.1, 0.2, np.nan], True),
        ([], [], True),
    ]:
        values = np.asarray(values)
        expected = values.cumsum(dtype=float) / np.arange(1, len(scores) + 1)
        if not peps:
            expected *= 2
        for i in range(len(scores) - 1, 0, -1):
            if scores[i] == scores[i - 1] or expected[i - 1] > expected[i]:
                expected[i - 1] = expected[i]
        actual = _calculate_qvalues(np.asarray(scores), values, peps=peps)
        np.testing.assert_allclose(actual, expected)
