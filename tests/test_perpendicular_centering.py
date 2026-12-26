import numpy as np

from pyteomics.auxiliary.math import linear_regression_perpendicular


def test_perpendicular_centering():
    data = np.array([[1e8, 0], [1e8 + 8, 8]], dtype=np.float32)
    slope, intercept, _, _ = linear_regression_perpendicular(data)
    np.testing.assert_allclose([slope, intercept], [1, -1e8])
