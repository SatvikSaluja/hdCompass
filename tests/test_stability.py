import numpy as np

from hdcompass.stability.data import Block, FeatureMap
from hdcompass.stability.estimators import LAGS, fit_covariance
from hdcompass.stability.geometry import ClosedCurve, transport, wrapdiff


def test_normal_projection_and_transport():
    t = np.linspace(0, 2 * np.pi, 300, endpoint=False)
    x = np.c_[np.cos(t), np.sin(t), 0 * t]
    curve = ClosedCurve.fit(x, t, 1)
    result = curve.project(1.15 * x + [0, 0, 0.3])
    np.testing.assert_allclose(wrapdiff(result["theta"] - t), 0, atol=1e-6)
    np.testing.assert_allclose(result["distance"], np.hypot(0.15, 0.3), atol=0.001)
    old, new = result["tangent"][:-1], result["tangent"][1:]
    moved, ok = transport(result["residual"][:-1], old, new)
    assert ok.all()
    np.testing.assert_allclose((moved * new).sum(1), 0, atol=1e-9)


def test_covariance_separates_white_noise():
    cov = np.r_[10, 2 * np.exp(-3 * LAGS) + 1]
    r = fit_covariance([np.c_[np.ones(6), cov]])
    assert abs(r["kappa"] - 3) < 0.1
    assert abs(r["observation_variance"] - 7) < 0.1
    assert fit_covariance([np.c_[np.ones(6), np.r_[10, np.zeros(5)]]])["flags"]


def test_feature_fit_excludes_test():
    x = np.ones((100, 5))
    x[:, 0] = 0
    train = Block(np.arange(100), x, "wake", "manifold", 0)
    test = Block(np.arange(100), x + 500, "wake", "test", 1)
    fm = FeatureMap.fit([train, test], 0.1)
    assert list(fm.keep) == [1, 2, 3, 4]
    np.testing.assert_allclose(fm.mean, 1)
