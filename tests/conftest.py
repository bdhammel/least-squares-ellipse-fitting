import numpy as np
import pytest


def _make_ellipse(center, width, height, phi, n_points, noise=0.0, seed=0):
    """Sample points along an ellipse, optionally with Gaussian noise.

    Points run from t=0 to t=1.8*pi rather than 2*pi, so the first and last
    points never coincide; with 5 points a duplicate would leave too few
    distinct points to fit.

    Parameters
    ----------
    center : sequence of float
        (x0, y0)
    width, height : float
        Semi-axes along the x and y directions before rotation
    phi : float
        Counterclockwise rotation [radians] of the width axis from the x-axis
    n_points : int
        Number of points to return
    noise : float
        Standard deviation of the Gaussian noise added to x and y
    seed : int
        Seed for the noise, so that a noisy test gives the same data every run

    Returns
    -------
    X : array, shape (n_points, 2)
    """
    t = np.linspace(0, 1.8 * np.pi, n_points)

    x = (center[0] + width * np.cos(t) * np.cos(phi) - height * np.sin(t) * np.sin(phi))
    y = (center[1] + width * np.cos(t) * np.sin(phi) + height * np.sin(t) * np.cos(phi))
    X = np.c_[x, y]

    if noise:
        X = X + noise * np.random.default_rng(seed).standard_normal(X.shape)

    return X


@pytest.fixture
def make_ellipse():
    """Return a function that samples (noisy) points from an ellipse."""
    return _make_ellipse


def pytest_collection_modifyitems(config, items):
    # numpy>=2.5 makes linalg.eig always return complex (numpy gh-30411), so the
    # LsqEllipse doctest prints complex numbers. Fix tracked in home-4gs.1. Once
    # it lands the doctest XPASSes, which xfail_strict turns into a failure:
    # delete this hook then.
    if np.lib.NumpyVersion(np.__version__) < "2.5.0":
        return
    for item in items:
        if item.nodeid == "ellipse.py::ellipse.LsqEllipse":
            item.add_marker(pytest.mark.xfail(
                reason="numpy>=2.5 returns complex results (home-4gs.1)"
            ))
