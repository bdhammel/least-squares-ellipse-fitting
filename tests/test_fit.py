import numpy as np
import numpy.testing as nptest
import pytest

from ellipse import LsqEllipse


def _normalize_result(major, minor, phi):
    """Map parameters back to original orientation.

    If phi > np.pi/2 then we are actually measuring a tall ellipse
    chaneg this to measure angle of the waist
    """
    if phi >= np.pi/2:
        width, height = minor, major
        phi -= np.pi/2
    else:
        width, height = major, minor

    return width, height, phi


# phi needs to be < (1/4 * pi) and width != height or test is degenerate
@pytest.mark.parametrize('center', [[1, 1], [0, 1]])
@pytest.mark.parametrize('width', [.4, 10])
@pytest.mark.parametrize('height', [.2, 3])
@pytest.mark.parametrize('phi', [np.pi/5, np.pi/13])
def test_ellipse_fit(make_ellipse, center, width, height, phi):
    X = make_ellipse(
        center=center,
        width=width,
        height=height,
        phi=phi,
        n_points=10
    )
    elp = LsqEllipse()
    elp.fit(X)
    _center, _major, _minor, _phi = elp.as_parameters()

    _width, _height, _phi = _normalize_result(_major, _minor, _phi)

    nptest.assert_array_almost_equal(_center, center)
    nptest.assert_almost_equal(_width, width)
    nptest.assert_almost_equal(_height, height)
    nptest.assert_almost_equal(_phi, phi)


def test_minimum_data_points(make_ellipse):
    X = make_ellipse(
        center=[0, 0],
        width=1,
        height=.5,
        phi=np.pi/20,
        n_points=5
    )
    elp = LsqEllipse()
    elp.fit(X)
    _center, _major, _minor, _phi = elp.as_parameters()

    _width, _height, _phi = _normalize_result(_major, _minor, _phi)

    nptest.assert_array_almost_equal(_center, [0, 0])
    nptest.assert_almost_equal(_width, 1)
    nptest.assert_almost_equal(_height, .5)
    nptest.assert_almost_equal(_phi, np.pi/20)


def test_less_than_minimum_data_points_raises_err(make_ellipse):
    X = make_ellipse(
        center=[0, 0],
        width=1,
        height=.5,
        phi=0,
        n_points=4
    )
    elp = LsqEllipse()
    with pytest.raises(ValueError):
        elp.fit(X)


def test_cannot_get_coef_without_fitting():
    elp = LsqEllipse()
    with pytest.raises(ValueError):
        _ = elp.coefficients


@pytest.mark.parametrize('n_points', [6, 100])
def test_return_fit_returns_correct_ellipse(make_ellipse, n_points):
    center, width, height, phi = [1, -2], 1, .5, np.pi/7
    X = make_ellipse(
        center=center,
        width=width,
        height=height,
        phi=phi,
        n_points=n_points
    )

    elp = LsqEllipse().fit(X)
    t = np.linspace(0, 1.8 * np.pi, n_points)
    x = elp.return_fit(t=t)

    # Each returned point, rotated into the frame of the true ellipse, must
    # satisfy (u/width)**2 + (v/height)**2 == 1. Unlike comparing against X
    # point by point, this does not depend on how as_parameters labels
    # width, height and phi.
    dx, dy = (x - center).T
    u = dx * np.cos(phi) + dy * np.sin(phi)
    v = -dx * np.sin(phi) + dy * np.cos(phi)
    assert x.shape == (n_points, 2)
    nptest.assert_allclose((u / width)**2 + (v / height)**2, 1)


def test_noisy_ellipse_fit(make_ellipse):
    X = make_ellipse(
        center=[1, 1],
        width=3,
        height=1,
        phi=np.pi/5,
        n_points=200,
        noise=.01
    )
    elp = LsqEllipse().fit(X)
    _center, _major, _minor, _phi = elp.as_parameters()

    _width, _height, _phi = _normalize_result(_major, _minor, _phi)

    nptest.assert_allclose(_center, [1, 1], atol=.01)
    nptest.assert_allclose(_width, 3, atol=.01)
    nptest.assert_allclose(_height, 1, atol=.01)
    nptest.assert_allclose(_phi, np.pi/5, atol=.01)


# 5 points (the minimum) on a circle give a == c exactly. as_parameters divided
# by (a - c) until 1eff720 (Dec 2021), which made the 5-point case return NaN and
# was marked xfail; since then it passes, so it runs as a normal case here.
@pytest.mark.parametrize('n_points', [5, 50])
def test_if_perfect_circle(make_ellipse, n_points):
    X = make_ellipse(
        center=[0, 0],
        width=1,
        height=1,
        phi=0,
        n_points=n_points
    )

    elp = LsqEllipse().fit(X)
    _center, _width, _height, _phi = elp.as_parameters()

    nptest.assert_array_almost_equal(_center, [0, 0])
    nptest.assert_almost_equal(_width, 1)
    nptest.assert_almost_equal(_height, 1)
    # nptest.assert_almost_equal(_phi, 0)
