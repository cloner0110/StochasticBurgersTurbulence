"""Accuracy and conservation properties of the spatial operators."""
import numpy as np
import pytest

from burgulence import kernels as K
from burgulence.filters import transfer_function

ORDERS = (2, 4, 6)


def _field(n):
    h = 2.0 * np.pi / n
    x = np.arange(n) * h
    u = np.sin(x) + 0.5 * np.cos(3.0 * x)
    du = np.cos(x) - 1.5 * np.sin(3.0 * x)
    d2u = -np.sin(x) - 4.5 * np.cos(3.0 * x)
    return h, x, u, du, d2u


def _rate(err):
    err = np.asarray(err)
    return np.log2(err[:-1] / err[1:])[-1]


@pytest.mark.parametrize("order", ORDERS)
def test_nodal_operators_have_formal_order(order):
    e_d, e_l, e_c, e_div, e_adv = [], [], [], [], []
    for n in (32, 64, 128):
        h, x, u, du, d2u = _field(n)
        p = K.pad(u, K.G)
        e_d.append(np.abs(K.ddx(p, n, h, order) - du).max())
        e_l.append(np.abs(K.lap(p, n, h, order) - d2u).max())
        e_c.append(np.abs(K.conv_skew(p, n, h, order) - u * du).max())
        e_div.append(np.abs(K.conv_div(p, n, h, order) - u * du).max())
        e_adv.append(np.abs(K.conv_adv(p, n, h, order) - u * du).max())
    for err in (e_d, e_l, e_c, e_div, e_adv):
        assert _rate(err) == pytest.approx(order, abs=0.15)


@pytest.mark.parametrize("order", ORDERS)
def test_staggered_operators_have_formal_order(order):
    e_g, e_d = [], []
    for n in (32, 64, 128):
        h, x, u, du, _ = _field(n)
        xm = x + 0.5 * h
        e_g.append(np.abs(K.grad_stag(K.pad(u, K.G), n, h, order) - (np.cos(xm) - 1.5 * np.sin(3 * xm))).max())
        um = np.sin(xm) + 0.5 * np.cos(3 * xm)
        e_d.append(np.abs(K.div_stag(K.pad(um, K.G), n, h, order) - du).max())
    assert _rate(e_g) == pytest.approx(order, abs=0.15)
    assert _rate(e_d) == pytest.approx(order, abs=0.15)


def test_weno5_is_fifth_order_on_smooth_data():
    err = []
    for n in (64, 128, 256):
        h = 2.0 * np.pi / n
        x = np.arange(n) * h
        u = 1.0 + 0.3 * np.sin(x)
        err.append(np.abs(K.conv_weno5(K.pad(u, K.G), n, h) - 0.3 * u * np.cos(x)).max())
    assert _rate(err) > 4.5


@pytest.mark.parametrize("order", ORDERS)
def test_skew_form_conserves_momentum_and_energy(order):
    rng = np.random.default_rng(order)
    n = 200
    h = 2.0 * np.pi / n
    u = rng.standard_normal(n)
    p = K.pad(u, K.G)
    c = K.conv_skew(p, n, h, order)
    scale = np.abs(u).max() ** 3 / h
    assert abs(c.sum()) < 1e-11 * n * scale
    assert abs(np.dot(u, c)) < 1e-11 * n * scale


@pytest.mark.parametrize("order", ORDERS)
def test_divergence_and_advective_forms_conserve_momentum_only(order):
    rng = np.random.default_rng(10 + order)
    n = 200
    h = 2.0 * np.pi / n
    u = rng.standard_normal(n)
    p = K.pad(u, K.G)
    c = K.conv_div(p, n, h, order)
    assert abs(c.sum()) < 1e-9 * n / h
    assert abs(np.dot(u, c)) > 1.0  # energy is not conserved
    a = K.conv_adv(p, n, h, order)
    assert abs(a.sum()) < 1e-9 * n / h  # the central advective form conserves momentum as well
    assert abs(np.dot(u, a)) > 1.0
    # its energy error is -2 times that of the divergence form
    assert np.isclose(np.dot(u, a), -2.0 * np.dot(u, c), rtol=1e-10)
    # the conservative form is the 2/3 - 1/3 combination of the two
    assert np.allclose(K.conv_skew(p, n, h, order), (2.0 * c + a) / 3.0, rtol=1e-12, atol=1e-9)


def test_weno5_conserves_momentum_and_dissipates_energy():
    rng = np.random.default_rng(3)
    n = 128
    h = 2.0 * np.pi / n
    u = rng.standard_normal(n)
    c = K.conv_weno5(K.pad(u, K.G), n, h)
    assert abs(c.sum()) < 1e-9 * n / h
    assert np.dot(u, c) > 0.0


@pytest.mark.parametrize("order", ORDERS)
def test_staggered_pair_satisfies_summation_by_parts(order):
    rng = np.random.default_rng(order)
    n = 96
    h = 2.0 * np.pi / n
    u = rng.standard_normal(n)
    q = rng.standard_normal(n)
    lhs = np.dot(u, K.div_stag(K.pad(q, K.G), n, h, order))
    rhs = -np.dot(K.grad_stag(K.pad(u, K.G), n, h, order), q)
    assert lhs == pytest.approx(rhs, rel=1e-11, abs=1e-9)


@pytest.mark.parametrize("order", ORDERS)
def test_laplacian_is_negative_semi_definite(order):
    rng = np.random.default_rng(order)
    n = 64
    h = 2.0 * np.pi / n
    for _ in range(5):
        u = rng.standard_normal(n)
        assert np.dot(u, K.lap(K.pad(u, K.G), n, h, order)) <= 0.0


@pytest.mark.parametrize("kind,code", [("trapezoid", K.FILTER_TRAPEZOID), ("simpson", K.FILTER_SIMPSON)])
def test_discrete_test_filter_matches_transfer_function(kind, code):
    n = 64
    h = 2.0 * np.pi / n
    x = np.arange(n) * h
    for m in (1, 5, 17, 31):
        g = transfer_function(kind, np.array([float(m)]), h)[0]
        assert np.allclose(K.tfilter(np.cos(m * x), code), g * np.cos(m * x), atol=1e-13)
    # constants are preserved, the mean is preserved
    rng = np.random.default_rng(0)
    f = rng.standard_normal(n)
    assert K.tfilter(f, code).mean() == pytest.approx(f.mean(), abs=1e-14)
