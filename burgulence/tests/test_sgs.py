"""Subgrid-scale closures and the dynamic procedure."""
import numpy as np
import pytest

import burgulence as bg
from burgulence import kernels as K
from burgulence.apriori import dynamic_coefficients

MODELS = ("smag", "dsmag", "dwl", "tke", "grad", "dgrad")


def _field(n=128, seed=0):
    rng = np.random.default_rng(seed)
    x = np.arange(n) * 2.0 * np.pi / n
    u = 0.1 * np.sin(x) + 0.05 * np.sin(3 * x + 1.0) + 0.01 * rng.standard_normal(n)
    return x, u


def _terms(model, stencil, order=4, seed=0, **kw):
    cfg = bg.Config(n=128, model=model, sgs_stencil=stencil, order=order, **kw)
    prm = cfg.params()
    _, u = _field(seed=seed)
    k = np.full_like(u, 1e-4)
    return u, prm, K.sgs_terms(u, K.pad(u, K.G), k, prm)


@pytest.mark.parametrize("model", MODELS)
@pytest.mark.parametrize("stencil", ("collocated", "staggered"))
@pytest.mark.parametrize("order", (2, 4, 6))
def test_sgs_force_is_conservative_and_energy_consistent(model, stencil, order):
    u, prm, (force, coef, prod, nut) = _terms(model, stencil, order)
    assert abs(force.mean()) < 1e-12 * np.abs(force).max()  # divergence form: no momentum source
    assert prod.mean() == pytest.approx(-np.mean(u * force), rel=1e-9, abs=1e-18)
    assert np.all(nut >= 0.0)


@pytest.mark.parametrize("model", ("smag", "dsmag", "dwl", "tke"))
@pytest.mark.parametrize("stencil", ("collocated", "staggered"))
def test_eddy_viscosity_closures_are_dissipative(model, stencil):
    for seed in range(4):
        u, prm, (force, coef, prod, nut) = _terms(model, stencil, seed=seed)
        assert -np.mean(u * force) >= 0.0
        if stencil == "collocated":
            assert np.all(prod >= 0.0)


def test_smagorinsky_stress_formula():
    cfg = bg.Config(n=128, model="smag", cs=0.2)
    prm = cfg.params()
    _, u = _field()
    s = K.ddx(K.pad(u, K.G), 128, prm.h, 4)
    tau, nut = K.sgs_stress_nodal(s, u, 0.04, prm)
    assert np.allclose(tau, -2.0 * (0.2 * prm.delta) ** 2 * np.abs(s) * s)
    assert np.allclose(nut, (0.2 * prm.delta) ** 2 * np.abs(s))


@pytest.mark.parametrize("kind,code", [("trapezoid", K.FILTER_TRAPEZOID), ("simpson", K.FILTER_SIMPSON)])
@pytest.mark.parametrize("alpha", (2.0, np.sqrt(6.0)))
def test_dynamic_procedure_agrees_with_independent_implementation(kind, code, alpha):
    _, u = _field(seed=3)
    n = u.size
    h = 2.0 * np.pi / n
    s = K.ddx(K.pad(u, K.G), n, h, 4)
    cs2_ref, cwl_ref = dynamic_coefficients(u, s, h, alpha=alpha, kind=kind)
    assert K.dynamic_smagorinsky(u, s, h, alpha, code, 0.0) == pytest.approx(float(cs2_ref), rel=1e-10)
    assert K.dynamic_wong_lilly(u, s, h, alpha, code) == pytest.approx(float(cwl_ref), rel=1e-10)
    cs2_mixed, _ = dynamic_coefficients(u, s, h, alpha=alpha, kind=kind, cgrad=1.0 / 12.0)
    assert K.dynamic_smagorinsky(u, s, h, alpha, code, 1.0 / 12.0) == pytest.approx(float(cs2_mixed), rel=1e-10)


def test_dynamic_coefficients_scale_correctly():
    """C_s^2 is invariant under u -> a u; C_WL scales like a (it carries eps^(1/3))."""
    _, u = _field(seed=5)
    n = u.size
    h = 2.0 * np.pi / n

    def coefs(v):
        s = K.ddx(K.pad(v, K.G), n, h, 4)
        return (K.dynamic_smagorinsky(v, s, h, 2.0, K.FILTER_TRAPEZOID, 0.0),
                K.dynamic_wong_lilly(v, s, h, 2.0, K.FILTER_TRAPEZOID))

    c1, w1 = coefs(u)
    c2, w2 = coefs(3.0 * u)
    assert c2 == pytest.approx(c1, rel=1e-10)
    assert w2 == pytest.approx(3.0 * w1, rel=1e-10)


def test_dynamic_coefficient_is_zero_for_vanishing_field_and_clipped():
    u = np.zeros(64)
    prm = bg.Config(n=64, model="dsmag").params()
    assert K.sgs_coefficient(u, u, prm) == 0.0
    # a field for which the unclipped estimate is negative
    rng = np.random.default_rng(1)
    found = False
    for _ in range(200):
        v = rng.standard_normal(64)
        s = K.ddx(K.pad(v, K.G), 64, prm.h, 4)
        raw = K.dynamic_smagorinsky(v, s, prm.delta, 2.0, K.FILTER_TRAPEZOID, 0.0)
        if raw < 0:
            found = True
            assert K.sgs_coefficient(v, s, prm) == 0.0
            assert K.sgs_coefficient(v, s, bg.Config(n=64, model="dsmag", clip=False).params()) == raw
            break
    assert found


@pytest.mark.parametrize("stencil", ("collocated", "staggered"))
def test_deardorff_model_conserves_total_energy_budget(stencil):
    """d/dt(<u^2>/2 + <k>) = -eps_visc - <C_eps k^(3/2)/Delta> (no forcing)."""
    cfg = bg.Config(n=128, model="tke", sgs_stencil=stencil, order=2, nu=1e-3, forcing=False)
    prm = cfg.params()
    x, u = _field(seed=2)
    k = 1e-4 * (1.0 + 0.5 * np.sin(x))
    y = np.vstack([u, k])
    dy, _ = K.rhs(y, np.zeros_like(u), prm)
    rate = np.mean(u * dy[0]) + np.mean(dy[1])
    eps_visc = -prm.nu * np.mean(u * K.lap(K.pad(u, K.G), 128, prm.h, 2))
    # molecular diffusion of k integrates to zero; dissipation of k:
    eps_k = np.mean(prm.ceps * k**1.5 / prm.delta)
    assert rate == pytest.approx(-eps_visc - eps_k, rel=1e-9)


def test_deardorff_upwind_transport_is_conservative_and_positive():
    """The donor-cell flux conserves the mean of k and cannot create negative values."""
    opts = dict(n=128, model="tke", order=4, nu=0.0, forcing=False, ck=0.0, ceps=0.0)
    cfg = bg.Config(tke_advection="upwind", **opts)
    prm = cfg.params()
    x = cfg.length * np.arange(cfg.n) / cfg.n
    # velocity with one converging and one diverging jump, and a compact patch of subgrid energy
    u = 0.3 * np.where(np.abs(x - np.pi) < 1.0, -1.0, 1.0) + 0.1 * np.sin(x)
    k = np.where(np.abs(x - np.pi) < 0.5, 1.0e-3, 0.0)
    zero = np.zeros_like(u)
    dk = K.tke_rhs(u, k, zero, zero, prm)
    assert np.mean(dk) == pytest.approx(0.0, abs=1e-15)
    # one explicit Euler step within the CFL limit keeps k non-negative ...
    dt = 0.5 * prm.h / np.abs(u).max()
    assert np.all(k + dt * dk >= 0.0)
    # ... which the central scheme does not
    dk_central = K.tke_rhs(u, k, zero, zero, bg.Config(**opts).params())
    assert np.mean(dk_central) == pytest.approx(0.0, abs=1e-15)
    assert np.any(k + dt * dk_central < 0.0)


def test_deardorff_upwind_option_is_validated():
    with pytest.raises(ValueError):
        bg.Config(model="tke", tke_advection="weno")


def test_deardorff_energy_stays_positive_in_a_forced_run():
    res = bg.run(bg.Config(n=128, model="tke", t_end=3.0, sample_every=1000))
    assert not res.diverged
    assert res.snap_k.shape == res.snap_u.shape
    assert np.all(res.snap_k > 0.0)
    assert res.ksgs_mean[-1] > 0.0


@pytest.mark.parametrize("model", MODELS)
def test_models_run_and_remove_energy(model):
    base = bg.run(bg.Config(n=128, model="none", t_end=3.0, sample_every=1000))
    res = bg.run(bg.Config(n=128, model=model, t_end=3.0, sample_every=1000))
    assert not res.diverged
    assert np.all(np.isfinite(res.snap_u))
    if model != "grad":
        assert res.eps_sgs[-1] > 0.0
        assert res.ke[-1] < base.ke[-1]
