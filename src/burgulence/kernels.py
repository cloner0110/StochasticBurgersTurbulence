"""Finite-difference kernels for the filtered Burgers equation.

Everything in this module operates on one-dimensional periodic arrays and is
written so that it is valid both as ordinary NumPy code and as Numba
``nopython`` code (see :mod:`burgulence._jit`).

Conventions
-----------
* The grid is ``x_i = i h``, ``i = 0 .. n-1`` with ``h = L / n`` (periodic).
* Stencil operators take a *padded* copy of the field, ``p = pad(u, G)``, with
  ``G = 3`` periodic ghost values on each side, so that ``p[G + i] == u[i]``.
* Mid-point ("staggered") arrays use index ``i`` for the location
  ``x_{i+1/2}``.
* The governing equation is written as in Basu (2009),

      du/dt + d(u^2/2)/dx = nu d2u/dx2 - (1/2) d(tau)/dx + eta ,

  where ``tau = bar(u u) - bar(u) bar(u)`` is the subgrid-scale (SGS) stress.

Integer codes (kept as plain module constants so that Numba treats them as
compile-time constants) select the discretisation and the SGS closure.
"""
from __future__ import annotations

from typing import NamedTuple

import numpy as np

from ._jit import njit

# ---------------------------------------------------------------------------
# integer codes
# ---------------------------------------------------------------------------
G = 3  #: number of periodic ghost points used by all stencil operators

# convective-term discretisations
CONV_SKEW = 0  #: fully conservative (momentum + energy) split form
CONV_DIV = 1  #: divergence form  (1/2) d(u^2)/dx
CONV_ADV = 2  #: advective form   u du/dx
CONV_WENO5 = 3  #: fifth-order WENO-JS with global Lax-Friedrichs splitting

# SGS closures
MODEL_NONE = 0  #: no model (under-resolved DNS / DNS)
MODEL_SMAG = 1  #: Smagorinsky, constant coefficient
MODEL_DSMAG = 2  #: dynamic Smagorinsky (Germano-Lilly, global averaging)
MODEL_DWL = 3  #: dynamic Wong-Lilly
MODEL_TKE = 4  #: Deardorff prognostic SGS kinetic-energy model
MODEL_GRAD = 5  #: gradient (Clark) model
MODEL_DGRAD = 6  #: dynamic mixed gradient + Smagorinsky ("dynamic Clark")

# test filters
FILTER_TRAPEZOID = 0  #: (1/4, 1/2, 1/4)
FILTER_SIMPSON = 1  #: (1/6, 2/3, 1/6)

# SGS-term stencils
STENCIL_COLLOCATED = 0  #: nodal stress, central difference of the stress
STENCIL_STAGGERED = 1  #: mid-point stress, compact divergence

# transport of the SGS kinetic energy (Deardorff model)
KADV_CENTRAL = 0  #: central difference of u k (order of the scheme)
KADV_UPWIND = 1  #: first-order donor-cell flux (keeps k positive)

# time-integration schemes
SCHEME_EULER = 0
SCHEME_AB2 = 1
SCHEME_RK2 = 2
SCHEME_RK3 = 3
SCHEME_RK4 = 4


class Params(NamedTuple):
    """Scalar parameters passed to the compiled kernels."""

    h: float  #: grid spacing
    nu: float  #: molecular viscosity
    order: int  #: order of the convective / first-derivative stencils (2, 4, 6)
    vorder: int  #: order of the viscous stencil (2, 4, 6)
    conv: int  #: convective form (``CONV_*``)
    model: int  #: SGS closure (``MODEL_*``)
    stencil: int  #: SGS stencil (``STENCIL_*``)
    filt: int  #: test filter (``FILTER_*``)
    delta: float  #: filter width Delta
    alpha: float  #: test-to-grid filter-width ratio
    cs: float  #: Smagorinsky constant C_s (static model)
    ck: float  #: Deardorff eddy-viscosity constant C_k
    ceps: float  #: Deardorff dissipation constant C_eps
    cgrad: float  #: gradient-model constant (1/12 for a box filter)
    clip: bool  #: clip negative dynamic coefficients at zero
    kmin: float  #: floor applied to the SGS kinetic energy
    kadv: int  #: transport scheme of the SGS kinetic energy (``KADV_*``)


# ---------------------------------------------------------------------------
# periodic padding and basic stencils
# ---------------------------------------------------------------------------
@njit
def pad(u, g):
    """Return ``u`` extended by ``g`` periodic ghost values on each side."""
    n = u.shape[0]
    p = np.empty(n + 2 * g)
    p[g : n + g] = u
    p[:g] = u[n - g :]
    p[n + g :] = u[:g]
    return p


@njit
def ddx(p, n, h, order):
    """Central first derivative of order 2, 4 or 6 at the nodes.

    ``p`` is the padded field (``G`` ghost points).
    """
    g = G
    d1 = p[g + 1 : g + 1 + n] - p[g - 1 : g - 1 + n]
    if order == 2:
        return d1 / (2.0 * h)
    d2 = p[g + 2 : g + 2 + n] - p[g - 2 : g - 2 + n]
    if order == 4:
        return (8.0 * d1 - d2) / (12.0 * h)
    d3 = p[g + 3 : g + 3 + n] - p[g - 3 : g - 3 + n]
    return (45.0 * d1 - 9.0 * d2 + d3) / (60.0 * h)


@njit
def lap(p, n, h, order):
    """Central second derivative of order 2, 4 or 6 at the nodes."""
    g = G
    c = p[g : g + n]
    s1 = p[g + 1 : g + 1 + n] + p[g - 1 : g - 1 + n]
    if order == 2:
        return (s1 - 2.0 * c) / (h * h)
    s2 = p[g + 2 : g + 2 + n] + p[g - 2 : g - 2 + n]
    if order == 4:
        return (16.0 * s1 - s2 - 30.0 * c) / (12.0 * h * h)
    s3 = p[g + 3 : g + 3 + n] + p[g - 3 : g - 3 + n]
    return (270.0 * s1 - 27.0 * s2 + 2.0 * s3 - 490.0 * c) / (180.0 * h * h)


@njit
def grad_stag(p, n, h, order):
    """Compact first derivative at the mid-points ``x_{i+1/2}`` from nodal data."""
    g = G
    d1 = p[g + 1 : g + 1 + n] - p[g : g + n]
    if order == 2:
        return d1 / h
    d2 = p[g + 2 : g + 2 + n] - p[g - 1 : g - 1 + n]
    if order == 4:
        return (27.0 * d1 - d2) / (24.0 * h)
    d3 = p[g + 3 : g + 3 + n] - p[g - 2 : g - 2 + n]
    return ((75.0 / 64.0) * d1 - (25.0 / 384.0) * d2 + (3.0 / 640.0) * d3) / h


@njit
def div_stag(ps, n, h, order):
    """Compact first derivative at the nodes from (padded) mid-point data.

    This operator is the negative transpose of :func:`grad_stag`, so that the
    discrete summation-by-parts identity ``sum(u * div(q)) == -sum(grad(u) * q)``
    holds exactly.
    """
    g = G
    d1 = ps[g : g + n] - ps[g - 1 : g - 1 + n]
    if order == 2:
        return d1 / h
    d2 = ps[g + 1 : g + 1 + n] - ps[g - 2 : g - 2 + n]
    if order == 4:
        return (27.0 * d1 - d2) / (24.0 * h)
    d3 = ps[g + 2 : g + 2 + n] - ps[g - 3 : g - 3 + n]
    return ((75.0 / 64.0) * d1 - (25.0 / 384.0) * d2 + (3.0 / 640.0) * d3) / h


@njit
def to_mid(p, n):
    """Second-order interpolation of (padded) nodal data to ``x_{i+1/2}``."""
    g = G
    return 0.5 * (p[g : g + n] + p[g + 1 : g + 1 + n])


@njit
def to_node(ps, n):
    """Second-order interpolation of (padded) mid-point data to the nodes."""
    g = G
    return 0.5 * (ps[g - 1 : g - 1 + n] + ps[g : g + n])


# ---------------------------------------------------------------------------
# convective term  N(u) ~ u du/dx
# ---------------------------------------------------------------------------
@njit
def conv_skew(p, n, h, order):
    """Fully conservative discretisation of ``u du/dx``.

    The split form ``(1/3) d(u^2)/dx + (1/3) u du/dx`` discretised with the
    central difference over a stencil of half-width ``m`` reads

        C_m[i] = (u[i+m] + u[i] + u[i-m]) (u[i+m] - u[i-m]) / (6 m h),

    which conserves both ``sum(u)`` and ``sum(u^2)`` exactly.  Richardson
    combinations of ``C_1, C_2, C_3`` raise the formal order to 4 and 6 while
    retaining both conservation properties.
    """
    g = G
    c = p[g : g + n]
    a = p[g + 1 : g + 1 + n]
    b = p[g - 1 : g - 1 + n]
    c1 = (a + c + b) * (a - b) / (6.0 * h)
    if order == 2:
        return c1
    a = p[g + 2 : g + 2 + n]
    b = p[g - 2 : g - 2 + n]
    c2 = (a + c + b) * (a - b) / (12.0 * h)
    if order == 4:
        return (4.0 / 3.0) * c1 - (1.0 / 3.0) * c2
    a = p[g + 3 : g + 3 + n]
    b = p[g - 3 : g - 3 + n]
    c3 = (a + c + b) * (a - b) / (18.0 * h)
    return 1.5 * c1 - 0.6 * c2 + 0.1 * c3


@njit
def conv_div(p, n, h, order):
    """Divergence form ``(1/2) d(u^2)/dx`` (conserves momentum but not energy)."""
    return 0.5 * ddx(p * p, n, h, order)


@njit
def conv_adv(p, n, h, order):
    """Advective form ``u du/dx``.

    On a periodic grid the central stencils conserve momentum (the sum of
    ``u_i (u_{i+m} - u_{i-m})`` telescopes) but not energy; the energy error
    is -2 times that of the divergence form.
    """
    return p[G : G + n] * ddx(p, n, h, order)


@njit
def _weno5(v0, v1, v2, v3, v4, eps):
    """WENO-JS reconstruction at the face between ``v2`` and ``v3``."""
    q0 = (2.0 * v0 - 7.0 * v1 + 11.0 * v2) / 6.0
    q1 = (-v1 + 5.0 * v2 + 2.0 * v3) / 6.0
    q2 = (2.0 * v2 + 5.0 * v3 - v4) / 6.0
    b0 = (13.0 / 12.0) * (v0 - 2.0 * v1 + v2) ** 2 + 0.25 * (v0 - 4.0 * v1 + 3.0 * v2) ** 2
    b1 = (13.0 / 12.0) * (v1 - 2.0 * v2 + v3) ** 2 + 0.25 * (v1 - v3) ** 2
    b2 = (13.0 / 12.0) * (v2 - 2.0 * v3 + v4) ** 2 + 0.25 * (3.0 * v2 - 4.0 * v3 + v4) ** 2
    a0 = 0.1 / (eps + b0) ** 2
    a1 = 0.6 / (eps + b1) ** 2
    a2 = 0.3 / (eps + b2) ** 2
    return (a0 * q0 + a1 * q1 + a2 * q2) / (a0 + a1 + a2)


@njit
def conv_weno5(p, n, h):
    """Fifth-order WENO-JS flux difference for ``d(u^2/2)/dx``.

    A global Lax-Friedrichs splitting ``f = f+ + f-`` with
    ``f± = (u^2/2 ± a u)/2``, ``a = max|u|`` is used.  The smoothness-indicator
    regularisation is scaled with ``a^4`` so that the scheme is invariant
    under a rescaling of the velocity (the standard constant 1e-6 would switch
    the non-linear weights off for the small velocities of this problem).
    """
    a = np.max(np.abs(p))
    f = 0.5 * p * p
    fp = 0.5 * (f + a * p)
    fm = 0.5 * (f - a * p)
    eps = 1.0e-6 * a**4 + 1.0e-99
    m = n + 1  # faces i+1/2 for i = -1 .. n-1
    flux = _weno5(fp[0:m], fp[1 : m + 1], fp[2 : m + 2], fp[3 : m + 3], fp[4 : m + 4], eps) + _weno5(
        fm[5 : m + 5], fm[4 : m + 4], fm[3 : m + 3], fm[2 : m + 2], fm[1 : m + 1], eps
    )
    return (flux[1:] - flux[:-1]) / h


@njit
def convective(p, n, h, order, conv):
    """Dispatch on the convective form."""
    if conv == CONV_SKEW:
        return conv_skew(p, n, h, order)
    elif conv == CONV_DIV:
        return conv_div(p, n, h, order)
    elif conv == CONV_ADV:
        return conv_adv(p, n, h, order)
    return conv_weno5(p, n, h)


# ---------------------------------------------------------------------------
# test filters and the dynamic procedure
# ---------------------------------------------------------------------------
@njit
def tfilter(f, kind):
    """Three-point discrete test filter (trapezoidal or Simpson weights)."""
    n = f.shape[0]
    p = pad(f, 1)
    if kind == FILTER_TRAPEZOID:
        return 0.25 * (p[0:n] + p[2 : n + 2]) + 0.5 * p[1 : n + 1]
    return (p[0:n] + p[2 : n + 2]) / 6.0 + (2.0 / 3.0) * p[1 : n + 1]


@njit
def dynamic_smagorinsky(u, s, delta, alpha, kind, cgrad):
    """Germano-Lilly estimate of the Smagorinsky coefficient ``C_s^2``.

    With ``tau = cgrad Delta^2 s^2 - 2 C Delta^2 |s| s`` (``cgrad = 0`` for the
    pure Smagorinsky model) the Germano identity gives ``L - H = C M`` with

        L = hat(u u) - hat(u) hat(u),
        H = cgrad Delta^2 (alpha^2 hat(s)^2 - hat(s^2)),
        M = 2 Delta^2 (hat(|s| s) - alpha^2 |hat(s)| hat(s)),

    and the least-squares solution with averaging over the homogeneous
    direction is ``C = <(L - H) M> / <M M>``.  The (unclipped) value of
    ``C = C_s^2`` is returned.
    """
    uh = tfilter(u, kind)
    lm = tfilter(u * u, kind) - uh * uh
    sh = tfilter(s, kind)
    if cgrad != 0.0:
        lm = lm - cgrad * delta * delta * (alpha * alpha * sh * sh - tfilter(s * s, kind))
    m = 2.0 * delta * delta * (tfilter(np.abs(s) * s, kind) - alpha * alpha * np.abs(sh) * sh)
    mm = np.mean(m * m)
    if mm <= 1.0e-300:
        return 0.0
    return np.mean(lm * m) / mm


@njit
def dynamic_wong_lilly(u, s, delta, alpha, kind):
    """Dynamic estimate of the Wong-Lilly coefficient ``C_WL``.

    With ``tau = -2 C_WL Delta^(4/3) s`` the Germano identity gives
    ``L = C_WL N`` with ``N = 2 Delta^(4/3) (1 - alpha^(4/3)) hat(s)``.
    """
    uh = tfilter(u, kind)
    lm = tfilter(u * u, kind) - uh * uh
    nn = 2.0 * delta ** (4.0 / 3.0) * (1.0 - alpha ** (4.0 / 3.0)) * tfilter(s, kind)
    den = np.mean(nn * nn)
    if den <= 1.0e-300:
        return 0.0
    return np.mean(lm * nn) / den


@njit
def sgs_coefficient(u, s, prm):
    """Model coefficient for the current field.

    Returns ``C_s^2`` for the Smagorinsky family (static, dynamic and the
    eddy-viscosity part of the dynamic mixed model), ``C_WL`` for the dynamic
    Wong-Lilly model, ``C_k`` for the Deardorff model and zero otherwise.
    """
    model = prm.model
    coef = 0.0
    if model == MODEL_SMAG:
        coef = prm.cs * prm.cs
    elif model == MODEL_DSMAG:
        coef = dynamic_smagorinsky(u, s, prm.delta, prm.alpha, prm.filt, 0.0)
    elif model == MODEL_DGRAD:
        coef = dynamic_smagorinsky(u, s, prm.delta, prm.alpha, prm.filt, prm.cgrad)
    elif model == MODEL_DWL:
        coef = dynamic_wong_lilly(u, s, prm.delta, prm.alpha, prm.filt)
    elif model == MODEL_TKE:
        coef = prm.ck
    if prm.clip and coef < 0.0:
        coef = 0.0
    return coef


# ---------------------------------------------------------------------------
# SGS stress and its contribution to the right-hand side
# ---------------------------------------------------------------------------
@njit
def sgs_stress_nodal(s, ksgs, coef, prm):
    """SGS stress ``tau`` and eddy viscosity ``nu_t`` at the nodes."""
    model = prm.model
    d = prm.delta
    n = s.shape[0]
    nut = np.zeros(n)
    tau = np.zeros(n)
    if model == MODEL_SMAG or model == MODEL_DSMAG or model == MODEL_DGRAD:
        nut = coef * d * d * np.abs(s)
    elif model == MODEL_DWL:
        nut = nut + coef * d ** (4.0 / 3.0)
    elif model == MODEL_TKE:
        nut = coef * d * np.sqrt(np.maximum(ksgs, 0.0))
    if model != MODEL_NONE and model != MODEL_GRAD:
        tau = -2.0 * nut * s
    if model == MODEL_GRAD or model == MODEL_DGRAD:
        tau = tau + prm.cgrad * d * d * s * s
    return tau, nut


@njit
def sgs_stress_mid(gs, s_mid_abs, ksgs_mid, coef, prm):
    """SGS stress and eddy viscosity at the mid-points ``x_{i+1/2}``.

    ``gs`` is the compact mid-point gradient, ``s_mid_abs`` the magnitude used
    in the Smagorinsky eddy viscosity and ``ksgs_mid`` the interpolated SGS
    kinetic energy (only used by the Deardorff model).
    """
    model = prm.model
    d = prm.delta
    n = gs.shape[0]
    nut = np.zeros(n)
    tau = np.zeros(n)
    if model == MODEL_SMAG or model == MODEL_DSMAG or model == MODEL_DGRAD:
        nut = coef * d * d * s_mid_abs
    elif model == MODEL_DWL:
        nut = nut + coef * d ** (4.0 / 3.0)
    elif model == MODEL_TKE:
        nut = coef * d * np.sqrt(np.maximum(ksgs_mid, 0.0))
    if model != MODEL_NONE and model != MODEL_GRAD:
        tau = -2.0 * nut * gs
    if model == MODEL_GRAD or model == MODEL_DGRAD:
        tau = tau + prm.cgrad * d * d * gs * gs
    return tau, nut


@njit
def sgs_terms(u, up, ksgs, prm):
    """Evaluate the SGS closure.

    Returns
    -------
    force : ndarray
        Contribution ``-(1/2) d(tau)/dx`` to ``du/dt``.
    coef : float
        Model coefficient (see :func:`sgs_coefficient`).
    prod : ndarray
        Local rate of energy transfer from the resolved to the subgrid scales
        that is *discretely consistent* with ``force`` in the sense that
        ``mean(prod) == -mean(u * force)``.
    nut : ndarray
        Nodal eddy viscosity (zero for non eddy-viscosity closures).
    """
    n = u.shape[0]
    h = prm.h
    s = ddx(up, n, h, prm.order)
    coef = sgs_coefficient(u, s, prm)
    if prm.stencil == STENCIL_COLLOCATED:
        tau, nut = sgs_stress_nodal(s, ksgs, coef, prm)
        force = -0.5 * ddx(pad(tau, G), n, h, prm.order)
        prod = -0.5 * tau * s
    else:
        gs = grad_stag(up, n, h, prm.order)
        kmid = to_mid(pad(ksgs, G), n)
        tau_m, nut_m = sgs_stress_mid(gs, np.abs(gs), kmid, coef, prm)
        force = -0.5 * div_stag(pad(tau_m, G), n, h, prm.order)
        prod = to_node(pad(-0.5 * tau_m * gs, G), n)
        nut = to_node(pad(nut_m, G), n)
    return force, coef, prod, nut


@njit
def tke_rhs(u, ksgs, prod, nut, prm):
    """Right-hand side of the Deardorff SGS kinetic-energy equation (1-D form).

        dk/dt = - d(u k)/dx + P + d/dx[(nu + 2 nu_t) dk/dx] - C_eps k^(3/2)/Delta

    The production ``P`` equals the energy drained from the resolved scales by
    the SGS term, so that the sum of resolved and subgrid energy is only
    changed by forcing, molecular dissipation and the SGS dissipation term.
    The diffusion term is always discretised compactly.  The transport term
    is either the central difference of ``u k`` (``KADV_CENTRAL``), which does
    not keep ``k`` positive next to a shock, or the first-order donor-cell
    flux with the mid-point velocity (``KADV_UPWIND``), which does.
    """
    n = u.shape[0]
    h = prm.h
    kp = np.maximum(ksgs, 0.0)
    if prm.kadv == KADV_UPWIND:
        um = to_mid(pad(u, G), n)
        kpad = pad(ksgs, G)
        flux = np.where(um > 0.0, um * kpad[G : G + n], um * kpad[G + 1 : G + 1 + n])
        fp = pad(flux, G)
        adv = (fp[G : G + n] - fp[G - 1 : G - 1 + n]) / h
    else:
        adv = ddx(pad(u * ksgs, G), n, h, prm.order)
    gk = grad_stag(pad(ksgs, G), n, h, prm.order)
    dmid = to_mid(pad(prm.nu + 2.0 * nut, G), n)
    diff = div_stag(pad(dmid * gk, G), n, h, prm.order)
    return -adv + prod + diff - prm.ceps * kp * np.sqrt(kp) / prm.delta


# ---------------------------------------------------------------------------
# right-hand side and time integration
# ---------------------------------------------------------------------------
@njit
def rhs(y, f, prm):
    """Time derivative of the state.

    Parameters
    ----------
    y : ndarray, shape (nvar, n)
        ``y[0]`` is the (filtered) velocity; ``y[1]`` (present only for the
        Deardorff model) is the SGS kinetic energy.
    f : ndarray, shape (n,)
        Forcing, held constant during the time step.
    prm : Params

    Returns
    -------
    dy : ndarray, shape (nvar, n)
    coef : float
        SGS model coefficient evaluated for this state.
    """
    n = y.shape[1]
    h = prm.h
    u = y[0]
    up = pad(u, G)
    dy = np.empty_like(y)
    du = prm.nu * lap(up, n, h, prm.vorder) - convective(up, n, h, prm.order, prm.conv) + f
    coef = 0.0
    if prm.model != MODEL_NONE:
        if prm.model == MODEL_TKE:
            ksgs = y[1]
        else:
            ksgs = u  # dummy, never used
        force, coef, prod, nut = sgs_terms(u, up, ksgs, prm)
        du = du + force
        if prm.model == MODEL_TKE:
            dy[1] = tke_rhs(u, ksgs, prod, nut, prm)
    dy[0] = du
    return dy, coef


@njit
def advance(y, forcing, dt, scheme, prm, rprev, have_prev):
    """Advance the state over ``forcing.shape[0]`` time steps.

    The stochastic forcing is piecewise constant in time: row ``it`` of
    ``forcing`` acts during step ``it``.  In the Runge-Kutta schemes it is held
    fixed over the stages; in the Adams-Bashforth scheme the deterministic
    terms are extrapolated and the forcing is added as an Euler-Maruyama
    increment.  In every scheme each step therefore adds exactly
    ``dt * forcing[it]`` to the velocity.

    Returns the new state, the per-step SGS coefficient (evaluated at the
    beginning of each step), and the Adams-Bashforth history.
    """
    nsteps = forcing.shape[0]
    n = y.shape[1]
    coefs = np.empty(nsteps)
    zero = np.zeros(n)
    for it in range(nsteps):
        f = forcing[it]
        if scheme == SCHEME_RK4:
            k1, c = rhs(y, f, prm)
            k2, c2 = rhs(y + (0.5 * dt) * k1, f, prm)
            k3, c3 = rhs(y + (0.5 * dt) * k2, f, prm)
            k4, c4 = rhs(y + dt * k3, f, prm)
            y = y + (dt / 6.0) * (k1 + 2.0 * k2 + 2.0 * k3 + k4)
        elif scheme == SCHEME_RK3:
            k1, c = rhs(y, f, prm)
            y1 = y + dt * k1
            k2, c2 = rhs(y1, f, prm)
            y2 = 0.75 * y + 0.25 * (y1 + dt * k2)
            k3, c3 = rhs(y2, f, prm)
            y = (1.0 / 3.0) * y + (2.0 / 3.0) * (y2 + dt * k3)
        elif scheme == SCHEME_RK2:
            k1, c = rhs(y, f, prm)
            k2, c2 = rhs(y + dt * k1, f, prm)
            y = y + (0.5 * dt) * (k1 + k2)
        elif scheme == SCHEME_AB2:
            r, c = rhs(y, zero, prm)
            if have_prev:
                y = y + dt * (1.5 * r - 0.5 * rprev)
            else:
                y = y + dt * r
            y[0] = y[0] + dt * f
            rprev = r
            have_prev = True
        else:  # forward Euler (Euler-Maruyama)
            r, c = rhs(y, f, prm)
            y = y + dt * r
        if prm.model == MODEL_TKE:
            y[1] = np.maximum(y[1], prm.kmin)
        coefs[it] = c
    return y, coefs, rprev, have_prev


@njit
def energy_rates(y, prm):
    """Instantaneous terms of the resolved kinetic-energy budget.

    Returns ``(ke, eps_visc, eps_sgs, eps_conv, coef)`` where

    * ``ke = <u^2>/2``,
    * ``eps_visc = -nu <u L u>`` is the resolved molecular dissipation
      (``L`` is the discrete Laplacian),
    * ``eps_sgs = -<u F_sgs>`` is the energy drained by the SGS term,
    * ``eps_conv = <u C(u)>`` is the energy removed by the discrete convective
      term (identically zero, to round-off, for the fully conservative form).
    """
    n = y.shape[1]
    h = prm.h
    u = y[0]
    up = pad(u, G)
    ke = 0.5 * np.mean(u * u)
    eps_visc = -prm.nu * np.mean(u * lap(up, n, h, prm.vorder))
    eps_conv = np.mean(u * convective(up, n, h, prm.order, prm.conv))
    eps_sgs = 0.0
    coef = 0.0
    if prm.model != MODEL_NONE:
        if prm.model == MODEL_TKE:
            ksgs = y[1]
        else:
            ksgs = u
        force, coef, prod, nut = sgs_terms(u, up, ksgs, prm)
        eps_sgs = -np.mean(u * force)
    return ke, eps_visc, eps_sgs, eps_conv, coef
