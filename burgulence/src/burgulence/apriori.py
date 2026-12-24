"""*A priori* analysis of subgrid-scale closures from DNS data.

Given fully resolved fields ``u`` the exact SGS stress on a coarse grid is

    tau = bar(u u) - bar(u) bar(u),

where the overbar denotes the grid filter (sharp spectral cut-off or box
filter) followed by sampling on the coarse grid.  (For the cut-off filter,
which is a projection, the resolved non-linear term is itself projected and
the stress is ``tau = P(u u) - P(P(u) P(u))``; its mean transfer then equals
the spectral energy flux through the cut-off exactly.)  The filtered Burgers
equation reads

    d(ubar)/dt + d(ubar^2/2)/dx = nu d2(ubar)/dx2 - (1/2) d(tau)/dx + bar(eta),

so that ``-(1/2) d(tau)/dx`` is the SGS force and ``Pi = -(1/2) tau S`` with
``S = d(ubar)/dx`` is the local rate of energy transfer from the resolved to
the subgrid scales.  Note that in one dimension ``tau`` equals twice the SGS
kinetic energy and is therefore non-negative for positive filters.

The closures are written as ``tau_model = C * basis``:

=============  =======================================  =================
closure        basis                                    coefficient
=============  =======================================  =================
Smagorinsky    ``-2 Delta^2 |S| S``                     ``C_s^2``
Wong-Lilly     ``-2 Delta^(4/3) S``                     ``C_WL``
gradient       ``Delta^2 S^2``                          ``1/12``
=============  =======================================  =================
"""
from __future__ import annotations

import numpy as np

from .diagnostics import spectral_derivative
from .filters import filter_to_grid, test_filter

__all__ = ["fd_derivative", "apriori_fields", "apriori_statistics", "dynamic_coefficients", "correlation"]


def fd_derivative(u, h, order):
    """Central finite-difference first derivative along the last axis."""
    d1 = np.roll(u, -1, axis=-1) - np.roll(u, 1, axis=-1)
    if order == 2:
        return d1 / (2.0 * h)
    d2 = np.roll(u, -2, axis=-1) - np.roll(u, 2, axis=-1)
    if order == 4:
        return (8.0 * d1 - d2) / (12.0 * h)
    d3 = np.roll(u, -3, axis=-1) - np.roll(u, 3, axis=-1)
    if order == 6:
        return (45.0 * d1 - 9.0 * d2 + d3) / (60.0 * h)
    raise ValueError("order must be 2, 4 or 6")


def _derivative(f, h, deriv, length):
    if deriv == "spectral":
        return spectral_derivative(f, length)
    return fd_derivative(f, h, int(deriv))


def _coarse_nyquist(u, n_coarse):
    """Contribution of the coarse-grid Nyquist mode to ``u`` on the fine grid.

    :func:`burgulence.filters.filter_cutoff` discards the Nyquist mode of the
    coarse grid, whereas the spectral test filter keeps it; subtracting this
    contribution makes the two consistent.
    """
    n = u.shape[-1]
    uh = np.fft.rfft(u, axis=-1)
    keep = np.zeros(n // 2 + 1)
    keep[n_coarse // 2] = 1.0
    return np.fft.irfft(uh * keep, n=n, axis=-1)


def correlation(a, b):
    """Pearson correlation coefficient of two samples."""
    a = np.asarray(a, dtype=float).ravel()
    b = np.asarray(b, dtype=float).ravel()
    a = a - a.mean()
    b = b - b.mean()
    den = np.sqrt(np.mean(a * a) * np.mean(b * b))
    return float(np.mean(a * b) / den) if den > 0 else 0.0


def apriori_fields(u, n_coarse, filt="box", deriv="spectral", length=2.0 * np.pi, filter_ratio=1.0):
    """Exact and modelled SGS quantities on the coarse grid.

    Parameters
    ----------
    u : ndarray (..., n_fine)
        DNS velocity fields.
    n_coarse : int
        Number of points of the LES grid.
    filt : {"box", "cutoff"}
        Grid filter.
    deriv : {"spectral", 2, 4, 6}
        Derivative operator used on the coarse grid.
    filter_ratio : float
        ``Delta / h`` used in the model bases.

    Returns a dictionary with the filtered velocity ``ubar``, its gradient
    ``s``, the exact stress ``tau``, the exact SGS force and transfer, and the
    model bases ``smag``, ``wl`` and ``grad``.
    """
    u = np.asarray(u, dtype=float)
    h = length / n_coarse
    delta = filter_ratio * h
    ubar = filter_to_grid(u, n_coarse, filt)
    if filt == "cutoff":
        # projection filter: the resolved non-linear term is P(ubar^2), so the
        # stress that an LES has to model is tau = P(u u) - P(ubar ubar)
        ufine = test_filter(u, "cutoff", alpha=u.shape[-1] / n_coarse, length=length)
        ufine -= _coarse_nyquist(u, n_coarse)
        tau = filter_to_grid(u * u - ufine * ufine, n_coarse, filt)
    else:
        tau = filter_to_grid(u * u, n_coarse, filt) - ubar * ubar
    s = _derivative(ubar, h, deriv, length)
    out = {
        "h": h,
        "delta": delta,
        "ubar": ubar,
        "s": s,
        "tau": tau,
        "force": -0.5 * _derivative(tau, h, deriv, length),
        "transfer": -0.5 * tau * s,
        "smag": -2.0 * delta**2 * np.abs(s) * s,
        "wl": -2.0 * delta ** (4.0 / 3.0) * s,
        "grad": delta**2 * s * s,
    }
    return out


def dynamic_coefficients(ubar, s, delta, alpha=2.0, kind="trapezoid", length=2.0 * np.pi, cgrad=0.0):
    """Coefficients returned by the dynamic procedure for given fields.

    Vectorised over leading axes; returns ``(cs2, cwl)`` with one value per
    snapshot.  With ``cgrad != 0`` the Smagorinsky coefficient is that of the
    dynamic mixed (gradient + Smagorinsky) model.
    """

    def tf(f):
        return test_filter(f, kind, alpha=alpha, length=length)

    uh = tf(ubar)
    lm = tf(ubar * ubar) - uh * uh
    sh = tf(s)
    if cgrad != 0.0:
        lm_mixed = lm - cgrad * delta**2 * (alpha**2 * sh * sh - tf(s * s))
    else:
        lm_mixed = lm
    m = 2.0 * delta**2 * (tf(np.abs(s) * s) - alpha**2 * np.abs(sh) * sh)
    nn = 2.0 * delta ** (4.0 / 3.0) * (1.0 - alpha ** (4.0 / 3.0)) * sh
    cs2 = np.mean(lm_mixed * m, axis=-1) / np.mean(m * m, axis=-1)
    cwl = np.mean(lm * nn, axis=-1) / np.mean(nn * nn, axis=-1)
    return cs2, cwl


def apriori_statistics(u, n_coarse, nu, filt="box", deriv="spectral", length=2.0 * np.pi,
                       alpha=2.0, test_kind="trapezoid", filter_ratio=1.0):
    """Summary statistics of an *a priori* test.

    Returns a dictionary of scalars:

    ``eps_sgs``
        mean SGS dissipation ``<Pi>``;
    ``eps_visc``
        resolved molecular dissipation ``nu <S^2>``;
    ``backscatter_fraction``, ``backscatter_ratio``
        fraction of points with ``Pi < 0`` and ratio of backward to forward
        transfer;
    ``tau_mean``, ``tau_rms``
        mean and standard deviation of the exact stress;
    ``cs2_diss``, ``cwl_diss``
        coefficients that reproduce the mean SGS dissipation;
    ``cs2_ls``, ``cwl_ls``
        least-squares coefficients for the SGS force;
    ``cs2_dyn``, ``cwl_dyn``, ``cs2_dyn_mixed``
        mean coefficients returned by the dynamic procedure applied to the
        filtered DNS fields (and their standard deviations ``*_std``);
    ``corr_<level>_<model>``
        correlation coefficients between exact and modelled quantities at the
        ``stress``, ``force`` and ``transfer`` levels for the models ``smag``,
        ``wl``, ``grad`` and ``mixed`` (gradient + dissipation-matched
        Smagorinsky).
    """
    f = apriori_fields(u, n_coarse, filt=filt, deriv=deriv, length=length, filter_ratio=filter_ratio)
    h, delta, s, tau = f["h"], f["delta"], f["s"], f["tau"]
    pi = f["transfer"]
    stats = {
        "n_coarse": int(n_coarse),
        "delta": float(delta),
        "eps_sgs": float(pi.mean()),
        "eps_visc": float(nu * np.mean(s * s)),
        "backscatter_fraction": float(np.mean(pi < 0.0)),
        "backscatter_ratio": float(-np.minimum(pi, 0.0).mean() / max(np.maximum(pi, 0.0).mean(), 1e-300)),
        "tau_mean": float(tau.mean()),
        "tau_rms": float(tau.std()),
        "s_rms": float(s.std()),
        "s_skewness": float(np.mean(s**3) / np.mean(s**2) ** 1.5),
    }
    # coefficients matching the mean dissipation
    stats["cs2_diss"] = float(pi.mean() / np.mean(-0.5 * f["smag"] * s))
    stats["cwl_diss"] = float(pi.mean() / np.mean(-0.5 * f["wl"] * s))
    stats["grad_diss_ratio"] = float(np.mean(-0.5 * f["grad"] * s / 12.0) / pi.mean())

    def dx(g):
        return -0.5 * _derivative(g, h, deriv, length)

    forces = {name: dx(f[name]) for name in ("smag", "wl", "grad")}
    stats["cs2_ls"] = float(np.mean(f["force"] * forces["smag"]) / np.mean(forces["smag"] ** 2))
    stats["cwl_ls"] = float(np.mean(f["force"] * forces["wl"]) / np.mean(forces["wl"] ** 2))

    cs2, cwl = dynamic_coefficients(f["ubar"], s, delta, alpha=alpha, kind=test_kind, length=length)
    cs2m, _ = dynamic_coefficients(f["ubar"], s, delta, alpha=alpha, kind=test_kind, length=length, cgrad=1.0 / 12.0)
    stats.update(
        cs2_dyn=float(np.mean(cs2)), cs2_dyn_std=float(np.std(cs2)),
        cwl_dyn=float(np.mean(cwl)), cwl_dyn_std=float(np.std(cwl)),
        cs2_dyn_mixed=float(np.mean(cs2m)), cs2_dyn_mixed_std=float(np.std(cs2m)),
    )
    # dissipation left to the eddy-viscosity part of the mixed model
    cs2_mixed = float((pi.mean() - np.mean(-0.5 * f["grad"] * s / 12.0)) / np.mean(-0.5 * f["smag"] * s))
    stats["cs2_diss_mixed"] = cs2_mixed

    models = {
        "smag": f["smag"],
        "wl": f["wl"],
        "grad": f["grad"],
        "mixed": f["grad"] / 12.0 + cs2_mixed * f["smag"],
    }
    for name, basis in models.items():
        stats[f"corr_stress_{name}"] = correlation(tau, basis)
        stats[f"corr_force_{name}"] = correlation(f["force"], dx(basis))
        stats[f"corr_transfer_{name}"] = correlation(pi, -0.5 * basis * s)
    return stats
