#!/usr/bin/env python3
"""Deterministic single-shock test of the subgrid-scale closures.

The inviscid Burgers equation with the smooth travelling-wave forcing

    f(x, t) = (A^2 / 4) sin(x - c t)

has the exact entropy solution

    u(x, t) = c + A sin(phi / 2),    phi = (x - c t) wrapped to (-pi, pi],

a single shock of jump ``a = 2 A`` located at ``phi = pi`` that sweeps the
grid with the constant speed ``c``.  Solving this problem with a closure and
*zero* molecular viscosity isolates how the closure regularises a shock:

* the coefficient chosen by a dynamic procedure can be compared with the
  fixed point predicted from the analytic shock profiles
  (``postprocess.py shock``), and
* the phase-averaged numerical shock profile, sampled at all positions of
  the shock relative to the grid, can be compared with the analytic profile.

The ratio ``c / A`` of the shock speed to the half jump controls how fast the
shock moves relative to the grid, i.e. the dispersive wave train emitted on
the upstream side by a central scheme.

Usage::

    python single_shock.py            # run all cases, write results/processed/single_shock.*
"""

from __future__ import annotations

import sys
import time

import numpy as np

from common import save_json, save_npz  # also puts the package on the path

from burgulence import kernels as K  # noqa: E402
from burgulence.config import Config  # noqa: E402

TWO_PI = 2.0 * np.pi


def exact(x, t, amp, speed):
    """Inviscid travelling single-shock solution."""
    phi = (x - speed * t + np.pi) % TWO_PI - np.pi
    return speed + amp * np.sin(0.5 * phi)


def run_case(model, n=256, amp=1.0, order=4, stencil="collocated", test_filter="trapezoid", alpha=2.0,
             cs=0.16, filter_ratio=1.0, speed=None, cfl=0.05, crossings=1.0, scheme="rk4", clip=True, nu=0.0,
             tke_advection="central"):
    """Integrate the single-shock problem and return its statistics.

    The run lasts until the shock has travelled ``crossings`` domain lengths;
    statistics are taken over the last two thirds.
    """
    speed = 0.5 * amp if speed is None else speed
    h = TWO_PI / n
    dt = cfl * h / (abs(speed) + amp)
    t_end = crossings * TWO_PI / abs(speed)
    nsteps = int(round(t_end / dt))
    dt = t_end / nsteps
    cfg = Config(n=n, nu=nu, dt=dt, t_end=t_end, scheme=scheme, order=order, model=model, forcing=False,
                 sgs_stencil=stencil, test_filter=test_filter, alpha=alpha, cs=cs, filter_ratio=filter_ratio, clip=clip,
                 tke_advection=tke_advection)
    prm = cfg.params()
    x = cfg.length * np.arange(n) / n
    y = np.zeros((cfg.nvar, n))
    y[0] = exact(x, 0.0, amp, speed)
    if model == "tke":
        y[1] = 1.0e-8
    rprev = np.zeros_like(y)
    have_prev = False

    chunk = max(1, int(round(0.13 * h / abs(speed) / dt)))  # ~8 samples while the shock crosses a cell
    coef, xi_all, u_all, tsamp = [], [], [], []
    half = 10 if filter_ratio <= 2 else int(6 * filter_ratio)
    done = 0
    while done < nsteps:
        nb = min(chunk, nsteps - done)
        tt = (done + np.arange(nb) + 0.5) * dt
        f = 0.25 * amp * amp * np.sin(x[None, :] - speed * tt[:, None])
        y, c, rprev, have_prev = K.advance(y, f, dt, cfg.scheme_code, prm, rprev, have_prev)
        done += nb
        t = done * dt
        if not np.all(np.isfinite(y)):
            return {"diverged": True}
        coef.append(c)
        if t > t_end / 3.0:
            # sample the solution around the shock in the co-moving frame
            xs = (np.pi + speed * t) % TWO_PI
            j0 = int(np.floor(xs / h))
            idx = (j0 + np.arange(-half + 1, half + 1)) % n
            xi = ((x[idx] - xs + np.pi) % TWO_PI - np.pi) / h
            xi_all.append(xi)
            u_all.append((y[0][idx] - speed) / (2.0 * amp))
            tsamp.append(t)
    coef = np.concatenate(coef)
    tc = (np.arange(coef.size) + 0.0) * dt
    sel = tc > t_end / 3.0
    xi = np.concatenate(xi_all)
    uu = np.concatenate(u_all)
    order_ = np.argsort(xi)
    xi, uu = xi[order_], uu[order_]
    # phase-averaged profile on a fine grid of xi
    edges = np.linspace(-half + 1, half, 16 * (2 * half - 1) + 1)
    which = np.digitize(xi, edges) - 1
    good = (which >= 0) & (which < edges.size - 1)
    cnt = np.bincount(which[good], minlength=edges.size - 1)
    prof = np.bincount(which[good], weights=uu[good], minlength=edges.size - 1) / np.maximum(cnt, 1)
    prof2 = np.bincount(which[good], weights=uu[good] ** 2, minlength=edges.size - 1) / np.maximum(cnt, 1)
    centres = 0.5 * (edges[1:] + edges[:-1])
    ok = cnt > 0
    centres, prof, prof2 = centres[ok], prof[ok], prof2[ok]

    def crossing(level):
        """Position at which the phase-averaged profile crosses ``level`` (closest to the centre)."""
        i = np.where((prof[:-1] - level) * (prof[1:] - level) <= 0.0)[0]
        if i.size == 0:
            return np.nan
        mid = centres[np.argmin(np.abs(prof))]
        j = i[np.argmin(np.abs(centres[i] - mid))]
        return centres[j] + (level - prof[j]) * (centres[j + 1] - centres[j]) / (prof[j + 1] - prof[j])

    # thickness: distance over which the phase-averaged profile covers the central 80 % of the jump, in cells
    width = float(crossing(-0.4) - crossing(0.4))
    shift = float(crossing(0.0))
    # overshoot of the instantaneous solution relative to the outer states (+-1/2 in these units)
    overshoot = float(np.max(np.abs(uu)) - 0.5)
    # error of the smooth part
    err = np.abs(y[0] - exact(x, t_end, amp, speed))
    xs = (np.pi + speed * t_end) % TWO_PI
    dist = np.abs((x - xs + np.pi) % TWO_PI - np.pi)
    smooth_err = float(np.max(err[dist > 0.5]) / amp)
    out = {
        "diverged": False, "n": n, "amp": amp, "order": order, "stencil": stencil, "test_filter": test_filter,
        "alpha": alpha, "model": model, "cs": cs, "filter_ratio": filter_ratio, "speed": speed, "dt": dt,
        "coef_mean": float(coef[sel].mean()), "coef_std": float(coef[sel].std()),
        "coef_min": float(coef[sel].min()), "coef_max": float(coef[sel].max()),
        "width_cells": width, "shift_cells": shift, "overshoot": overshoot, "smooth_err": smooth_err,
        "ripple": float(np.sqrt(np.mean(prof2 - prof**2))),
        "theta": float(coef[sel].mean() * cfg.delta ** (4.0 / 3.0) / (2.0 * amp * h)) if model == "dwl" else None,
    }
    arrays = {"xi": centres, "profile": prof, "profile_rms": np.sqrt(np.maximum(prof2 - prof**2, 0.0)),
              "t": tc[sel][::8], "coef": coef[sel][::8]}
    return out, arrays


FILTERS = {"trap": ("trapezoid", 2.0), "simp": ("simpson", 2.0), "trap6": ("trapezoid", float(np.sqrt(6.0)))}


SPEED_RATIOS = (0.05, 0.1, 0.25, 0.5, 1.0, 2.0, 4.0)
KEEP_SERIES = ("dsmag_fd4_trap", "dsmag_fd4_trap_stag", "dwl_fd4_trap", "dwl_fd4_trap_stag")


def cases():
    """All cases of the study as ``name -> keyword arguments``."""
    out = {}
    # (1) dynamic models: scheme order, SGS stencil and test filter
    for model in ("dsmag", "dgrad", "dwl"):
        for order in (2, 4, 6):
            for stencil, stag in (("collocated", ""), ("staggered", "_stag")):
                for ftag, (kind, alpha) in FILTERS.items():
                    out[f"{model}_fd{order}_{ftag}{stag}"] = dict(model=model, order=order, stencil=stencil,
                                                                  test_filter=kind, alpha=alpha)
    # (2) amplitude, (3) resolution and (4) shock-speed dependence
    for model in ("dsmag", "dwl"):
        for amp in (0.25, 0.5, 2.0, 4.0):
            out[f"{model}_fd4_trap_a{amp:g}"] = dict(model=model, amp=amp)
        for n in (64, 128, 512, 1024):
            out[f"{model}_fd4_trap_n{n}"] = dict(model=model, n=n)
        for order in (2, 4):
            for stencil, stag in (("collocated", ""), ("staggered", "_stag")):
                for ratio in SPEED_RATIOS:
                    out[f"{model}_fd{order}_trap{stag}_c{ratio:g}"] = dict(
                        model=model, order=order, stencil=stencil, speed=ratio, crossings=1.0 if ratio >= 0.25 else 0.25)
    # (5) static Smagorinsky: resolved shock (Delta = 8 h) and LES-like shock (Delta = h)
    for cs in (0.16, 0.4):
        out[f"smag_wide_cs{int(100 * cs):03d}"] = dict(model="smag", cs=cs, filter_ratio=8.0, n=512)
    for cs in (0.05, 0.10, 0.16, 0.20, 0.25, 0.30, 0.35, 0.40, 0.45, 0.50, 0.60, 0.70):
        for stencil, stag in (("collocated", ""), ("staggered", "_stag")):
            out[f"smag_fd4_cs{int(round(100 * cs)):03d}{stag}"] = dict(model="smag", cs=cs, stencil=stencil)
    # (6) the remaining closures
    for model in ("tke", "grad"):
        out[f"{model}_fd4"] = dict(model=model)
    out["tke_fd4_stag"] = dict(model="tke", stencil="staggered")
    # (7) Deardorff model with donor-cell transport of the SGS energy, which needs no limiter, and at a
    #     shock that is resolved on the grid (Delta = 8 h)
    out["tke_fd4_upw"] = dict(model="tke", tke_advection="upwind")
    out["tke_fd4_stag_upw"] = dict(model="tke", stencil="staggered", tke_advection="upwind")
    out["tke_wide"] = dict(model="tke", filter_ratio=8.0, n=512)
    # (8) is the state reached after one crossing stationary?  Twice the duration for the two cases
    #     in which it is not
    out["grad_fd4_x2"] = dict(model="grad", crossings=2.0)
    out["dsmag_fd2_trap_c4_x2"] = dict(model="dsmag", order=2, speed=4.0, crossings=2.0)
    out["dsmag_fd2_trap_stag_c4_x2"] = dict(model="dsmag", order=2, stencil="staggered", speed=4.0, crossings=2.0)
    return out


def main(argv=None):
    argv = sys.argv[1:] if argv is None else argv
    allc = cases()
    if argv:
        allc = {k: v for k, v in allc.items() if any(a in k for a in argv)}
    summary, arrays = {}, {}
    t0 = time.perf_counter()
    for name, kw in allc.items():
        res = run_case(**kw)
        if isinstance(res, dict):
            summary[name] = res
            print(f"  {name}: diverged", flush=True)
            continue
        scal, arr = res
        summary[name] = scal
        for key, val in arr.items():
            if key in ("t", "coef") and name not in KEEP_SERIES:
                continue
            arrays[f"{name}/{key}"] = val.astype(np.float32)
        extra = f" theta={scal['theta']:.4f}" if scal["theta"] is not None else ""
        print(f"  {name}: coef={scal['coef_mean']:.4f}+-{scal['coef_std']:.4f} width={scal['width_cells']:.2f}h "
              f"shift={scal['shift_cells']:+.2f}h overshoot={scal['overshoot']:.3f}{extra}", flush=True)
    if not argv:
        save_json("single_shock", summary)
        save_npz("single_shock", **arrays)
    print(f"done in {time.perf_counter() - t0:.1f}s")
    return summary


if __name__ == "__main__":
    main()
