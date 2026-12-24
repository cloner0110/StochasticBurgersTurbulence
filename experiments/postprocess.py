#!/usr/bin/env python
"""Reduce the raw simulation output to the data shown in the paper.

Each task reads ``results/raw`` (or runs a few inexpensive verification
problems) and writes compact files to ``results/processed``; the figure and
table scripts only use the latter, so that they can be re-run without the raw
data.

Usage
-----
    python experiments/postprocess.py [verification] [dns] [apriori] [les] [sync] [shock]

Without arguments all tasks are executed.  Runs that are missing from
``results/raw`` are skipped.
"""
from __future__ import annotations

import sys
import time

import numpy as np

from common import (MODELS, N_DNS, N_LES, SEEDS, SWEEP_N, T0, T1, bg, have, load, load_npz, save_json, save_npz,
                    seed_tag)

from burgulence import diagnostics as dg
from burgulence import kernels as K
from burgulence.apriori import apriori_fields, apriori_statistics
from burgulence.filters import filter_box, filter_cutoff

BETA_TAGS = {"b050": -0.5, "": -0.75, "b100": -1.0, "b150": -1.5}


# ===========================================================================
# 1. verification problems (no raw data needed)
# ===========================================================================
def task_verification():
    out = {}

    # ---- (a) Moin, Example 6.8: N = 32, dt = 0.005, nu = 1, u0 = 10 sin x --------
    times = (0.1, 0.2, 0.4, 0.6, 1.0)
    cases = {
        "fd2_ab2": dict(order=2, scheme="ab2"),
        "fd2_rk2": dict(order=2, scheme="rk2"),
        "fd4_rk4": dict(order=4, scheme="rk4"),
        "fd6_rk4": dict(order=6, scheme="rk4"),
        "spec_rk4": dict(method="spectral", scheme="rk4"),
    }
    xf = np.linspace(0.0, 2.0 * np.pi, 513)
    out["moin_times"] = np.array(times)
    out["moin_xf"] = xf
    out["moin_exact"] = np.array([bg.cole_hopf_sine(xf, t) for t in times])
    moin_err = {}
    for tag, opts in cases.items():
        cfg = bg.Config(n=32, nu=1.0, dt=0.005, t_end=1.0, forcing=False, ic="sine", ic_amplitude=10.0,
                        sample_every=20, **opts)
        res = bg.run(cfg)
        idx = [int(np.argmin(np.abs(res.snap_t - t))) for t in times]
        u = res.snap_u[idx]
        exact = np.array([bg.cole_hopf_sine(res.x, t) for t in times])
        out[f"moin_u_{tag}"] = u
        out["moin_x"] = res.x
        moin_err[tag] = {
            "max": np.abs(u - exact).max(axis=1),
            "l2": np.sqrt(np.mean((u - exact) ** 2, axis=1)),
        }
        out[f"moin_err_{tag}"] = moin_err[tag]["max"]

    # ---- (b) spatial convergence at t = 0.2 ----------------------------------------
    ns = np.array([16, 32, 64, 128, 256, 512])
    out["conv_n"] = ns
    t_end, dt = 0.2, 2.0e-5
    for tag, opts in {"fd2": dict(order=2), "fd4": dict(order=4), "fd6": dict(order=6),
                      "spec": dict(method="spectral")}.items():
        errs = []
        for n in ns:
            cfg = bg.Config(n=int(n), nu=1.0, dt=dt, t_end=t_end, forcing=False, ic="sine", ic_amplitude=10.0,
                            scheme="rk4", sample_every=int(round(t_end / dt)), **opts)
            res = bg.run(cfg)
            errs.append(np.abs(res.u - bg.cole_hopf_sine(res.x, t_end)).max())
        out[f"conv_space_{tag}"] = np.array(errs)

    # ---- (c) temporal convergence (semi-discrete reference) -----------------------------
    dts = np.array([1.0e-3, 5.0e-4, 2.5e-4, 1.25e-4, 6.25e-5])
    out["conv_dt"] = dts
    base = dict(n=64, nu=1.0, t_end=0.1, order=6, forcing=False, ic="sine", ic_amplitude=10.0)
    ref = bg.run(bg.Config(dt=3.125e-6, scheme="rk4", sample_every=32000, **base)).u
    for scheme in ("euler", "ab2", "rk2", "rk3", "rk4"):
        errs = []
        for dt in dts:
            res = bg.run(bg.Config(dt=float(dt), scheme=scheme, sample_every=int(round(0.1 / dt)), **base))
            errs.append(np.abs(res.u - ref).max())
        out[f"conv_time_{scheme}"] = np.array(errs)

    # ---- (d) discrete conservation: inviscid, unforced, u0 = sin x, N = 64 ----------------
    base = dict(n=64, nu=0.0, dt=1.0e-3, t_end=10.0, forcing=False, ic="sine", ic_amplitude=1.0,
                scheme="rk4", sample_every=10)
    for order in (2, 4, 6):
        for conv in ("skew", "div", "adv"):
            res = bg.run(bg.Config(order=order, convection=conv, **base))
            out[f"cons_t_{conv}{order}"] = res.t
            out[f"cons_ke_{conv}{order}"] = res.ke / res.ke[0]
    res = bg.run(bg.Config(order=4, convection="weno5", **base))
    out["cons_t_weno5"] = res.t
    out["cons_ke_weno5"] = res.ke / res.ke[0]
    # energy error of the conservative form versus time step (time-integration error only)
    cons_dt = np.array([8.0e-3, 4.0e-3, 2.0e-3, 1.0e-3, 5.0e-4])
    drift = []
    for dt in cons_dt:
        res = bg.run(bg.Config(order=4, convection="skew", **{**base, "dt": float(dt), "sample_every": 1}))
        drift.append(np.abs(res.ke / res.ke[0] - 1.0).max())
    out["cons_dt"] = cons_dt
    out["cons_drift"] = np.array(drift)

    # ---- (e) statistics of the forcing ------------------------------------------------------
    n, dt = 512, 1.0e-4
    f = bg.Forcing(n, dt, D=1.0e-6, beta=-0.75, seed=123)
    acc = np.zeros(n // 2 + 1)
    nsamp = 0
    for _ in range(10):
        coef = f.spectral_block(2000) / n
        acc += (np.abs(coef) ** 2).sum(axis=0)
        nsamp += coef.shape[0]
    out["forcing_k"] = np.arange(n // 2 + 1)
    out["forcing_measured"] = acc / nsamp
    out["forcing_theory"] = f.variance_spectrum()
    out["forcing_nsamp"] = np.array(nsamp)
    # the same realisation on two grids
    f512 = bg.Forcing(512, dt, seed=1).block(1)[0]
    f8192 = bg.Forcing(8192, dt, seed=1).block(1)[0]
    out["forcing_x512"] = np.arange(512) * 2.0 * np.pi / 512
    out["forcing_x8192"] = np.arange(8192) * 2.0 * np.pi / 8192
    out["forcing_f512"] = f512
    out["forcing_f8192"] = f8192
    out["forcing_f8192_filtered"] = filter_cutoff(f8192, 512)

    save_npz("verification", **out)
    summary = {
        "moin_err_max": {k: v["max"].max() for k, v in moin_err.items()},
        "space_rate": {tag: float(np.log2(out[f"conv_space_{tag}"][-3] / out[f"conv_space_{tag}"][-2]))
                       for tag in ("fd2", "fd4", "fd6")},
        "time_rate": {s: float(np.log2(out[f"conv_time_{s}"][0] / out[f"conv_time_{s}"][1]))
                      for s in ("euler", "ab2", "rk2", "rk3", "rk4")},
        "cons_drift": dict(zip([f"{d:g}" for d in cons_dt], drift)),
        "cons_drift_rate": float(np.log2(drift[0] / drift[1])),
        "cons_drift_rate_last": float(np.log2(drift[-2] / drift[-1])),
        "cons_final": {key[8:]: float(out[key][-1]) for key in out if key.startswith("cons_ke_")},
        "cons_tfinal": {key[7:]: float(out[key][-1]) for key in out if key.startswith("cons_t_")},
        "forcing_ratio_mean": float(np.mean(out["forcing_measured"][1:-1] / out["forcing_theory"][1:-1])),
        "forcing_ratio_std": float(np.std(out["forcing_measured"][1:-1] / out["forcing_theory"][1:-1])),
        "forcing_truncation_error": float(np.abs(out["forcing_f8192_filtered"] - f512).max() / np.abs(f512).max()),
    }
    save_json("verification", summary)
    return summary


# ===========================================================================
# 2. DNS statistics
# ===========================================================================
def _separations(n):
    return np.unique(np.round(np.logspace(0.0, np.log10(n // 2), 90)).astype(int))


def dns_statistics(name, full=True):
    """Statistics of one DNS over the window ``[T0, T1]``."""
    res = load(name)
    if res is None:
        return None, None
    cfg = res.config
    n, nu = cfg.n, cfg.nu
    h = cfg.h
    sel = res.t >= T0 - 1e-9
    snaps = res.window(T0, T1)
    forcing = bg.Forcing(n, cfg.dt, D=cfg.D, beta=cfg.beta, seed=cfg.seed, kmax=cfg.kmax_force)
    k = dg.wavenumbers(n)
    e, e_err = dg.mean_spectrum(snaps)
    # the dissipation is evaluated with the symbol of the discrete viscous operator of the run
    sym = dg.laplacian_symbol(k, h, cfg.visc_order or cfg.order) if cfg.method == "fd" else k**2
    fl = dg.energy_flux(snaps, nu, visc_symbol=sym)
    cum_in = forcing.cumulative_injection()
    urms = float(np.sqrt(np.mean(snaps**2)))
    ux = dg.spectral_derivative(snaps)
    eps = float(nu * np.mean(ux**2))
    lam = urms / np.sqrt(np.mean(ux**2))
    # dissipation scale from the dissipation of the discrete system, which is the rate that enters the budget
    eta = (nu**3 / float(res.eps_visc[sel].mean())) ** 0.25
    # integral scale from the spectrum: L = (pi / u'^2) E_1D(0) ~ sum E(k)/k
    w = np.full(k.size, 2.0)
    w[0] = w[-1] = 1.0
    l_int = float(np.sum(w[1:] * e[1:] / k[1:]) / np.sum(w[1:] * e[1:]))
    grad = dg.gradient_moments(snaps)
    # Jump of the strongest shock, located by the largest compression rate in the stored fields: difference
    # between the averages of the velocity over eight spacings of the 8192-point grid on either side of it,
    # leaving out two spacings next to it.  The gradient itself cannot be used to infer the jump as
    # (8 nu |u_x|)^(1/2): a shock thinner than the grid spacing has a gradient that is limited by the grid.
    isnap, ix = np.unravel_index(np.argmin(ux), ux.shape)
    fine = max(n // 8192, 1)
    jump = dg.jump_across(snaps[isnap], ix, cells=8 * fine, gap=2 * fine)
    scal = {
        "n": n, "nu": nu, "h": h, "eps_in": res.eps_in, "walltime": res.walltime, "diverged": res.diverged,
        "nsnap": int(snaps.shape[0]),
        "ke_mean": float(res.ke[sel].mean()), "ke_std": float(res.ke[sel].std()),
        "eps_visc_mean": float(res.eps_visc[sel].mean()), "eps_visc_std": float(res.eps_visc[sel].std()),
        "eps_conv_mean": float(res.eps_conv[sel].mean()),
        "eps_spectral": eps, "urms": urms, "umax": float(np.abs(snaps).max()),
        "taylor_scale": float(lam), "re_taylor": float(urms * lam / nu),
        "kolmogorov_scale": float(eta), "kmax_eta": float((n // 2) * eta), "h_over_eta": float(h / eta),
        "integral_scale": l_int, "re_integral": float(urms * l_int / nu), "turnover_time": float(l_int / urms),
        "grad_skewness": grad["skewness"], "grad_flatness": grad["flatness"],
        "grad_min": float(ux.min()), "grad_max": float(ux.max()),
        # strongest shock: the steady profile u = -(a/2) tanh(a x / 4 nu) has the thickness 4 nu / a
        "shock_jump_max": jump,
        "shock_jump_time": float(res.snap_t[(res.snap_t >= T0 - 1e-9) & (res.snap_t <= T1 + 1e-9)][isnap]),
        "shock_thickness_min": float(4.0 * nu / jump),
        "h_over_shock_thickness": float(h * jump / (4.0 * nu)),
        "budget_ratio": float((res.eps_visc[sel].mean() + res.eps_conv[sel].mean()) / res.eps_in),
    }
    # spectral slopes in several ranges
    for lo, hi in ((4, 64), (8, 128), (16, 256), (32, 512), (10, 1000)):
        if hi < n // 2:
            p, a, err = dg.fit_power_law(k, e, lo, hi)
            scal[f"slope_{lo}_{hi}"] = p
            scal[f"slope_err_{lo}_{hi}"] = err
    arr = {
        "t": res.t, "ke": res.ke, "eps_visc": res.eps_visc, "k": k, "E": e, "E_err": e_err,
        "flux": fl["flux"], "transfer": fl["transfer"], "cum_diss": fl["dissipation"], "cum_in": cum_in,
        "x": res.x, "u_final": res.u,
    }
    # Kolmogorov-type constant of the local-flux scaling E(k) = C Pi(k)^(2/3) k^(-5/3)
    band = (k >= 16) & (k <= 128)
    comp = e[band] * k[band] ** (5.0 / 3.0) / np.maximum(fl["flux"][band], 1e-300) ** (2.0 / 3.0)
    scal["flux_constant"], scal["flux_constant_std"] = float(comp.mean()), float(comp.std())
    scal["flux_max_fraction"] = float(fl["flux"].max() / res.eps_in)
    scal["flux_max_k"] = float(k[np.argmax(fl["flux"])])
    scal["budget_residual_max"] = float(np.max(np.abs(cum_in - fl["dissipation"] - fl["flux"])) / res.eps_in)
    tb, kb = dg.block_average(res.t, res.ke, 1.0)
    arr["t_block"], arr["ke_block"] = tb, kb
    if full:
        seps = _separations(n)
        r = seps * h
        orders = (1, 2, 3, 4, 5, 6, 8)
        sp = dg.structure_functions(snaps, seps, orders=orders)
        s3 = dg.third_order_structure_function(snaps, seps)
        kmaxf = forcing.kmax
        visc, forc = dg.khm_third_order(r, nu, cfg.D, cfg.beta, kmaxf, spectrum=e)
        arr.update(r=r, seps=seps, sf_orders=np.array(orders), sf=sp, s3=s3, khm_visc=visc, khm_forc=forc)
        # scaling exponents in the range eta_shock << r << L
        rlo, rhi = 30.0 * h * (n / N_DNS), 0.3
        zeta, zeta_err = [], []
        for i in range(len(orders)):
            p, a, err = dg.fit_power_law(r, sp[i], rlo, rhi)
            zeta.append(p)
            zeta_err.append(err)
        arr.update(zeta=np.array(zeta), zeta_err=np.array(zeta_err), zeta_range=np.array([rlo, rhi]))
        p3, _, e3 = dg.fit_power_law(r, -s3, rlo, rhi)
        scal["zeta3_signed"], scal["zeta3_signed_err"] = p3, e3
        # the same fit applied to the exact relation (finite range and viscous corrections included)
        scal["zeta3_exact"] = dg.fit_power_law(r, -(visc + forc), rlo, rhi)[0]
        scal["zeta3_forcing"] = dg.fit_power_law(r, -forc, rlo, rhi)[0]
        for rmax in (0.05, 0.1, 0.3, 1.0):
            m = (r > rlo) & (r < rmax)
            scal[f"khm_err_{rmax:g}"] = float(np.max(np.abs(s3 - visc - forc)[m] / np.abs(s3)[m]))
        # local exponents of the structure functions in two sub-ranges
        for tag, (a, b) in {"lo": (rlo, 0.08), "hi": (0.08, rhi)}.items():
            arr[f"zeta_{tag}"] = np.array([dg.fit_power_law(r, sp[i], a, b)[0] for i in range(len(orders))])
        scal["khm_max_rel_error"] = float(np.max(np.abs(s3 - visc - forc)[(r > rlo) & (r < rhi)]
                                                 / np.abs(s3)[(r > rlo) & (r < rhi)]))
        # increment PDFs
        pdf_seps = np.array([1, 8, 64, 512]) * (n // N_DNS if n >= N_DNS else 1)
        pdfs, sig = [], []
        for s in pdf_seps:
            c, pdf, sigma = dg.increment_pdf(snaps, int(s), bins=241, span=24.0)
            pdfs.append(pdf)
            sig.append(sigma)
        arr.update(pdf_centres=c, pdf=np.array(pdfs), pdf_sigma=np.array(sig), pdf_seps=pdf_seps)
        # PDF of the velocity gradient (in units of its rms), logarithmic bins on both sides
        g = ux.ravel() / ux.std()
        ledges = np.logspace(-1.0, 2.0, 91)
        neg, _ = np.histogram(-g[g < 0], bins=ledges)
        pos, _ = np.histogram(g[g > 0], bins=ledges)
        width = np.diff(ledges)
        arr.update(gpdf_centres=np.sqrt(ledges[1:] * ledges[:-1]), gpdf_neg=neg / (g.size * width),
                   gpdf_pos=pos / (g.size * width))
        cen = np.sqrt(ledges[1:] * ledges[:-1])
        ptail, _, etail = dg.fit_power_law(cen, neg / (g.size * width), 4.0, 30.0)
        scal["grad_pdf_tail_exponent"], scal["grad_pdf_tail_err"] = ptail, etail
        # space-time diagram (decimated)
        st_sel = (res.snap_t >= 150.0 - 1e-9)
        step = max(1, n // 1024)
        arr.update(st_t=res.snap_t[st_sel], st_x=res.x[::step], st_u=res.snap_u[st_sel][:, ::step].astype(np.float32))
    return scal, arr


def dns_ensemble(members, summary):
    """Statistics averaged over the forcing realisations of the reference DNS."""
    arrs = [load_npz(m) for m in members]
    arrs = [a for a in arrs if a is not None and "sf" in a]
    if not arrs:
        return None
    first = summary[members[0]]
    nu, n = first["nu"], first["n"]
    r, k, orders = arrs[0]["r"], arrs[0]["k"], arrs[0]["sf_orders"]
    mean = {key: np.mean([a[key] for a in arrs], axis=0)
            for key in ("E", "flux", "cum_diss", "sf", "s3", "pdf", "gpdf_neg", "gpdf_pos")}
    cfg = load(members[0], snapshots=False).config
    visc, forc = dg.khm_third_order(r, nu, cfg.D, cfg.beta, n // 2 - 1, spectrum=mean["E"])
    rlo, rhi = arrs[0]["zeta_range"]
    fit = lambda y, a=rlo, b=rhi: dg.fit_power_law(r, y, a, b)[0]
    zeta = np.array([fit(mean["sf"][i]) for i in range(len(orders))])
    zeta_lo = np.array([fit(mean["sf"][i], rlo, 0.08) for i in range(len(orders))])
    zeta_hi = np.array([fit(mean["sf"][i], 0.08, rhi) for i in range(len(orders))])
    zeta_members = np.array([[fit(a["sf"][i]) for i in range(len(orders))] for a in arrs])
    resid = np.abs(mean["s3"] - visc - forc) / np.abs(mean["s3"])
    cen = arrs[0]["gpdf_centres"]
    eps_in = first["eps_in"]
    band = (k >= 16) & (k <= 128)
    comp = mean["E"][band] * k[band] ** (5.0 / 3.0) / np.maximum(mean["flux"][band], 1e-300) ** (2.0 / 3.0)
    scal = {
        "members": len(arrs),
        "zeta3_signed": fit(-mean["s3"]), "zeta3_exact": fit(-(visc + forc)), "zeta3_forcing": fit(-forc),
        "zeta3_signed_std": float(np.std([fit(-a["s3"]) for a in arrs], ddof=1)) if len(arrs) > 1 else 0.0,
        "tail_exponent": dg.fit_power_law(cen, mean["gpdf_neg"], 4.0, 30.0)[0],
        "flux_constant": float(comp.mean()), "flux_constant_std": float(comp.std()),
        "flux_max_fraction": float(mean["flux"].max() / eps_in), "flux_max_k": float(k[np.argmax(mean["flux"])]),
        "budget_residual_max": float(np.max(np.abs(arrs[0]["cum_in"] - mean["cum_diss"] - mean["flux"])) / eps_in),
    }
    for lo, hi in ((4, 64), (8, 128), (16, 256)):
        scal[f"slope_{lo}_{hi}"], _, scal[f"slope_err_{lo}_{hi}"] = dg.fit_power_law(k, mean["E"], lo, hi)
    for rmax in (0.1, 0.3, 1.0):
        scal[f"khm_err_{rmax:g}"] = float(resid[(r > rlo) & (r < rmax)].max())
    save_npz("dns_ensemble", r=r, k=k, sf_orders=orders, khm_visc=visc, khm_forc=forc, zeta=zeta, zeta_lo=zeta_lo,
             zeta_hi=zeta_hi, zeta_std=zeta_members.std(axis=0, ddof=1) if len(arrs) > 1 else np.zeros(len(orders)),
             zeta_range=np.array([rlo, rhi]), cum_in=arrs[0]["cum_in"], pdf_centres=arrs[0]["pdf_centres"],
             pdf_seps=arrs[0]["pdf_seps"], gpdf_centres=cen, E_members=np.array([a["E"] for a in arrs]), **mean)
    print(f"  ensemble of {len(arrs)}: zeta={np.round(zeta, 3)} zeta3={scal['zeta3_signed']:.3f} "
          f"(exact relation {scal['zeta3_exact']:.3f}) tail={scal['tail_exponent']:.2f}", flush=True)
    return scal


def task_dns():
    summary = {}
    names = [f"dns_fd4{seed_tag(s)}" for s in SEEDS] + ["dns_spec", "dns_fd2", "dns_fd6", "dns_fd4_n16384"]
    names += [f"dns_fd4_{tag}" for tag in BETA_TAGS if tag]
    for name in names:
        t0 = time.perf_counter()
        scal, arr = dns_statistics(name, full=True)
        if scal is None:
            continue
        summary[name] = scal
        save_npz(name, **arr)
        print(f"  {name}: ke={scal['ke_mean']:.4e} eps={scal['eps_visc_mean']:.4e} eps_in={scal['eps_in']:.4e} "
              f"slope(8-128)={scal.get('slope_8_128', np.nan):.3f} ({time.perf_counter() - t0:.0f}s)", flush=True)

    ens = dns_ensemble([n for n in (f"dns_fd4{seed_tag(s)}" for s in SEEDS) if n in summary], summary)
    if ens is not None:
        summary["ensemble"] = ens
    # ---- grid / scheme convergence of the reference DNS --------------------------------------
    ref = load("dns_fd4")
    conv = {}
    if ref is not None:
        for other in ("dns_spec", "dns_fd2", "dns_fd6", "dns_fd4_n16384"):
            res = load(other)
            if res is None:
                continue
            # compare on the snapshots both runs have, after truncation to common modes
            common_t = np.intersect1d(np.round(ref.snap_t, 6), np.round(res.snap_t, 6))
            common_t = common_t[common_t >= T0 - 1e-9]
            ia = np.searchsorted(np.round(ref.snap_t, 6), common_t)
            ib = np.searchsorted(np.round(res.snap_t, 6), common_t)
            entry = {}
            for nc in (512, 2048, 8192):
                a = filter_cutoff(ref.snap_u[ia], nc) if nc < ref.config.n else ref.snap_u[ia]
                b = filter_cutoff(res.snap_u[ib], nc) if nc < res.config.n else res.snap_u[ib]
                if a.shape != b.shape:
                    b = filter_cutoff(res.snap_u[ib], nc)
                    a = filter_cutoff(ref.snap_u[ia], nc)
                err, corr = dg.pointwise_error(b, a)
                entry[f"err_{nc}"] = float(err.mean())
                entry[f"corr_{nc}"] = float(corr.mean())
            ea, _ = dg.mean_spectrum(ref.snap_u[ia])
            eb, _ = dg.mean_spectrum(res.snap_u[ib])
            for kmax in (256, 1024, 2048):
                entry[f"spec_err_{kmax}"] = dg.spectrum_error(eb, ea, 1, kmax)
            sel = res.t >= T0 - 1e-9
            selr = ref.t >= T0 - 1e-9
            entry["ke_ratio"] = float(res.ke[sel].mean() / ref.ke[selr].mean())
            entry["eps_ratio"] = float(res.eps_visc[sel].mean() / ref.eps_visc[selr].mean())
            # moments of the velocity gradient (differences over one grid spacing) in the common fields
            ga, gb = dg.gradient_moments(ref.snap_u[ia]), dg.gradient_moments(res.snap_u[ib])
            entry.update(grad_skewness=gb["skewness"], grad_flatness=gb["flatness"],
                         grad_skewness_ref=ga["skewness"], grad_flatness_ref=ga["flatness"], nfields=int(common_t.size))
            conv[other] = entry
            print(f"  convergence {other}: {entry}", flush=True)
    summary["convergence"] = conv
    save_json("dns", summary)
    return summary


# ===========================================================================
# 3. a priori analysis
# ===========================================================================
def apriori_continuum(snaps, ratio):
    """A priori statistics of the box-filtered field *without* sampling on a coarse grid.

    The filter of width ``Delta = ratio * h`` is applied with its exact transfer
    function and all derivatives are spectral, so that the result is free of
    the discretisation of the LES grid.  For an isolated shock much thinner
    than ``Delta`` the filtered field is a ramp of slope ``-a / Delta`` and

    * the SGS transfer integrates to the shock dissipation ``a^3 / 12``,
    * the Smagorinsky model reproduces it for ``C_s^2 = 1/12``,
    * the gradient model gives exactly one half of it,
    * a uniform eddy viscosity reproduces it for ``nu_t = a Delta / 12``.
    """
    snaps = np.asarray(snaps, dtype=float)
    n = snaps.shape[-1]
    h = 2.0 * np.pi / n
    delta = ratio * h
    k = np.fft.rfftfreq(n, 1.0 / n)
    g = np.sinc(k * delta / (2.0 * np.pi))
    box = lambda f: np.fft.irfft(np.fft.rfft(f, axis=-1) * g, n=n, axis=-1)
    ub = box(snaps)
    tau = box(snaps**2) - ub**2
    s = dg.spectral_derivative(ub)
    pi = -0.5 * tau * s
    jump = np.clip(np.roll(ub, ratio, axis=-1) - np.roll(ub, -ratio, axis=-1), 0.0, None)
    aeff = np.mean(np.sum(jump**3, axis=1) / np.sum(jump**2, axis=1))
    comp = s < 0.0
    return {
        "delta": float(delta),
        "cs2_diss": float(pi.mean() / np.mean(delta**2 * np.abs(s) ** 3)),
        "cs2_diss_compression": float(pi[comp].sum() / np.sum(delta**2 * np.abs(s[comp]) ** 3)),
        "grad_share": float(np.mean(-0.5 * (delta**2 / 12.0) * s**3) / pi.mean()),
        "theta_wl": float(pi.mean() / np.mean(s**2) / (aeff * delta)),
        "expansion_fraction": float(np.mean(~comp)),
        "backscatter_ratio": float(-np.minimum(pi, 0.0).mean() / np.maximum(pi, 0.0).mean()),
        "smag_expansion_share": float(np.sum(np.abs(s[~comp]) ** 3) / np.sum(np.abs(s) ** 3)),
        "tau_min": float(tau.min() / tau.mean()),
        "eps_sgs": float(pi.mean()),
        "tau_mean": float(tau.mean()),
        "s_rms": float(s.std()),
    }


def apriori_step(order, kind="trapezoid", alpha=2.0, nphase=2000):
    """A priori coefficients of one thin shock seen through a box filter of width ``h``.

    A step of unit amplitude is box filtered, sampled on the grid at ``nphase``
    positions relative to the nodes, and treated like the filtered DNS: finite
    differences of the given order, nodal products.  Returns the Smagorinsky
    coefficient that reproduces the transfer, the one returned by the dynamic
    procedure, the fraction of the exact transfer ``a^3 / 12`` captured by the
    nodal product, the share of it given by the gradient model, and the
    eddy-viscosity factor ``theta = nu_t / (a h)`` that reproduces it.
    """
    from burgulence.apriori import fd_derivative
    from burgulence.filters import test_filter

    n = 64
    x = np.arange(n, dtype=float)
    win = slice(n // 4 - 10, n // 4 + 12)
    acc = dict(lm=0.0, mm=0.0, pi=0.0, smag=0.0, grad=0.0, s2=0.0)
    for xi in (np.arange(nphase) + 0.5) / nphase:
        left = np.clip(n // 4 + xi - (x - 0.5), 0.0, 1.0)  # part of each cell on the left of the shock
        ub = left - 0.5
        sg = fd_derivative(ub, 1.0, order)
        tf = lambda f: test_filter(f, kind, alpha=alpha, length=float(n))
        uh, sh = tf(ub), tf(sg)
        lm = tf(ub * ub) - uh * uh
        mm = 2.0 * (tf(np.abs(sg) * sg) - alpha**2 * np.abs(sh) * sh)
        tau = 0.25 - ub**2
        acc["lm"] += np.sum((lm * mm)[win])
        acc["mm"] += np.sum((mm * mm)[win])
        acc["pi"] += np.sum((-0.5 * tau * sg)[win])
        acc["smag"] += np.sum((np.abs(sg) ** 3)[win])
        acc["grad"] += np.sum((-sg**3 / 24.0)[win])
        acc["s2"] += np.sum((sg**2)[win])
    return {
        "cs2_dyn": float(acc["lm"] / acc["mm"]),
        "cs2_diss": float(acc["pi"] / acc["smag"]),
        "transfer_fraction": float(12.0 * acc["pi"] / nphase),
        "grad_share": float(acc["grad"] / acc["pi"]),
        "theta_diss": float(acc["pi"] / acc["s2"]),
    }


def task_apriori():
    res = load("dns_fd4")
    if res is None:
        return None
    nu = res.config.nu
    snaps = res.window(T0, T1)[::5]  # every 0.5 time units
    out = {"nsnap": int(snaps.shape[0]), "cases": {}}
    arr = {}
    out["continuum"] = {str(nc): apriori_continuum(snaps[::2], res.config.n // nc) for nc in SWEEP_N}
    out["step"] = {}
    for order in (2, 4, 6):
        for lab, kind, alpha in (("trap", "trapezoid", 2.0), ("simp", "simpson", 2.0), ("trap6", "trapezoid", float(np.sqrt(6.0)))):
            out["step"][f"fd{order}_{lab}"] = apriori_step(order, kind, alpha)
    print("  a priori continuum: " + ", ".join(
        f"N={nc}: cs2={v['cs2_diss']:.3f} grad={v['grad_share']:.2f} theta={v['theta_wl']:.3f}"
        for nc, v in out["continuum"].items()), flush=True)
    settings = {
        "box_fd4": dict(filt="box", deriv=4),
        "box_fd2": dict(filt="box", deriv=2),
        "cut_spec": dict(filt="cutoff", deriv="spectral"),
        "cut_fd4": dict(filt="cutoff", deriv=4),
    }
    for tag, opt in settings.items():
        out["cases"][tag] = {}
        for nc in SWEEP_N:
            st = apriori_statistics(snaps, nc, nu, alpha=2.0, test_kind="trapezoid", **opt)
            # dynamic coefficients with the other test-filter choices
            for tk, al, lab in (("simpson", 2.0, "simp"), ("trapezoid", float(np.sqrt(6.0)), "trap6"),
                                ("cutoff", 2.0, "cutoff")):
                st2 = apriori_statistics(snaps, nc, nu, alpha=al, test_kind=tk, **opt)
                for key in ("cs2_dyn", "cwl_dyn", "cs2_dyn_mixed"):
                    st[f"{key}_{lab}"] = st2[key]
            out["cases"][tag][str(nc)] = st
        print(f"  a priori {tag}: " + ", ".join(
            f"N={nc}: cs2_diss={out['cases'][tag][str(nc)]['cs2_diss']:.3f} cs2_dyn={out['cases'][tag][str(nc)]['cs2_dyn']:.3f}"
            for nc in SWEEP_N), flush=True)

    # ---- sample fields and PDFs at the baseline LES resolution ---------------------------------
    for tag, opt in (("box", dict(filt="box", deriv=4)), ("cut", dict(filt="cutoff", deriv="spectral"))):
        f = apriori_fields(snaps, N_LES, **opt)
        st = out["cases"]["box_fd4" if tag == "box" else "cut_spec"][str(N_LES)]
        last = -1
        arr[f"{tag}_x"] = np.arange(N_LES) * f["h"]
        arr[f"{tag}_ubar"] = f["ubar"][last]
        arr[f"{tag}_tau"] = f["tau"][last]
        arr[f"{tag}_tau_smag"] = st["cs2_diss"] * f["smag"][last]
        arr[f"{tag}_tau_wl"] = st["cwl_diss"] * f["wl"][last]
        arr[f"{tag}_tau_grad"] = f["grad"][last] / 12.0
        arr[f"{tag}_pi"] = f["transfer"][last]
        # PDF of the SGS transfer normalised by its mean (logarithmic bins, forward and backward branches)
        pi = f["transfer"].ravel() / f["transfer"].mean()
        edges = np.logspace(-2.0, 3.5, 56)
        centres = np.sqrt(edges[1:] * edges[:-1])
        arr[f"{tag}_pi_centres"] = centres
        arr[f"{tag}_pi_pos"] = np.histogram(pi[pi > 0], bins=edges)[0] / (pi.size * np.diff(edges))
        arr[f"{tag}_pi_neg"] = np.histogram(-pi[pi < 0], bins=edges)[0] / (pi.size * np.diff(edges))
        # conditional mean of the exact stress given the resolved gradient (logarithmic bins in |S|)
        sn = f["s"].ravel() / f["s"].std()
        tau = f["tau"].ravel()
        sedges = np.logspace(-1.5, 1.7, 41)
        arr[f"{tag}_cond_s"] = np.sqrt(sedges[1:] * sedges[:-1])
        for sign, lab in ((-1.0, "neg"), (1.0, "pos")):
            m = sign * sn > 0
            idx = np.digitize(np.abs(sn[m]), sedges) - 1
            good = (idx >= 0) & (idx < sedges.size - 1)
            cnt = np.bincount(idx[good], minlength=sedges.size - 1)
            tot = np.bincount(idx[good], weights=tau[m][good], minlength=sedges.size - 1)
            cm = np.where(cnt > 30, tot / np.maximum(cnt, 1), np.nan)
            arr[f"{tag}_cond_tau_{lab}"] = cm
            arr[f"{tag}_cond_count_{lab}"] = cnt
        arr[f"{tag}_s_std"] = np.array(f["s"].std())
        arr[f"{tag}_delta"] = np.array(f["delta"])
        # fraction of the SGS dissipation that comes from the strongest compressions
        order = np.argsort(f["s"].ravel())
        cum = np.cumsum(f["transfer"].ravel()[order]) / f["transfer"].sum()
        frac = np.arange(1, cum.size + 1) / cum.size
        pick = np.unique(np.round(np.logspace(0, np.log10(cum.size - 1), 400)).astype(int))
        arr[f"{tag}_lorenz_frac"] = frac[pick]
        arr[f"{tag}_lorenz_cum"] = cum[pick]
        out[f"{tag}_dissipation_from_1pct"] = float(cum[int(0.01 * cum.size)])
        out[f"{tag}_dissipation_from_5pct"] = float(cum[int(0.05 * cum.size)])
    save_npz("apriori", **arr)
    save_json("apriori", out)
    return out


# ===========================================================================
# 4. a posteriori LES
# ===========================================================================
class Reference:
    """Filtered DNS fields, cached per (dns name, resolution, filter)."""

    def __init__(self):
        self._dns = {}
        self._cache = {}

    def dns(self, name):
        if name not in self._dns:
            self._dns[name] = load(name)
        return self._dns[name]

    def get(self, name, n, kind="cutoff"):
        key = (name, n, kind)
        if key not in self._cache:
            res = self.dns(name)
            if res is None:
                self._cache[key] = None
            else:
                fn = filter_cutoff if kind == "cutoff" else filter_box
                self._cache[key] = (res.snap_t, fn(res.snap_u, n).astype(np.float64))
        return self._cache[key]

    def drop(self, name):
        self._dns.pop(name, None)
        for key in [k for k in self._cache if k[0] == name]:
            self._cache.pop(key)


def reference_name(cfg):
    """Name of the DNS driven by the same forcing as an LES."""
    for tag, beta in BETA_TAGS.items():
        if abs(cfg.beta - beta) < 1e-12:
            if tag:
                return f"dns_fd4_{tag}"
            return f"dns_fd4{seed_tag(cfg.seed)}"
    return None


def les_statistics(name, refs: Reference):
    res = load(name)
    if res is None:
        return None, None
    cfg = res.config
    n = cfg.n
    sel = res.t >= T0 - 1e-9
    scal = {
        "n": n, "model": cfg.model, "order": cfg.order, "scheme": cfg.scheme, "method": cfg.method,
        "convection": cfg.convection, "stencil": cfg.sgs_stencil, "test_filter": cfg.test_filter,
        "alpha": cfg.alpha, "seed": cfg.seed, "cs": cfg.cs, "beta": cfg.beta,
        "diverged": bool(res.diverged), "t_final": float(res.t[-1]), "walltime": res.walltime,
        "eps_in": res.eps_in,
    }
    arr = {"t": res.t, "ke": res.ke, "coef": res.coef_mean, "coef_inst": res.coef, "x": res.x, "u_final": res.u}
    tb, kb = dg.block_average(res.t, res.ke, 1.0)
    arr["t_block"], arr["ke_block"] = tb, kb
    # extremes over the whole run (bursts of the non-conservative convective forms)
    finite = np.isfinite(res.ke)
    if finite.any():
        j = int(np.argmax(np.where(finite, res.ke, -np.inf)))
        scal.update(ke_max_all=float(res.ke[j]), t_ke_max=float(res.t[j]), umax_all=float(np.nanmax(res.umax)),
                    clip_frac_all=float(np.nanmean(res.clip_frac)))
    if cfg.model == "dsmag" and cfg.method == "fd" and getattr(res, "snap_u", None) is not None and np.size(res.snap_u):
        # Numerator <L M> of the dynamic procedure: share of the points that contribute with the wrong sign.
        # A filtered variance L is never negative, and M is positive in compression and negative in expansion.
        prm = cfg.params()
        g = K.G
        neg, pos = np.zeros(res.snap_t.size), np.zeros(res.snap_t.size)
        for i, u in enumerate(res.snap_u):
            if not np.all(np.isfinite(u)):
                neg[i] = pos[i] = np.nan
                continue
            sg = K.ddx(K.pad(u, g), n, prm.h, prm.order)
            uh = K.tfilter(u, prm.filt)
            lm = K.tfilter(u * u, prm.filt) - uh * uh
            sh = K.tfilter(sg, prm.filt)
            mm = K.tfilter(np.abs(sg) * sg, prm.filt) - prm.alpha**2 * np.abs(sh) * sh
            prod = lm * mm
            neg[i], pos[i] = -np.minimum(prod, 0.0).mean(), np.maximum(prod, 0.0).mean()
        ok = np.isfinite(pos) & (pos > 0) & (res.snap_t >= 5.0)
        if ok.any():
            ratio = neg[ok] / pos[ok]
            ts = res.snap_t[ok]
            win = ts >= T0 - 1e-9
            scal["lm_neg_ratio_all"] = float(ratio.mean())
            scal["lm_neg_ratio_max"] = float(ratio.max())
            if win.any():
                scal["lm_neg_ratio"] = float(ratio[win].mean())
            # the same ratio while the coefficient is clipped at zero
            cz = np.interp(ts, res.t, res.coef_mean) <= 1e-12
            if cz.any():
                scal["lm_neg_ratio_clipped"] = float(ratio[cz].mean())
                scal["t_clip_first"], scal["t_clip_last"] = float(ts[cz][0]), float(ts[cz][-1])
            early = (ts >= 5.0) & (ts <= 12.0)
            if early.any():
                scal["lm_neg_ratio_early"] = float(ratio[early].mean())
                scal["coef_early"] = float(np.mean(res.coef_mean[(res.t >= 5.0) & (res.t <= 12.0)]))
    if res.diverged or res.t[-1] < T1 - 1e-6:
        return scal, arr
    scal.update(
        ke_mean=float(res.ke[sel].mean()), ke_std=float(res.ke[sel].std()),
        eps_visc=float(res.eps_visc[sel].mean()), eps_sgs=float(res.eps_sgs[sel].mean()),
        eps_conv=float(res.eps_conv[sel].mean()),
        coef_mean=float(res.coef_mean[sel].mean()), coef_std=float(res.coef_mean[sel].std()),
        coef_min=float(res.coef_min[sel].min()), coef_max=float(res.coef_max[sel].max()),
        clip_frac=float(res.clip_frac[sel].mean()), ksgs_mean=float(res.ksgs_mean[sel].mean()),
        umax=float(res.umax[sel].max()),
    )
    scal["budget_ratio"] = (scal["eps_visc"] + scal["eps_sgs"] + scal["eps_conv"]) / res.eps_in
    if cfg.model == "tke" and getattr(res, "snap_k", None) is not None and np.size(res.snap_k):
        # how often the SGS energy sits at its lower limit (1e-14), and its typical magnitude
        ks = res.snap_k[res.snap_t >= T0 - 1e-9].astype(np.float64)
        scal.update(ksgs_floor_frac=float(np.mean(ks <= 1.01e-14)), ksgs_median=float(np.median(ks)),
                    ksgs_snap_mean=float(np.mean(ks)), tke_advection=cfg.tke_advection)
        # Budget of the SGS energy.  Transport and diffusion are in conservation form, so that the mean of
        # k_s changes only by the production (equal to eps_sgs), the dissipation C_eps k^(3/2)/Delta and
        # the energy that the lower limit adds where the transport term has made k_s negative.
        ksgs_diss = cfg.ceps * float(np.mean(np.maximum(ks, 0.0) ** 1.5)) / cfg.delta
        ksgs_rate = float(ks[-1].mean() - ks[0].mean()) / (T1 - T0)
        scal.update(ksgs_diss=ksgs_diss, ksgs_limiter=ksgs_diss + ksgs_rate - scal["eps_sgs"])
    snaps = res.window(T0, T1)
    e, e_err = dg.mean_spectrum(snaps)
    arr.update(k=dg.wavenumbers(n), E=e, E_err=e_err)
    grad = dg.gradient_moments(snaps)
    scal.update(grad_skewness=grad["skewness"], grad_flatness=grad["flatness"], grad_variance=grad["variance"])
    # total variation: a measure of grid-scale oscillations
    scal["total_variation"] = float(np.mean(np.sum(np.abs(np.diff(snaps, axis=1, append=snaps[:, :1])), axis=1)))
    # effective shock amplitude: jump over two cells, weighted as in the dynamic Wong-Lilly procedure
    allu = res.snap_u.astype(np.float64)
    jump = np.clip(np.roll(allu, 1, axis=1) - np.roll(allu, -1, axis=1), 0.0, None)
    with np.errstate(invalid="ignore", divide="ignore"):
        amp = np.sum(jump**3, axis=1) / np.sum(jump**2, axis=1)
    amp[~np.isfinite(amp)] = 0.0
    wsel = res.snap_t >= T0 - 1e-9
    arr.update(amp_t=res.snap_t, amp=amp, amp_max=jump.max(axis=1))
    scal.update(shock_amp=float(amp[wsel].mean()), shock_amp_max=float(jump.max(axis=1)[wsel].mean()))
    if cfg.model == "dsmag" and cfg.method == "fd":
        # speed of the shocks relative to the grid, 2|c|/a, with the weight a^4 of the averages of the
        # dynamic procedure
        ratio, jumps = dg.shock_speed_ratio(snaps, 0.5 * float(np.sqrt(np.mean(snaps**2))))
        if ratio.size:
            w4 = jumps**4
            scal.update(speed_ratio_median=dg.weighted_quantile(ratio, w4, 0.5),
                        speed_ratio_q1=dg.weighted_quantile(ratio, w4, 0.25),
                        speed_ratio_q3=dg.weighted_quantile(ratio, w4, 0.75),
                        speed_ratio_below_half=float(w4[ratio < 0.5].sum() / w4.sum()))
    if cfg.model in ("dsmag", "dwl", "dgrad"):
        coef_s = np.interp(res.snap_t, res.t, res.coef_mean)
        scal["corr_coef_amp"] = float(np.corrcoef(coef_s[wsel], amp[wsel])[0, 1])
        if cfg.model == "dwl":
            theta = coef_s[wsel] * cfg.delta ** (4.0 / 3.0) / (amp[wsel] * cfg.h)
            scal.update(theta_eff=float(np.mean(theta)), theta_eff_std=float(np.std(theta)),
                        theta_ratio=float(coef_s[wsel].mean() * cfg.delta ** (4.0 / 3.0) / (amp[wsel].mean() * cfg.h)))

    # ---- comparison with the filtered DNS driven by the same forcing ----------------------------
    ref_name = reference_name(cfg)
    ref = refs.get(ref_name, n, "cutoff") if ref_name else None
    if ref is not None and cfg.ic == "zero":
        rt, ru = ref
        common = np.intersect1d(np.round(rt, 6), np.round(res.snap_t, 6))
        ia = np.searchsorted(np.round(rt, 6), common)
        ib = np.searchsorted(np.round(res.snap_t, 6), common)
        with np.errstate(invalid="ignore", divide="ignore"):
            err, corr = dg.pointwise_error(res.snap_u[ib], ru[ia])
        win = common >= T0 - 1e-9
        arr.update(err_t=common, err=err, corr=corr, u_ref_final=ru[-1])
        e_ref, _ = dg.mean_spectrum(ru[ia][win])
        ke_ref_t = 0.5 * np.mean(ru[ia] ** 2, axis=1)
        tbr, kbr = dg.block_average(common, ke_ref_t, 1.0)
        arr.update(E_ref=e_ref, ke_ref_t=ke_ref_t, t_block_ref=tbr, ke_block_ref=kbr)
        gref = dg.gradient_moments(ru[ia][win])
        tv_ref = float(np.mean(np.sum(np.abs(np.diff(ru[ia][win], axis=1, append=ru[ia][win][:, :1])), axis=1)))
        half = max(2, n // 4)
        scal.update(
            err_l2=float(err[win].mean()), err_l2_std=float(err[win].std()), corr=float(corr[win].mean()),
            err_final=float(err[-1]), corr_final=float(corr[-1]),
            ke_ref=float(ke_ref_t[win].mean()), ke_ratio=float(res.ke[sel].mean() / ke_ref_t[win].mean()),
            spec_err=dg.spectrum_error(e, e_ref, 1, n // 2 - 1),
            spec_err_low=dg.spectrum_error(e, e_ref, 1, half),
            spec_err_high=dg.spectrum_error(e, e_ref, half + 1, n // 2 - 1),
            grad_skewness_ref=gref["skewness"], grad_flatness_ref=gref["flatness"],
            grad_variance_ratio=grad["variance"] / gref["variance"],
            total_variation_ratio=scal["total_variation"] / tv_ref,
        )
        # error of the time-averaged kinetic-energy history (block averages)
        m = min(kb.size, kbr.size)
        scal["ke_block_err"] = float(np.sqrt(np.mean((kb[:m] - kbr[:m]) ** 2)) / np.mean(kbr[:m]))
        # box-filtered reference (only where the ratio is an integer)
        refb = refs.get(ref_name, n, "box")
        if refb is not None:
            with np.errstate(invalid="ignore", divide="ignore"):
                errb, corrb = dg.pointwise_error(res.snap_u[ib], refb[1][ia])
            scal.update(err_l2_box=float(errb[win].mean()), corr_box=float(corrb[win].mean()))
    return scal, arr


def task_les():
    from campaign import RUNS

    refs = Reference()
    summary = {}
    names = [n for n in RUNS if n.startswith("les") and have(n)]
    # process seed by seed so that only one DNS is kept in memory at a time
    names.sort(key=lambda n: (reference_name(RUNS[n]) or "", n))
    current = None
    fields = {}
    for name in names:
        ref_name = reference_name(RUNS[name])
        if ref_name != current:
            if current is not None:
                refs.drop(current)
            current = ref_name
        scal, arr = les_statistics(name, refs)
        if scal is None:
            continue
        summary[name] = scal
        # keep the arrays needed by the figures: everything for the baseline runs, a reduced set otherwise
        cfg = RUNS[name]
        baseline = cfg.n == N_LES and cfg.seed == 1 and abs(cfg.beta + 0.75) < 1e-12
        small = ("k", "E", "E_ref", "t_block", "ke_block", "t_block_ref", "ke_block_ref")
        keep = {}
        for key, val in arr.items():
            if not baseline and key not in small:
                continue
            if key in ("coef_inst", "err_t", "ke_ref_t", "x"):
                continue
            keep[key] = val.astype(np.float32) if val.dtype == np.float64 and key not in ("t", "k") else val
        fields[name] = keep
        msg = f"  {name}: "
        if "err_l2" in scal:
            msg += f"ke={scal['ke_mean']:.3e} (ref {scal['ke_ref']:.3e}) err={scal['err_l2']:.3f} corr={scal['corr']:.3f} " \
                   f"spec={scal['spec_err']:.3f} coef={scal['coef_mean']:.4f}"
        elif scal["diverged"]:
            msg += f"DIVERGED at t={scal['t_final']:.2f}"
        else:
            msg += f"ke={scal.get('ke_mean', np.nan):.3e} (no reference)"
        print(msg, flush=True)
    flat = {}
    for name, d in fields.items():
        for key, val in d.items():
            flat[f"{name}/{key}"] = val
    save_npz("les", **flat)
    save_json("les", summary)
    save_json("les_pairs", les_pairs())
    return summary


def les_pairs():
    """Differences between LES that differ in the time-integration scheme only (second-order runs)."""
    out = {}
    for model in MODELS:
        a, b = load(f"les{N_LES}_fd2ab2_{model}"), load(f"les{N_LES}_fd2rk4_{model}")
        if a is None or b is None or a.diverged or b.diverged:
            continue
        win = a.snap_t >= T0 - 1e-9
        ua, ub = a.snap_u[win].astype(np.float64), b.snap_u[win].astype(np.float64)
        dist = np.sqrt(np.mean((ua - ub) ** 2, axis=1)) / np.sqrt(np.mean(ub**2, axis=1))
        sel = a.t >= T0 - 1e-9
        out[f"ab2_rk4_{model}"] = {
            "diff_mean": float(dist.mean()), "diff_max": float(dist.max()),
            "ke_diff": float(abs(a.ke[sel].mean() / b.ke[sel].mean() - 1.0)),
        }
        print(f"  AB2 - RK4, {model}: field difference {dist.mean():.2e} (max {dist.max():.2e})", flush=True)
    return out


# ===========================================================================
# 5. synchronisation
# ===========================================================================
def task_sync():
    out, arr = {}, {}
    pairs = {"dns": ("dns_fd4", "sync_dns_fd4"),
             "les_none": (f"les{N_LES}_fd4rk4_none", f"sync_les{N_LES}_fd4rk4_none"),
             "les_dsmag": (f"les{N_LES}_fd4rk4_dsmag", f"sync_les{N_LES}_fd4rk4_dsmag")}
    for tag, (a_name, b_name) in pairs.items():
        a, b = load(a_name), load(b_name)
        if a is None or b is None:
            continue
        common = np.intersect1d(np.round(a.snap_t, 6), np.round(b.snap_t, 6))
        ia = np.searchsorted(np.round(a.snap_t, 6), common)
        ib = np.searchsorted(np.round(b.snap_t, 6), common)
        diff = b.snap_u[ib] - a.snap_u[ia]
        dist = np.sqrt(np.mean(diff**2, axis=1))
        norm = np.sqrt(np.mean(a.snap_u[ia][common >= T0] ** 2))
        arr[f"{tag}_t"] = common
        arr[f"{tag}_dist"] = dist
        arr[f"{tag}_dist_max"] = np.abs(diff).max(axis=1)
        arr[f"{tag}_norm"] = np.array(norm)
        out[tag] = {"dist_initial": float(dist[0]), "dist_final": float(dist[-1]), "urms": float(norm),
                    "dist_100": float(dist[np.argmin(np.abs(common - 100.0))]),
                    "t_1pct": float(common[np.argmax(dist < 0.01 * norm)]) if np.any(dist < 0.01 * norm) else None}
        print(f"  sync {tag}: {out[tag]}", flush=True)
    if arr:
        save_npz("sync", **arr)
    save_json("sync", out)
    return out


# ===========================================================================
# 6. the dynamic procedure applied to an isolated grid-scale shock
# ===========================================================================
def _smagorinsky_shock(x, cs_delta, amplitude=1.0):
    """Steady shock profile of the Smagorinsky-Burgers equation (centred at 0)."""
    w = np.sqrt(2.0) * cs_delta
    arg = np.clip(x / w, -0.5 * np.pi, 0.5 * np.pi) if w > 0 else np.sign(x) * 0.5 * np.pi
    return -0.5 * amplitude * np.sin(arg)


def _viscous_shock(x, nu, amplitude=1.0):
    """Steady shock profile of the Burgers equation with constant viscosity."""
    return -0.5 * amplitude * np.tanh(amplitude * x / (4.0 * nu))


def _shock_response(profile, order, kind, alpha, model="dsmag", cgrad=0.0, nshift=64, n=64, h=1.0):
    """Coefficient returned by a dynamic procedure for a sampled model shock.

    ``profile(x)`` is a shock of unit jump centred at the origin.  The result
    is averaged over the position of the shock relative to the grid and only
    a window around the shock enters the averages, so that the (non-periodic)
    ends of the array play no role.
    """
    code = K.FILTER_TRAPEZOID if kind == "trapezoid" else K.FILTER_SIMPSON
    x = (np.arange(n) - n // 2) * h
    num = den = 0.0
    lo, hi = n // 2 - 14, n // 2 + 14
    for j in range(nshift):
        x0 = (j + 0.5) / nshift * h
        u = profile(x - x0)
        s = K.ddx(K.pad(u, K.G), n, h, order)
        s[:6] = 0.0
        s[-6:] = 0.0
        uh = K.tfilter(u, code)
        lm = K.tfilter(u * u, code) - uh * uh
        sh = K.tfilter(s, code)
        if model == "dwl":
            m = 2.0 * h ** (4.0 / 3.0) * (1.0 - alpha ** (4.0 / 3.0)) * sh
        else:
            if cgrad != 0.0:
                lm = lm - cgrad * h * h * (alpha * alpha * sh * sh - K.tfilter(s * s, code))
            m = 2.0 * h**2 * (K.tfilter(np.abs(s) * s, code) - alpha**2 * np.abs(sh) * sh)
        num += np.sum((lm * m)[lo:hi])
        den += np.sum((m * m)[lo:hi])
    return num / den


def _dynamic_on_profile(cs, order, kind, alpha):
    """Dynamic Smagorinsky coefficient on the Smagorinsky shock of constant ``cs``."""
    return _shock_response(lambda x: _smagorinsky_shock(x, cs), order, kind, alpha, "dsmag")


def _mixed_on_profile(c, order, kind, alpha, cgrad=1.0 / 12.0):
    """Dynamic mixed-model coefficient on its own shock (Smagorinsky shock with C + cgrad/2)."""
    cs = np.sqrt(max(c + 0.5 * cgrad, 0.0))
    return _shock_response(lambda x: _smagorinsky_shock(x, cs), order, kind, alpha, "dgrad", cgrad=cgrad)


def _wl_on_profile(theta, order, kind, alpha):
    """Dynamic Wong-Lilly eddy viscosity (in units of a h) on a viscous shock with nu = theta a h."""
    return _shock_response(lambda x: _viscous_shock(x, theta), order, kind, alpha, "dwl")


SHOCK_FILTERS = (("trapezoid", 2.0, "trap"), ("simpson", 2.0, "simp"), ("trapezoid", float(np.sqrt(6.0)), "trap6"))


def task_shock():
    """Fixed points of the dynamic coefficients on their own shock profiles."""
    from scipy.optimize import brentq

    out = {}
    cs = np.linspace(0.02, 1.0, 197)
    theta = np.linspace(0.01, 0.6, 119)
    arr = {"cs": cs, "theta": theta}
    for order in (2, 4, 6):
        for kind, alpha, lab in SHOCK_FILTERS:
            key = f"fd{order}_{lab}"
            arr[f"cs2_dyn_{key}"] = np.array([_dynamic_on_profile(c, order, kind, alpha) for c in cs])
            arr[f"theta_dyn_{key}"] = np.array([_wl_on_profile(th, order, kind, alpha) for th in theta])
            try:
                root = brentq(lambda c: _dynamic_on_profile(c, order, kind, alpha) - c * c, 0.05, 1.0)
            except ValueError:
                root = float("nan")
            try:
                cmix = brentq(lambda c: _mixed_on_profile(c, order, kind, alpha) - c, -0.03, 1.0)
            except ValueError:
                cmix = float("nan")
            try:
                th = brentq(lambda t: _wl_on_profile(t, order, kind, alpha) - t, 0.01, 2.0)
            except ValueError:
                th = float("nan")
            out[key] = {
                "cs_fixed": float(root), "cs2_fixed": float(root**2),
                "cs2_step": float(_dynamic_on_profile(1e-6, order, kind, alpha)),
                "width_cells": float(np.pi * np.sqrt(2.0) * root),
                "cmix_fixed": float(cmix), "cmix_eff": float(cmix + 1.0 / 24.0),
                "theta_fixed": float(th), "theta_step": float(_wl_on_profile(1e-4, order, kind, alpha)),
                "wl_width_cells": float(4.0 * th * 2.0 * np.arctanh(0.9)),
                # coefficient returned on the shock that the customary constant would produce
                "cs2_dyn_at_016": float(_dynamic_on_profile(0.16, order, kind, alpha)),
            }
            print(f"  fd{order} {lab}: C_s^2* = {root**2:.4f} (C_s = {root:.3f}), step {out[key]['cs2_step']:.4f}; "
                  f"mixed C* = {cmix:.4f} (C*+1/24 = {cmix + 1 / 24:.4f}); WL theta* = {th:.4f}", flush=True)
    save_npz("shock", **arr)
    save_json("shock", out)
    return out


TASKS = {
    "verification": task_verification,
    "dns": task_dns,
    "apriori": task_apriori,
    "les": task_les,
    "sync": task_sync,
    "shock": task_shock,
}


def main(argv=None):
    argv = sys.argv[1:] if argv is None else argv
    todo = argv or list(TASKS)
    for name in todo:
        if name not in TASKS:
            raise SystemExit(f"unknown task {name!r}; choose from {', '.join(TASKS)}")
    for name in todo:
        t0 = time.perf_counter()
        print(f"[{name}]", flush=True)
        TASKS[name]()
        print(f"[{name}] done in {time.perf_counter() - t0:.1f}s", flush=True)


if __name__ == "__main__":
    main()
