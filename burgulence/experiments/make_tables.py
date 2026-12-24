#!/usr/bin/env python3
"""Generate the numbers and tables of the manuscript from the processed results.

Writes ``paper/generated/numbers.tex`` (one macro per number, used in the text
as ``\\val{key}``) and ``paper/generated/table_*.tex``.  Nothing in the
manuscript is typed by hand that can be generated here.
"""

from __future__ import annotations

import math

import numpy as np
from scipy.optimize import brentq

from common import GEN, MODELS, N_LES, SEEDS, SWEEP_N, load_json, load_npz, save_json, seed_tag

NUM = {}

MODEL_NAME = {
    "none": "No closure", "smag": "Smagorinsky", "dsmag": "Dynamic Smagorinsky", "dwl": "Dynamic Wong--Lilly",
    "tke": "Deardorff", "dgrad": "Dynamic mixed", "grad": "Gradient", "weno5": "WENO5 (implicit)",
}


# ---------------------------------------------------------------------------
# formatting helpers
# ---------------------------------------------------------------------------
def put(key, value, fmt="{:.3f}"):
    if value is None:
        return
    if isinstance(value, str):
        NUM[key] = value
        return
    if not np.isfinite(value):
        return
    NUM[key] = fmt.format(value)


WORDS = ("zero", "one", "two", "three", "four", "five", "six", "seven", "eight", "nine", "ten", "eleven", "twelve")


def put_count(key, n):
    """A count, as digits under ``key`` and spelt out (up to twelve) under ``key + "word"`` for running text."""
    put(key, n, "{:d}")
    put(key + "word", WORDS[n] if 0 <= n < len(WORDS) else str(n))


def sci(x, digits=2):
    """LaTeX scientific notation (math mode not included)."""
    if x == 0 or not np.isfinite(x):
        return "0"
    e = int(math.floor(math.log10(abs(x))))
    m = x / 10**e
    if round(abs(m), digits - 1) >= 10:
        m /= 10
        e += 1
    return f"{m:.{digits - 1}f}\\times10^{{{e}}}"


def put_sci(key, value, digits=2):
    if value is None or not np.isfinite(value):
        return
    NUM[key] = sci(value, digits)


def tex(value):
    """A stored number as LaTeX: a leading hyphen becomes a minus sign in text and in math mode."""
    return r"\ensuremath{-}" + value[1:] if value.startswith("-") else value


def cell(key, default="--"):
    return tex(NUM[key]) if key in NUM else default


def write_table(name, lines):
    GEN.mkdir(parents=True, exist_ok=True)
    (GEN / f"{name}.tex").write_text("\n".join(lines) + "\n")


# ---------------------------------------------------------------------------
# numbers
# ---------------------------------------------------------------------------
def numbers_verification():
    v = load_json("verification")
    if not v:
        return
    for tag, val in v["moin_err_max"].items():
        put(f"ver.moin.{tag}", val, "{:.3f}")
    for tag, val in v["space_rate"].items():
        put(f"ver.space.{tag}", val, "{:.2f}")
    for tag, val in v["time_rate"].items():
        put(f"ver.time.{tag}", val, "{:.2f}")
    for dt, val in v["cons_drift"].items():
        put_sci(f"ver.drift.{dt}", val)
    put("ver.drift.rate", v["cons_drift_rate"], "{:.1f}")
    put("ver.drift.ratelast", v.get("cons_drift_rate_last"), "{:.1f}")
    for tag, val in v["cons_tfinal"].items():
        put(f"ver.blowup.{tag}", val, "{:.1f}")
    put(f"ver.weno.energy", v["cons_final"]["weno5"], "{:.3f}")
    # energy of the exact entropy solution for u0 = sin x at t = 10, in units of the initial energy 1/4:
    # the shock stands at x = pi and has absorbed the characteristics that start beyond x0, x0 + t sin x0 = pi
    t_end = 10.0
    x0 = brentq(lambda x: x + t_end * math.sin(x) - math.pi, 1e-12, math.pi - 1e-12)
    exact = ((x0 / 2 - math.sin(2 * x0) / 4) + t_end * math.sin(x0) ** 3 / 3) / (2 * math.pi) / 0.25
    put("ver.weno.deficit", 100 * (1 - v["cons_final"]["weno5"] / exact), "{:.0f}")
    put(f"ver.forcing.mean", v["forcing_ratio_mean"], "{:.4f}")
    put(f"ver.forcing.std", v["forcing_ratio_std"], "{:.4f}")
    put_sci(f"ver.forcing.trunc", v["forcing_truncation_error"])
    put_sci("ver.cons.skew2", abs(v["cons_final"]["skew2"] - 1.0))
    put_sci("ver.cons.skew4", abs(v["cons_final"]["skew4"] - 1.0))
    put_sci("ver.cons.skew6", abs(v["cons_final"]["skew6"] - 1.0))


def numbers_dns():
    d = load_json("dns")
    if not d:
        return
    ens = d.get("ensemble")
    if ens:
        put("dnsens.n", ens["members"], "{:d}")
        for key, tag, fmt in (("zeta3_signed", "zeta3", "{:.2f}"), ("zeta3_exact", "zeta3exact", "{:.2f}"),
                              ("zeta3_signed_std", "zeta3std", "{:.2f}"), ("flux_constant", "fluxconst", "{:.2f}"),
                              ("flux_constant_std", "fluxconststd", "{:.2f}"), ("slope_8_128", "slope8_128", "{:.2f}"),
                              ("slope_4_64", "slope4_64", "{:.2f}"), ("slope_16_256", "slope16_256", "{:.2f}"),
                              ("slope_err_8_128", "slopeerr8_128", "{:.2f}"), ("flux_max_k", "fluxmaxk", "{:.0f}")):
            put(f"dnsens.{tag}", ens[key], fmt)
        put("dnsens.tailexp", -ens["tail_exponent"], "{:.1f}")
        put("dnsens.fluxmax", 100 * ens["flux_max_fraction"], "{:.0f}")
        put("dnsens.budgetres", 100 * ens["budget_residual_max"], "{:.1f}")
        for rmax in ("0.1", "0.3", "1"):
            put(f"dnsens.khmerr{rmax.replace('.', '')}", 100 * ens[f"khm_err_{rmax}"], "{:.0f}")
        ea = load_npz("dns_ensemble")
        if ea is not None:
            for i, pp in enumerate(ea["sf_orders"]):
                put(f"dnsens.zeta.{int(pp)}", float(ea["zeta"][i]), "{:.2f}")
                put(f"dnsens.zetastd.{int(pp)}", float(ea["zeta_std"][i]), "{:.2f}")
                put(f"dnsens.zetalo.{int(pp)}", float(ea["zeta_lo"][i]), "{:.2f}")
                put(f"dnsens.zetahi.{int(pp)}", float(ea["zeta_hi"][i]), "{:.2f}")
            put("dnsens.zetarlo", float(ea["zeta_range"][0]), "{:.3f}")
            put("dnsens.zetarhi", float(ea["zeta_range"][1]), "{:.1f}")
    for name, s in d.items():
        if name in ("convergence", "ensemble"):
            continue
        p = name
        put(f"{p}.ke4", 1e4 * s["ke_mean"], "{:.2f}")
        put(f"{p}.kestd4", 1e4 * s["ke_std"], "{:.2f}")
        put(f"{p}.eps5", 1e5 * s["eps_visc_mean"], "{:.2f}")
        put(f"{p}.epsin5", 1e5 * s["eps_in"], "{:.2f}")
        put(f"{p}.epsspec5", 1e5 * s.get("eps_spectral", np.nan), "{:.2f}")
        put(f"{p}.budget", s["budget_ratio"], "{:.3f}")
        put(f"{p}.budgetpct", 100 * (1 - s["budget_ratio"]), "{:.1f}")
        put(f"{p}.urms", s["urms"], "{:.4f}")
        put(f"{p}.umax", s["umax"], "{:.3f}")
        put(f"{p}.taylor", s["taylor_scale"], "{:.4f}")
        put(f"{p}.retaylor", s["re_taylor"], "{:.0f}")
        # dissipation scale from the tabulated dissipation rate (that of the discrete system)
        eta = (s["nu"] ** 3 / s["eps_visc_mean"]) ** 0.25
        put(f"{p}.eta3", 1e3 * eta, "{:.2f}")
        put(f"{p}.kmaxeta", (s["n"] // 2) * eta, "{:.1f}")
        put(f"{p}.hovereta", s["h"] / eta, "{:.2f}")
        put(f"{p}.lint", s["integral_scale"], "{:.2f}")
        put(f"{p}.relint", s["re_integral"], "{:.0f}")
        put(f"{p}.tturn", s["turnover_time"], "{:.0f}")
        put(f"{p}.skew", s["grad_skewness"], "{:.1f}")
        put(f"{p}.flat", s["grad_flatness"], "{:.0f}")
        put(f"{p}.jump", s["shock_jump_max"], "{:.3f}")
        put(f"{p}.thick4", 1e4 * s["shock_thickness_min"], "{:.1f}")
        put(f"{p}.hoverthick", s["h_over_shock_thickness"], "{:.1f}")
        for rng in ("4_64", "8_128", "16_256"):
            if f"slope_{rng}" in s:
                put(f"{p}.slope{rng}", s[f"slope_{rng}"], "{:.2f}")
                put(f"{p}.slopeerr{rng}", s[f"slope_err_{rng}"], "{:.2f}")
        if "zeta3_signed" in s:
            put(f"{p}.zeta3", s["zeta3_signed"], "{:.2f}")
            put(f"{p}.khmerr", 100 * s["khm_max_rel_error"], "{:.0f}")
            put(f"{p}.tailexp", -s["grad_pdf_tail_exponent"], "{:.1f}")
        put(f"{p}.wallmin", s["walltime"] / 60.0, "{:.0f}")
        put(f"{p}.kecv", 100 * s["ke_std"] / s["ke_mean"], "{:.0f}")
        put(f"{p}.jumprel", s["shock_jump_max"] / s["urms"], "{:.1f}")
        put(f"{p}.thickh", 1.0 / s["h_over_shock_thickness"], "{:.2f}")
        put(f"{p}.h4", 1e4 * s["h"], "{:.2f}")
        if "flux_constant" in s:
            put(f"{p}.fluxconst", s["flux_constant"], "{:.2f}")
            put(f"{p}.fluxconststd", s["flux_constant_std"], "{:.2f}")
            put(f"{p}.fluxmax", 100 * s["flux_max_fraction"], "{:.0f}")
            put(f"{p}.fluxmaxk", s["flux_max_k"], "{:.0f}")
            put(f"{p}.budgetres", 100 * s["budget_residual_max"], "{:.1f}")
        if "zeta3_exact" in s:
            put(f"{p}.zeta3exact", s["zeta3_exact"], "{:.2f}")
            put(f"{p}.khmerr01", 100 * s["khm_err_0.1"], "{:.0f}")
            put(f"{p}.khmerr03", 100 * s["khm_err_0.3"], "{:.0f}")
    for other, c in d.get("convergence", {}).items():
        for key in ("err_512", "err_2048", "err_8192"):
            put_sci(f"conv.{other}.{key.replace('_', '')}", c[key])
        put_sci(f"conv.{other}.ke", abs(c["ke_ratio"] - 1.0))
        put_sci(f"conv.{other}.eps", abs(c["eps_ratio"] - 1.0))
        put_sci(f"conv.{other}.spec256", c["spec_err_256"])
        put_sci(f"conv.{other}.spec2048", c["spec_err_2048"])
        if "grad_skewness" in c:
            put(f"conv.{other}.skew", c["grad_skewness"], "{:.1f}")
            put(f"conv.{other}.flat", c["grad_flatness"], "{:.0f}")
            put(f"conv.{other}.skewref", c["grad_skewness_ref"], "{:.1f}")
            put(f"conv.{other}.flatref", c["grad_flatness_ref"], "{:.0f}")
            put(f"conv.{other}.nfields", c["nfields"], "{:d}")
    # seed-to-seed statistics of the DNS
    seeds = [d[f"dns_fd4{seed_tag(s)}"] for s in SEEDS if f"dns_fd4{seed_tag(s)}" in d]
    if len(seeds) >= 2:
        ke = np.array([s["ke_mean"] for s in seeds])
        sl = np.array([s["slope_8_128"] for s in seeds])
        ep = np.array([s["eps_visc_mean"] / s["eps_in"] for s in seeds])
        put_count("dnsseeds.n", len(seeds))
        put("dnsseeds.ke4", 1e4 * ke.mean(), "{:.2f}")
        put("dnsseeds.kestd4", 1e4 * ke.std(ddof=1), "{:.2f}")
        put("dnsseeds.kecv", 100 * ke.std(ddof=1) / ke.mean(), "{:.0f}")
        put("dnsseeds.slope", sl.mean(), "{:.2f}")
        put("dnsseeds.slopestd", sl.std(ddof=1), "{:.2f}")
        put("dnsseeds.budget", ep.mean(), "{:.3f}")
        put("dnsseeds.budgetstd", ep.std(ddof=1), "{:.3f}")
        sk = np.array([s["grad_skewness"] for s in seeds])
        fl = np.array([s["grad_flatness"] for s in seeds])
        put("dnsseeds.skew", sk.mean(), "{:.1f}")
        put("dnsseeds.flat", fl.mean(), "{:.0f}")
    # spectral budget of the reference run at the LES cut-offs
    a = load_npz("dns_fd4")
    if a is not None:
        eps_in = d["dns_fd4"]["eps_in"]
        for n in SWEEP_N:
            kc = n // 2 - 1
            put(f"dnsflux.{n}.flux", 100 * a["flux"][kc] / eps_in, "{:.0f}")
            put(f"dnsflux.{n}.cumin", 100 * a["cum_in"][kc] / eps_in, "{:.0f}")
            put(f"dnsflux.{n}.cumdiss", 100 * a["cum_diss"][kc] / eps_in, "{:.0f}")
            put(f"dnsflux.{n}.fluxfrac", 100 * a["flux"][kc] / a["cum_in"][kc], "{:.0f}")
            put(f"dnsflux.{n}.epsin5", 1e5 * a["cum_in"][kc], "{:.2f}")
        k, e = a["k"], a["E"]
        # balance between forcing and dissipation at the highest wavenumbers, E -> D k^beta / (2 nu ktilde^2),
        # where ktilde^2 is the symbol of the fourth-order viscous operator of the reference DNS
        hd = 2.0 * np.pi / d["dns_fd4"]["n"]
        sym = (30.0 - 32.0 * np.cos(k * hd) + 2.0 * np.cos(2.0 * k * hd)) / (12.0 * hd**2)
        lin = 1e-6 * k[1:] ** (-0.75) / (2 * 1e-5 * sym[1:])
        for kk in (1024, 2048, 3072, 4000):
            put(f"dnshighk.{kk}", e[kk] / lin[kk - 1], "{:.1f}")
        put("dns.zeta2", float(a["zeta"][1]), "{:.2f}")
        for i, (p, z) in enumerate(zip(a["sf_orders"], a["zeta"])):
            put(f"dns.zeta.{int(p)}", float(z), "{:.2f}")
            if "zeta_lo" in a:
                put(f"dns.zetalo.{int(p)}", float(a["zeta_lo"][i]), "{:.2f}")
                put(f"dns.zetahi.{int(p)}", float(a["zeta_hi"][i]), "{:.2f}")
        put("dns.zetarlo", float(a["zeta_range"][0]), "{:.3f}")
        put("dns.zetarhi", float(a["zeta_range"][1]), "{:.1f}")
        # residual unsteadiness of the kinetic energy over the statistics window
        t, ke = a["t"], a["ke"]
        i0, i1 = int(np.argmin(np.abs(t - 100.0))), int(np.argmin(np.abs(t - 200.0)))
        put("dns_fd4.dkdt", 100 * (ke[i1] - ke[i0]) / (t[i1] - t[i0]) / eps_in, "{:.1f}")
        eps = a["eps_visc"]
        put("dns_fd4.epsearly", 100 * float(np.mean(eps[(t > 10) & (t <= 20)]) / eps_in), "{:.0f}")
        put("dns_fd4.kemax4", 1e4 * float(ke.max()), "{:.1f}")
        put("dns_fd4.kemaxt", float(t[np.argmax(ke)]), "{:.0f}")
        sel = t >= 100.0 - 1e-9
        put("dns_fd4.kemin4", 1e4 * float(ke[sel].min()), "{:.1f}")
        put("dns_fd4.kewmax4", 1e4 * float(ke[sel].max()), "{:.1f}")
        # the work done by the white-noise force on the mode pair +-k over a time T has mean 2 D k^beta T and
        # variance 8 D k^beta E(k) T: expected scatter of the realised injection over the window
        s0 = d["dns_fd4"]
        D, beta, T = 1e-6, -0.75, 100.0
        kk = k[1:-1]
        var = 8.0 * D * np.sum(kk**beta * e[1:-1]) / T
        put("dns_fd4.injstd", 100 * np.sqrt(var) / eps_in, "{:.0f}")
        put("dns_fd4.inj1std", 100 * np.sqrt(8.0 * D * e[1] / T) / (2.0 * D), "{:.0f}")
        put("dns_fd4.e1frac", 100 * 2 * e[1] / (2 * e[1:-1].sum() + e[-1]), "{:.0f}")
        put("dns_fd4.e3frac", 100 * 2 * e[1:4].sum() / (2 * e[1:-1].sum() + e[-1]), "{:.0f}")
        put("dns_fd4.t1", e[1] / D, "{:.0f}")
        put("dns_fd4.epsspecpct", 100 * (s0["eps_spectral"] / s0["eps_visc_mean"] - 1.0), "{:.1f}")
        put("dns_fd4.typthick", 4.0 * 1e-5 / (2.0 * s0["urms"]) / s0["h"], "{:.1f}")
        put("dns_fd4.typwidth", 2.0 * np.arctanh(0.8) * 4.0 * 1e-5 / (2.0 * s0["urms"]) / s0["h"], "{:.1f}")
        put("dns_fd4.maxwidth", 2.0 * np.arctanh(0.8) / s0["h_over_shock_thickness"], "{:.1f}")
        put("dns_fd4.cellre", s0["shock_jump_max"] * s0["h"] / 1e-5, "{:.1f}")
        put("dns_fd4.gradmin", -s0["grad_min"], "{:.0f}")
        # the same in units of the standard deviation of the gradient, (eps/nu)^(1/2)
        put("dns_fd4.gradminsig", -s0["grad_min"] / np.sqrt(s0["eps_visc_mean"] / s0["nu"]), "{:.0f}")
        put("dns_fd4.nsnap", s0["nsnap"], "{:d}")
        put("les.hratio", s0["n"] / N_LES, "{:.0f}")
        put("les.hthick", s0["n"] / N_LES * s0["h_over_shock_thickness"], "{:.0f}")
        for n in SWEEP_N:
            ratio = s0["n"] / n * s0["h_over_shock_thickness"]
            put(f"les.hthick{n}", ratio, "{:.0f}" if ratio >= 10 else "{:.1f}")


def numbers_apriori():
    a = load_json("apriori")
    if not a:
        return
    put("ap.nsnap", a["nsnap"], "{:d}")
    for tag in ("box", "cut"):
        put(f"ap.{tag}.diss1", 100 * a[f"{tag}_dissipation_from_1pct"], "{:.0f}")
        put(f"ap.{tag}.diss5", 100 * a[f"{tag}_dissipation_from_5pct"], "{:.0f}")
    for case, byn in a["cases"].items():
        for n, s in byn.items():
            p = f"ap.{case}.{n}"
            put(f"{p}.cs2diss", s["cs2_diss"], "{:.3f}")
            put(f"{p}.cs2dyn", s["cs2_dyn"], "{:.3f}")
            put(f"{p}.cs2dynstd", s["cs2_dyn_std"], "{:.3f}")
            put(f"{p}.cs2ls", s["cs2_ls"], "{:.3f}")
            put(f"{p}.cs2dynsimp", s["cs2_dyn_simp"], "{:.3f}")
            put(f"{p}.cs2dyntrap6", s["cs2_dyn_trap6"], "{:.3f}")
            put(f"{p}.cs2dyncut", s["cs2_dyn_cutoff"], "{:.3f}")
            put(f"{p}.cmixdyn", s["cs2_dyn_mixed"], "{:.3f}")
            put(f"{p}.cwldiss", 100 * s["cwl_diss"], "{:.2f}")
            put(f"{p}.cwldyn", 100 * s["cwl_dyn"], "{:.2f}")
            put(f"{p}.backfrac", 100 * s["backscatter_fraction"], "{:.0f}")
            put(f"{p}.backratio", 100 * s["backscatter_ratio"], "{:.0f}")
            put(f"{p}.graddiss", 100 * s["grad_diss_ratio"], "{:.0f}")
            put(f"{p}.sskew", s["s_skewness"], "{:.1f}")
            for level in ("stress", "force", "transfer"):
                for model in ("smag", "wl", "grad", "mixed"):
                    put(f"{p}.corr.{level}.{model}", s[f"corr_{level}_{model}"], "{:.2f}")
            put(f"{p}.csdiss", np.sqrt(s["cs2_diss"]), "{:.2f}")
            put(f"{p}.csdyn", np.sqrt(s["cs2_dyn"]), "{:.2f}")
            put(f"{p}.classic", 100 * 0.16**2 / s["cs2_diss"], "{:.0f}")
            put(f"{p}.cs2dyncv", 100 * s["cs2_dyn_std"] / s["cs2_dyn"], "{:.0f}")
            put(f"{p}.cwldyncv", 100 * s["cwl_dyn_std"] / s["cwl_dyn"], "{:.0f}")
            put(f"{p}.cwldynstd", 100 * s["cwl_dyn_std"], "{:.2f}")
            put(f"{p}.dynoverdiss", s["cs2_dyn"] / s["cs2_diss"], "{:.2f}")
            put(f"{p}.simpratio", s["cs2_dyn_simp"] / s["cs2_dyn"], "{:.2f}")
            cont = a.get("continuum", {}).get(n)
            if case.startswith("box") and cont and "eps_sgs" in cont and "eps_sgs" in s:
                # the nodal product -tau S/2 holds only part of the exact transfer; the coefficient for which
                # the model removes ALL of it from the sampled field is larger by the inverse of that part
                frac = s["eps_sgs"] / cont["eps_sgs"]
                flux = s["cs2_diss"] / frac
                put(f"{p}.nodalfrac", 100 * frac, "{:.0f}")
                put(f"{p}.cs2flux", flux, "{:.3f}")
                put(f"{p}.csflux", np.sqrt(flux), "{:.2f}")
                put(f"{p}.classicflux", 100 * 0.16**2 / flux, "{:.0f}")
                put(f"{p}.dynoverflux", s["cs2_dyn"] / flux, "{:.2f}")
                put(f"{p}.cwlflux", 100 * s["cwl_diss"] / frac, "{:.2f}")
    byn = a["cases"].get("box_fd4", {})
    if byn:
        vals = [byn[str(n)]["cs2_dyn"] for n in SWEEP_N if n >= 128]
        put("ap.box_fd4.cs2dynmin", min(vals), "{:.3f}")
        put("ap.box_fd4.cs2dynmax", max(vals), "{:.3f}")
    n0 = str(N_LES)
    b4 = a["cases"].get("box_fd4", {})
    if b4:
        xs = np.log([float(n) for n in SWEEP_N])
        put("ap.box_fd4.cwlslope", np.polyfit(xs, np.log([b4[str(n)]["cwl_dyn"] for n in SWEEP_N]), 1)[0], "{:.2f}")
        put("ap.box_fd4.cwlgrowth", b4[str(SWEEP_N[-1])]["cwl_dyn"] / b4[str(SWEEP_N[0])]["cwl_dyn"], "{:.1f}")
        st = b4[n0]
        put("ap.taunorm", st["tau_mean"] / (st["delta"] ** 2 * st["s_rms"] ** 2), "{:.2f}")
        put("ap.taucv", st["tau_rms"] / st["tau_mean"], "{:.1f}")
        put("ap.mixdiff", st["cs2_dyn"] - st["cs2_dyn_mixed"], "{:.3f}")
    d = load_npz("apriori")
    if d is not None and b4:
        sig, delta = float(d["box_s_std"]), float(d["box_delta"])
        sc, neg, pos = d["box_cond_s"], d["box_cond_tau_neg"], d["box_cond_tau_pos"]
        norm = delta**2 * sig**2
        low = sc < 0.3
        put("ap.cond.plateauneg", np.nanmean(neg[low]) / norm, "{:.2f}")
        put("ap.cond.plateaupos", np.nanmean(pos[low]) / norm, "{:.2f}")
        put("ap.cond.plateaufrac", 100 * np.nanmean(pos[low]) / b4[n0]["tau_mean"], "{:.0f}")
        put("ap.cond.plateaufracneg", 100 * np.nanmean(neg[low]) / b4[n0]["tau_mean"], "{:.0f}")
        mid = (sc >= 2.0) & (sc <= 4.5) & np.isfinite(neg)
        put("ap.cond.cs2mid", np.mean(neg[mid] / (2.0 * delta**2 * (sc[mid] * sig) ** 2)), "{:.2f}")
        last = np.flatnonzero(np.isfinite(neg))[-1]
        put("ap.cond.cs2max", neg[last] / (2.0 * delta**2 * (sc[last] * sig) ** 2), "{:.2f}")
        put("ap.cond.smax", sc[last], "{:.0f}")
        put("ap.cond.sposmax", sc[np.flatnonzero(np.isfinite(pos))[-1]], "{:.1f}")
        x = d["box_x"]
        win = (x > 4.57) & (x < 5.27)
        peak = d["box_tau"][win].max()
        put("ap.sample.taumax4", 1e4 * peak, "{:.1f}")
        for key, lab in (("box_tau_smag", "smag"), ("box_tau_wl", "wl"), ("box_tau_grad", "grad")):
            put(f"ap.sample.{lab}ratio", peak / d[key][win].max(), "{:.1f}")
    for key, st in a.get("step", {}).items():
        order, filt = key.split("_")
        q = f"apstep.{key}"
        put(f"{q}.cs2dyn", st["cs2_dyn"], "{:.3f}")
        put(f"{q}.cs2diss", st["cs2_diss"], "{:.3f}")
        put(f"{q}.frac", 100 * st["transfer_fraction"], "{:.0f}")
        put(f"{q}.grad", 100 * st["grad_share"], "{:.0f}")
        put(f"{q}.theta", st["theta_diss"], "{:.3f}")
        put(f"{q}.cs2flux", st["cs2_diss"] / st["transfer_fraction"], "{:.3f}")
        put(f"{q}.csflux", np.sqrt(st["cs2_diss"] / st["transfer_fraction"]), "{:.2f}")
        put(f"{q}.thetaflux", st["theta_diss"] / st["transfer_fraction"], "{:.3f}")
        dns = a["cases"].get(f"box_{order}", {}).get(n0)
        if dns:
            cont0 = a.get("continuum", {}).get(n0)
            if cont0 and "eps_sgs" in cont0:
                flux = dns["cs2_diss"] * cont0["eps_sgs"] / dns["eps_sgs"]
                put(f"{q}.dns.cs2flux", flux, "{:.3f}")
                put(f"{q}.dns.csflux", np.sqrt(flux), "{:.2f}")
                put(f"{q}.fluxratio", flux * st["transfer_fraction"] / st["cs2_diss"], "{:.2f}")
            dyn = dns[{"trap": "cs2_dyn", "simp": "cs2_dyn_simp", "trap6": "cs2_dyn_trap6"}[filt]]
            put(f"{q}.dns.cs2dyn", dyn, "{:.3f}")
            put(f"{q}.dynratio", dyn / st["cs2_dyn"], "{:.2f}")
            put(f"{q}.dns.cs2diss", dns["cs2_diss"], "{:.3f}")
            put(f"{q}.dissratio", dns["cs2_diss"] / st["cs2_diss"], "{:.2f}")
            cont = a.get("continuum", {}).get(n0)
            if cont and "eps_sgs" in cont:
                put(f"{q}.dns.frac", 100 * dns["eps_sgs"] / cont["eps_sgs"], "{:.0f}")
            put(f"{q}.dns.grad", 100 * dns["grad_diss_ratio"], "{:.0f}")
    cont = a.get("continuum", {}).get(n0)
    if cont:
        put("apc.dissratio", cont["cs2_diss"] * 12.0, "{:.2f}")
        put("apc.thetaratio", cont["theta_wl"] * 12.0, "{:.2f}")
        if "eps_sgs" in cont:
            put_sci("apc.epssgs", cont["eps_sgs"])
            cut = a["cases"]["cut_spec"][n0]
            put_sci("ap.cut_spec.epssgs", cut["eps_sgs"])
            put("apc.boxovercut", cont["eps_sgs"] / cut["eps_sgs"], "{:.2f}")
            put("apc.taunorm", cont["tau_mean"] / (cont["delta"] ** 2 * cont["s_rms"] ** 2), "{:.2f}")
    for n, s in a.get("continuum", {}).items():
        p = f"apc.{n}"
        put(f"{p}.cs2", s["cs2_diss"], "{:.3f}")
        put(f"{p}.cs", np.sqrt(s["cs2_diss"]), "{:.2f}")
        put(f"{p}.cs2comp", s["cs2_diss_compression"], "{:.3f}")
        put(f"{p}.grad", 100 * s["grad_share"], "{:.0f}")
        put(f"{p}.theta", s["theta_wl"], "{:.3f}")
        put(f"{p}.expfrac", 100 * s["expansion_fraction"], "{:.0f}")
        put(f"{p}.backratio", 100 * s["backscatter_ratio"], "{:.0f}")
        put(f"{p}.smagexp", 100 * s["smag_expansion_share"], "{:.1f}")


def les_numbers(name, s):
    p = name
    put(f"{p}.diverged", "yes" if s.get("diverged") else "no")
    if s.get("diverged"):
        put(f"{p}.tdiv", s["t_final"], "{:.1f}")
        return
    if "ke_mean" not in s:
        return
    eps_in = s["eps_in"]
    put(f"{p}.ke4", 1e4 * s["ke_mean"], "{:.3f}")
    put(f"{p}.sgsfrac", 100 * s["eps_sgs"] / eps_in, "{:.0f}")
    put(f"{p}.viscfrac", 100 * s["eps_visc"] / eps_in, "{:.0f}")
    put(f"{p}.convfrac", 100 * s["eps_conv"] / eps_in, "{:.0f}")
    put(f"{p}.budget", s["budget_ratio"], "{:.3f}")
    put(f"{p}.coef", s["coef_mean"], "{:.3f}")
    put(f"{p}.coefstd", s["coef_std"], "{:.3f}")
    put(f"{p}.coefcv", 100 * s["coef_std"] / s["coef_mean"] if s["coef_mean"] > 0 else np.nan, "{:.0f}")
    put(f"{p}.cs", math.sqrt(max(s["coef_mean"], 0.0)), "{:.2f}")
    put(f"{p}.coefp", 100 * s["coef_mean"], "{:.2f}")
    put(f"{p}.coefpstd", 100 * s["coef_std"], "{:.2f}")
    put(f"{p}.clip", 100 * s["clip_frac"], "{:.1f}")
    put(f"{p}.coefmin", s["coef_min"], "{:.3f}")
    put(f"{p}.coefmax", s["coef_max"], "{:.3f}")
    put(f"{p}.coefpmin", 100 * s["coef_min"], "{:.2f}")
    put(f"{p}.coefpmax", 100 * s["coef_max"], "{:.2f}")
    if s.get("model") in ("dsmag", "dgrad") and s["coef_mean"] > 0:
        extra = 1.0 / 24.0 if s["model"] == "dgrad" else 0.0
        put(f"{p}.nutfac", (s["coef_mean"] + extra) / 0.16**2, "{:.1f}")
        put(f"{p}.csfac", math.sqrt(s["coef_mean"] + extra) / 0.16, "{:.1f}")
        put(f"{p}.coefeff", s["coef_mean"] + extra, "{:.3f}")
    put(f"{p}.umax", s.get("umax"), "{:.3f}")
    put(f"{p}.errstd", s.get("err_l2_std"), "{:.3f}")
    put(f"{p}.errfinal", s.get("err_final"), "{:.3f}")
    put(f"{p}.corrfinal", s.get("corr_final"), "{:.3f}")
    put(f"{p}.skew", s["grad_skewness"], "{:.2f}")
    put(f"{p}.flat", s["grad_flatness"], "{:.1f}")
    put(f"{p}.wall", s["walltime"], "{:.0f}")
    put(f"{p}.amp", s.get("shock_amp"), "{:.4f}")
    put(f"{p}.amp2", 100 * s["shock_amp"] if "shock_amp" in s else None, "{:.2f}")
    put(f"{p}.corramp", s.get("corr_coef_amp"), "{:.2f}")
    put(f"{p}.lmneg", 100 * s["lm_neg_ratio"] if "lm_neg_ratio" in s else None, "{:.0f}")
    put(f"{p}.lmnegf", s.get("lm_neg_ratio"), "{:.2f}")
    put(f"{p}.theta", s.get("theta_ratio"), "{:.3f}")
    put(f"{p}.thetaeff", s.get("theta_eff"), "{:.3f}")
    put(f"{p}.thetaeffstd", s.get("theta_eff_std"), "{:.3f}")
    if "ksgs_limiter" in s:
        # budget of the SGS energy of the Deardorff model: dissipation and the source due to the lower limit
        put(f"{p}.ksdiss", s["ksgs_diss"] / eps_in, "{:.2f}")
        put(f"{p}.ksprod", s["eps_sgs"] / eps_in, "{:.2f}")
        put(f"{p}.kslim", s["ksgs_limiter"] / eps_in, "{:.2f}")
        put(f"{p}.kslimprod", s["ksgs_limiter"] / s["eps_sgs"], "{:.1f}")
        put(f"{p}.ksfloor", 100 * s["ksgs_floor_frac"], "{:.0f}")
    if "speed_ratio_median" in s:
        put(f"{p}.speedmed", s["speed_ratio_median"], "{:.2f}")
        put(f"{p}.speedq1", s["speed_ratio_q1"], "{:.2f}")
        put(f"{p}.speedq3", s["speed_ratio_q3"], "{:.2f}")
        put(f"{p}.speedbelow", 100 * s["speed_ratio_below_half"], "{:.0f}")
    if "err_l2" not in s:
        return
    put(f"{p}.err", s["err_l2"], "{:.3f}")
    put(f"{p}.errpct", 100 * s["err_l2"], "{:.0f}")
    put(f"{p}.errbox", s.get("err_l2_box"), "{:.3f}")
    put(f"{p}.corr", s["corr"], "{:.3f}")
    put(f"{p}.spec", s["spec_err"], "{:.3f}")
    put(f"{p}.speclow", s["spec_err_low"], "{:.3f}")
    put(f"{p}.spechigh", s["spec_err_high"], "{:.3f}")
    put(f"{p}.keratio", s["ke_ratio"], "{:.3f}")
    put(f"{p}.kepct", 100 * (s["ke_ratio"] - 1.0), "{:+.1f}")
    put(f"{p}.kedef", 100 * (1.0 - s["ke_ratio"]), "{:.1f}")
    put(f"{p}.keblock", 100 * s["ke_block_err"], "{:.1f}")
    put(f"{p}.gradvar", s["grad_variance_ratio"], "{:.2f}")
    put(f"{p}.tv", s["total_variation_ratio"], "{:.2f}")
    put(f"{p}.skewref", s["grad_skewness_ref"], "{:.2f}")
    put(f"{p}.flatref", s["grad_flatness_ref"], "{:.1f}")


def spectrum_numbers(name, arr):
    """Where and by how much the LES spectrum departs from that of the filtered DNS."""
    e, ref, k = arr.get(f"{name}/E"), arr.get(f"{name}/E_ref"), arr.get(f"{name}/k")
    if e is None or ref is None:
        return
    m = min(e.size, ref.size)
    sel = np.arange(1, m - 1) if e.size % 2 == 0 or True else np.arange(1, m)
    kk, ratio = k[sel], e[sel] / ref[sel]
    put(f"{name}.spec.rkc", ratio[-1], "{:.1f}")
    put(f"{name}.spec.kc", kk[-1], "{:.0f}")
    hi = kk >= 20
    j = np.argmin(ratio[hi])
    put(f"{name}.spec.rmin", ratio[hi][j], "{:.2f}")
    put(f"{name}.spec.kmin", kk[hi][j], "{:.0f}")
    bad = np.flatnonzero((ratio > 1.25) | (ratio < 0.8))
    put(f"{name}.spec.k25", kk[bad[0]] if bad.size else kk[-1], "{:.0f}")
    bad = np.flatnonzero((ratio[hi] > 1.25) | (ratio[hi] < 0.8))
    put(f"{name}.spec.k25hi", kk[hi][bad[0]] if bad.size else kk[-1], "{:.0f}")
    put(f"{name}.spec.rlowmin", ratio[kk < 20].min(), "{:.2f}")
    # excess of energy in the largest scales (k <= 7), in per cent of the energy of the reference
    low = kk <= 7
    put(f"{name}.spec.xlow", 100 * (e[sel][low].sum() - ref[sel][low].sum()) / ref[sel].sum(), "{:.1f}")
    put(f"{name}.spec.xlowabs", 100 * abs(e[sel][low].sum() - ref[sel][low].sum()) / ref[sel].sum(), "{:.1f}")
    half = kk >= kk[-1] / 2
    rhalf = ratio[np.flatnonzero(half)[0]]
    put(f"{name}.spec.rhalf", rhalf, "{:.1f}" if rhalf >= 2.0 else "{:.2f}")


def numbers_les():
    les = load_json("les")
    if not les:
        return {}
    arr = load_npz("les") or {}
    for name, s in les.items():
        les_numbers(name, s)
        spectrum_numbers(name, arr)
    # Wong-Lilly model: correlation between the deviation of the resolved energy from the reference and
    # the coefficient, both averaged over unit intervals (t > 5)
    for tag in ("fd2ab2", "fd4rk4"):
        name = f"les{N_LES}_{tag}_dwl"
        tb, kb, kr = (arr.get(f"{name}/{q}") for q in ("t_block", "ke_block", "ke_block_ref"))
        t, c = arr.get(f"{name}/t"), arr.get(f"{name}/coef")
        if tb is not None and kr is not None and c is not None:
            m = min(kb.size, kr.size)
            cb = np.array([c[(t > x - 1.0 + 1e-9) & (t <= x + 1e-9)].mean() for x in tb[:m]])
            w = tb[:m] > 5.0
            put(f"{name}.corrke", np.corrcoef(kb[:m][w] / kr[:m][w] - 1.0, cb[w])[0, 1], "{:.2f}")
    ds2, ds4 = les.get(f"les{N_LES}_fd2ab2_dsmag"), les.get(f"les{N_LES}_fd4rk4_dsmag")
    if ds2 and ds4 and "coef_mean" in ds2 and "coef_mean" in ds4:
        put("les.dsmag.orderratio", ds2["coef_mean"] / ds4["coef_mean"], "{:.2f}")
    for key, tag in (("fd2", "fd2ab2"), ("fd4", "fd4rk4")):
        a, b = les.get(f"les{N_LES}_{tag}_dsmag"), les.get(f"les{N_LES}_{tag}_dgrad")
        if a and b and "coef_mean" in a and "coef_mean" in b:
            put(f"les.mixdiff.{key}", a["coef_mean"] - b["coef_mean"], "{:.3f}")
            put(f"les.mixexp.{key}", b["coef_mean"] - 1.0 / 24.0, "{:.3f}")
    diffs = []
    for tag in ("fd2rk4", "fd4rk4", "fd6rk4"):
        for suffix in ("", "_stag"):
            a, b = les.get(f"les{N_LES}_{tag}_dsmag{suffix}"), les.get(f"les{N_LES}_{tag}_dgrad{suffix}")
            if a and b and "coef_mean" in a and "coef_mean" in b:
                diffs.append(a["coef_mean"] - b["coef_mean"])
    if diffs:
        put("les.mixdiff.min", min(diffs), "{:.3f}")
        put("les.mixdiff.max", max(diffs), "{:.3f}")
        put("les.mixdiff.n", len(diffs), "{:d}")
    base = les.get(f"les{N_LES}_fd4rk4_dsmag")
    if base and "grad_skewness_ref" in base:
        put("les.ref.skew", base["grad_skewness_ref"], "{:.2f}")
        put("les.ref.flat", base["grad_flatness_ref"], "{:.1f}")
        put("les.ref.ke4", 1e4 * base["ke_ref"], "{:.3f}")
        put_sci("les.epsin", base["eps_in"])
    # statistics over the forcing realisations
    for n in (128, N_LES):
        for model in MODELS:
            runs = [les.get(f"les{n}_fd4rk4_{model}{seed_tag(s)}", {}) for s in SEEDS]
            runs = [r for r in runs if "err_l2" in r]
            if len(runs) < 2:
                continue
            p = f"seeds.{n}.{model}"
            put(f"{p}.n", len(runs), "{:d}")
            for key, short, fmt in (("err_l2", "err", "{:.3f}"), ("spec_err", "spec", "{:.3f}"), ("ke_ratio", "keratio", "{:.3f}"),
                                    ("coef_mean", "coef", "{:.3f}")):
                v = np.array([r[key] for r in runs])
                put(f"{p}.{short}", v.mean(), fmt)
                put(f"{p}.{short}std", v.std(ddof=1), fmt)
                put(f"{p}.{short}min", v.min(), fmt)
                put(f"{p}.{short}max", v.max(), fmt)
            v = np.array([r["coef_mean"] for r in runs])
            put(f"{p}.coefp", 100 * v.mean(), "{:.2f}")
            put(f"{p}.coefpstd", 100 * v.std(ddof=1), "{:.2f}")
            v = np.array([r["ke_ratio"] for r in runs])
            put(f"{p}.kespread", 100 * (v.max() - v.min()), "{:.1f}")
        # is the ordering of the closures the same for every realisation?
        dyn, fixed = ("dsmag", "dwl", "dgrad"), ("none", "smag", "tke")
        table = {m: [les.get(f"les{n}_fd4rk4_{m}{seed_tag(s)}", {}).get("err_l2") for s in SEEDS] for m in MODELS}
        if all(v is not None for row in table.values() for v in row):
            put(f"seeds.{n}.dynmax", max(max(table[m]) for m in dyn), "{:.3f}")
            ker = {m: [les[f"les{n}_fd4rk4_{m}{seed_tag(s)}"]["ke_ratio"] for s in SEEDS] for m in dyn}
            put(f"seeds.{n}.dynkespread", 100 * max(max(v) - min(v) for v in ker.values()), "{:.1f}")
            put(f"seeds.{n}.dynkesign", "yes" if all(len({x > 1 for x in v}) == 1 for v in ker.values()) else "no")
            put(f"seeds.{n}.tkebest", sum(table["tke"][i] < table["smag"][i] for i in range(len(SEEDS))), "{:d}")
            put(f"seeds.{n}.dynmin", min(min(table[m]) for m in dyn), "{:.3f}")
            put(f"seeds.{n}.fixmin", min(min(table[m]) for m in fixed), "{:.3f}")
            best = [min(MODELS, key=lambda m: table[m][i]) for i in range(len(SEEDS))]
            put(f"seeds.{n}.dsmagbest", sum(b == "dsmag" for b in best), "{:d}")
            order = [tuple(sorted(MODELS, key=lambda m: table[m][i])) for i in range(len(SEEDS))]
            put(f"seeds.{n}.sameorder", "yes" if len(set(order)) == 1 else "no")
            order = [tuple(sorted(fixed, key=lambda m: table[m][i])) for i in range(len(SEEDS))]
            put(f"seeds.{n}.samefixedorder", "yes" if len(set(order)) == 1 else "no")
    return les


def numbers_sensitivity(les):
    """Derived numbers of the section on sensitivity studies."""
    if not les:
        return
    n = N_LES
    dyn = ("dsmag", "dwl", "dgrad")

    def get(run, key="err_l2"):
        return (les.get(run) or {}).get(key)

    lo, hi = {}, {}

    def track(name, value):
        lo[name] = min(lo.get(name, value), value)
        hi[name] = max(hi.get(name, value), value)

    pairs = load_json("les_pairs") or {}
    if pairs:
        put_sci("sens.ab2rk4.diff", max(v["diff_mean"] for v in pairs.values()), 1)
        put_sci("sens.ab2rk4.diffmax", max(v["diff_max"] for v in pairs.values()), 1)
        put("sens.ab2rk4.n", len(pairs), "{:d}")
    # reduction of the pointwise error by the order of the scheme and by the compact SGS stencil (per cent)
    for model in MODELS:
        for suffix in ("", "_stag"):
            e2, e4, e6 = (get(f"les{n}_{t}_{model}{suffix}") for t in ("fd2rk4", "fd4rk4", "fd6rk4"))
            if e2 and e4:
                put(f"sens.order24.{model}{suffix}", 100 * (1 - e4 / e2), "{:.0f}")
                if model in dyn:
                    track("order24", 100 * (1 - e4 / e2))
            if e4 and e6:
                put(f"sens.order46.{model}{suffix}", 100 * (1 - e6 / e4), "{:.0f}")
                if model in dyn:
                    track("order46", 100 * (1 - e6 / e4))
        e4, es = get(f"les{n}_fd4rk4_{model}"), get(f"les{n}_specrk4_{model}")
        if e4 and es:
            put(f"sens.order4s.{model}", 100 * (1 - es / e4), "{:.0f}")
        e6 = get(f"les{n}_fd6rk4_{model}")
        if e6 and es:
            put(f"sens.spec6.{model}", es / e6, "{:.2f}")
        for tag in ("fd2rk4", "fd4rk4"):
            a, b = get(f"les{n}_{tag}_{model}"), get(f"les{n}_{tag}_{model}_stag")
            if a and b:
                put(f"sens.stag.{tag}.{model}", 100 * (1 - b / a), "{:.0f}")
                track("stag" if model in dyn else "stagfix", 100 * (1 - b / a))
            a, b = get(f"les{n}_{tag}_{model}", "spec_err"), get(f"les{n}_{tag}_{model}_stag", "spec_err")
            if a and b:
                put(f"sens.stagspec.{tag}.{model}", 100 * (1 - b / a), "{:.0f}")
    a, b, c = get(f"les{n}_fd2rk4_dsmag"), get(f"les{n}_fd4rk4_dsmag"), get(f"les{n}_fd4rk4_dsmag_stag")
    if a and b and c:
        put("sens.dsmag.f24", b / a, "{:.2f}")
        put("sens.dsmag.fstag", c / b, "{:.2f}")
        put("sens.dsmag.fboth", c / a, "{:.2f}")
    # test filter: change of the error and of the coefficient relative to the baseline filter
    for model in dyn:
        base = les.get(f"les{n}_fd4rk4_{model}") or {}
        for suffix in ("_simp", "_trap6"):
            r = les.get(f"les{n}_fd4rk4_{model}{suffix}") or {}
            if "err_l2" in r and "err_l2" in base:
                put(f"sens.filter.{model}{suffix}.err", 100 * (r["err_l2"] / base["err_l2"] - 1), "{:.0f}")
                put(f"sens.filter.{model}{suffix}.coef", r["coef_mean"] / base["coef_mean"], "{:.2f}")
                track("filtererr", 100 * (r["err_l2"] / base["err_l2"] - 1))
                if model != "dgrad":
                    track("filtercoef", r["coef_mean"] / base["coef_mean"])
    for name in lo:
        fmt = "{:.2f}" if name == "filtercoef" else "{:.0f}"
        put(f"sens.{name}.min", lo[name], fmt)
        put(f"sens.{name}.max", hi[name], fmt)
    # non-conservative convective forms: bursts
    ref = get(f"les{n}_fd4rk4_dsmag", "ke_ref")
    for form in ("div", "adv"):
        for model in ("none", "dsmag"):
            r = les.get(f"les{n}_fd4rk4_{model}_{form}") or {}
            p = f"sens.{form}.{model}"
            if "ke_max_all" in r and ref:
                put(f"{p}.kemax", r["ke_max_all"] / ref, "{:.0f}")
                put(f"{p}.tkemax", r["t_ke_max"], "{:.1f}")
                put(f"{p}.umax", r["umax_all"], "{:.1f}")
                put(f"{p}.clip", 100 * r.get("clip_frac_all", 0.0), "{:.0f}")
    # largest deviation of the resolved energy of the dynamic models from the reference (finite differences)
    devs = [abs(get(f"les{n}_{t}_{m}{sfx}", "ke_ratio") - 1.0) for t in ("fd2ab2", "fd2rk4", "fd4rk4", "fd6rk4")
            for m in dyn for sfx in ("", "_stag") if get(f"les{n}_{t}_{m}{sfx}", "ke_ratio")]
    if devs:
        put("sens.dynke.maxdev", 100 * max(devs), "{:.0f}")
        put("sens.dynke.n", len(devs), "{:d}")
    # sign of the contributions to the numerator of the dynamic procedure
    for tag, run in (("cons", f"les{n}_fd4rk4_dsmag"), ("div", f"les{n}_fd4rk4_dsmag_div")):
        r = les.get(run) or {}
        put(f"sens.{tag}.dsmag.lmneg", 100 * r["lm_neg_ratio"] if "lm_neg_ratio" in r else None, "{:.0f}")
        put(f"sens.{tag}.dsmag.lmnegearly", 100 * r["lm_neg_ratio_early"] if "lm_neg_ratio_early" in r else None, "{:.0f}")
        put(f"sens.{tag}.dsmag.lmnegclip", r.get("lm_neg_ratio_clipped"), "{:.1f}")
        put(f"sens.{tag}.dsmag.coefearly", r.get("coef_early"), "{:.2f}")
        put(f"sens.{tag}.dsmag.tclip", r.get("t_clip_first"), "{:.0f}")
    # sensitivity of the dynamic Smagorinsky coefficient to the numerical choices
    c4 = get(f"les{n}_fd4rk4_dsmag", "coef_mean")
    if c4:
        others = [get(f"les{n}_fd4rk4_dsmag{sfx}", "coef_mean") for sfx in ("_simp", "_trap6")]
        others = [c for c in others if c]
        if others:
            put("sens.filterfac", c4 / min(others), "{:.1f}")
        c2, cst = get(f"les{n}_fd2rk4_dsmag", "coef_mean"), get(f"les{n}_fd4rk4_dsmag_stag", "coef_mean")
        if c2:
            put("sens.orderfac", 100 * (c2 / c4 - 1), "{:.0f}")
        if cst:
            put("sens.stagfac", 100 * (1 - cst / c4), "{:.0f}")
        c6, c2st = get(f"les{n}_fd6rk4_dsmag", "coef_mean"), get(f"les{n}_fd2rk4_dsmag_stag", "coef_mean")
        if c2 and c6:
            put("sens.orderfac26", 100 * (c2 / c6 - 1), "{:.0f}")
        if c2 and c2st:
            put("sens.stagfac2", 100 * (1 - c2st / c2), "{:.0f}")
    # static Smagorinsky model: constant with the smallest pointwise error
    sweep = {0.16: les.get(f"les{n}_fd4rk4_smag") or {}}
    for cs in (0.1, 0.2, 0.3, 0.4, 0.5, 0.6):
        sweep[cs] = les.get(f"les{n}_fd4rk4_smag_cs{int(round(100 * cs)):03d}") or {}
    sweep = {cs: r for cs, r in sweep.items() if "err_l2" in r}
    if len(sweep) >= 5:
        best = min(sweep, key=lambda c: sweep[c]["err_l2"])
        put("sens.cs.best", best, "{:.1f}")
        put("sens.cs.besterr", sweep[best]["err_l2"], "{:.3f}")
        put("sens.cs.bestspec", sweep[best]["spec_err"], "{:.3f}")
        put("sens.cs.bestsgs", 100 * sweep[best]["eps_sgs"] / sweep[best]["eps_in"], "{:.0f}")
        bests = min(sweep, key=lambda c: sweep[c]["spec_err"])
        put("sens.cs.bestforspec", bests, "{:.1f}")
        for cs, r in sweep.items():
            put(f"sens.cs.{int(round(100 * cs)):03d}.err", r["err_l2"], "{:.3f}")
        # constant at which the static model dissipates the share of the injection that crosses the cut-off in the DNS
        ref = load_npz("dns_fd4")
        if ref is not None:
            kc = n // 2 - 1
            target = float(ref["flux"][kc] / ref["cum_in"][kc])
            cs_list = sorted(sweep)
            share = [sweep[c]["eps_sgs"] / sweep[c]["eps_in"] for c in cs_list]
            for i in range(len(cs_list) - 1):
                if share[i] <= target <= share[i + 1]:
                    w = (target - share[i]) / (share[i + 1] - share[i])
                    put("sens.cs.fluxmatch", cs_list[i] + w * (cs_list[i + 1] - cs_list[i]), "{:.2f}")
                    put("sens.cs.fluxmatchlo", cs_list[i], "{:.1f}")
                    put("sens.cs.fluxmatchhi", cs_list[i + 1], "{:.1f}")
                    put("sens.cs.fluxmatchlosgs", 100 * share[i], "{:.0f}")
                    put("sens.cs.fluxmatchhisgs", 100 * share[i + 1], "{:.0f}")
            dyn_share = (les.get(f"les{n}_fd4rk4_dsmag") or {})
            if "eps_sgs" in dyn_share:
                put("sens.dsmag.sgsoverflux", dyn_share["eps_sgs"] / dyn_share["eps_in"] / target, "{:.2f}")
        # gain of the static model with C_s = 0.5 and 0.6 over the dynamic model
        dyn_run = les.get(f"les{n}_fd4rk4_dsmag") or {}
        for cs in (0.5, 0.6):
            if cs in sweep and "err_l2" in dyn_run:
                tag = f"sens.cs.{int(round(100 * cs)):03d}"
                put(f"{tag}.gainerr", 100 * (1 - sweep[cs]["err_l2"] / dyn_run["err_l2"]), "{:.0f}")
                put(f"{tag}.gainspec", 100 * (1 - sweep[cs]["spec_err"] / dyn_run["spec_err"]), "{:.0f}")
                put(f"{tag}.coefratio", cs * cs / dyn_run["coef_mean"], "{:.1f}")
    # Deardorff model: constant and transport of the subgrid energy
    for run, tag in ((f"les{n}_fd4rk4_tke", "wide"), (f"les{n}_fd4rk4_tke_stag", "compact"), (f"les{n}_fd4rk4_tke_upw", "wideupw"),
                     (f"les{n}_fd4rk4_tke_stag_upw", "compactupw"), (f"les{n}_fd4rk4_tke_ck025", "wideck"),
                     (f"les{n}_fd4rk4_tke_stag_ck025", "compactck"), (f"les{n}_fd2ab2_tke", "fd2")):
        r = les.get(run) or {}
        if "ksgs_floor_frac" in r:
            put(f"sens.tke.{tag}.floor", 100 * r["ksgs_floor_frac"], "{:.0f}")
            put(f"sens.tke.{tag}.floor1", 100 * r["ksgs_floor_frac"], "{:.1f}")
    # the same runs with donor-cell transport of the SGS energy: change of the two errors
    deu, dee = [], []
    for sfx in ("", "_stag", "_ck025", "_stag_ck025"):
        a = les.get(f"les{n}_fd4rk4_tke{sfx}") or {}
        b = les.get(f"les{n}_fd4rk4_tke{sfx.replace('_ck025', '')}_upw{'_ck025' if 'ck025' in sfx else ''}") or {}
        if "err_l2" in a and "err_l2" in b:
            deu.append(100 * (b["err_l2"] / a["err_l2"] - 1))
            dee.append(100 * (b["spec_err"] / a["spec_err"] - 1))
    if len(deu) == 4:
        put("sens.tke.upw.errmax", max(abs(d) for d in deu), "{:.0f}")
        put("sens.tke.upw.specmax", max(abs(d) for d in dee), "{:.0f}")
        put("sens.tke.upw.errck", max(deu[2:]), "{:.0f}")
    # constant of the static Smagorinsky model (wide stencil) that gives the same error measures,
    # SGS dissipation and resolved energy as the Deardorff model
    if len(sweep) >= 5:
        cs_list = np.array(sorted(sweep))
        for tag, run in (("central", f"les{n}_fd4rk4_tke"), ("upwind", f"les{n}_fd4rk4_tke_upw"),
                         ("centralck", f"les{n}_fd4rk4_tke_ck025"), ("upwindck", f"les{n}_fd4rk4_tke_upw_ck025")):
            r = les.get(run) or {}
            if "err_l2" not in r:
                continue
            eq = []
            for key in ("err_l2", "spec_err", "eps_sgs", "ke_ratio"):
                y = np.array([sweep[c][key] for c in cs_list])
                order = np.argsort(y)
                eq.append(float(np.interp(r[key], y[order], cs_list[order])))
            put(f"sens.tke.cseq.{tag}.min", min(eq), "{:.2f}")
            put(f"sens.tke.cseq.{tag}.max", max(eq), "{:.2f}")


def numbers_shock():
    th = load_json("shock")
    if th:
        for key, s in th.items():
            p = f"shock.{key}"
            put(f"{p}.cs2", s["cs2_fixed"], "{:.3f}")
            put(f"{p}.cs", s["cs_fixed"], "{:.2f}")
            put(f"{p}.step", s["cs2_step"], "{:.3f}")
            put(f"{p}.width", s["width_cells"], "{:.2f}")
            put(f"{p}.cmix", s["cmix_fixed"], "{:.3f}")
            put(f"{p}.theta", s["theta_fixed"], "{:.3f}")
            put(f"{p}.wlwidth", s["wl_width_cells"], "{:.2f}")
            # 80 % widths of the fixed-point profiles in grid spacings
            put(f"{p}.w80", 2.0 * np.arcsin(0.8) * np.sqrt(2.0) * s["cs_fixed"], "{:.2f}")
            put(f"{p}.wlw80", 2.0 * np.arctanh(0.8) * 4.0 * s["theta_fixed"], "{:.2f}")
            put(f"{p}.csstep", np.sqrt(s["cs2_step"]), "{:.2f}")
            put(f"{p}.ratio", s["cs2_fixed"] / 0.16**2, "{:.1f}")
            put(f"{p}.dyn016", s.get("cs2_dyn_at_016"), "{:.2f}")
        # fixed points with the consistent test filters relative to that with the baseline filter
        for order in (2, 4, 6):
            base = th.get(f"fd{order}_trap")
            for filt in ("simp", "trap6"):
                s = th.get(f"fd{order}_{filt}")
                if base and s:
                    put(f"shock.fd{order}_{filt}.cs2rel", s["cs2_fixed"] / base["cs2_fixed"], "{:.2f}")
    ss = load_json("single_shock")
    if ss:
        for name, s in ss.items():
            if s.get("diverged"):
                continue
            p = f"ss.{name}"
            put(f"{p}.coef", s["coef_mean"], "{:.3f}")
            put(f"{p}.coefstd", s["coef_std"], "{:.3f}")
            put(f"{p}.over", s["overshoot"], "{:.2f}")
            put(f"{p}.width", s["width_cells"], "{:.2f}")
            put(f"{p}.theta", s.get("theta"), "{:.3f}")
            put(f"{p}.smooth", s["smooth_err"], "{:.2f}")
            put(f"{p}.ripple", s["ripple"], "{:.2f}")
            put(f"{p}.cs", np.sqrt(max(s["coef_mean"], 0.0)), "{:.2f}")
            put(f"{p}.coefmin", s["coef_min"], "{:.3f}")
            put(f"{p}.coefmax", s["coef_max"], "{:.3f}")
            put(f"{p}.over0", s["overshoot"], "{:.0f}")
            if s["filter_ratio"] > 1.0:
                # shock resolved on the grid: width in units of the filter width, and the Smagorinsky
                # constant that gives this width, w80 = 2 sqrt(2) arcsin(0.8) Cs Delta
                rel = s["width_cells"] / s["filter_ratio"]
                put(f"{p}.widthdelta", rel, "{:.2f}")
                put(f"{p}.cseq", rel / (2.0 * math.sqrt(2.0) * math.asin(0.8)), "{:.2f}")
        put("ss.w80.cs019", 2.0 * math.sqrt(2.0) * math.asin(0.8) * 0.19, "{:.2f}")
        # scatter of the dynamic Smagorinsky coefficient about the fixed points, by stencil
        dw, dc = [], []
        for order in (2, 4, 6):
            for ftag in ("trap", "simp", "trap6"):
                fixed = th.get(f"fd{order}_{ftag}", {}).get("cs2_fixed")
                a, b = ss.get(f"dsmag_fd{order}_{ftag}"), ss.get(f"dsmag_fd{order}_{ftag}_stag")
                if fixed and a and b:
                    dw.append(100 * (a["coef_mean"] / fixed - 1))
                    dc.append(100 * (b["coef_mean"] / fixed - 1))
        if dw:
            put("ss.fixed.widemin", min(dw), "{:.0f}")
            put("ss.fixed.widemax", max(dw), "{:.0f}")
            put("ss.fixed.compactmax", math.ceil(max(abs(d) for d in dc)), "{:d}")  # "to within": rounded up
        # difference between the coefficients of the dynamic Smagorinsky and dynamic mixed models
        diffs = [ss[f"dsmag_fd{o}_trap{t}"]["coef_mean"] - ss[f"dgrad_fd{o}_trap{t}"]["coef_mean"]
                 for o in (2, 4, 6) for t in ("", "_stag") if f"dsmag_fd{o}_trap{t}" in ss and f"dgrad_fd{o}_trap{t}" in ss]
        if diffs:
            put("ss.mixdiff.min", min(diffs), "{:.3f}")
            put("ss.mixdiff.max", max(diffs), "{:.3f}")
        # scaling of the Wong-Lilly coefficient with amplitude and resolution
        base = ss.get("dwl_fd4_trap")
        if base:
            for amp in ("0.25", "0.5", "2", "4"):
                c = ss.get(f"dwl_fd4_trap_a{amp}")
                if c:
                    put(f"ss.dwl.amp.{amp}", c["coef_mean"] / base["coef_mean"], "{:.3f}")
            ns = {64: "dwl_fd4_trap_n64", 128: "dwl_fd4_trap_n128", 256: "dwl_fd4_trap", 512: "dwl_fd4_trap_n512",
                  1024: "dwl_fd4_trap_n1024"}
            cn = {n: ss[k]["coef_mean"] for n, k in ns.items() if k in ss}
            if len(cn) == 5:
                nn = np.array(sorted(cn))
                slope = np.polyfit(np.log(nn), np.log([cn[n] for n in nn]), 1)[0]
                put("ss.dwl.nslope", slope, "{:.2f}")
                put("ss.dwl.thetamin", min(ss[k]["theta"] for k in ns.values()), "{:.3f}")
                put("ss.dwl.thetamax", max(ss[k]["theta"] for k in ns.values()), "{:.3f}")
            cs_n = [ss[k]["coef_mean"] for k in ("dsmag_fd4_trap_n64", "dsmag_fd4_trap_n128", "dsmag_fd4_trap",
                                                 "dsmag_fd4_trap_n512", "dsmag_fd4_trap_n1024") if k in ss]
            if cs_n:
                put("ss.dsmag.nmin", min(cs_n), "{:.3f}")
                put("ss.dsmag.nmax", max(cs_n), "{:.3f}")
    return th, ss


def numbers_sweep(les):
    """Resolution sweep with the fourth-order scheme: convergence rates and the scaling of the coefficients."""
    def series(tag, key):
        return np.array([(les.get(tag.format(n=n)) or {}).get(key, np.nan) for n in SWEEP_N], dtype=float)

    nn = np.array(SWEEP_N, dtype=float)
    i128, i512, i2048 = SWEEP_N.index(128), SWEEP_N.index(N_LES), SWEEP_N.index(2048)
    for model, tag in (("none", "les{n}_fd4rk4_none"), ("smag", "les{n}_fd4rk4_smag"), ("dsmag", "les{n}_fd4rk4_dsmag"),
                       ("dwl", "les{n}_fd4rk4_dwl"), ("tke", "les{n}_fd4rk4_tke"), ("dgrad", "les{n}_fd4rk4_dgrad"),
                       ("weno5", "les{n}_weno5_none")):
        err = series(tag, "err_l2")
        if np.isfinite(err).all():
            put(f"sweep.{model}.ratecoarse", np.log(err[i128] / err[i512]) / np.log(4.0), "{:.2f}")
            put(f"sweep.{model}.ratefine", np.log(err[i512] / err[i2048]) / np.log(4.0), "{:.2f}")
            put(f"sweep.{model}.ratelast", np.log2(err[i2048 - 1] / err[i2048]), "{:.2f}")
    # the two rates of the Wong-Lilly model as running text, and the spread of the FC4 errors on the finest grid
    coarse, fine = NUM.get("sweep.dwl.ratecoarse"), NUM.get("sweep.dwl.ratefine")
    if coarse and fine:
        put("sweep.dwl.rates", f"$N^{{-{coarse}}}$ over both ranges" if coarse == fine
            else f"$N^{{-{coarse}}}$ and $N^{{-{fine}}}$ over the two ranges")
    finest = [v["err_l2"] for k, v in les.items() if k.startswith(f"les{SWEEP_N[-1]}_fd4rk4_") and np.isfinite(v.get("err_l2", np.nan))]
    if finest:
        put("sweep.finest.errspread", math.ceil(10 * max(finest) / min(finest)) / 10, "{:.1f}")
        put_count("sweep.finest.nfc4", len(finest))
    # resolution from which the dynamic Smagorinsky model is more accurate than the implicit LES
    ds, weno = series("les{n}_fd4rk4_dsmag", "err_l2"), series("les{n}_weno5_none", "err_l2")
    if np.isfinite(ds).all() and np.isfinite(weno).all():
        better = [n for n, a, b in zip(SWEEP_N, ds, weno) if a < b]
        if better:
            put("sweep.cross.eu", min(better), "{:d}")
        put("sweep.weno.advantage64", weno[0] / ds[0], "{:.2f}")
    # the dynamic Smagorinsky model with the compact stencil, and with FC2, on all grids
    dsc, dsc_spec = series("les{n}_fd4rk4_dsmag_stag", "err_l2"), series("les{n}_fd4rk4_dsmag_stag", "spec_err")
    if np.isfinite(dsc).all() and np.isfinite(ds).all() and np.isfinite(weno).all():
        put("sweep.dsmagstag.ratecoarse", np.log(dsc[i128] / dsc[i512]) / np.log(4.0), "{:.2f}")
        put("sweep.dsmagstag.ratefine", np.log(dsc[i512] / dsc[i2048]) / np.log(4.0), "{:.2f}")
        gain = 100 * (1 - dsc / ds)
        put("sweep.stag.gain.min", gain.min(), "{:.0f}")
        put("sweep.stag.gain.max", gain.max(), "{:.0f}")
        put("sweep.stag.gain.nmin", SWEEP_N[int(np.argmin(gain))], "{:d}")
        put("sweep.stag.gain.nmax", SWEEP_N[int(np.argmax(gain))], "{:d}")
        below = 100 * (1 - dsc / weno)
        put("sweep.stag.belowweno.min", below.min(), "{:.0f}")
        put("sweep.stag.belowweno.max", below.max(), "{:.0f}")
        put("sweep.stag.belowweno.coarse", below[:3].min(), "{:.0f}")
        put("sweep.stag.belowweno.coarsemax", below[:3].max(), "{:.0f}")
        put_count("sweep.stag.nbetter", int(np.sum(dsc < weno)))
        specgain = 100 * (1 - dsc_spec / series("les{n}_fd4rk4_dsmag", "spec_err"))
        put("sweep.stag.specgain.min", specgain.min(), "{:.0f}")
        put("sweep.stag.specgain.max", specgain.max(), "{:.0f}")
        cst = series("les{n}_fd4rk4_dsmag_stag", "coef_mean")
        put("sweep.cs2stag.min", cst.min(), "{:.3f}")
        put("sweep.cs2stag.max", cst.max(), "{:.3f}")
        kst = 100 * (1 - series("les{n}_fd4rk4_dsmag_stag", "ke_ratio"))
        put("sweep.stag.kedef.min", kst.min(), "{:.1f}")
        put("sweep.stag.kedef.max", kst.max(), "{:.1f}")
        put("sweep.stag.clip.max", 100 * series("les{n}_fd4rk4_dsmag_stag", "clip_frac").max(), "{:.1f}")
        nspec = [n for n, a, b in zip(SWEEP_N, dsc_spec, series("les{n}_fd4rk4_dsmag", "spec_err")) if a < b]
        put("sweep.stag.specbetter.nmax", max(nspec), "{:d}")
        put_count("sweep.stag.specbetter.n", len(nspec))
    ds2 = series("les{n}_fd2rk4_dsmag", "err_l2")
    if np.isfinite(ds2).all() and np.isfinite(ds).all() and np.isfinite(weno).all():
        put("sweep.fc2.ratio.min", (ds2 / ds).min(), "{:.1f}")
        put("sweep.fc2.ratio.max", (ds2 / ds).max(), "{:.1f}")
        better = [n for n, a, b in zip(SWEEP_N, ds2, weno) if a < b]
        if better:
            put("sweep.cross.eufc2", min(better), "{:d}")
        none2, none4 = series("les{n}_fd2rk4_none", "err_l2"), series("les{n}_fd4rk4_none", "err_l2")
        if np.isfinite(none2).all() and np.isfinite(none4).all():
            put("sweep.fc2.noneratio.min", (none2 / none4).min(), "{:.2f}")
            put("sweep.fc2.noneratio.max", (none2 / none4).max(), "{:.2f}")
        c2 = series("les{n}_fd2rk4_dsmag", "coef_mean")
        put("sweep.cs2fc2.min", c2.min(), "{:.3f}")
        put("sweep.cs2fc2.max", c2.max(), "{:.3f}")
    # Deardorff model: SGS energy added by the lower limit, relative to the production, on the other grids
    lim, prod = series("les{n}_fd4rk4_tke", "ksgs_limiter"), series("les{n}_fd4rk4_tke", "eps_sgs")
    if np.isfinite(lim).all() and np.isfinite(prod).all():
        other = np.array([n != N_LES for n in SWEEP_N])
        put("sweep.tke.kslimprod.min", (lim / prod)[other].min(), "{:.1f}")
        put("sweep.tke.kslimprod.max", (lim / prod)[other].max(), "{:.1f}")
    # dynamic coefficients against the resolution
    cs2 = series("les{n}_fd4rk4_dsmag", "coef_mean")
    if np.isfinite(cs2).all():
        put("sweep.cs2.min", cs2.min(), "{:.3f}")
        put("sweep.cs2.max", cs2.max(), "{:.3f}")
        put("sweep.cs2.spread", 100 * (cs2.max() - cs2.min()) / cs2.mean(), "{:.0f}")
    mixed = series("les{n}_fd4rk4_dgrad", "coef_mean")
    if np.isfinite(cs2).all() and np.isfinite(mixed).all():
        put("sweep.mixdiff.min", (cs2 - mixed).min(), "{:.3f}")
        put("sweep.mixdiff.max", (cs2 - mixed).max(), "{:.3f}")
    cwl, amp = series("les{n}_fd4rk4_dwl", "coef_mean"), series("les{n}_fd4rk4_dwl", "shock_amp")
    if np.isfinite(cwl).all() and np.isfinite(amp).all():
        put("sweep.cwl.growth", cwl[-1] / cwl[0], "{:.1f}")
        put("sweep.cwl.slope", np.polyfit(np.log(nn), np.log(cwl), 1)[0], "{:.2f}")
        put("sweep.cwl.third", (nn[-1] / nn[0]) ** (1.0 / 3.0), "{:.1f}")
        put("sweep.aeff.drop", 100 * (1 - amp[-1] / amp[0]), "{:.0f}")
        theta = cwl * (2.0 * np.pi / nn) ** (1.0 / 3.0) / amp
        put("sweep.theta.min", theta.min(), "{:.3f}")
        put("sweep.theta.max", theta.max(), "{:.3f}")
        put("sweep.cwl.slopeamp", np.polyfit(np.log(nn), np.log(cwl / amp), 1)[0], "{:.2f}")
    # share of the dissipation carried by the closure against the flux of the DNS through the cut-off
    ref = load_npz("dns_fd4")
    if ref is not None:
        for n in SWEEP_N:
            kc = n // 2 - 1
            target = float(ref["flux"][kc] / ref["cum_in"][kc])
            for model, tag in (("dsmag", f"les{n}_fd4rk4_dsmag"), ("dwl", f"les{n}_fd4rk4_dwl"), ("dgrad", f"les{n}_fd4rk4_dgrad"),
                               ("smag", f"les{n}_fd4rk4_smag"), ("tke", f"les{n}_fd4rk4_tke"),
                               ("dsmagstag", f"les{n}_fd4rk4_dsmag_stag")):
                r = les.get(tag) or {}
                if "eps_sgs" in r:
                    put(f"sweep.{n}.{model}.sgsoverflux", r["eps_sgs"] / r["eps_in"] / target, "{:.2f}")
            r = les.get(f"les{n}_weno5_none") or {}
            if "eps_conv" in r:
                put(f"sweep.{n}.weno5.numoverflux", r["eps_conv"] / r["eps_in"] / target, "{:.2f}")


def numbers_beta(les):
    """Forcing-exponent study: gain of the dynamic Smagorinsky model over the run without closure."""
    gains = []
    for tag in ("_b050", "", "_b100", "_b150"):
        none, ds = les.get(f"les{N_LES}_fd4rk4_none{tag}") or {}, les.get(f"les{N_LES}_fd4rk4_dsmag{tag}") or {}
        if "err_l2" in none and "err_l2" in ds:
            gains.append(ds["err_l2"] / none["err_l2"])
    if gains:
        put("beta.dsovernone.min", 100 * min(gains), "{:.0f}")
        put("beta.dsovernone.max", 100 * max(gains), "{:.0f}")


def numbers_shockcmp(les, th, ss=None):
    """Coefficients of the turbulent LES against the single-shock fixed points."""
    if not les or not th:
        return
    # the turbulent coefficients against those of a single shock that moves as slowly as the strong
    # shocks of the turbulent field do (2|c|/a = 0.25)
    slow = []
    for order in (2, 4):
        for stag in ("", "_stag"):
            a = (ss or {}).get(f"dsmag_fd{order}_trap{stag}_c0.25")
            r = les.get(f"les{N_LES}_fd{order}rk4_dsmag{stag}") or {}
            if a and r.get("coef_mean"):
                slow.append(100 * (1 - r["coef_mean"] / a["coef_mean"]))
    if slow:
        put("shockcmp.slow.defmin", min(slow), "{:.0f}")
        put("shockcmp.slow.defmax", max(slow), "{:.0f}")
    dev, devw, devc = [], [], []
    for order in (2, 4, 6):
        for ftag, suffix in (("trap", ""), ("simp", "_simp"), ("trap6", "_trap6")):
            fixed = th.get(f"fd{order}_{ftag}", {}).get("cs2_fixed")
            for stag in ("", "_stag"):
                r = les.get(f"les{N_LES}_fd{order}rk4_dsmag{suffix}{stag}") or {}
                if fixed and r.get("coef_mean"):
                    d = 100 * (r["coef_mean"] / fixed - 1)
                    dev.append(abs(d))
                    (devc if stag else devw).append(d)
    if dev:
        put("shockcmp.les.maxdev", math.ceil(max(dev)), "{:d}")  # "to within": rounded up
        put_count("shockcmp.les.n", len(dev))
    # the same for every conservative finite-difference run with the dynamic Smagorinsky model:
    # all resolutions, realisations of the force and forcing exponents
    devall = {}
    for name, r in les.items():
        if r.get("model") != "dsmag" or r.get("method") != "fd" or r.get("convection") != "skew" or not r.get("coef_mean"):
            continue
        if name.startswith("sync"):
            continue
        ftag = "simp" if r["test_filter"] == "simpson" else ("trap" if abs(r["alpha"] - 2.0) < 1e-9 else "trap6")
        fixed = th.get(f"fd{r['order']}_{ftag}", {}).get("cs2_fixed")
        if fixed:
            devall[name] = 100 * (r["coef_mean"] / fixed - 1)
    if devall:
        put("shockcmp.les.maxdevall", math.ceil(max(abs(d) for d in devall.values())), "{:d}")
        put("shockcmp.les.nall", len(devall), "{:d}")
        put("shockcmp.les.allmin", min(devall.values()), "{:+.0f}")
        put("shockcmp.les.allmax", max(devall.values()), "{:+.0f}")
        put("shockcmp.les.nabove", sum(1 for d in devall.values() if abs(d) > max(dev)), "{:d}")
    if devw:
        put("shockcmp.les.widemin", min(devw), "{:+.0f}")
        put("shockcmp.les.widemax", max(devw), "{:+.0f}")
    if devc:
        put("shockcmp.les.compactmin", min(devc), "{:+.0f}")
        put("shockcmp.les.compactmax", max(devc), "{:+.0f}")
    r = les.get(f"les{N_LES}_fd4rk4_dwl") or {}
    fixed = th.get("fd4_trap", {}).get("theta_fixed")
    if fixed and r.get("theta_ratio"):
        put("shockcmp.theta.def", 100 * (1 - r["theta_ratio"] / fixed), "{:.0f}")
    others = []
    for order in (2, 4, 6):
        for ftag, suffix in (("trap", ""), ("simp", "_simp"), ("trap6", "_trap6")):
            fx = th.get(f"fd{order}_{ftag}", {}).get("theta_fixed")
            for stag in ("", "_stag"):
                name = f"les{N_LES}_fd{order}rk4_dwl{suffix}{stag}"
                if fx and (les.get(name) or {}).get("theta_ratio") and name != f"les{N_LES}_fd4rk4_dwl":
                    others.append(100 * (1 - les[name]["theta_ratio"] / fx))
    if others:
        put("shockcmp.theta.defmin", min(others), "{:.0f}")
        put("shockcmp.theta.defmax", max(others), "{:.0f}")
        put_count("shockcmp.theta.nother", len(others))


def numbers_sync():
    s = load_json("sync")
    if not s:
        return
    for tag, v in s.items():
        put_sci(f"sync.{tag}.final", v["dist_final"] / v["urms"])
        put(f"sync.{tag}.finalf", v["dist_final"] / v["urms"], "{:.2f}")
        put(f"sync.{tag}.initialf", v["dist_initial"] / v["urms"], "{:.1f}")
        put(f"sync.{tag}.at100f", v["dist_100"] / v["urms"], "{:.2f}")
        put_sci(f"sync.{tag}.initial", v["dist_initial"] / v["urms"])
        put_sci(f"sync.{tag}.at100", v["dist_100"] / v["urms"])
        if v.get("t_1pct") is not None:
            put(f"sync.{tag}.t1pct", v["t_1pct"], "{:.0f}")
    d = load_npz("sync")
    if d is not None:
        for tag in s:
            t, dist = d[f"{tag}_t"], d[f"{tag}_dist"]
            sel = t >= 100.0
            rate = np.polyfit(t[sel], np.log(dist[sel]), 1)[0]
            put(f"sync.{tag}.efold", round(-1.0 / rate, -1), "{:.0f}")
            early = (t >= 30.0) & (t <= 100.0)
            put(f"sync.{tag}.plateaumin", (dist[early] / float(d[f"{tag}_norm"])).min(), "{:.2f}")
            put(f"sync.{tag}.plateaumax", (dist[early] / float(d[f"{tag}_norm"])).max(), "{:.2f}")


# ---------------------------------------------------------------------------
# tables
# ---------------------------------------------------------------------------
def table_les_baseline():
    """A posteriori metrics of the twelve baseline LES (project items 5 and 6)."""
    lines = [r"\begin{tabular}{llcccccccc}", r"\toprule",
             r"Scheme & Closure & $K^R/K^R_{\rm DNS}$ & $e_u$ & $\rho$ & $e_E$ & $\varepsilon_{\rm sgs}$ & "
             r"$\varepsilon_\nu$ & $\mathrm{Sk}$ & Coefficient \\", r"\midrule"]
    for tag, lab in (("fd2ab2", "FC2, AB2"), ("fd4rk4", "FC4, RK4")):
        for j, model in enumerate(MODELS):
            p = f"les{N_LES}_{tag}_{model}"
            coef = "--"
            if model in ("dsmag", "dgrad") and f"{p}.coef" in NUM:
                coef = f"${NUM[f'{p}.coef']}\\pm{NUM[f'{p}.coefstd']}$"
            elif model == "dwl" and f"{p}.coefp" in NUM:
                coef = f"$({NUM[f'{p}.coefp']}\\pm{NUM[f'{p}.coefpstd']})\\times10^{{-2}}$"
            elif model == "smag":
                coef = "$C_s=0.16$"
            elif model == "tke":
                coef = "$C_k=0.1$"
            row = [lab if j == 0 else "", MODEL_NAME[model], cell(f"{p}.keratio"), cell(f"{p}.err"), cell(f"{p}.corr"), cell(f"{p}.spec"),
                   "$" + cell(f"{p}.sgsfrac") + r"\,\%$" if f"{p}.sgsfrac" in NUM else "--",
                   "$" + cell(f"{p}.viscfrac") + r"\,\%$" if f"{p}.viscfrac" in NUM else "--", cell(f"{p}.skew"), coef]
            lines.append(" & ".join(row) + r" \\")
        if tag == "fd2ab2":
            lines.append(r"\midrule")
    lines += [r"\bottomrule", r"\end{tabular}"]
    write_table("table_les_baseline", lines)


def table_numerics():
    """Effect of the scheme and of the SGS stencil at N = 512 (rows: closures, columns: discretisations).

    The blocks of the pointwise and of the spectral error stand side by side and share the row labels.
    """
    cols = (("fd2rk4", ""), ("fd2rk4", "_stag"), ("fd4rk4", ""), ("fd4rk4", "_stag"), ("fd6rk4", ""), ("specrk4", ""))
    ncol = len(cols)
    schemes = r"\multicolumn{2}{c}{FC2} & \multicolumn{2}{c}{FC4} & FC6 & Fourier"
    stencils = "wide & compact & wide & compact & wide &"

    def title(text):
        return rf"\multicolumn{{{ncol}}}{{c}}{{\emph{{{text}}}}}"

    def values(model, key):
        return " & ".join("" if model == "none" and suffix else cell(f"les{N_LES}_{tag}_{model}{suffix}.{key}")
                          for tag, suffix in cols)

    lines = [r"\begin{tabular}{@{}l" + "c" * ncol + r"@{\hspace{1.5em}}" + "c" * ncol + "@{}}", r"\toprule",
             " & " + title("Pointwise error $e_u$") + " & " + title("Spectral error $e_E$") + r" \\",
             rf"\cmidrule(lr){{2-{ncol + 1}}}\cmidrule(l){{{ncol + 2}-{2 * ncol + 1}}}",
             rf" & {schemes} & {schemes} \\",
             rf"Closure & {stencils} & {stencils} \\", r"\midrule"]
    for model in MODELS:
        lines.append(MODEL_NAME[model] + " & " + values(model, "err") + " & " + values(model, "spec") + r" \\")
    lines += [r"\midrule", " & " + title(r"Resolved energy $K^R/K^R_{\rm DNS}$") + r" \\",
              rf"\cmidrule(lr){{2-{ncol + 1}}}"]
    for model in MODELS:
        lines.append(MODEL_NAME[model] + " & " + values(model, "keratio") + r" \\")
    lines += [r"\bottomrule", r"\end{tabular}"]
    write_table("table_numerics", lines)


def table_testfilter():
    """Effect of the test filter of the dynamic procedures at N = 512."""
    lines = [r"\begin{tabular}{lllcccc}", r"\toprule",
             r"Closure & Scheme & Test filter & $e_u$ & $e_E$ & $\varepsilon_{\rm sgs}/\varepsilon_{\rm in}^R$ & Coefficient \\",
             r"\midrule"]
    filt = (("", r"trapezoidal, $\alpha=2$"), ("_simp", r"Simpson, $\alpha=2$"), ("_trap6", r"trapezoidal, $\alpha=\sqrt6$"))

    def row(model, scheme, flab, run, first):
        if f"{run}.err" not in NUM:
            return
        coef = f"${NUM[f'{run}.coefp']}\\times10^{{-2}}$" if model == "dwl" else NUM[f"{run}.coef"]
        lines.append(f"{MODEL_NAME[model] if first else ''} & {scheme} & {flab} & {NUM[f'{run}.err']} & {NUM[f'{run}.spec']} & "
                     f"${NUM[f'{run}.sgsfrac']}\\,\\%$ & {coef} \\\\")

    for model in ("dsmag", "dwl", "dgrad"):
        for j, (suffix, flab) in enumerate(filt):
            row(model, "FC4", flab, f"les{N_LES}_fd4rk4_{model}{suffix}", j == 0)
        if model == "dsmag":
            row(model, "Fourier", r"trapezoidal, $\alpha=2$", f"les{N_LES}_specrk4_dsmag_trap", False)
            row(model, "Fourier", r"cut-off, $\alpha=2$", f"les{N_LES}_specrk4_dsmag", False)
        if model == "dwl":
            row(model, "Fourier", r"cut-off, $\alpha=2$", f"les{N_LES}_specrk4_dwl", False)
        if model != "dgrad":
            lines.append(r"\addlinespace")
    lines += [r"\bottomrule", r"\end{tabular}"]
    write_table("table_testfilter", lines)


def table_shock(les, th, ss):
    """Dynamic coefficients: single-shock theory, single-shock experiment and turbulent LES."""
    if not th or not ss:
        return
    lines = [r"\begin{tabular}{llcccccc}", r"\toprule",
             r" & & \multicolumn{2}{c}{Theory} & \multicolumn{2}{c}{Single-shock LES} & \multicolumn{2}{c}{Turbulent LES} \\",
             r"\cmidrule(lr){3-4}\cmidrule(lr){5-6}\cmidrule(lr){7-8}",
             r"Scheme & Test filter & step & fixed point & wide & compact & wide & compact \\", r"\midrule"]
    filt = (("trap", r"trapezoidal, $\alpha=2$", ""), ("simp", r"Simpson, $\alpha=2$", "_simp"), ("trap6", r"trapezoidal, $\alpha=\sqrt6$", "_trap6"))
    lines.append(r"\multicolumn{8}{l}{\emph{Dynamic Smagorinsky,} $C_s^2$} \\")
    for order in (2, 4, 6):
        for ftag, flab, suffix in filt:
            key = f"fd{order}_{ftag}"
            wide = cell(f"les{N_LES}_fd{order}rk4_dsmag{suffix}.coef")
            comp = cell(f"les{N_LES}_fd{order}rk4_dsmag_stag.coef") if ftag == "trap" else "--"
            lines.append(f"FC{order} & {flab} & {cell(f'shock.{key}.step')} & {cell(f'shock.{key}.cs2')} & "
                         f"{cell(f'ss.dsmag_{key}.coef')} & {cell(f'ss.dsmag_{key}_stag.coef')} & {wide} & {comp} \\\\")
    lines.append(r"\midrule")
    lines.append(r"\multicolumn{8}{l}{\emph{Dynamic mixed,} $C$} \\")
    for order in (2, 4, 6):
        key = f"fd{order}_trap"
        lines.append(f"FC{order} & trapezoidal, $\\alpha=2$ & -- & {cell(f'shock.{key}.cmix')} & "
                     f"{cell(f'ss.dgrad_{key}.coef')} & {cell(f'ss.dgrad_{key}_stag.coef')} & {cell(f'les{N_LES}_fd{order}rk4_dgrad.coef')} & "
                     f"{cell(f'les{N_LES}_fd{order}rk4_dgrad_stag.coef')} \\\\")
    lines.append(r"\midrule")
    lines.append(r"\multicolumn{8}{l}{\emph{Dynamic Wong--Lilly,} $\theta=C_{\rm WL}h^{1/3}/a$} \\")
    for order in (2, 4, 6):
        for ftag, flab, suffix in filt:
            if ftag != "trap" and order != 4:
                continue
            key = f"fd{order}_{ftag}"
            wide = cell(f"les{N_LES}_fd{order}rk4_dwl{suffix}.theta")
            comp = cell(f"les{N_LES}_fd{order}rk4_dwl_stag.theta") if ftag == "trap" else "--"
            lines.append(f"FC{order} & {flab} & -- & {cell(f'shock.{key}.theta')} & "
                         f"{cell(f'ss.dwl_{key}.theta')} & {cell(f'ss.dwl_{key}_stag.theta')} & {wide} & {comp} \\\\")
    lines += [r"\bottomrule", r"\end{tabular}"]
    write_table("table_shock", lines)


def table_apriori():
    a = load_json("apriori")
    if not a:
        return
    lines = [r"\begin{tabular}{llcccc}", r"\toprule",
             r"Filter & Quantity & Smagorinsky & Wong--Lilly & Gradient & Mixed \\", r"\midrule"]
    for case, lab in (("box_fd4", "Box"), ("cut_spec", "Cut-off")):
        for j, (level, name) in enumerate((("stress", r"stress $\tau$"), ("force", r"force $-\tfrac12\partial_x\tau$"),
                                             ("transfer", r"transfer $\Pi_\Delta$"))):
            vals = [cell(f"ap.{case}.{N_LES}.corr.{level}.{m}") for m in ("smag", "wl", "grad", "mixed")]
            lines.append(f"{lab if j == 0 else ''} & {name} & " + " & ".join(vals) + r" \\")
        if case == "box_fd4":
            lines.append(r"\midrule")
    lines += [r"\bottomrule", r"\end{tabular}"]
    write_table("table_apriori", lines)


def table_apriori_step():
    """Smagorinsky coefficients a priori: one thin shock against the filtered DNS."""
    a = load_json("apriori")
    if not a or "step" not in a:
        return
    lines = [r"\begin{tabular}{llccc}", r"\toprule",
             r"Coefficient & Evaluation & Isolated shock & Filtered DNS & Ratio \\", r"\midrule"]
    lines.append(r"Dissipation-matched & exact derivative, no sampling & $1/12=0.083$ & " + cell(f"apc.{N_LES}.cs2")
                 + " & " + cell("apc.dissratio") + r" \\")
    for order, lab in ((2, "second order"), (4, "fourth order")):
        q = f"apstep.fd{order}_trap"
        if cell(f"{q}.dns.cs2diss") == "--":
            continue
        lines.append(f" & nodal, {lab} & " + cell(f"{q}.cs2diss") + " & " + cell(f"{q}.dns.cs2diss") + " & "
                     + cell(f"{q}.dissratio") + r" \\")
    lines.append(r"\midrule")
    first = True
    for order, lab in ((2, "second order"), (4, "fourth order")):
        q = f"apstep.fd{order}_trap"
        if cell(f"{q}.dns.cs2flux") == "--":
            continue
        lines.append(("Flux-matched" if first else "") + f" & nodal, {lab} & " + cell(f"{q}.cs2flux") + " & "
                     + cell(f"{q}.dns.cs2flux") + " & " + cell(f"{q}.fluxratio") + r" \\")
        first = False
    lines.append(r"\midrule")
    first = True
    for order, lab in ((2, "second order"), (4, "fourth order")):
        for filt, flab in (("trap", r"trapezoidal, $\alpha=2$"), ("simp", r"Simpson, $\alpha=2$"),
                           ("trap6", r"trapezoidal, $\alpha=\sqrt6$")):
            q = f"apstep.fd{order}_{filt}"
            if cell(f"{q}.dns.cs2dyn") == "--":
                continue
            lines.append(("Dynamic procedure" if first else "") + f" & {lab}, {flab} & " + cell(f"{q}.cs2dyn") + " & "
                         + cell(f"{q}.dns.cs2dyn") + " & " + cell(f"{q}.dynratio") + r" \\")
            first = False
    lines += [r"\bottomrule", r"\end{tabular}"]
    write_table("table_apriori_step", lines)


def table_sweep():
    """Resolution sweep with the fourth-order scheme: errors and dynamic coefficients, two blocks abreast."""
    ncol = len(SWEEP_N)
    models = MODELS[: MODELS.index("dsmag") + 1] + ("dsmag_stag",) + MODELS[MODELS.index("dsmag") + 1:] + ("weno5",)
    names = {**MODEL_NAME, "dsmag_stag": r"\quad compact stencil"}
    head = " & ".join(str(n) for n in SWEEP_N)

    def run(model, n):
        return f"les{n}_weno5_none" if model == "weno5" else f"les{n}_fd4rk4_{model}"

    def values(fn):
        return " & ".join(fn(n) for n in SWEEP_N)

    def emph(text):
        return rf"\emph{{{text}}}"

    lines = [r"\begin{tabular}{@{}l" + "c" * ncol + r"@{\hspace{1.5em}}l" + "c" * ncol + "@{}}", r"\toprule",
             rf"$N$ & {head} & & {head} \\", r"\midrule",
             rf"\multicolumn{{{ncol + 1}}}{{@{{}}l}}{{{emph('Pointwise error $e_u$')}}} & & "
             rf"\multicolumn{{{ncol}}}{{l@{{}}}}{{{emph('Spectral error $e_E$')}}} \\"]
    for m in models:
        lines.append(names[m] + " & " + values(lambda n, m=m: cell(f"{run(m, n)}.err")) + " & & "
                     + values(lambda n, m=m: cell(f"{run(m, n)}.spec")) + r" \\")
    coefs = ((r"$C_s^2$ (DS)", "dsmag.coef"), (r"\quad compact stencil", "dsmag_stag.coef"), (r"$C$ (DM)", "dgrad.coef"),
             (r"$10^2\,C_{\rm WL}$ (DWL)", "dwl.coefp"),
             (r"$10^2\,a_{\rm eff}$ (DWL)", "dwl.amp2"), (r"$\theta$ (DWL)", "dwl.theta"))
    lines += [r"\midrule",
              rf"\multicolumn{{{ncol + 1}}}{{@{{}}l}}{{{emph(r'Resolved energy $K^R/K^R_{\rm DNS}$')}}} & "
              rf"\multicolumn{{{ncol + 1}}}{{l@{{}}}}{{{emph('Dynamic coefficients')}}} \\"]
    for i, m in enumerate(models):
        row = names[m] + " & " + values(lambda n, m=m: cell(f"{run(m, n)}.keratio"))
        if i < len(coefs):
            label, key = coefs[i]
            row += f" & {label} & " + values(lambda n, key=key: cell(f"les{n}_fd4rk4_{key}"))
        lines.append(row + r" \\")
    lines += [r"\bottomrule", r"\end{tabular}"]
    write_table("table_sweep", lines)


def table_summary():
    """One-glance summary of the sensitivity studies at N = 512 (FC4, wide stencil unless stated)."""
    les = load_json("les") or {}
    b = f"les{N_LES}_fd4rk4_"
    groups = (
        ("Closure", (
            ("no closure $\\to$ dynamic Smagorinsky", b + "none", b + "dsmag", "none2ds"),
            ("Smagorinsky, $C_s=0.16\\to0.5$", b + "smag", b + "smag_cs050", "cs"),
            ("Deardorff, $C_k=0.1\\to0.25$", b + "tke", b + "tke_ck025", "ck"),
            ("dynamic Smagorinsky $\\to$ dynamic Wong--Lilly", b + "dsmag", b + "dwl", "ds2dwl"),
            ("dynamic Smagorinsky $\\to$ dynamic mixed", b + "dsmag", b + "dgrad", "ds2dm"))),
        ("Numerical method (dynamic Smagorinsky)", (
            ("scheme, FC2 $\\to$ FC4", f"les{N_LES}_fd2rk4_dsmag", b + "dsmag", "fc24"),
            ("scheme, FC4 $\\to$ FC6", b + "dsmag", f"les{N_LES}_fd6rk4_dsmag", "fc46"),
            ("scheme, FC4 $\\to$ Fourier (cut-off test filter)", b + "dsmag", f"les{N_LES}_specrk4_dsmag", "fc4spec"),
            ("SGS stencil, wide $\\to$ compact", b + "dsmag", b + "dsmag_stag", "stencil"),
            ("test filter, trapezoidal $\\to$ Simpson", b + "dsmag", b + "dsmag_simp", "filter"),
            ("time integration, RK4 $\\to$ AB2 (FC2)", f"les{N_LES}_fd2rk4_dsmag", f"les{N_LES}_fd2ab2_dsmag", "time"))),
        ("Problem (dynamic Smagorinsky)", (
            ("resolution, $N=256\\to512$", "les256_fd4rk4_dsmag", b + "dsmag", "n256"),
            ("resolution, $N=512\\to1024$", b + "dsmag", "les1024_fd4rk4_dsmag", "n1024"),
            ("forcing exponent, $\\beta=-3/4\\to-1$", b + "dsmag", b + "dsmag_b100", "beta"))),
    )
    lines = [r"\begin{tabular}{lcccccc}", r"\toprule",
             r" & \multicolumn{3}{c}{$e_u$} & \multicolumn{3}{c}{$e_E$} \\", r"\cmidrule(lr){2-4}\cmidrule(lr){5-7}",
             r"Change & from & to & \% & from & to & \% \\", r"\midrule"]
    rank = []
    for gi, (title, rows) in enumerate(groups):
        if gi:
            lines.append(r"\addlinespace")
        lines.append(r"\multicolumn{7}{l}{\emph{" + title + r"}} \\")
        for label, a, c, slug in rows:
            ra, rc = les.get(a, {}), les.get(c, {})
            row = [label]
            for key, short in (("err_l2", "eu"), ("spec_err", "ee")):
                if key in ra and key in rc:
                    chg = 100.0 * (rc[key] / ra[key] - 1.0)
                    row += [f"{ra[key]:.3f}", f"{rc[key]:.3f}", "$0$" if abs(chg) < 0.5 else f"${chg:+.0f}$"]
                    put(f"sum.{slug}.{short}", abs(chg), "{:.0f}")
                    if key == "err_l2":
                        rank.append((abs(chg), label))
                else:
                    row += ["--", "--", "--"]
            lines.append(" & ".join(row) + r" \\")
    runs = [les.get(f"les{N_LES}_fd4rk4_dsmag{seed_tag(sd)}", {}) for sd in SEEDS]
    if all("err_l2" in r for r in runs):
        eu = [r["err_l2"] for r in runs]
        ee = [r["spec_err"] for r in runs]
        put("sum.seeds.eu", 50 * (max(eu) - min(eu)) / np.mean(eu), "{:.0f}")
        put("sum.seeds.ee", 50 * (max(ee) - min(ee)) / np.mean(ee), "{:.0f}")
        lines.append(f"realisation of the force (range of {len(runs)}) & {min(eu):.3f} & {max(eu):.3f} & "
                     f"$\\pm{50 * (max(eu) - min(eu)) / np.mean(eu):.0f}$ & {min(ee):.3f} & {max(ee):.3f} & "
                     f"$\\pm{50 * (max(ee) - min(ee)) / np.mean(ee):.0f}$ \\\\")
    lines += [r"\bottomrule", r"\end{tabular}"]
    write_table("table_summary", lines)


def table_seeds():
    """Spread of the main measures over the four realisations of the force."""
    lines = [r"\begin{tabular}{lcccc}", r"\toprule",
             r" & \multicolumn{2}{c}{$N=128$} & \multicolumn{2}{c}{$N=512$} \\", r"\cmidrule(lr){2-3}\cmidrule(lr){4-5}",
             r"Closure & $e_u$ & $K^R/K^R_{\rm DNS}$ & $e_u$ & $K^R/K^R_{\rm DNS}$ \\", r"\midrule"]

    def rng(key):
        lo, hi = NUM.get(key + "min"), NUM.get(key + "max")
        return "--" if lo is None or hi is None else f"{lo}--{hi}"

    for model in MODELS:
        row = [MODEL_NAME[model]]
        for n in (128, N_LES):
            row += [rng(f"seeds.{n}.{model}.err"), rng(f"seeds.{n}.{model}.keratio")]
        lines.append(" & ".join(row) + r" \\")
    lines += [r"\bottomrule", r"\end{tabular}"]
    write_table("table_seeds", lines)


def table_beta():
    """Forcing exponents: DNS spectrum, LES errors and dynamic coefficients."""
    dns = load_json("dns") or {}
    lines = [r"\begin{tabular}{lccccccccc}", r"\toprule",
             r" & \multicolumn{2}{c}{Spectral slope} & & \multicolumn{3}{c}{$e_u$} & \multicolumn{3}{c}{Dynamic coefficients} \\",
             r"\cmidrule(lr){2-3}\cmidrule(lr){5-7}\cmidrule(lr){8-10}",
             r"$\beta$ & $-1+2\beta/3$ & DNS & $10^{5}\varepsilon_{\rm in}$ & N & DS & DWL & "
             r"$C_s^2$ & $\langle\mathcal LM\rangle^-/\langle\mathcal LM\rangle^+$ & $\theta$ \\", r"\midrule"]
    for tag, beta in (("b050", -0.5), ("", -0.75), ("b100", -1.0), ("b150", -1.5)):
        name = f"dns_fd4_{tag}" if tag else "dns_fd4"
        suffix = f"_{tag}" if tag else ""
        if name not in dns:
            continue
        theory = max(-1.0 + 2.0 * beta / 3.0, -2.0)
        row = [f"${beta:g}$", f"${theory:.2f}$", f"${NUM.get(name + '.slope8_128', '--')}$", NUM.get(name + ".epsin5", "--"),
               cell(f"les{N_LES}_fd4rk4_none{suffix}.err"), cell(f"les{N_LES}_fd4rk4_dsmag{suffix}.err"),
               cell(f"les{N_LES}_fd4rk4_dwl{suffix}.err"), cell(f"les{N_LES}_fd4rk4_dsmag{suffix}.coef"),
               cell(f"les{N_LES}_fd4rk4_dsmag{suffix}.lmnegf"), cell(f"les{N_LES}_fd4rk4_dwl{suffix}.theta")]
        lines.append(" & ".join(row) + r" \\")
    lines += [r"\bottomrule", r"\end{tabular}"]
    write_table("table_beta", lines)


def table_dns_convergence():
    """Sensitivity of the reference solution to the discretisation and to the resolution."""
    dns = load_json("dns") or {}
    conv = dns.get("convergence", {})
    if not conv:
        return
    lines = [r"\begin{tabular}{lccccccc}", r"\toprule",
             r" & & & \multicolumn{3}{c}{pointwise difference, filtered to} & \multicolumn{2}{c}{spectrum, $k\le$} \\",
             r"\cmidrule(lr){4-6}\cmidrule(lr){7-8}",
             r"Simulation & $|\Delta K|/K$ & $|\Delta\varepsilon|/\varepsilon$ & $N=512$ & $N=2048$ & $N=8192$ & $256$ & $2048$ \\",
             r"\midrule"]
    labels = (("dns_fd2", "FC2, $N=8192$"), ("dns_fd6", "FC6, $N=8192$"), ("dns_spec", "Fourier, $N=8192$"),
              ("dns_fd4_n16384", "FC4, $N=16384$"))
    for name, lab in labels:
        c = conv.get(name)
        if c is None:
            continue
        cells = [sci(abs(c["ke_ratio"] - 1.0)), sci(abs(c["eps_ratio"] - 1.0)), sci(c["err_512"]), sci(c["err_2048"]),
                 sci(c["err_8192"]), sci(c["spec_err_256"]), sci(c["spec_err_2048"])]
        lines.append(lab + " & " + " & ".join(f"${x}$" for x in cells) + r" \\")
    lines += [r"\bottomrule", r"\end{tabular}"]
    write_table("table_dns_convergence", lines)


def table_dns_cutoff():
    """Energy budget of the reference DNS below the cut-off wavenumbers of the LES grids."""
    a, d = load_npz("dns_fd4"), load_json("dns") or {}
    if a is None or "dns_fd4" not in d:
        return
    eps_in = d["dns_fd4"]["eps_in"]
    e = a["E"]
    w = np.full(e.size, 2.0)
    w[0] = 0.0
    w[-1] = 1.0
    ke = np.cumsum(w * e)
    lines = [r"\begin{tabular}{rrccccc}", r"\toprule",
             r" & & resolved & injection & \multicolumn{3}{c}{share of the resolved injection (\%)} \\",
             r"\cmidrule(lr){5-7}",
             r"$N$ & $k_c$ & energy (\%) & below $k_c$ (\%) & flux $\Pi(k_c)$ & viscous dissipation & sum \\",
             r"\midrule"]
    for n in SWEEP_N:
        kc = n // 2 - 1
        cin, fl, di = a["cum_in"][kc], a["flux"][kc], a["cum_diss"][kc]
        put(f"dnsflux.{n}.kefrac", 100 * ke[kc] / ke[-1], "{:.1f}")
        put(f"dnsflux.{n}.dissfrac", 100 * di / cin, "{:.0f}")
        lines.append(f"{n} & {kc} & {100 * ke[kc] / ke[-1]:.1f} & {100 * cin / eps_in:.0f} & {100 * fl / cin:.0f} & "
                     f"{100 * di / cin:.0f} & {100 * (fl + di) / cin:.0f} \\\\")
    lines += [r"\bottomrule", r"\end{tabular}"]
    write_table("table_dns_cutoff", lines)


def numbers_campaign():
    """Size and cost of the campaign (wall times of the individual runs, one core each).

    The wall times are read from the log files of the raw results when these
    are present and kept in ``results/processed/campaign.json`` otherwise.
    """
    import campaign

    names = list(campaign.RUNS)
    put("campaign.nruns", len(names), "{:d}")
    put("campaign.ndns", sum(1 for k in names if campaign.RUNS[k].model == "none" and campaign.RUNS[k].n >= 8192), "{:d}")
    put("campaign.nles", sum(1 for k in names if not (campaign.RUNS[k].model == "none" and campaign.RUNS[k].n >= 8192)), "{:d}")
    walls = dict((load_json("campaign") or {}).get("walltime", {}))
    for name in names:
        log = campaign.RAW / f"{name}.log"
        if not log.exists():
            continue
        last = log.read_text().strip().splitlines()[-1:]
        if last and last[0].startswith("done") and "wall=" in last[0]:
            walls[name] = float(last[0].split("wall=")[1].rstrip("s"))
    walls = {k: v for k, v in walls.items() if k in campaign.RUNS}
    save_json("campaign", {"walltime": walls})
    put("campaign.ndone", len(walls), "{:d}")
    if len(walls) == len(names):
        put("campaign.cpuhours", sum(walls.values()) / 3600.0, "{:.0f}")


def write_numbers():
    GEN.mkdir(parents=True, exist_ok=True)
    lines = ["% Generated by experiments/make_tables.py -- do not edit."]
    for key in sorted(NUM):
        lines.append(f"\\expandafter\\def\\csname burg@{key}\\endcsname{{{tex(NUM[key])}}}")
    (GEN / "numbers.tex").write_text("\n".join(lines) + "\n")
    print(f"{len(NUM)} numbers written to {GEN / 'numbers.tex'}")


def write_plain_abstract():
    """Plain-text abstract for the metadata form of a preprint server, with the numbers filled in."""
    import re

    src = GEN.parent / "sections" / "00_abstract.tex"
    if not src.exists():
        return
    text = re.sub(r"\\val\{([^}]*)\}", lambda m: str(NUM.get(m.group(1), "??")), src.read_text())
    for a, b in ((r"\,\%", "%"), ("$", ""), ("~", " "), ("--", "-"), ("\n", " ")):
        text = text.replace(a, b)
    text = " ".join(text.split())
    (GEN / "abstract.txt").write_text(text + "\n")
    print(f"plain-text abstract: {len(text)} characters")


def main():
    numbers_campaign()
    numbers_verification()
    numbers_dns()
    numbers_apriori()
    les = numbers_les()
    numbers_sensitivity(les)
    th, ss = numbers_shock()
    numbers_shockcmp(les, th, ss)
    numbers_sweep(les)
    numbers_beta(les)
    numbers_sync()
    table_les_baseline()
    table_numerics()
    table_testfilter()
    table_shock(les, th, ss)
    table_apriori()
    table_apriori_step()
    table_sweep()
    table_seeds()
    table_beta()
    table_summary()
    table_dns_convergence()
    table_dns_cutoff()
    write_numbers()
    write_plain_abstract()


if __name__ == "__main__":
    main()
