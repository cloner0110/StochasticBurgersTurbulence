#!/usr/bin/env python3
"""Generate the numbers and tables of the manuscript from the processed results.

Writes ``paper/generated/numbers.tex`` (one macro per number, used in the text
as ``\\val{key}``) and ``paper/generated/table_*.tex``.  Nothing in the
manuscript is typed by hand that can be generated here.
"""

from __future__ import annotations

import math

import numpy as np

from common import GEN, MODELS, N_LES, SEEDS, SWEEP_N, load_json, load_npz, seed_tag

NUM = {}

MODEL_NAME = {
    "none": "No model", "smag": "Smagorinsky", "dsmag": "Dynamic Smagorinsky", "dwl": "Dynamic Wong--Lilly",
    "tke": "Deardorff TKE", "dgrad": "Dynamic mixed", "grad": "Gradient", "weno5": "WENO5 (implicit)",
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


def cell(key, default="--"):
    return NUM.get(key, default)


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
    put(f"ver.drift.rate", v["cons_drift_rate"], "{:.1f}")
    for tag, val in v["cons_tfinal"].items():
        put(f"ver.blowup.{tag}", val, "{:.1f}")
    put(f"ver.weno.energy", v["cons_final"]["weno5"], "{:.3f}")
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
    for name, s in d.items():
        if name == "convergence":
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
        put(f"{p}.eta3", 1e3 * s["kolmogorov_scale"], "{:.2f}")
        put(f"{p}.kmaxeta", s["kmax_eta"], "{:.1f}")
        put(f"{p}.hovereta", s["h_over_eta"], "{:.2f}")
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
    for other, c in d.get("convergence", {}).items():
        for key in ("err_512", "err_2048", "err_8192"):
            put_sci(f"conv.{other}.{key.replace('_', '')}", c[key])
        put_sci(f"conv.{other}.ke", abs(c["ke_ratio"] - 1.0))
        put_sci(f"conv.{other}.eps", abs(c["eps_ratio"] - 1.0))
        put_sci(f"conv.{other}.spec256", c["spec_err_256"])
        put_sci(f"conv.{other}.spec2048", c["spec_err_2048"])
    # seed-to-seed statistics of the DNS
    seeds = [d[f"dns_fd4{seed_tag(s)}"] for s in SEEDS if f"dns_fd4{seed_tag(s)}" in d]
    if len(seeds) >= 2:
        ke = np.array([s["ke_mean"] for s in seeds])
        sl = np.array([s["slope_8_128"] for s in seeds])
        ep = np.array([s["eps_visc_mean"] / s["eps_in"] for s in seeds])
        put("dnsseeds.n", len(seeds), "{:d}")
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
        lin = 1e-6 * k[1:] ** (-2.75) / (2 * 1e-5)
        for kk in (1024, 2048, 3072):
            put(f"dnshighk.{kk}", e[kk] / lin[kk - 1], "{:.1f}")
        put("dns.zeta2", float(a["zeta"][1]), "{:.2f}")
        for p, z in zip(a["sf_orders"], a["zeta"]):
            put(f"dns.zeta.{int(p)}", float(z), "{:.2f}")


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
    put(f"{p}.skew", s["grad_skewness"], "{:.2f}")
    put(f"{p}.flat", s["grad_flatness"], "{:.1f}")
    put(f"{p}.wall", s["walltime"], "{:.0f}")
    put(f"{p}.amp", s.get("shock_amp"), "{:.4f}")
    put(f"{p}.corramp", s.get("corr_coef_amp"), "{:.2f}")
    put(f"{p}.theta", s.get("theta_ratio"), "{:.3f}")
    put(f"{p}.thetaeff", s.get("theta_eff"), "{:.3f}")
    put(f"{p}.thetaeffstd", s.get("theta_eff_std"), "{:.3f}")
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
    put(f"{p}.keblock", 100 * s["ke_block_err"], "{:.1f}")
    put(f"{p}.gradvar", s["grad_variance_ratio"], "{:.2f}")
    put(f"{p}.tv", s["total_variation_ratio"], "{:.2f}")
    put(f"{p}.skewref", s["grad_skewness_ref"], "{:.2f}")
    put(f"{p}.flatref", s["grad_flatness_ref"], "{:.1f}")


def numbers_les():
    les = load_json("les")
    if not les:
        return {}
    for name, s in les.items():
        les_numbers(name, s)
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
    return les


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
    return th, ss


def numbers_sync():
    s = load_json("sync")
    if not s:
        return
    for tag, v in s.items():
        put_sci(f"sync.{tag}.final", v["dist_final"] / v["urms"])
        put_sci(f"sync.{tag}.initial", v["dist_initial"] / v["urms"])
        put_sci(f"sync.{tag}.at100", v["dist_100"] / v["urms"])
        if v.get("t_1pct") is not None:
            put(f"sync.{tag}.t1pct", v["t_1pct"], "{:.0f}")


# ---------------------------------------------------------------------------
# tables
# ---------------------------------------------------------------------------
def table_les_baseline():
    """A posteriori metrics of the twelve baseline LES (project items 5 and 6)."""
    lines = [r"\begin{tabular}{llcccccccc}", r"\toprule",
             r"Numerics & Closure & $k^R/k^R_{\rm DNS}$ & $e_u$ & $\rho$ & $e_E$ & $\varepsilon_{\rm sgs}/\varepsilon_{\rm in}$ & "
             r"$\varepsilon_\nu/\varepsilon_{\rm in}$ & $S_3$ & Coefficient \\", r"\midrule"]
    for tag, lab in (("fd2ab2", "2nd order, AB2"), ("fd4rk4", "4th order, RK4")):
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
                   cell(f"{p}.sgsfrac") + r"\,\%" if f"{p}.sgsfrac" in NUM else "--",
                   cell(f"{p}.viscfrac") + r"\,\%" if f"{p}.viscfrac" in NUM else "--", cell(f"{p}.skew"), coef]
            lines.append(" & ".join(row) + r" \\")
        if tag == "fd2ab2":
            lines.append(r"\midrule")
    lines += [r"\bottomrule", r"\end{tabular}"]
    write_table("table_les_baseline", lines)


def table_numerics():
    """Effect of scheme order, SGS stencil and test filter at N = 512."""
    lines = [r"\begin{tabular}{llccccc}", r"\toprule",
             r"Discretisation & SGS stencil / test filter & Closure & $e_u$ & $e_E$ & $k^R/k^R_{\rm DNS}$ & Coefficient \\", r"\midrule"]

    def rows(entries):
        for disc, variant, model, run in entries:
            if f"{run}.err" not in NUM and f"{run}.tdiv" not in NUM:
                continue
            if f"{run}.tdiv" in NUM:
                lines.append(f"{disc} & {variant} & {MODEL_NAME[model]} & \\multicolumn{{4}}{{c}}{{diverges at $t={NUM[f'{run}.tdiv']}$}} \\\\")
                continue
            coef = "--"
            if model in ("dsmag", "dgrad"):
                coef = NUM.get(f"{run}.coef", "--")
            elif model == "dwl":
                coef = f"${NUM[f'{run}.coefp']}\\times10^{{-2}}$" if f"{run}.coefp" in NUM else "--"
            lines.append(f"{disc} & {variant} & {MODEL_NAME[model]} & {NUM[f'{run}.err']} & {NUM[f'{run}.spec']} & {NUM[f'{run}.keratio']} & {coef} \\\\")

    orders = (("fd2rk4", "2nd order"), ("fd4rk4", "4th order"), ("fd6rk4", "6th order"))
    for model in ("none", "dsmag", "dwl", "dgrad"):
        ent = []
        for tag, lab in orders:
            ent.append((lab, "wide" if model != "none" else "--", model, f"les{N_LES}_{tag}_{model}"))
            if model != "none":
                ent.append((lab, "compact", model, f"les{N_LES}_{tag}_{model}_stag"))
        if model in ("none", "dsmag", "dwl"):
            ent.append(("Fourier", "spectral" + (", cut-off" if model != "none" else ""), model, f"les{N_LES}_specrk4_{model}"))
        if model == "dsmag":
            ent.append(("Fourier", "spectral, trapezoid", model, f"les{N_LES}_specrk4_dsmag_trap"))
        rows(ent)
        lines.append(r"\midrule")
    ent = []
    for model in ("dsmag", "dwl", "dgrad"):
        ent.append(("4th order", "wide, Simpson ($\\alpha=2$)", model, f"les{N_LES}_fd4rk4_{model}_simp"))
        ent.append(("4th order", "wide, trapezoid ($\\alpha=\\sqrt6$)", model, f"les{N_LES}_fd4rk4_{model}_trap6"))
    rows(ent)
    lines.append(r"\midrule")
    ent = []
    for model in ("none", "dsmag"):
        for form, lab in (("div", "divergence form"), ("adv", "advective form")):
            ent.append(("4th order", lab, model, f"les{N_LES}_fd4rk4_{model}_{form}"))
    rows(ent)
    lines += [r"\bottomrule", r"\end{tabular}"]
    write_table("table_numerics", lines)


def table_shock(les, th, ss):
    """Dynamic coefficients: single-shock theory, single-shock experiment and turbulent LES."""
    if not th or not ss:
        return
    lines = [r"\begin{tabular}{llcccccc}", r"\toprule",
             r" & & \multicolumn{2}{c}{Theory} & \multicolumn{2}{c}{Single-shock LES} & \multicolumn{2}{c}{Turbulent LES} \\",
             r"\cmidrule(lr){3-4}\cmidrule(lr){5-6}\cmidrule(lr){7-8}",
             r"Scheme & Test filter & step & fixed point & wide & compact & wide & compact \\", r"\midrule"]
    filt = (("trap", r"trapezoid, $\alpha=2$", ""), ("simp", r"Simpson, $\alpha=2$", "_simp"), ("trap6", r"trapezoid, $\alpha=\sqrt6$", "_trap6"))
    lines.append(r"\multicolumn{8}{l}{\emph{Dynamic Smagorinsky,} $C_s^2$} \\")
    for order in (2, 4, 6):
        for ftag, flab, suffix in filt:
            key = f"fd{order}_{ftag}"
            wide = cell(f"les{N_LES}_fd{order}rk4_dsmag{suffix}.coef")
            comp = cell(f"les{N_LES}_fd{order}rk4_dsmag_stag.coef") if ftag == "trap" else "--"
            lines.append(f"{'%d%s order' % (order, 'nd' if order == 2 else 'th')} & {flab} & {cell(f'shock.{key}.step')} & {cell(f'shock.{key}.cs2')} & "
                         f"{cell(f'ss.dsmag_{key}.coef')} & {cell(f'ss.dsmag_{key}_stag.coef')} & {wide} & {comp} \\\\")
    lines.append(r"\midrule")
    lines.append(r"\multicolumn{8}{l}{\emph{Dynamic mixed,} $C$} \\")
    for order in (2, 4, 6):
        key = f"fd{order}_trap"
        lines.append(f"{'%d%s order' % (order, 'nd' if order == 2 else 'th')} & trapezoid, $\\alpha=2$ & -- & {cell(f'shock.{key}.cmix')} & "
                     f"{cell(f'ss.dgrad_{key}.coef')} & {cell(f'ss.dgrad_{key}_stag.coef')} & {cell(f'les{N_LES}_fd{order}rk4_dgrad.coef')} & "
                     f"{cell(f'les{N_LES}_fd{order}rk4_dgrad_stag.coef')} \\\\")
    lines.append(r"\midrule")
    lines.append(r"\multicolumn{8}{l}{\emph{Dynamic Wong--Lilly,} $\theta=C_{\rm WL}\Delta^{4/3}/(a h)$} \\")
    for order in (2, 4, 6):
        for ftag, flab, suffix in filt:
            if ftag != "trap" and order != 4:
                continue
            key = f"fd{order}_{ftag}"
            wide = cell(f"les{N_LES}_fd{order}rk4_dwl{suffix}.theta")
            comp = cell(f"les{N_LES}_fd{order}rk4_dwl_stag.theta") if ftag == "trap" else "--"
            lines.append(f"{'%d%s order' % (order, 'nd' if order == 2 else 'th')} & {flab} & -- & {cell(f'shock.{key}.theta')} & "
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
                                             ("transfer", r"transfer $\Pi$"))):
            vals = [cell(f"ap.{case}.{N_LES}.corr.{level}.{m}") for m in ("smag", "wl", "grad", "mixed")]
            lines.append(f"{lab if j == 0 else ''} & {name} & " + " & ".join(vals) + r" \\")
        if case == "box_fd4":
            lines.append(r"\midrule")
    lines += [r"\bottomrule", r"\end{tabular}"]
    write_table("table_apriori", lines)


def table_sweep():
    lines = [r"\begin{tabular}{l" + "c" * len(SWEEP_N) + "}", r"\toprule",
             "Closure & " + " & ".join(f"$N={n}$" for n in SWEEP_N) + r" \\", r"\midrule"]
    for model in MODELS + ("weno5",):
        vals = []
        for n in SWEEP_N:
            run = f"les{n}_weno5_none" if model == "weno5" else f"les{n}_fd4rk4_{model}"
            vals.append(cell(f"{run}.err"))
        lines.append(MODEL_NAME[model] + " & " + " & ".join(vals) + r" \\")
    lines += [r"\bottomrule", r"\end{tabular}"]
    write_table("table_sweep", lines)


def table_beta():
    dns = load_json("dns") or {}
    lines = [r"\begin{tabular}{lcccccccc}", r"\toprule",
             r"$\beta$ & $-1+2\beta/3$ & DNS slope & $10^{5}\varepsilon_{\rm in}$ & $10^{4}k$ & "
             r"$e_u$ (none) & $e_u$ (DS) & $e_u$ (DWL) & $C_s^2$ (DS) \\", r"\midrule"]
    for tag, beta in (("b050", -0.5), ("", -0.75), ("b100", -1.0), ("b150", -1.5)):
        name = f"dns_fd4_{tag}" if tag else "dns_fd4"
        suffix = f"_{tag}" if tag else ""
        if name not in dns:
            continue
        theory = max(-1.0 + 2.0 * beta / 3.0, -2.0)
        row = [f"${beta:g}$", f"${theory:.2f}$", f"${NUM.get(name + '.slope8_128', '--')}$", NUM.get(name + ".epsin5", "--"),
               NUM.get(name + ".ke4", "--"), cell(f"les{N_LES}_fd4rk4_none{suffix}.err"), cell(f"les{N_LES}_fd4rk4_dsmag{suffix}.err"),
               cell(f"les{N_LES}_fd4rk4_dwl{suffix}.err"), cell(f"les{N_LES}_fd4rk4_dsmag{suffix}.coef")]
        lines.append(" & ".join(row) + r" \\")
    lines += [r"\bottomrule", r"\end{tabular}"]
    write_table("table_beta", lines)


def table_dns():
    dns = load_json("dns") or {}
    if "dns_fd4" not in dns:
        return
    rows = (
        (r"Kinetic energy $k=\tfrac12\langle u^2\rangle$", r"$\val{dns_fd4.ke4}\times10^{-4}$"),
        (r"Energy injection rate $\varepsilon_{\rm in}$", r"$\val{dns_fd4.epsin5}\times10^{-5}$"),
        (r"Viscous dissipation rate $\varepsilon=\nu\langle u_x^2\rangle$", r"$\val{dns_fd4.eps5}\times10^{-5}$"),
        (r"Root-mean-square velocity $u_{\rm rms}$", r"$\val{dns_fd4.urms}$"),
        (r"Maximum velocity $|u|_{\max}$", r"$\val{dns_fd4.umax}$"),
        (r"Integral scale $L=\pi E(0^+)\ldots$", ""),
    )
    del rows  # the table is short enough to be written directly in the manuscript


def write_numbers():
    GEN.mkdir(parents=True, exist_ok=True)
    lines = ["% Generated by experiments/make_tables.py -- do not edit."]
    for key in sorted(NUM):
        lines.append(f"\\expandafter\\def\\csname burg@{key}\\endcsname{{{NUM[key]}}}")
    (GEN / "numbers.tex").write_text("\n".join(lines) + "\n")
    print(f"{len(NUM)} numbers written to {GEN / 'numbers.tex'}")


def main():
    numbers_verification()
    numbers_dns()
    numbers_apriori()
    les = numbers_les()
    th, ss = numbers_shock()
    numbers_sync()
    table_les_baseline()
    table_numerics()
    table_shock(les, th, ss)
    table_apriori()
    table_sweep()
    table_beta()
    write_numbers()


if __name__ == "__main__":
    main()
