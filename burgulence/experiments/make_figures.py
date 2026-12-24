#!/usr/bin/env python
"""Figures of the paper, drawn from ``results/processed``.

Usage
-----
    python experiments/make_figures.py [NAME ...]

Without arguments every figure whose data are available is produced; the
output goes to ``paper/figures`` (PDF for LaTeX and PNG for inspection).
"""
from __future__ import annotations

import sys

import numpy as np

from common import (BLUES, FIG, GRID, INK, INK2, MODELS, N_DNS, N_LES, SHORT, STYLE, SWEEP_N, T0, T1, load_json,
                    load_npz, model_line, panel_label, savefig, seed_tag, setup_matplotlib)

plt = setup_matplotlib()
from matplotlib.lines import Line2D  # noqa: E402
from matplotlib.ticker import LogLocator, MaxNLocator, NullFormatter, NullLocator  # noqa: E402

WIDTH = 6.5  # text width of the manuscript in inches

# colours of discretisations (a second family of entities, used in the
# verification and scheme-comparison figures only)
SCHEME = {
    "fd2":  dict(color="#257de0", marker="o", ls="-", label="2nd order"),
    "fd4":  dict(color="#f47230", marker="s", ls=(0, (5, 1.5)), label="4th order"),
    "fd6":  dict(color="#00b894", marker="^", ls=(0, (3, 1, 1, 1)), label="6th order"),
    "spec": dict(color="#f2a600", marker="D", ls=(0, (1, 1)), label="Fourier"),
}
TIME = {
    "euler": dict(color="#257de0", marker="o", label="Euler"),
    "ab2":   dict(color="#f47230", marker="s", label="AB2"),
    "rk2":   dict(color="#00b894", marker="^", label="RK2"),
    "rk3":   dict(color="#f2a600", marker="D", label="RK3"),
    "rk4":   dict(color="#ee7fac", marker="v", label="RK4"),
}
RING = dict(markeredgecolor="white", markeredgewidth=0.6)


def ref_slope(ax, x0, x1, y0, slope, text, dy=1.0, **kw):
    """Dashed reference power law with a label (secondary ink)."""
    x = np.array([x0, x1])
    y = y0 * (x / x0) ** slope
    ax.plot(x, y, color=INK2, lw=0.9, ls=(0, (4, 3)), zorder=1.5)
    opts = dict(color=INK2, fontsize=7, ha="left", va="bottom")
    opts.update(kw)
    ax.text(x1, y[1] * dy, text, **opts)


def log_minor(ax, axis="both"):
    for a in ((ax.xaxis, ax.yaxis) if axis == "both" else ((ax.xaxis,) if axis == "x" else (ax.yaxis,))):
        a.set_minor_locator(LogLocator(base=10.0, subs=np.arange(2, 10) * 0.1, numticks=100))
        a.set_minor_formatter(NullFormatter())


# ===========================================================================
# verification
# ===========================================================================
def fig_moin():
    d = load_npz("verification")
    if d is None:
        return
    fig, axes = plt.subplots(1, 2, figsize=(WIDTH, 2.55), gridspec_kw=dict(width_ratios=[1.45, 1.0], wspace=0.28))
    ax = axes[0]
    times = d["moin_times"]
    for j, t in enumerate(times):
        ax.plot(d["moin_xf"], d["moin_exact"][j], color=INK, lw=0.9, zorder=2)
    ax.plot(d["moin_x"], d["moin_u_fd2_ab2"].T, ls="none", marker="o", ms=4.2, color=SCHEME["fd2"]["color"], **RING, zorder=3)
    ax.plot(d["moin_x"], d["moin_u_fd4_rk4"].T, ls="none", marker="s", ms=3.0, color=SCHEME["fd4"]["color"], **RING, zorder=4)
    handles = [Line2D([], [], color=INK, lw=0.9, label="Exact (Cole\u2013Hopf)"),
               Line2D([], [], ls="none", marker="o", ms=4.2, color=SCHEME["fd2"]["color"], **RING, label="2nd order, AB2"),
               Line2D([], [], ls="none", marker="s", ms=3.0, color=SCHEME["fd4"]["color"], **RING, label="4th order, RK4")]
    ax.legend(handles=handles, loc="lower left")
    ax.set_xlabel("$x$")
    ax.set_ylabel("$u(x,t)$")
    ax.set_xlim(0, 2 * np.pi)
    ax.set_ylim(-11.5, 12.0)
    ax.annotate("", xy=(2.42, 0.7), xytext=(2.42, 10.6), arrowprops=dict(arrowstyle="->", color=INK2, lw=0.7), zorder=5)
    ax.text(2.30, 10.9, "$t=0.1,\\ 0.2,\\ 0.4,\\ 0.6,\\ 1$", color=INK2, fontsize=7, ha="right", va="center")
    ax.set_xticks([0, np.pi / 2, np.pi, 3 * np.pi / 2, 2 * np.pi])
    ax.set_xticklabels(["0", r"$\pi/2$", r"$\pi$", r"$3\pi/2$", r"$2\pi$"])
    panel_label(ax, "(a)")

    ax = axes[1]
    labels = {"fd2_ab2": ("2nd order, AB2", SCHEME["fd2"]), "fd4_rk4": ("4th order, RK4", SCHEME["fd4"]),
              "fd6_rk4": ("6th order, RK4", SCHEME["fd6"]), "spec_rk4": ("Fourier, RK4", SCHEME["spec"])}
    for tag, (lab, st) in labels.items():
        ax.semilogy(times, d[f"moin_err_{tag}"], color=st["color"], marker=st["marker"], ls=st["ls"], label=lab, **RING)
    ax.set_xlabel("$t$")
    ax.set_ylabel(r"$\max_i |u_i - u_{\rm exact}(x_i)|$")
    ax.legend(loc="lower left", fontsize=7)
    ax.set_ylim(2e-7, 1.0)
    log_minor(ax, "y")
    panel_label(ax, "(b)")
    savefig(fig, "verif_moin")


def fig_convergence():
    d = load_npz("verification")
    if d is None:
        return
    fig, axes = plt.subplots(1, 3, figsize=(WIDTH, 2.3), gridspec_kw=dict(wspace=0.52, width_ratios=[1.0, 1.15, 0.85]))
    ax = axes[0]
    n = d["conv_n"]
    for tag, st in SCHEME.items():
        ax.loglog(n, d[f"conv_space_{tag}"], color=st["color"], marker=st["marker"], ls=st["ls"], label=st["label"], **RING)
    for tag, p in (("fd2", 2), ("fd4", 4), ("fd6", 6)):
        y = d[f"conv_space_{tag}"][-1] * 0.3
        xx = np.array([128.0, 512.0])
        ax.loglog(xx, y * (xx / 512.0) ** (-p), color=INK2, lw=0.9, ls=(0, (4, 3)), zorder=1.5)
        ax.text(590, y, f"$N^{{-{p}}}$", color=INK2, fontsize=7, ha="left", va="center")
    ax.set_xlabel("$N$")
    ax.set_ylabel("max. error at $t=0.2$")
    ax.set_xscale("log", base=2)
    ax.set_xticks(n)
    ax.set_xticklabels([str(int(v)) for v in n])
    ax.set_xlim(13, 1500)
    ax.set_ylim(1e-13, 5)
    ax.legend(loc="lower left", fontsize=7, handlelength=2.2)
    panel_label(ax, "(a)")

    ax = axes[1]
    dt = d["conv_dt"]
    off = {"euler": 1.0, "ab2": 1.9, "rk2": 0.55, "rk3": 1.0, "rk4": 1.0}
    for tag, st in TIME.items():
        ax.loglog(dt, d[f"conv_time_{tag}"], color=st["color"], marker=st["marker"], **RING)
        ax.text(dt[0] * 1.25, d[f"conv_time_{tag}"][0] * off[tag], st["label"], color=INK, fontsize=7, ha="left", va="center")
    for tag, p in (("euler", 1), ("ab2", 2), ("rk3", 3), ("rk4", 4)):
        y = d[f"conv_time_{tag}"][4] * (0.3 if tag != "ab2" else 3.5)
        xx = np.array([dt[4], dt[2]])
        ax.loglog(xx, y * (xx / dt[4]) ** p, color=INK2, lw=0.9, ls=(0, (4, 3)), zorder=1.5)
        ax.text(dt[4] * 0.82, y, rf"$\Delta t^{p}$", color=INK2, fontsize=7, ha="right", va="center")
    ax.set_xlabel(r"$\Delta t$")
    ax.set_ylabel("time-integration error at $t=0.1$")
    ax.set_xlim(1.6e-5, 3.2e-3)
    ax.set_ylim(1e-14, 1.0)
    log_minor(ax, "x")
    panel_label(ax, "(b)")

    ax = axes[2]
    ax.loglog(d["cons_dt"], d["cons_drift"], color=INK, marker="o", **RING)
    # guide lines: fifth power at the large steps, fourth power (the asymptotic order of RK4) at the small ones
    dts, drift = np.asarray(d["cons_dt"]), np.asarray(d["cons_drift"])
    xx = np.array([dts[2], dts[0]])
    ax.loglog(xx, 0.3 * drift[0] * (xx / dts[0]) ** 5, color=INK2, lw=0.9, ls=(0, (4, 3)))
    ax.text(dts[1], 0.12 * drift[1], r"$\Delta t^{5}$", color=INK2, fontsize=7, ha="left", va="top")
    xx = np.array([dts[-1], dts[-3]])
    ax.loglog(xx, 3.0 * drift[-1] * (xx / dts[-1]) ** 4, color=INK2, lw=0.9, ls=(0, (1, 1.5)))
    ax.text(dts[-2], 9.0 * drift[-2], r"$\Delta t^{4}$", color=INK2, fontsize=7, ha="right", va="bottom")
    ax.set_xlabel(r"$10^{3}\,\Delta t$")
    ax.set_ylabel("energy error, $\\max_t|E/E_0-1|$")
    ax.set_xticks(dts)
    ax.set_xticklabels([f"{1e3 * v:g}" for v in dts])
    ax.xaxis.set_minor_locator(NullLocator())
    ax.set_xlim(0.8 * dts.min(), 1.25 * dts.max())
    panel_label(ax, "(c)")
    savefig(fig, "verif_convergence")


def fig_conservation():
    d = load_npz("verification")
    if d is None:
        return
    fig, axes = plt.subplots(1, 2, figsize=(WIDTH, 2.45), gridspec_kw=dict(wspace=0.3))
    ax = axes[0]
    forms = {"skew": dict(color="#00b894", ls="-", label="Conservative form"),
             "div": dict(color="#257de0", ls=(0, (5, 1.5)), label="Divergence form"),
             "adv": dict(color="#f47230", ls=(0, (1, 1)), label="Advective form")}
    for conv, st in forms.items():
        t, ke = d[f"cons_t_{conv}4"], d[f"cons_ke_{conv}4"]
        ax.semilogy(t, ke, **st)
    ax.semilogy(d["cons_t_weno5"], d["cons_ke_weno5"], color="#ec4647", ls=(0, (4, 1, 1, 1, 1, 1)), label="WENO5")
    t = d["cons_t_weno5"]
    saw = (np.pi**2 / (6.0 * (1.0 + t) ** 2)) / 0.25
    ax.semilogy(t[t > 3], saw[t > 3], color=INK2, lw=0.9, ls=(0, (4, 3)))
    ax.text(5.4, 0.2, "sawtooth asymptote,\n" + r"$E=\pi^2/[6(1+t)^2]$", color=INK2, fontsize=7, ha="left", va="bottom")
    ax.axvline(1.0, color=INK2, lw=0.6)
    ax.text(1.12, 4.5e-2, "shock forms", color=INK2, fontsize=7, rotation=90, va="bottom", ha="left")
    ax.set_ylim(3e-2, 30)
    ax.set_xlim(0, 10)
    ax.set_xlabel("$t$")
    ax.set_ylabel("$E(t)/E(0)$")
    ax.legend(loc="upper right", fontsize=7)
    panel_label(ax, "(a)")

    ax = axes[1]
    for order, tag in ((2, "fd2"), (4, "fd4"), (6, "fd6")):
        st = SCHEME[tag]
        ax.semilogy(d[f"cons_t_skew{order}"][1:], np.maximum(np.abs(d[f"cons_ke_skew{order}"][1:] - 1.0), 1e-17),
                    color=st["color"], ls=st["ls"], label=st["label"])
    ax.set_xlabel("$t$")
    ax.set_ylabel("$|E(t)/E(0)-1|$, conservative form")
    ax.set_xlim(0, 10)
    ax.set_ylim(1e-16, 1e-9)
    ax.legend(loc="lower right", fontsize=7)
    panel_label(ax, "(b)")
    savefig(fig, "verif_conservation")


def fig_forcing():
    d = load_npz("verification")
    if d is None:
        return
    fig, axes = plt.subplots(1, 2, figsize=(WIDTH, 2.35), gridspec_kw=dict(wspace=0.3))
    ax = axes[0]
    k = d["forcing_k"][1:-1]
    ax.loglog(k, d["forcing_measured"][1:-1], color="#257de0", lw=1.0, label=f"sample variance ({int(d['forcing_nsamp'])} steps)")
    ax.loglog(k, d["forcing_theory"][1:-1], color=INK, lw=0.9, ls=(0, (4, 3)), label=r"$(2D/\Delta t)\,k^{\beta}$")
    ax.set_xlabel("$k$")
    ax.set_ylabel(r"$\langle|\hat\eta_k|^2\rangle$")
    ax.legend(loc="upper right")
    panel_label(ax, "(a)")

    ax = axes[1]
    ax.plot(d["forcing_x8192"], d["forcing_f8192"], color="#c2c2c2", lw=0.4, label="$N=8192$", rasterized=True)
    ax.plot(d["forcing_x8192"][::16], d["forcing_f8192_filtered"], color=INK, lw=1.1, label="$N=8192$, truncated to 256 modes")
    ax.plot(d["forcing_x512"][::4], d["forcing_f512"][::4], ls="none", marker="o", ms=2.6, color="#f47230",
            markeredgecolor="white", markeredgewidth=0.3, label="$N=512$ (same seed)")
    ax.set_xlim(2.0, 3.0)
    lim = 1.25 * np.abs(d["forcing_f512"]).max()
    ax.set_ylim(-2.2 * lim, 2.2 * lim)
    ax.set_xlabel("$x$")
    ax.set_ylabel(r"$\eta(x,t_1)$")
    ax.legend(loc="upper right", fontsize=7)
    panel_label(ax, "(b)")
    savefig(fig, "verif_forcing")


# ===========================================================================
# DNS
# ===========================================================================
def fig_dns_fields():
    d = load_npz("dns_fd4")
    if d is None:
        return
    from matplotlib.colors import LinearSegmentedColormap

    cmap = LinearSegmentedColormap.from_list("div", ["#0f4a96", "#257de0", "#9dc8f7", "#efefef", "#f6a9a9", "#ec4647", "#9c1f20"])
    fig = plt.figure(figsize=(WIDTH, 4.3))
    gs = fig.add_gridspec(2, 2, height_ratios=[1.25, 1.0], width_ratios=[2.2, 1.0], hspace=0.42, wspace=0.25)
    ax = fig.add_subplot(gs[0, :])
    vmax = 0.08
    im = ax.imshow(d["st_u"], origin="lower", aspect="auto", cmap=cmap, vmin=-vmax, vmax=vmax,
                   extent=[0, 2 * np.pi, d["st_t"][0], d["st_t"][-1]], interpolation="nearest", rasterized=True)
    ax.grid(False)
    ax.set_xlabel("$x$")
    ax.set_ylabel("$t$")
    ax.set_xticks([0, np.pi / 2, np.pi, 3 * np.pi / 2, 2 * np.pi])
    ax.set_xticklabels(["0", r"$\pi/2$", r"$\pi$", r"$3\pi/2$", r"$2\pi$"])
    cb = fig.colorbar(im, ax=ax, pad=0.015, aspect=18)
    cb.set_label("$u$")
    cb.outline.set_visible(False)
    panel_label(ax, "(a)")

    ax = fig.add_subplot(gs[1, 0])
    x, u = d["x"], d["u_final"]
    ax.plot(x, u, color=INK, lw=0.8, rasterized=True)
    ax.set_xlim(0, 2 * np.pi)
    ax.set_xticks([0, np.pi / 2, np.pi, 3 * np.pi / 2, 2 * np.pi])
    ax.set_xticklabels(["0", r"$\pi/2$", r"$\pi$", r"$3\pi/2$", r"$2\pi$"])
    ax.set_xlabel("$x$")
    ax.set_ylabel("$u(x, t=200)$")
    panel_label(ax, "(b)")

    # zoom on the strongest shock, with the truncated field
    from burgulence.filters import filter_cutoff

    ux = np.gradient(u, x)
    i0 = int(np.argmin(ux))
    half = 0.11
    xc = x[i0]
    ax.axvspan(xc - half, xc + half, color="#efefef", zorder=0)
    ax2 = fig.add_subplot(gs[1, 1])
    sel = (x > xc - half) & (x < xc + half)
    ax2.plot(x[sel], u[sel], color=INK, lw=0.9, label="DNS, $N=8192$")
    ub = filter_cutoff(u, N_LES)
    xb = np.arange(N_LES) * 2 * np.pi / N_LES
    selb = (xb > xc - half) & (xb < xc + half)
    ax2.plot(xb[selb], ub[selb], color="#257de0", lw=0.9, marker="o", ms=3.0, **RING, label="truncated to $N=512$")
    ax2.set_xlim(xc - half, xc + half)
    lo, hi = u[sel].min(), u[sel].max()
    ax2.set_ylim(lo - 0.06 * (hi - lo), hi + 0.42 * (hi - lo))
    ax2.set_xlabel("$x$")
    ax2.legend(loc="upper right", fontsize=7, handlelength=1.8)
    panel_label(ax2, "(c)")
    savefig(fig, "dns_fields")


def fig_dns_timeseries():
    js = load_json("dns")
    fig, axes = plt.subplots(1, 2, figsize=(WIDTH, 2.3), gridspec_kw=dict(wspace=0.3))
    found = False
    # the reference realisation (seed 1) is drawn last, in ink; the other realisations are context
    for seed in (4, 3, 2, 1):
        d = load_npz(f"dns_fd4{seed_tag(seed)}")
        if d is None:
            continue
        found = True
        ref = seed == 1
        style = dict(color=INK if ref else BLUES[1], lw=1.2 if ref else 0.8, zorder=3 if ref else 2,
                     label="reference realisation" if ref else ("other realisations" if seed == 2 else None))
        axes[0].plot(d["t_block"], d["ke_block"] * 1e4, **style)
        tb, eb = d["t"], d["eps_visc"]
        nb = (tb.size - 1) // 10
        axes[1].plot(tb[1:1 + 10 * nb].reshape(nb, 10).mean(axis=1), eb[1:1 + 10 * nb].reshape(nb, 10).mean(axis=1) * 1e5,
                     **style)
    if not found:
        plt.close(fig)
        return
    eps_in = js["dns_fd4"]["eps_in"]
    axes[1].axhline(eps_in * 1e5, color=INK2, lw=0.9, ls=(0, (4, 3)), zorder=4)
    axes[1].text(3, eps_in * 1e5 + 0.25, r"$\varepsilon_{\rm in}$", color=INK2, fontsize=8, ha="left", va="bottom")
    for ax in axes:
        ax.axvspan(T0, T1, color="#f4f4f4", zorder=0)
        ax.set_xlim(0, 200)
        ax.set_xlabel("$t$")
    axes[0].text(150, 0.25, "averaging window", color=INK2, fontsize=7, ha="center")
    axes[0].set_ylabel(r"$10^{4}\,K$")
    axes[1].set_ylabel(r"$10^{5}\,\varepsilon$")
    axes[0].set_ylim(0, None)
    axes[1].set_ylim(0, None)
    handles, labels = axes[1].get_legend_handles_labels()
    order = sorted(range(len(labels)), key=lambda i: labels[i] != "reference realisation")
    axes[1].legend([handles[i] for i in order], [labels[i] for i in order], loc="lower right", fontsize=7)
    panel_label(axes[0], "(a)")
    panel_label(axes[1], "(b)")
    savefig(fig, "dns_timeseries")


def _mean_dns(key, seeds=(1, 2, 3, 4)):
    vals = []
    for s in seeds:
        d = load_npz(f"dns_fd4{seed_tag(s)}")
        if d is not None:
            vals.append(d[key])
    return np.mean(vals, axis=0), len(vals)


def fig_dns_spectrum():
    d = load_npz("dns_fd4")
    if d is None:
        return
    from burgulence import diagnostics as dg

    k = d["k"]
    e, nseed = _mean_dns("E")
    nu, D, beta = 1e-5, 1e-6, -0.75
    fig, axes = plt.subplots(1, 3, figsize=(WIDTH, 2.45), gridspec_kw=dict(wspace=0.5))
    ax = axes[0]
    ax.loglog(k[1:-1], e[1:-1], color=INK, lw=1.1)
    kk = np.array([6.0, 150.0])
    ax.loglog(kk, 3.5e-5 * (kk / 6.0) ** -1.5, color=INK2, lw=0.9, ls=(0, (4, 3)))
    ax.text(40, 4.0e-6, "$k^{-3/2}$", color=INK2, fontsize=7.5, ha="left", va="bottom")
    kk = np.array([200.0, 4000.0])
    ax.loglog(kk, 0.35 * D * kk ** (beta - 2) / (2 * nu), color=INK2, lw=0.9, ls=(0, (1, 1.5)))
    ax.text(170, 2.5e-10, r"$\propto k^{\beta-2}$", color=INK2, fontsize=7.5, ha="right", va="center")
    for n in (64, 512, 2048):
        ax.axvline(n // 2, color=GRID, lw=0.8, zorder=0)
        ax.text(n // 2 * 0.93, 1.5e-12, f"$N={n}$", color=INK2, fontsize=6.5, rotation=90, ha="right", va="bottom")
    ax.set_xlabel("$k$")
    ax.set_ylabel("$E(k)$")
    ax.set_xlim(1, 4096)
    ax.set_ylim(1e-12, 2e-4)
    log_minor(ax)
    panel_label(ax, "(a)")

    ax = axes[1]
    for seed, col in zip((1, 2, 3, 4), BLUES[0:4]):
        ds = load_npz(f"dns_fd4{seed_tag(seed)}")
        if ds is not None:
            ax.semilogx(k[1:-1], ds["E"][1:-1] * k[1:-1] ** 1.5 * 1e4, color=col, lw=0.5, zorder=1.5)
    ax.semilogx(k[1:-1], e[1:-1] * k[1:-1] ** 1.5 * 1e4, color=INK, lw=1.1)
    ax.set_xlabel("$k$")
    ax.set_ylabel(r"$10^{4}\,k^{3/2}E(k)$")
    ax.set_xlim(1, 4096)
    ax.set_ylim(0, 1.6)
    log_minor(ax, "x")
    panel_label(ax, "(b)")

    ax = axes[2]
    ls = dg.local_slope(k[1:-1], e[1:-1], 0.2)
    ax.semilogx(k[3:-1], ls[2:], color=INK, lw=1.1)
    for val, lab, xpos, ha in ((-1.5, "$-3/2$", 3800, "right"), (-2.0, "$-2$", 3800, "right"), (-2.75, r"$\beta-2$", 3.5, "left")):
        ax.axhline(val, color=INK2, lw=0.9, ls=(0, (4, 3)), zorder=1.5)
        ax.text(xpos, val + 0.04, lab, color=INK2, fontsize=7, ha=ha, va="bottom")
    ax.set_xlabel("$k$")
    ax.set_ylabel(r"local slope ${\rm d}\ln E/{\rm d}\ln k$")
    ax.set_xlim(1, 4096)
    ax.set_ylim(-3.4, -0.8)
    log_minor(ax, "x")
    panel_label(ax, "(c)")
    savefig(fig, "dns_spectrum")


def fig_dns_budget():
    d = load_npz("dns_fd4")
    js = load_json("dns")
    if d is None:
        return
    k = d["k"]
    flux, n1 = _mean_dns("flux")
    diss, _ = _mean_dns("cum_diss")
    e, _ = _mean_dns("E")
    cin = d["cum_in"]
    eps = js["dns_fd4"]["eps_in"]
    fig, axes = plt.subplots(1, 2, figsize=(WIDTH, 2.45), gridspec_kw=dict(wspace=0.3))
    ax = axes[0]
    ax.semilogx(k[1:], cin[1:] / eps, color="#257de0", ls="-", label=r"injection $\sum_{k'\leq k}F(k')$")
    ax.semilogx(k[1:], diss[1:] / eps, color="#f47230", ls=(0, (5, 1.5)), label=r"dissipation $2\nu\sum_{k'\leq k}k'^2E$")
    ax.semilogx(k[1:], flux[1:] / eps, color=INK, lw=1.1, label=r"flux $\Pi(k)$")
    ax.semilogx(k[1:], (cin[1:] - diss[1:]) / eps, color="#00b894", ls=(0, (1, 1)), lw=1.6, label="injection $-$ dissipation")
    ax.set_xlabel("$k$")
    ax.set_ylabel(r"cumulative rate / $\varepsilon_{\rm in}$")
    ax.set_xlim(1, 4096)
    ax.set_ylim(0, 1.05)
    ax.legend(loc="upper left", fontsize=7)
    log_minor(ax, "x")
    panel_label(ax, "(a)")

    ax = axes[1]
    sel = slice(2, -1)
    comp = e[sel] * k[sel] ** (5.0 / 3.0) / np.maximum(flux[sel], 1e-30) ** (2.0 / 3.0)
    good = flux[sel] > 0.02 * eps
    ax.loglog(k[sel][good], comp[good], color=INK, lw=1.1)
    ax.set_xlabel("$k$")
    ax.set_ylabel(r"$E(k)\,k^{5/3}\,\Pi(k)^{-2/3}$")
    ax.set_xlim(1, 4096)
    ax.set_ylim(0.01, 3)
    log_minor(ax)
    panel_label(ax, "(b)")
    savefig(fig, "dns_budget")


def fig_dns_structure():
    d = load_npz("dns_fd4")
    js = load_json("dns")
    if d is None or "sf" not in d:
        return
    from burgulence import diagnostics as dg

    ens = load_npz("dns_ensemble")
    if ens is None:
        return
    sf, s3, visc, forc = ens["sf"], ens["s3"], ens["khm_visc"], ens["khm_forc"]
    r = d["r"]
    orders = d["sf_orders"]
    urms = js["dns_fd4"]["urms"]
    fig, axes = plt.subplots(1, 3, figsize=(WIDTH, 2.5), gridspec_kw=dict(wspace=0.42))
    ax = axes[0]
    cols = ("#84b9f3", "#519ced", "#257de0", "#1b64be", "#0f4a96", "#0e3d7e")
    for i, p in enumerate(orders[:6]):
        ax.loglog(r, sf[i] / urms**p, color=cols[i], lw=1.1)
        ax.text(r[-1] * 1.12, sf[i][-1] / urms**p, f"$p={p}$", color=INK2, fontsize=6.5, va="center", ha="left")
    ax.axvspan(ens["zeta_range"][0], ens["zeta_range"][1], color="#f4f4f4", zorder=0)
    ax.set_xlabel("$r$")
    ax.set_ylabel(r"$S_p(r)/u_{\rm rms}^p$")
    ax.set_xlim(r[0], 2 * np.pi)
    log_minor(ax)
    panel_label(ax, "(a)")

    ax = axes[1]
    rlo, rhi = ens["zeta_range"]
    zeta = ens["zeta"]
    pp = np.linspace(0, 8.4, 200)
    ax.plot(pp, np.minimum(pp / 4.0, 1.0), color=INK2, lw=0.9, ls=(0, (4, 3)))
    ax.text(5.2, 1.03, r"$\min(-\beta p/3,\,1)$", color=INK2, fontsize=7, ha="left", va="bottom")
    ax.plot(orders, ens["zeta_lo"], ls="none", marker="^", color="#257de0", ms=4.5, mfc="white", mew=1.0,
            label=f"${rlo:.3f}<r<0.08$")
    ax.plot(orders, ens["zeta_hi"], ls="none", marker="v", color="#257de0", ms=4.5, mfc="white", mew=1.0,
            label=f"$0.08<r<{rhi:.1f}$")
    ax.plot(orders, zeta, ls="none", marker="o", color="#257de0", ms=5, label=f"${rlo:.3f}<r<{rhi:.1f}$", **RING)
    ax.legend(loc="lower right", fontsize=6.5, handletextpad=0.2, borderaxespad=0.3)
    ax.set_xlabel("$p$")
    ax.set_ylabel(r"$\zeta_p$")
    ax.set_xlim(0, 8.5)
    ax.set_ylim(0, 1.2)
    panel_label(ax, "(b)")

    ax = axes[2]
    ax.loglog(r, -s3, color=INK, lw=1.3, label=r"DNS")
    ax.loglog(r, -(visc + forc), color="#f47230", ls=(0, (5, 1.5)), lw=1.3, label="exact relation")
    ax.loglog(r, -forc, color="#00b894", ls=(0, (1, 1)), lw=1.2, label="forcing term")
    xx = np.array([8e-3, 0.5])
    ax.loglog(xx, 1.6e-8 * (xx / 8e-3) ** 0.75, color=INK2, lw=0.9, ls=(0, (4, 3)))
    ax.text(0.09, 4.0e-8, r"$r^{-\beta}$", color=INK2, fontsize=7.5, ha="left", va="top")
    ax.set_xlabel("$r$")
    ax.set_ylabel(r"$-\langle(\delta_r u)^3\rangle$")
    ax.set_xlim(r[0], np.pi)
    ax.set_ylim(3e-10, 2e-3)
    ax.legend(loc="upper left", fontsize=7, handlelength=2.2)
    log_minor(ax)
    panel_label(ax, "(c)")
    savefig(fig, "dns_structure")


def fig_dns_pdfs():
    d = load_npz("dns_ensemble")
    if d is None or "pdf" not in d:
        return
    fig, axes = plt.subplots(1, 2, figsize=(WIDTH, 2.5), gridspec_kw=dict(wspace=0.3))
    ax = axes[0]
    c = d["pdf_centres"]
    h = 2 * np.pi / N_DNS
    cols = ("#0e3d7e", "#1b64be", "#519ced", "#9dc8f7")
    for j, s in enumerate(d["pdf_seps"]):
        pdf = d["pdf"][j]
        m = pdf > 0
        ax.semilogy(c[m], pdf[m], color=cols[j], lw=1.1, label=f"$r={s * h:.2g}$")
    ax.semilogy(c, np.exp(-0.5 * c**2) / np.sqrt(2 * np.pi), color=INK2, lw=0.9, ls=(0, (4, 3)), label="Gaussian")
    ax.set_xlim(-24, 12)
    ax.set_ylim(1e-7, 2)
    ax.set_xlabel(r"$\delta_r u/\sigma_r$")
    ax.set_ylabel("probability density")
    ax.legend(loc="upper left", fontsize=7)
    panel_label(ax, "(a)")

    ax = axes[1]
    g = d["gpdf_centres"]
    m = d["gpdf_neg"] > 0
    ax.loglog(g[m], d["gpdf_neg"][m], color="#257de0", lw=1.2, label=r"$\xi<0$ (compression)")
    m = d["gpdf_pos"] > 0
    ax.loglog(g[m], d["gpdf_pos"][m], color="#f47230", ls=(0, (5, 1.5)), lw=1.2, label=r"$\xi>0$ (expansion)")
    xx = np.array([5.0, 40.0])
    ax.loglog(xx, 2.5e-3 * (xx / 5.0) ** -3.0, color=INK2, lw=0.9, ls=(0, (1, 1.5)))
    ax.loglog(xx, 2.5e-3 * (xx / 5.0) ** -3.5, color=INK2, lw=0.9, ls=(0, (4, 3)))
    ax.text(44, 2.5e-3 * 8.0 ** -3.0, r"$|\xi|^{-3}$", color=INK2, fontsize=7.5, ha="left", va="center")
    ax.text(44, 2.5e-3 * 8.0 ** -3.5 * 0.55, r"$|\xi|^{-7/2}$", color=INK2, fontsize=7.5, ha="left", va="center")
    ax.set_xlabel(r"$|\xi|$,  $\xi=u_x/\langle u_x^2\rangle^{1/2}$")
    ax.set_ylabel("probability density")
    ax.set_xlim(0.1, 100)
    ax.set_ylim(1e-8, 2)
    ax.legend(loc="lower left", fontsize=7)
    log_minor(ax)
    panel_label(ax, "(b)")
    savefig(fig, "dns_pdfs")



# ===========================================================================
# a priori analysis
# ===========================================================================
AP_MODELS = {
    "smag": dict(color=STYLE["smag"]["color"], marker="s", ls=STYLE["smag"]["ls"], label="Smagorinsky"),
    "wl": dict(color=STYLE["dwl"]["color"], marker="D", ls=STYLE["dwl"]["ls"], label="Wong\u2013Lilly"),
    "grad": dict(color=STYLE["grad"]["color"], marker="X", ls=STYLE["grad"]["ls"], label="Gradient"),
    "mixed": dict(color=STYLE["dgrad"]["color"], marker="P", ls=STYLE["dgrad"]["ls"], label="Mixed"),
}


def fig_apriori_fields():
    d = load_npz("apriori")
    if d is None:
        return
    fig, axes = plt.subplots(2, 2, figsize=(WIDTH, 3.9), gridspec_kw=dict(wspace=0.3, hspace=0.5))
    x = d["box_x"]
    # window around the largest stress
    i0 = int(np.argmax(d["box_tau"]))
    lo, hi = max(i0 - 28, 0), min(i0 + 28, x.size)
    sl = slice(lo, hi)
    ax = axes[0, 0]
    ax.plot(x[sl], d["box_ubar"][sl], color=INK, marker="o", ms=2.6, lw=0.9, **RING)
    ax.set_xlabel("$x$")
    ax.set_ylabel(r"$\bar u$")
    panel_label(ax, "(a)")
    ax = axes[0, 1]
    ax.plot(x[sl], d["box_tau"][sl] * 1e4, color=INK, lw=1.3, label="exact")
    ax.plot(x[sl], d["box_tau_grad"][sl] * 1e4, color=AP_MODELS["grad"]["color"], ls=AP_MODELS["grad"]["ls"], label="gradient")
    ax.plot(x[sl], d["box_tau_smag"][sl] * 1e4, color=AP_MODELS["smag"]["color"], ls=AP_MODELS["smag"]["ls"], label="Smagorinsky")
    ax.plot(x[sl], d["box_tau_wl"][sl] * 1e4, color=AP_MODELS["wl"]["color"], ls=AP_MODELS["wl"]["ls"], label="Wong\u2013Lilly")
    ax.set_xlabel("$x$")
    ax.set_ylabel(r"$10^{4}\,\tau$")
    ax.legend(loc="upper right", fontsize=7, handlelength=2.4)
    panel_label(ax, "(b)")

    # conditional mean of the exact stress given the resolved gradient
    ax = axes[1, 0]
    sig, delta = float(d["box_s_std"]), float(d["box_delta"])
    sc = d["box_cond_s"]
    norm = delta**2 * sig**2
    m = np.isfinite(d["box_cond_tau_neg"])
    ax.loglog(sc[m], d["box_cond_tau_neg"][m] / norm, color="#257de0", marker="o", ms=3, lw=1.0, **RING, label="$S<0$ (compression)")
    m = np.isfinite(d["box_cond_tau_pos"])
    ax.loglog(sc[m], d["box_cond_tau_pos"][m] / norm, color="#f47230", marker="s", ms=3, lw=1.0, ls=(0, (5, 1.5)), **RING,
              label="$S>0$ (expansion)")
    ss = np.array([0.05, 40.0])
    ax.loglog(ss, ss**2 / 12.0, color=AP_MODELS["grad"]["color"], ls=AP_MODELS["grad"]["ls"], label=r"gradient model, $S^2/12$")
    js = load_json("apriori")
    c2 = js["cases"]["box_fd4"][str(N_LES)]["cs2_diss"]
    ax.loglog(ss, 2.0 * c2 * ss**2, color=AP_MODELS["smag"]["color"], ls=(0, (1, 1)), label=f"Smagorinsky, $C_s^2={c2:.2f}$ ($S<0$)")
    ax.set_xlabel(r"$|S|/S_{\rm rms}$")
    ax.set_ylabel(r"$\langle\tau\,|\,S\rangle/(\Delta^2 S_{\rm rms}^2)$")
    ax.set_xlim(0.04, 20)
    ax.set_ylim(2e-3, 1e2)
    ax.legend(loc="upper left", fontsize=6.5, handlelength=2.6)
    log_minor(ax)
    panel_label(ax, "(c)")

    ax = axes[1, 1]
    c = d["box_pi_centres"]
    for tag, lsty, lab in (("box", "-", "box"), ("cut", (0, (5, 1.5)), "cut-off")):
        m = d[f"{tag}_pi_pos"] > 0
        ax.loglog(c[m], d[f"{tag}_pi_pos"][m], color="#257de0", ls=lsty, label=rf"$\Pi>0$, {lab}")
        m = d[f"{tag}_pi_neg"] > 0
        if m.sum() > 2:
            ax.loglog(c[m], d[f"{tag}_pi_neg"][m], color="#f47230", ls=lsty, label=rf"$\Pi<0$, {lab}")
    ax.set_xlabel(r"$|\Pi|/\langle\Pi\rangle$")
    ax.set_ylabel("probability density")
    ax.set_xlim(1e-2, 3e3)
    ax.legend(loc="lower left", fontsize=6.5, handlelength=2.4)
    log_minor(ax)
    panel_label(ax, "(d)")
    savefig(fig, "apriori_fields")


def fig_apriori_correlations():
    js = load_json("apriori")
    if js is None:
        return
    fig, axes = plt.subplots(2, 3, figsize=(WIDTH, 3.9), sharex=True, sharey=True, gridspec_kw=dict(wspace=0.12, hspace=0.22))
    levels = (("stress", r"stress $\tau$"), ("force", r"force $-\frac{1}{2}\partial_x\tau$"), ("transfer", r"transfer $\Pi$"))
    for row, (case, lab) in enumerate((("box_fd4", "box filter"), ("cut_spec", "cut-off filter"))):
        for col, (level, title) in enumerate(levels):
            ax = axes[row, col]
            for name, st in AP_MODELS.items():
                y = [js["cases"][case][str(n)][f"corr_{level}_{name}"] for n in SWEEP_N]
                ax.plot(SWEEP_N, y, color=st["color"], marker=st["marker"], ls=st["ls"], label=st["label"], **RING)
            ax.set_xscale("log", base=2)
            ax.set_xticks(SWEEP_N)
            ax.set_xticklabels([str(n) for n in SWEEP_N], fontsize=6.5)
            ax.set_ylim(0.0, 1.08)
            if row == 0:
                ax.set_title(title, fontsize=8)
            if row == 1:
                ax.set_xlabel("$N$ (LES grid)")
            if col == 0:
                ax.set_ylabel(f"correlation\n({lab})")
    axes[0, 0].legend(loc="lower left", fontsize=6.5, ncol=1, handlelength=2.4, labelspacing=0.25, borderaxespad=0.3)
    for ax, lab in zip(axes.ravel(), "abcdef"):
        ax.text(0.97, 0.05, f"({lab})", transform=ax.transAxes, ha="right", va="bottom", fontsize=8, fontweight="bold")
    savefig(fig, "apriori_correlations")


def _les_summary():
    return load_json("les") or {}


def fig_coefficients():
    """Model coefficients from the a priori tests, the LES and the single-shock analysis."""
    js = load_json("apriori")
    les = _les_summary()
    shock = load_json("shock") or {}
    single = load_json("single_shock") or {}
    if js is None:
        return
    fig, axes = plt.subplots(1, 2, figsize=(WIDTH, 2.8), gridspec_kw=dict(wspace=0.3))
    ax = axes[0]
    c = js["cases"]["box_fd4"]
    cont = js.get("continuum", {})
    if all("eps_sgs" in cont.get(str(n), {}) for n in SWEEP_N):
        flux = [c[str(n)]["cs2_diss"] * cont[str(n)]["eps_sgs"] / c[str(n)]["eps_sgs"] for n in SWEEP_N]
        ax.plot(SWEEP_N, flux, color=INK, marker="v", ls=(0, (1, 1.2)), **RING, label="a priori, flux-matched")
    ax.plot(SWEEP_N, [c[str(n)]["cs2_diss"] for n in SWEEP_N], color=INK, marker="o", **RING, label="a priori, dissipation-matched")
    ax.plot(SWEEP_N, [c[str(n)]["cs2_dyn"] for n in SWEEP_N], color="#257de0", marker="s", ls=(0, (5, 1.5)), **RING,
            label="a priori, dynamic procedure")
    y = [les.get(f"les{n}_fd4rk4_dsmag", {}).get("coef_mean", np.nan) for n in SWEEP_N]
    ax.plot(SWEEP_N, y, color=STYLE["dsmag"]["color"], marker="^", ls="none", ms=6, **RING, label="LES, dynamic Smagorinsky")
    y = [les.get(f"les{n}_fd4rk4_dgrad", {}).get("coef_mean", np.nan) + 1.0 / 24.0 for n in SWEEP_N]
    ax.plot(SWEEP_N, y, color=STYLE["dgrad"]["color"], marker="P", ls="none", ms=5.5, **RING, label="LES, dynamic mixed ($C+1/24$)")
    if "fd4_trap" in shock:
        ax.axhline(shock["fd4_trap"]["cs2_fixed"], color=INK2, lw=0.9, ls=(0, (4, 3)), label="single-shock fixed point")
    ax.axhline(0.16**2, color=INK2, lw=0.9, ls=(0, (1, 1.5)), label="$C_s=0.16$")
    ax.set_xscale("log", base=2)
    ax.set_xticks(SWEEP_N)
    ax.set_xticklabels([str(n) for n in SWEEP_N])
    ax.set_xlabel("$N$")
    ax.set_ylabel("$C_s^2$")
    ax.set_ylim(0, 0.44)
    ax.legend(loc="upper left", fontsize=6.3, handlelength=2.2)
    panel_label(ax, "(a)")

    ax = axes[1]
    nn = np.array(SWEEP_N, dtype=float)
    ax.loglog(SWEEP_N, [100 * c[str(n)]["cwl_diss"] for n in SWEEP_N], color=INK, marker="o", **RING, label="a priori, dissipation-matched")
    ax.loglog(SWEEP_N, [100 * c[str(n)]["cwl_dyn"] for n in SWEEP_N], color="#257de0", marker="s", ls=(0, (5, 1.5)), **RING,
              label="a priori, dynamic procedure")
    y = np.array([100 * les.get(f"les{n}_fd4rk4_dwl", {}).get("coef_mean", np.nan) for n in SWEEP_N])
    ax.loglog(SWEEP_N, y, color=STYLE["dwl"]["color"], marker="D", ls="none", ms=5.5, **RING, label="LES, dynamic Wong\u2013Lilly")
    if np.isfinite(y).any():
        i = int(np.where(np.isfinite(y))[0][len(np.where(np.isfinite(y))[0]) // 2])
        ax.loglog(nn, y[i] * (nn / nn[i]) ** (1.0 / 3.0), color=INK2, lw=0.9, ls=(0, (4, 3)), label=r"$\propto N^{1/3}$ (single-shock scaling)")
    ax.set_xscale("log", base=2)
    ax.set_xticks(SWEEP_N)
    ax.set_xticklabels([str(n) for n in SWEEP_N])
    ax.set_yticks([0.5, 1, 2, 4])
    ax.set_yticklabels(["0.5", "1", "2", "4"])
    ax.yaxis.set_minor_formatter(NullFormatter())
    ax.set_ylim(0.4, 6)
    ax.set_xlabel("$N$")
    ax.set_ylabel(r"$10^{2}\,C_{\rm WL}$")
    ax.legend(loc="upper left", fontsize=6.3)
    panel_label(ax, "(b)")
    savefig(fig, "coefficients")


# ===========================================================================
# a posteriori LES
# ===========================================================================
NUMERICS = {"fd2ab2": "2nd order, AB2", "fd4rk4": "4th order, RK4"}


def _les(name):
    d = load_npz("les")
    if d is None:
        return None
    pre = name + "/"
    out = {k[len(pre):]: v for k, v in d.items() if k.startswith(pre)}
    return out or None


_LES_CACHE = {}


def les_arrays(name):
    if "all" not in _LES_CACHE:
        _LES_CACHE["all"] = load_npz("les") or {}
    pre = name + "/"
    out = {k[len(pre):]: v for k, v in _LES_CACHE["all"].items() if k.startswith(pre)}
    return out or None


def fig_les_fields():
    fig, axes = plt.subplots(2, 1, figsize=(WIDTH, 4.3), sharex=True, sharey=True, gridspec_kw=dict(hspace=0.12))
    ok = False
    for ax, (tag, title), lab in zip(axes, NUMERICS.items(), "ab"):
        ref = les_arrays(f"les{N_LES}_{tag}_dsmag")
        if ref is None or "u_ref_final" not in ref:
            continue
        ok = True
        x = 2 * np.pi * np.arange(N_LES) / N_LES
        for model in ("none", "dsmag"):
            a = les_arrays(f"les{N_LES}_{tag}_{model}")
            if a is not None:
                ax.plot(x, a["u_final"], color=STYLE[model]["color"], lw=0.9, label=STYLE[model]["label"])
        ax.plot(x, ref["u_ref_final"], color=INK, lw=0.8, label="Filtered DNS")
        ax.set_ylabel(r"$\bar u(x, t=200)$")
        ax.set_xlim(0, 2 * np.pi)
        ax.text(0.012, 0.06, f"({lab}) {title}", transform=ax.transAxes, fontsize=8, color=INK, ha="left", va="bottom")
    if not ok:
        plt.close(fig)
        return
    axes[1].set_xticks([0, np.pi / 2, np.pi, 3 * np.pi / 2, 2 * np.pi])
    axes[1].set_xticklabels(["0", r"$\pi/2$", r"$\pi$", r"$3\pi/2$", r"$2\pi$"])
    axes[1].set_xlabel("$x$")
    h, l = axes[0].get_legend_handles_labels()
    fig.legend(h, l, loc="upper center", ncol=3, fontsize=7.5, columnspacing=1.5, bbox_to_anchor=(0.5, 0.955), frameon=False)
    savefig(fig, "les_fields")


def fig_les_zoom():
    dns = load_npz("dns_fd4")
    base = les_arrays(f"les{N_LES}_fd4rk4_dsmag")
    if dns is None or base is None or "u_ref_final" not in base:
        return
    x = 2 * np.pi * np.arange(N_LES) / N_LES
    xd, ud = dns["x"], dns["u_final"]
    # centre the window on the strongest shock of the DNS
    i0 = int(np.argmin(np.gradient(ud, xd)))
    xc, half = xd[i0], 0.105
    sel = (x > xc - half) & (x < xc + half)
    seld = (xd > xc - half) & (xd < xc + half)
    fig, axes = plt.subplots(2, 6, figsize=(WIDTH, 3.0), sharex=True, sharey=True, gridspec_kw=dict(wspace=0.08, hspace=0.12))
    for row, (tag, title) in enumerate(NUMERICS.items()):
        for col, model in enumerate(MODELS):
            ax = axes[row, col]
            ax.plot(xd[seld], ud[seld], color="#c2c2c2", lw=0.8, zorder=1)
            ax.plot(x[sel], base["u_ref_final"][sel], color=INK, lw=0.8, marker="o", ms=1.8, zorder=2)
            a = les_arrays(f"les{N_LES}_{tag}_{model}")
            if a is not None:
                ax.plot(x[sel], a["u_final"][sel], color=STYLE[model]["color"], lw=1.0, marker=STYLE[model]["marker"], ms=2.6,
                        markeredgecolor="white", markeredgewidth=0.3, zorder=3)
            if row == 0:
                ax.set_title(STYLE[model]["label"].replace(" ", "\n", 1), fontsize=7, linespacing=1.0)
            if row == 1:
                ax.set_xlabel("$x$")
            if col == 0:
                ax.set_ylabel(f"{title}\n" + r"$\bar u$", fontsize=7.5)
            ax.tick_params(labelsize=6.5)
            ax.set_xlim(xc - half, xc + half)
    handles = [Line2D([], [], color="#c2c2c2", lw=0.8, label="DNS"),
               Line2D([], [], color=INK, lw=0.8, marker="o", ms=1.8, label="filtered DNS"),
               Line2D([], [], color=INK2, lw=1.0, marker="s", ms=2.6, label="LES (colour: closure)")]
    fig.legend(handles=handles, loc="lower center", ncol=3, fontsize=7, bbox_to_anchor=(0.5, -0.09), frameon=False)
    savefig(fig, "les_zoom")


def fig_les_energy():
    fig, axes = plt.subplots(2, 2, figsize=(WIDTH, 4.0), sharex=True, gridspec_kw=dict(wspace=0.25, hspace=0.2, height_ratios=[1.2, 1.0]))
    ok = False
    for col, (tag, title) in enumerate(NUMERICS.items()):
        ref = les_arrays(f"les{N_LES}_{tag}_dsmag")
        if ref is None or "ke_block_ref" not in ref:
            continue
        ok = True
        tr, kr = ref["t_block_ref"], ref["ke_block_ref"]
        for model in MODELS:
            a = les_arrays(f"les{N_LES}_{tag}_{model}")
            if a is None:
                continue
            st = STYLE[model]
            axes[0, col].plot(a["t_block"], a["ke_block"] * 1e4, color=st["color"], ls=st["ls"], lw=1.0, label=st["label"])
            m = min(a["ke_block"].size, kr.size)
            axes[1, col].plot(a["t_block"][:m], (a["ke_block"][:m] - kr[:m]) / kr[100:].mean() * 100.0, color=st["color"], ls=st["ls"], lw=1.0)
        axes[0, col].plot(tr, kr * 1e4, color=INK, lw=1.0, label="Filtered DNS")
        axes[0, col].set_title(f"({'ab'[col]}) {title}", fontsize=8, loc="left")
        axes[1, col].set_title(f"({'cd'[col]}) difference from the filtered DNS", fontsize=8, loc="left")
        axes[1, col].axhline(0.0, color=INK, lw=0.8)
        axes[1, col].set_xlabel("$t$")
        axes[0, col].set_xlim(0, 200)
    if not ok:
        plt.close(fig)
        return
    lo = min(axes[1, 0].get_ylim()[0], axes[1, 1].get_ylim()[0])
    hi = max(axes[1, 0].get_ylim()[1], axes[1, 1].get_ylim()[1])
    for ax in axes[1]:
        ax.set_ylim(lo, hi)
    axes[0, 0].set_ylabel(r"$10^{4}\,K^{R}$")
    axes[1, 0].set_ylabel(r"$(K^{R}-K^{R}_{\rm DNS})/\langle K^{R}_{\rm DNS}\rangle$  [%]")
    h, l = axes[0, 0].get_legend_handles_labels()
    fig.legend(h, l, loc="lower center", ncol=4, fontsize=7, columnspacing=1.2, handlelength=2.6, bbox_to_anchor=(0.5, -0.1), frameon=False)
    savefig(fig, "les_energy")


def logbin(k, e, first=12, per_decade=14):
    """Keep the first modes and average the rest in logarithmic bands."""
    k = np.asarray(k, dtype=float)
    edges = np.unique(np.round(np.logspace(np.log10(first + 0.5), np.log10(k[-1] + 0.5), int(per_decade * np.log10(k[-1] / first)) + 1), 6))
    kk, ee = list(k[k <= first]), list(e[k <= first])
    for a, b in zip(edges[:-1], edges[1:]):
        m = (k > a) & (k <= b)
        if m.any():
            kk.append(np.exp(np.mean(np.log(k[m]))))
            ee.append(e[m].mean())
    return np.array(kk), np.array(ee)


def fig_les_spectra():
    dns = load_npz("dns_fd4")
    if dns is None:
        return
    fig, axes = plt.subplots(2, 2, figsize=(WIDTH, 4.4), sharex=True, gridspec_kw=dict(wspace=0.25, hspace=0.2, height_ratios=[1.3, 1.0]))
    ok = False
    for col, (tag, title) in enumerate(NUMERICS.items()):
        ref = les_arrays(f"les{N_LES}_{tag}_dsmag")
        if ref is None or "E_ref" not in ref:
            continue
        ok = True
        k = ref["k"][1:-1]
        eref = ref["E_ref"][1:-1]
        kb, erb = logbin(k, eref)
        ax = axes[0, col]
        ax.loglog(dns["k"][1:1200], dns["E"][1:1200], color="#c2c2c2", lw=1.0, label="DNS")
        for model in MODELS:
            a = les_arrays(f"les{N_LES}_{tag}_{model}")
            if a is None or "E" not in a:
                continue
            st = STYLE[model]
            kb, eb = logbin(k, a["E"][1:-1])
            ax.loglog(kb, eb, color=st["color"], ls=st["ls"], lw=1.0, label=st["label"])
            axes[1, col].loglog(kb, eb / erb, color=st["color"], ls=st["ls"], lw=1.0)
        ax.loglog(kb, erb, color=INK, lw=1.0, label="Filtered DNS")
        ax.set_title(f"({'ab'[col]}) {title}", fontsize=8, loc="left")
        axes[1, col].set_title(f"({'cd'[col]}) ratio to the filtered DNS", fontsize=8, loc="left")
        ax.set_xlim(1, 400)
        ax.set_ylim(5e-9, 1e-4)
        axes[1, col].axhline(1.0, color=INK, lw=0.8)
        axes[1, col].set_ylim(0.5, 12)
        axes[1, col].set_yticks([0.5, 1, 2, 5, 10])
        axes[1, col].set_yticklabels(["0.5", "1", "2", "5", "10"])
        axes[1, col].yaxis.set_minor_formatter(NullFormatter())
        axes[1, col].set_xlabel("$k$")
        log_minor(ax)
        log_minor(axes[1, col], "x")
    if not ok:
        plt.close(fig)
        return
    axes[0, 0].set_ylabel("$E(k)$")
    axes[1, 0].set_ylabel(r"$E_{\rm LES}(k)/E_{\rm DNS}(k)$")
    h, l = axes[0, 0].get_legend_handles_labels()
    fig.legend(h, l, loc="lower center", ncol=4, fontsize=7, columnspacing=1.2, handlelength=2.6, bbox_to_anchor=(0.5, -0.09), frameon=False)
    savefig(fig, "les_spectra")


def fig_les_coefficients():
    """Dynamic coefficients against time, and the Wong-Lilly coefficient against the shock amplitude."""
    shock = load_json("shock") or {}
    les = load_json("les") or {}
    fig, axes = plt.subplots(2, 2, figsize=(WIDTH, 4.3), gridspec_kw=dict(wspace=0.3, hspace=0.42))
    spec = (("dsmag", "$C_s^2$", 1.0, axes[0, 0]), ("dgrad", "$C$ (dynamic mixed)", 1.0, axes[0, 1]),
            ("dwl", r"$10^{2}\,C_{\rm WL}$", 100.0, axes[1, 0]))
    ok = False
    nblock = 50
    for model, ylabel, fac, ax in spec:
        for tag, key in (("fd2ab2", "fd2"), ("fd4rk4", "fd4")):
            a = les_arrays(f"les{N_LES}_{tag}_{model}")
            if a is None:
                continue
            ok = True
            st = SCHEME[key]
            t, c = a["t"], a["coef"]
            ax.plot(t[1:], c[1:] * fac, color=st["color"], lw=0.35, alpha=0.4)
            nb = (t.size - 1) // nblock
            ax.plot(t[1:1 + nblock * nb].reshape(nb, nblock).mean(axis=1), c[1:1 + nblock * nb].reshape(nb, nblock).mean(axis=1) * fac,
                    color=st["color"], lw=1.3, label=NUMERICS[tag])
            fp = shock.get(f"{key}_trap", {}).get("cs2_fixed")
            if fp is not None and model in ("dsmag", "dgrad"):
                val = fp if model == "dsmag" else fp - 1.0 / 24.0
                ax.axhline(val, color=st["color"], lw=0.9, ls=(0, (4, 3)))
        ax.set_xlabel("$t$")
        ax.set_ylabel(ylabel)
        ax.set_xlim(0, 200)
        ax.set_ylim(0, None)
    if not ok:
        plt.close(fig)
        return

    # Wong-Lilly coefficient and the effective shock amplitude of the same run
    ax, ax2 = axes[1, 0], axes[1, 1]
    h = 2.0 * np.pi / N_LES
    name = f"les{N_LES}_fd4rk4_dwl"
    a = les_arrays(name)
    theta_fp = shock.get("fd4_trap", {}).get("theta_fixed")
    if a is not None and name in les:
        theta = les[name]["theta_ratio"]
        ta, amp = a["amp_t"], a["amp"]
        nb = (ta.size - 1) // nblock
        tb = ta[1:1 + nblock * nb].reshape(nb, nblock).mean(axis=1)
        ab = amp[1:1 + nblock * nb].reshape(nb, nblock).mean(axis=1)
        (line,) = ax.plot(tb, 100.0 * theta * ab * h ** (-1.0 / 3.0), color=INK, lw=1.0, ls=(0, (1, 1)))
        ax.legend([line], [rf"${theta:.3f}\,a_{{\rm eff}}(t)\,h^{{-1/3}}$ (4th order)"], loc="upper right", fontsize=6.5,
                  handlelength=2.2)
    for tag, key in (("fd2ab2", "fd2"), ("fd4rk4", "fd4")):
        a = les_arrays(f"les{N_LES}_{tag}_dwl")
        if a is None:
            continue
        st = SCHEME[key]
        cs = np.interp(a["amp_t"], a["t"], a["coef"])
        sel = a["amp_t"] >= 5.0
        ax2.plot(100.0 * a["amp"][sel], 100.0 * cs[sel], ls="none", marker="o", ms=1.6, color=st["color"], alpha=0.35,
                 mec="none", rasterized=True)
    amax = 0.105
    aa = np.array([0.0, amax])
    hd, ld = [], []
    if theta_fp is not None:
        hd += ax2.plot(100.0 * aa, 100.0 * theta_fp * aa * h ** (-1.0 / 3.0), color=INK2, lw=0.9, ls=(0, (4, 3)))
        ld.append(rf"$\theta^*={theta_fp:.3f}$ (single shock)")
    if name in les:
        hd += ax2.plot(100.0 * aa, 100.0 * les[name]["theta_ratio"] * aa * h ** (-1.0 / 3.0), color=INK, lw=1.0, ls=(0, (1, 1)))
        ld.append(rf"$\theta={les[name]['theta_ratio']:.3f}$ (mean, 4th order)")
    ax2.legend(hd, ld, loc="upper left", fontsize=6.5, handlelength=2.2, title=r"$C_{\rm WL}=\theta\,a_{\rm eff}\,h^{-1/3}$",
               title_fontsize=6.5, bbox_to_anchor=(0.0, 0.93))
    ax2.set_xlabel(r"$10^{2}\,a_{\rm eff}$")
    ax2.set_ylabel(r"$10^{2}\,C_{\rm WL}$")
    ax2.set_xlim(0, 100.0 * amax)
    ax2.set_ylim(0, None)
    for ax_, lab in zip(axes.ravel(), "abcd"):
        panel_label(ax_, f"({lab})")
    hh, ll = axes[0, 0].get_legend_handles_labels()
    hh.append(Line2D([], [], color=INK2, lw=0.9, ls=(0, (4, 3))))
    ll.append("single-shock fixed point")
    fig.legend(hh, ll, loc="upper center", ncol=3, fontsize=7, columnspacing=1.6, bbox_to_anchor=(0.5, 1.0), frameon=False)
    savefig(fig, "les_coefficients")


def fig_les_errors():
    les = _les_summary()
    if not les:
        return
    rows = list(MODELS)
    numerics = (("fd2rk4", "2nd order", SCHEME["fd2"]), ("fd4rk4", "4th order", SCHEME["fd4"]),
                ("fd6rk4", "6th order", SCHEME["fd6"]), ("specrk4", "Fourier", SCHEME["spec"]))
    metrics = (("err_l2", "pointwise error $e_u$"), ("spec_err", "spectral error $e_E$"), ("ke_ratio", r"$K^R/K^R_{\rm DNS}$"))
    fig, axes = plt.subplots(1, 3, figsize=(WIDTH, 2.7), sharey=True, gridspec_kw=dict(wspace=0.1))
    for ax, (key, title) in zip(axes, metrics):
        for j, model in enumerate(rows):
            for i, (tag, lab, st) in enumerate(numerics):
                yy = j + (i - 1.5) * 0.17
                r = les.get(f"les{N_LES}_{tag}_{model}", {})
                if key in r:
                    ax.plot(r[key], yy, ls="none", marker=st["marker"], color=st["color"], ms=5, **RING)
                r = les.get(f"les{N_LES}_{tag}_{model}_stag", {})
                if key in r:
                    ax.plot(r[key], yy, ls="none", marker=st["marker"], mfc="white", mec=st["color"], mew=1.0, ms=4.6)
        ax.set_yticks(range(len(rows)))
        ax.set_yticklabels([STYLE[m]["label"] for m in rows])
        ax.set_ylim(len(rows) - 0.5, -0.5)
        ax.set_xlabel(title)
        ax.grid(axis="y", visible=False)
        for j in range(len(rows) - 1):
            ax.axhline(j + 0.5, color=GRID, lw=0.6, zorder=0)
        if key == "ke_ratio":
            ax.axvline(1.0, color=INK, lw=0.8)
            ax.xaxis.set_major_locator(MaxNLocator(4))
        else:
            ax.set_xlim(0, None)
    handles = [Line2D([], [], ls="none", marker=st["marker"], color=st["color"], ms=5, **RING, label=lab) for _, lab, st in numerics]
    handles.append(Line2D([], [], ls="none", marker="o", mfc="white", mec=INK2, mew=1.0, ms=4.6, label="open: compact SGS stencil"))
    fig.legend(handles=handles, loc="lower center", ncol=5, fontsize=7, bbox_to_anchor=(0.5, 0.9), columnspacing=1.2,
               handletextpad=0.3, frameon=False)
    savefig(fig, "les_errors")


def _seed_stats(les, n, model, key, tag="fd4rk4"):
    vals = []
    for seed in (1, 2, 3, 4):
        r = les.get(f"les{n}_{tag}_{model}{seed_tag(seed)}", {})
        if key in r:
            vals.append(r[key])
    return np.array(vals)


def fig_sweep():
    les = _les_summary()
    if not les:
        return
    metrics = (("err_l2", "pointwise error $e_u$", True), ("spec_err", "spectral error $e_E$", True),
               ("ke_ratio", r"$K^R/K^R_{\rm DNS}$", False))
    fig, axes = plt.subplots(1, 3, figsize=(WIDTH, 2.6), gridspec_kw=dict(wspace=0.36))
    for ax, (key, title, logy) in zip(axes, metrics):
        for model in MODELS + ("weno5",):
            st = STYLE[model]
            xs, ys = [], []
            for n in SWEEP_N:
                name = f"les{n}_weno5_none" if model == "weno5" else f"les{n}_fd4rk4_{model}"
                r = les.get(name, {})
                if key in r:
                    xs.append(n)
                    ys.append(r[key])
            if xs:
                ax.plot(xs, ys, color=st["color"], ls=st["ls"], marker=st["marker"], label=st["label"], **RING,
                        ms=7 if model == "weno5" else 4)  # the star needs a larger size to be seen
            if model != "weno5":
                for n in (128, 512):
                    v = _seed_stats(les, n, model, key)
                    if v.size >= 2:
                        ax.plot([n, n], [v.min(), v.max()], color=st["color"], lw=2.2, alpha=0.35, solid_capstyle="butt")
        ax.set_xscale("log", base=2)
        ax.set_xticks(SWEEP_N)
        ax.set_xticklabels([str(n) for n in SWEEP_N], fontsize=6.5)
        ax.set_xlabel("$N$")
        ax.set_ylabel(title)
        ax.set_yscale("log")
        if not logy:  # energy ratio: logarithmic axis with plain tick labels, so that values near one stay legible
            ax.axhline(1.0, color=INK, lw=0.8)
            ticks = [0.8, 1.0, 1.5, 2.0, 3.0, 4.0, 6.0]
            ax.set_yticks(ticks)
            ax.set_yticklabels([f"{v:g}" for v in ticks])
            ax.yaxis.set_minor_locator(NullLocator())
            ax.set_ylim(0.78, 7.0)
    h, l = axes[0].get_legend_handles_labels()
    fig.legend(h, l, loc="lower center", ncol=4, fontsize=7, columnspacing=1.4, handlelength=2.8, bbox_to_anchor=(0.5, 0.94),
               frameon=False)
    for ax, lab in zip(axes, "abc"):
        panel_label(ax, f"({lab})")
    savefig(fig, "les_sweep")


def fig_budget():
    les = _les_summary()
    ap = load_json("apriori")
    dns = load_json("dns")
    if not les or ap is None:
        return
    fig, axes = plt.subplots(1, 2, figsize=(WIDTH, 2.6), gridspec_kw=dict(wspace=0.3))
    ax = axes[0]
    for model in ("smag", "dsmag", "dwl", "tke", "dgrad"):
        st = STYLE[model]
        xs, ys = [], []
        for n in SWEEP_N:
            r = les.get(f"les{n}_fd4rk4_{model}", {})
            if "eps_sgs" in r:
                xs.append(n)
                ys.append(r["eps_sgs"] / r["eps_in"])
        if xs:
            ax.plot(xs, ys, color=st["color"], ls=st["ls"], marker=st["marker"], label=st["label"], **RING, ms=4)
    d1 = load_npz("dns_fd4")
    if d1 is not None:
        frac = [d1["flux"][n // 2 - 1] / d1["cum_in"][n // 2 - 1] for n in SWEEP_N]
        ax.plot(SWEEP_N, frac, color=INK, marker="o", lw=1.1, **RING, ms=4, label="DNS: flux through $k_c$")
    xs, ys = [], []
    for n in SWEEP_N:
        r = les.get(f"les{n}_weno5_none", {})
        if "eps_conv" in r:
            xs.append(n)
            ys.append(r["eps_conv"] / r["eps_in"])
    if xs:
        st = STYLE["weno5"]
        ax.plot(xs, ys, color=st["color"], ls=st["ls"], marker=st["marker"], label="WENO5: numerical dissipation", **RING, ms=5)
    ax.set_xscale("log", base=2)
    ax.set_xticks(SWEEP_N)
    ax.set_xticklabels([str(n) for n in SWEEP_N])
    ax.set_xlabel("$N$")
    ax.set_ylabel(r"modelled dissipation / $\varepsilon_{\rm in}(N)$")
    ax.set_ylim(0, 1.05)
    panel_label(ax, "(a)")

    ax = axes[1]
    for model in MODELS:
        st = STYLE[model]
        xs, ys = [], []
        for n in SWEEP_N:
            r = les.get(f"les{n}_fd4rk4_{model}", {})
            if "grad_variance_ratio" in r:
                xs.append(n)
                ys.append(r["grad_variance_ratio"])
        if xs:
            ax.plot(xs, ys, color=st["color"], ls=st["ls"], marker=st["marker"], **RING, ms=4)
    ax.axhline(1.0, color=INK, lw=0.8)
    ax.set_xscale("log", base=2)
    ax.set_yscale("log")
    ax.set_xticks(SWEEP_N)
    ax.set_xticklabels([str(n) for n in SWEEP_N])
    ax.set_xlabel("$N$")
    ax.set_ylabel(r"$\langle(\delta_x\bar u)^2\rangle\,/\,\langle(\delta_x\bar u)^2\rangle_{\rm DNS}$")
    panel_label(ax, "(b)")
    h, l = axes[0].get_legend_handles_labels()
    h.insert(0, Line2D([], [], color=STYLE["none"]["color"], ls=STYLE["none"]["ls"], marker=STYLE["none"]["marker"], ms=4, **RING))
    l.insert(0, STYLE["none"]["label"])
    fig.legend(h, l, loc="lower center", ncol=4, fontsize=7, columnspacing=1.4, handlelength=2.8, bbox_to_anchor=(0.5, 0.94),
               frameon=False)
    savefig(fig, "les_budget")


def fig_cs_sweep():
    les = _les_summary()
    shock = load_json("shock") or {}
    cs_list = (0.10, 0.16, 0.20, 0.30, 0.40, 0.50, 0.60)
    xs, rows = [], []
    for cs in cs_list:
        name = f"les{N_LES}_fd4rk4_smag" if abs(cs - 0.16) < 1e-9 else f"les{N_LES}_fd4rk4_smag_cs{int(round(100 * cs)):03d}"
        r = les.get(name, {})
        if "err_l2" in r:
            xs.append(cs)
            rows.append(r)
    if len(xs) < 3:
        return
    fig, axes = plt.subplots(1, 3, figsize=(WIDTH, 2.4), gridspec_kw=dict(wspace=0.4))
    dyn = les.get(f"les{N_LES}_fd4rk4_dsmag", {})
    none = les.get(f"les{N_LES}_fd4rk4_none", {})
    for ax, (key, title), lab in zip(axes, (("err_l2", "pointwise error $e_u$"), ("spec_err", "spectral error $e_E$"),
                                              ("ke_ratio", r"$K^R/K^R_{\rm DNS}$")), "abc"):
        ax.plot(xs, [r[key] for r in rows], color=STYLE["smag"]["color"], marker="s", **RING, label="Smagorinsky, fixed $C_s$")
        if key in none:
            ax.plot([0.0], [none[key]], color=STYLE["none"]["color"], marker="o", ls="none", **RING, label="no model")
        if key in dyn:
            ax.plot([np.sqrt(dyn["coef_mean"])], [dyn[key]], color=STYLE["dsmag"]["color"], marker="^", ms=7, ls="none", **RING,
                    label="dynamic Smagorinsky")
        xk, yk = [], []
        for ck, name in ((0.1, f"les{N_LES}_fd4rk4_tke"), (0.25, f"les{N_LES}_fd4rk4_tke_ck025")):
            r = les.get(name, {})
            if key in r:
                xk.append((ck**3 / 0.7) ** 0.25)  # Smagorinsky constant of the model in local equilibrium
                yk.append(r[key])
        if xk:
            ax.plot(xk, yk, color=STYLE["tke"]["color"], marker="v", ms=6, ls="none", **RING,
                    label="Deardorff, $C_k=0.1$ and $0.25$")
        if "fd4_trap" in shock:
            ax.axvline(shock["fd4_trap"]["cs_fixed"], color=INK2, lw=0.9, ls=(0, (4, 3)))
        if key == "ke_ratio":
            ax.axhline(1.0, color=INK, lw=0.8)
        else:
            ax.set_ylim(0, None)
        ax.set_xlabel("$C_s$")
        ax.set_ylabel(title)
        ax.set_xlim(-0.03, 0.63)
        panel_label(ax, f"({lab})")
    h, l = axes[0].get_legend_handles_labels()
    h.append(Line2D([], [], color=INK2, lw=0.9, ls=(0, (4, 3))))
    l.append("single-shock fixed point")
    fig.legend(h, l, loc="lower center", ncol=3, fontsize=7, columnspacing=1.4, bbox_to_anchor=(0.5, 0.94), frameon=False)
    savefig(fig, "les_cs_sweep")


def fig_schemes():
    """Effect of the discretisation on the spectrum (no model and dynamic Smagorinsky)."""
    fig, axes = plt.subplots(1, 3, figsize=(WIDTH, 2.5), sharey=True, gridspec_kw=dict(wspace=0.08))
    numerics = (("fd2rk4", SCHEME["fd2"]), ("fd4rk4", SCHEME["fd4"]), ("fd6rk4", SCHEME["fd6"]), ("specrk4", SCHEME["spec"]))
    ok = False
    for ax, (model, suffix, title), lab in zip(axes, (("none", "", "no model"), ("dsmag", "", "dynamic Smagorinsky"),
                                                       ("dsmag", "_stag", "dynamic Smagorinsky,\ncompact SGS stencil")), "abc"):
        for tag, st in numerics:
            a = les_arrays(f"les{N_LES}_{tag}_{model}{suffix}")
            if a is None or "E_ref" not in a:
                continue
            ok = True
            kb, eb = logbin(a["k"][1:-1], a["E"][1:-1], per_decade=20)
            kb, erb = logbin(a["k"][1:-1], a["E_ref"][1:-1], per_decade=20)
            ax.loglog(kb, eb / erb, color=st["color"], ls=st["ls"], lw=1.1, label=st["label"])
        ax.axhline(1.0, color=INK, lw=0.8)
        ax.set_xlabel("$k$")
        ax.set_xlim(1, 256)
        ax.set_ylim(0.3, 20)
        ax.text(0.04, 0.95, f"({lab}) {title}", transform=ax.transAxes, fontsize=7.5, ha="left", va="top")
        log_minor(ax)
    if not ok:
        plt.close(fig)
        return
    axes[0].set_ylabel(r"$E_{\rm LES}(k)/E_{\rm DNS}(k)$")
    axes[0].legend(loc="center left", fontsize=7)
    savefig(fig, "les_schemes")


def fig_forms():
    """Energy history and dynamic coefficient for the three forms of the convective term."""
    forms = (("", "-", "conservative (2/3, 1/3)"), ("_div", (0, (5, 1.5)), "divergence"), ("_adv", (0, (1, 1)), "advective"))
    fig, axes = plt.subplots(1, 2, figsize=(WIDTH, 2.6), gridspec_kw=dict(wspace=0.3))
    ax = axes[0]
    ok = False
    for model in ("none", "dsmag"):
        col = STYLE[model]["color"]
        for suffix, lsty, _ in forms:
            a = les_arrays(f"les{N_LES}_fd4rk4_{model}{suffix}")
            if a is None or "ke" not in a:
                continue
            ok = True
            t, ke = a["t"], a["ke"]
            good = np.isfinite(ke) & (ke > 0)
            ax.semilogy(t[good], 1e4 * ke[good], color=col, ls=lsty, lw=1.1)
            if good.sum() < t.size or t[good][-1] < T1 - 1.0:  # the run diverged: mark where it stops
                ax.plot(t[good][-1], 1e4 * ke[good][-1], marker="x", color=col, ms=5, mew=1.2)
    if not ok:
        plt.close(fig)
        return
    ax.set_xlabel("$t$")
    ax.set_ylabel("$10^4\\,K^R$")
    ax.set_xlim(0, 200)
    ax.set_ylim(0.1, None)
    handles = [Line2D([], [], color=STYLE[m]["color"], lw=1.3, label=STYLE[m]["label"]) for m in ("none", "dsmag")]
    handles += [Line2D([], [], color=INK2, ls=lsty, lw=1.1, label=lab) for _, lsty, lab in forms]
    handles.append(Line2D([], [], color=INK2, marker="x", ls="none", ms=5, mew=1.2, label="simulation diverges"))
    fig.legend(handles=handles, loc="lower center", ncol=3, fontsize=7, columnspacing=1.4, handlelength=2.8,
               bbox_to_anchor=(0.5, 0.94), frameon=False)
    panel_label(ax, "(a)")
    log_minor(ax, "y")

    ax = axes[1]
    for suffix, lsty, _ in forms[:2]:
        a = les_arrays(f"les{N_LES}_fd4rk4_dsmag{suffix}")
        if a is None or "coef" not in a:
            continue
        # averages over one time unit (ten samples)
        m = (a["coef"].size - 1) // 10
        tb = a["t"][1 : 10 * m + 1].reshape(m, 10).mean(axis=1)
        cb = a["coef"][1 : 10 * m + 1].reshape(m, 10).mean(axis=1)
        ax.plot(tb, cb, color=STYLE["dsmag"]["color"] if not suffix else INK, ls=lsty, lw=1.0,
                label="conservative" if not suffix else "divergence")
    ax.set_xlabel("$t$")
    ax.set_ylabel("$C_s^2$ (dynamic Smagorinsky)")
    ax.set_xlim(0, 200)
    ax.set_ylim(0, None)
    ax.legend(loc="lower center", bbox_to_anchor=(0.5, 0.0), fontsize=7)  # clear of the two dips of the dashed curve
    panel_label(ax, "(b)")
    savefig(fig, "les_forms")


def fig_sync():
    d = load_npz("sync")
    if d is None:
        return
    fig, ax = plt.subplots(1, 1, figsize=(3.4, 2.5))
    items = (("dns", INK, "-", "DNS, $N=8192$"), ("les_dsmag", STYLE["dsmag"]["color"], STYLE["dsmag"]["ls"], "LES, dynamic Smagorinsky"),
             ("les_none", STYLE["none"]["color"], (0, (5, 1.5)), "LES, no model"))
    for tag, col, lsty, lab in items:
        if f"{tag}_t" in d:
            ax.semilogy(d[f"{tag}_t"], d[f"{tag}_dist"] / d[f"{tag}_norm"], color=col, ls=lsty, label=lab)
    ax.set_xlabel("$t$")
    ax.set_ylabel(r"$\|u_A-u_B\|_2\,/\,u_{\rm rms}$")
    ax.set_xlim(0, 200)
    ax.set_ylim(0.3, 2.2)
    ticks = [0.3, 0.5, 1.0, 2.0]
    ax.set_yticks(ticks)
    ax.set_yticklabels([f"{v:g}" for v in ticks])
    ax.yaxis.set_minor_formatter(NullFormatter())
    ax.legend(loc="lower left", fontsize=7)
    savefig(fig, "sync")


def fig_shock():
    """Single-shock analysis: analytic profiles, numerical experiment and the dynamic coefficient."""
    d = load_npz("single_shock")
    js = load_json("single_shock")
    th = load_json("shock")
    if d is None or js is None or th is None:
        return
    les = _les_summary()
    c2, c4 = SCHEME["fd2"]["color"], SCHEME["fd4"]["color"]
    fig, axes = plt.subplots(2, 2, figsize=(WIDTH, 4.9), gridspec_kw=dict(wspace=0.3, hspace=0.42))

    # (a) resolved Smagorinsky shock against the closed-form profile
    ax = axes[0, 0]
    for cs, col, mk in ((0.16, "#257de0", "o"), (0.40, "#f47230", "s")):
        name = f"smag_wide_cs{int(100 * cs):03d}"
        xi = (d[f"{name}/xi"] - js[name]["shift_cells"]) / 8.0
        ax.plot(xi[::24], d[f"{name}/profile"][::24], ls="none", marker=mk, color=col, ms=3.6, **RING, label=f"LES, $C_s={cs:.2f}$")
        xx = np.linspace(-2.2, 2.2, 400)
        w = np.sqrt(2.0) * cs
        ax.plot(xx, -0.5 * np.sin(np.clip(xx / w, -np.pi / 2, np.pi / 2)), color=INK, lw=0.9, zorder=1.5,
                label="analytic profile" if cs > 0.2 else None)
    ax.set_xlim(-1.6, 1.6)
    ax.set_xlabel(r"$(x-x_s)/\Delta$")
    ax.set_ylabel("$(u-c)/a$")
    ax.legend(loc="upper right", fontsize=7)
    ax.set_title(r"(a) resolved shock, $\Delta=8h$", fontsize=8, loc="left")

    # (b) the shock of an LES (Delta = h)
    ax = axes[0, 1]
    for name, lsty, lab in (("dsmag_fd4_trap", "-", "wide SGS stencil"), ("dsmag_fd4_trap_stag", (0, (5, 1.5)), "compact SGS stencil")):
        xi = d[f"{name}/xi"] - js[name]["shift_cells"]
        pr, rms = d[f"{name}/profile"], d[f"{name}/profile_rms"]
        ax.fill_between(xi, pr - rms, pr + rms, color=c4, alpha=0.16, lw=0)
        ax.plot(xi, pr, color=c4, ls=lsty, lw=1.2, label=lab)
    xx = np.linspace(-9, 5, 600)
    w = np.sqrt(2.0) * th["fd4_trap"]["cs_fixed"]
    ax.plot(xx, -0.5 * np.sin(np.clip(xx / w, -np.pi / 2, np.pi / 2)), color=INK, lw=0.9, label="fixed-point profile")
    ax.set_xlim(-8.5, 4.5)
    ax.set_ylim(-0.72, 0.9)
    ax.set_xlabel("$(x-x_s)/h$")
    ax.set_ylabel("$(u-c)/a$")
    ax.legend(loc="lower left", fontsize=7)
    ax.set_title(r"(b) dynamic Smagorinsky, $\Delta=h$", fontsize=8, loc="left")

    # (c) dynamic coefficient against the speed of the shock relative to the grid
    ax = axes[1, 0]
    import single_shock as ss

    ratios = np.array(ss.SPEED_RATIOS)
    for order, col in ((2, c2), (4, c4)):
        for stag, lsty, mfc in (("", "-", col), ("_stag", (0, (5, 1.5)), "white")):
            y = [js[f"dsmag_fd{order}_trap{stag}_c{r:g}"]["coef_mean"] for r in ratios]
            ax.semilogx(ratios, y, color=col, ls=lsty, marker="o", ms=4.5, mfc=mfc, mec=col if stag else "white", mew=0.9 if stag else 0.6,
                        label=f"{'2nd' if order == 2 else '4th'} order, {'compact' if stag else 'wide'} stencil")
        ax.axhline(th[f"fd{order}_trap"]["cs2_fixed"], color=col, lw=0.9, ls=(0, (1, 1.5)))
    # turbulent LES at the right margin
    xr = 9.0
    for run, col, mfc in ((f"les{N_LES}_fd2rk4_dsmag", c2, c2), (f"les{N_LES}_fd2rk4_dsmag_stag", c2, "white"),
                          (f"les{N_LES}_fd4rk4_dsmag", c4, c4), (f"les{N_LES}_fd4rk4_dsmag_stag", c4, "white")):
        r = les.get(run, {})
        if "coef_mean" in r:
            ax.errorbar([xr], [r["coef_mean"]], yerr=[r["coef_std"]], color=col, marker="D", ms=4.5, mfc=mfc, mec=col, mew=0.9, capsize=2, lw=0.8)
            xr *= 1.25
    ax.axvline(6.3, color=GRID, lw=0.8)
    ax.text(12.5, 0.008, "turbulent\nLES", fontsize=6.5, color=INK2, ha="center", va="bottom", linespacing=1.0)
    ax.set_xlim(0.04, 24)
    ax.set_ylim(0, 0.52)
    ax.set_xticks([0.1, 1, 10])
    ax.set_xticklabels(["0.1", "1", ""])
    ax.set_xlabel("shock speed / half jump, $2|c|/a$")
    ax.set_ylabel("$C_s^2$ of the dynamic procedure")
    ax.legend(loc="upper right", fontsize=6.3, bbox_to_anchor=(0.86, 1.0), ncol=1)
    ax.set_title("(c) dynamic coefficient", fontsize=8, loc="left")

    # (d) overshoot against the Smagorinsky constant
    ax = axes[1, 1]
    cs_list = (0.05, 0.10, 0.16, 0.20, 0.25, 0.30, 0.35, 0.40, 0.45, 0.50, 0.60, 0.70)
    for stag, lsty, mfc, lab in (("", "-", c4, "wide stencil"), ("_stag", (0, (5, 1.5)), "white", "compact stencil")):
        y = [js[f"smag_fd4_cs{int(round(100 * c)):03d}{stag}"]["overshoot"] for c in cs_list]
        ax.semilogy(cs_list, y, color=c4, ls=lsty, marker="o", ms=4.5, mfc=mfc, mec=c4 if stag else "white", mew=0.9 if stag else 0.6)
    ax.text(0.47, 0.25, "Smagorinsky,\nwide stencil", fontsize=6.5, color=INK2, ha="left", va="bottom", linespacing=1.0)
    ax.text(0.02, 0.17, "Smagorinsky,\ncompact stencil", fontsize=6.5, color=INK2, ha="left", va="top", linespacing=1.0)
    for name, mk, lab in (("dsmag_fd4_trap", "^", "dynamic Smagorinsky"), ("dsmag_fd4_trap_stag", "^", None)):
        r = js[name]
        ax.plot([np.sqrt(r["coef_mean"])], [r["overshoot"]], ls="none", marker=mk, ms=6.5, color=STYLE["dsmag"]["color"],
                mfc=STYLE["dsmag"]["color"] if "stag" not in name else "white", mec=STYLE["dsmag"]["color"] if "stag" in name else "white",
                mew=0.9, label=lab, zorder=4)
    cs_tke = (0.1**3 / 0.7) ** 0.25
    for name in ("tke_fd4", "tke_fd4_stag"):
        r = js[name]
        ax.plot([cs_tke], [r["overshoot"]], ls="none", marker="v", ms=6, color=STYLE["tke"]["color"],
                mfc=STYLE["tke"]["color"] if "stag" not in name else "white", mec=STYLE["tke"]["color"] if "stag" in name else "white",
                mew=0.9, label="Deardorff TKE" if name == "tke_fd4" else None, zorder=4)
    ax.axvline(th["fd4_trap"]["cs_fixed"], color=INK2, lw=0.9, ls=(0, (1, 1.5)))
    ax.set_xlabel("$C_s$")
    ax.set_ylabel("overshoot / jump")
    ax.set_xlim(0, 0.74)
    ax.set_ylim(0.03, 1.5)
    ax.set_yticks([0.05, 0.1, 0.2, 0.5, 1.0])
    ax.set_yticklabels(["0.05", "0.1", "0.2", "0.5", "1"])
    ax.yaxis.set_minor_formatter(NullFormatter())
    ax.legend(loc="upper right", fontsize=6.3, frameon=True, facecolor="white", edgecolor="none", framealpha=1.0)
    ax.set_title("(d) grid-scale oscillations", fontsize=8, loc="left")
    savefig(fig, "shock_theory")


FIGURES = {
    "verif_moin": fig_moin,
    "verif_convergence": fig_convergence,
    "verif_conservation": fig_conservation,
    "verif_forcing": fig_forcing,
    "dns_fields": fig_dns_fields,
    "dns_timeseries": fig_dns_timeseries,
    "dns_spectrum": fig_dns_spectrum,
    "dns_budget": fig_dns_budget,
    "dns_structure": fig_dns_structure,
    "dns_pdfs": fig_dns_pdfs,
    "apriori_fields": fig_apriori_fields,
    "apriori_correlations": fig_apriori_correlations,
    "coefficients": fig_coefficients,
    "les_fields": fig_les_fields,
    "les_zoom": fig_les_zoom,
    "les_energy": fig_les_energy,
    "les_spectra": fig_les_spectra,
    "les_coefficients": fig_les_coefficients,
    "les_errors": fig_les_errors,
    "les_sweep": fig_sweep,
    "les_budget": fig_budget,
    "les_cs_sweep": fig_cs_sweep,
    "les_schemes": fig_schemes,
    "les_forms": fig_forms,
    "sync": fig_sync,
    "shock_theory": fig_shock,
}


def main(argv=None):
    argv = sys.argv[1:] if argv is None else argv
    todo = argv or list(FIGURES)
    for name in todo:
        if name not in FIGURES:
            raise SystemExit(f"unknown figure {name!r}; choose from {', '.join(FIGURES)}")
    for name in todo:
        FIGURES[name]()
        status = "ok" if (FIG / f"{name}.pdf").exists() else "skipped (no data)"
        print(f"{name}: {status}")


if __name__ == "__main__":
    main()
