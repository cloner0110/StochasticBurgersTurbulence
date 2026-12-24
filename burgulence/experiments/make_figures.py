#!/usr/bin/env python
"""Figures of the paper, drawn from ``results/processed``.

Usage
-----
    python experiments/make_figures.py [NAME ...]

Without arguments every figure whose data are available is produced; the
output goes to ``paper/figures`` (PDF for LaTeX and a 300 dpi PNG).  Every
figure is drawn at its final size (the text width of the manuscript), so that
the lettering has the same size in all of them.
"""
from __future__ import annotations

import sys

import numpy as np

from common import (BLUE, DASH, DOT, FIG, FILL, FONT, GREY, INK, LW, LW_REF, MAP, MODELS, MS, N_DNS, N_LES, ORANGE, RED,
                    SEQUENCE, STYLE, SWEEP_N, T0, T1, TEAL, VIOLET, align_subcaptions, figkey, figure, key, load_json,
                    load_npz, mk, savefig, seed_tag, setup_matplotlib, subcaption)

plt = setup_matplotlib()
from matplotlib.lines import Line2D  # noqa: E402
from matplotlib.ticker import LogLocator, MaxNLocator, NullFormatter, NullLocator  # noqa: E402

WIDTH = 6.85  # text width of the manuscript (174 mm) in inches

# discretisations (a second family of entities; as in the reference, the colours follow the order of accuracy)
SCHEME = {
    "fd2":  dict(color=RED,    marker="o", ms=MS,       label="FC2"),
    "fd4":  dict(color=BLUE,   marker="s", ms=MS - 0.3, label="FC4"),
    "fd6":  dict(color=VIOLET, marker="^", ms=MS + 0.4, label="FC6"),
    "spec": dict(color=ORANGE, marker="v", ms=MS + 0.4, label="Fourier"),
}
TIME = {
    "euler": dict(color=RED,    marker="o", ms=MS,       label="Euler"),
    "ab2":   dict(color=BLUE,   marker="s", ms=MS - 0.3, label="AB2"),
    "rk2":   dict(color=VIOLET, marker="^", ms=MS + 0.4, label="RK2"),
    "rk3":   dict(color=ORANGE, marker="v", ms=MS + 0.4, label="RK3"),
    "rk4":   dict(color=TEAL,   marker="D", ms=MS - 0.5, label="RK4"),
}
PI_TICKS = ([0, np.pi / 2, np.pi, 3 * np.pi / 2, 2 * np.pi], ["0", r"$\pi/2$", r"$\pi$", r"$3\pi/2$", r"$2\pi$"])


def guide(ax, x, y, text=None, at=None, ls=DASH, **kw):
    """Black guide line (reference power law, asymptote) with an optional label at ``at``."""
    ax.plot(x, y, color=INK, lw=LW_REF, ls=ls, zorder=1.5)
    if text is not None:
        opts = dict(fontsize=FONT, ha="left", va="center")
        opts.update(kw)
        ax.text(at[0], at[1], text, **opts)


def log_minor(ax, axis="both"):
    for a in ((ax.xaxis, ax.yaxis) if axis == "both" else ((ax.xaxis,) if axis == "x" else (ax.yaxis,))):
        a.set_minor_locator(LogLocator(base=10.0, subs=np.arange(2, 10) * 0.1, numticks=100))
        a.set_minor_formatter(NullFormatter())


def sample(color=INK, ls="-", lw=LW, marker="none", fill=True, ms=MS, mew=0.5, **kw):
    """Key entry that is not tied to a plotted artist."""
    return Line2D([], [], color=color, ls=ls, lw=lw, marker=marker, ms=ms, mec=color, mew=mew,
                  mfc=color if fill else "white", **kw)


# ===========================================================================
# verification
# ===========================================================================
def fig_moin():
    d = load_npz("verification")
    if d is None:
        return
    fig, axes = figure(1, 2, height=1.80)
    ax = axes[0]
    times = d["moin_times"]
    for j, t in enumerate(times):
        ax.plot(d["moin_xf"], d["moin_exact"][j], color=INK, lw=LW, zorder=2)
    # the two schemes take alternate grid points, so that both stay visible
    ax.plot(d["moin_x"][0::2], d["moin_u_fd2_ab2"].T[0::2], **mk(SCHEME["fd2"], line=False, ms=MS - 0.4), zorder=3)
    ax.plot(d["moin_x"][1::2], d["moin_u_fd4_rk4"].T[1::2], **mk(SCHEME["fd4"], line=False, fill=False, ms=MS - 0.4), zorder=4)
    handles = [sample(label="Exact (Cole\u2013Hopf)"),
               sample(color=RED, marker="o", ms=MS - 0.4, ls="none", label="FC2, AB2"),
               sample(color=BLUE, marker="s", ms=MS - 0.4, fill=False, ls="none", label="FC4, RK4")]
    key(ax, handles=handles)
    ax.set_xlabel("$x$")
    ax.set_ylabel("$u(x,t)$")
    ax.set_xlim(0, 2 * np.pi)
    ax.set_ylim(-11.5, 11.5)
    ax.set_xticks(PI_TICKS[0])
    ax.set_xticklabels(PI_TICKS[1])
    subcaption(ax, "(a) Solution at $t=0.1$, 0.2, 0.4, 0.6 and 1", x=0.72)

    ax = axes[1]
    labels = {"fd2_ab2": ("FC2, AB2", SCHEME["fd2"]), "fd4_rk4": ("FC4, RK4", SCHEME["fd4"]),
              "fd6_rk4": ("FC6, RK4", SCHEME["fd6"]), "spec_rk4": ("Fourier, RK4", SCHEME["spec"])}
    for tag, (lab, st) in labels.items():
        ax.semilogy(times, d[f"moin_err_{tag}"], **mk(st), label=lab)
    ax.set_xlabel("$t$")
    ax.set_ylabel("Maximum error")
    key(ax)
    ax.set_ylim(2e-7, 1.0)
    log_minor(ax, "y")
    subcaption(ax, "(b) Error against the exact solution", x=0.72)
    savefig(fig, "verif_moin")


def fig_convergence():
    d = load_npz("verification")
    if d is None:
        return
    fig, axes = figure(1, 3, height=1.85)
    ax = axes[0]
    n = d["conv_n"]
    for tag, st in SCHEME.items():
        ax.loglog(n, d[f"conv_space_{tag}"], **mk(st), label=st["label"])
    for tag, p in (("fd2", 2), ("fd4", 4), ("fd6", 6)):
        y = d[f"conv_space_{tag}"][-1] * 0.3
        xx = np.array([128.0, 512.0])
        ax.loglog(xx, y * (xx / 512.0) ** (-p), color=SCHEME[tag]["color"], lw=LW_REF, ls=DASH, zorder=1.5)
    for tag, st in SCHEME.items():
        ax.text(620, d[f"conv_space_{tag}"][-1] * (0.45 if tag != "spec" else 1.0), st["label"], ha="left", va="center")
    ax.set_xlabel("$N$")
    ax.set_ylabel("Maximum error at $t=0.2$")
    ax.set_xscale("log", base=2)
    ax.set_xticks(n[::2])
    ax.set_xticklabels([str(int(v)) for v in n[::2]])
    ax.xaxis.set_minor_locator(NullLocator())
    ax.set_xlim(13, 5200)
    ax.set_ylim(1e-13, 5)
    ax.set_yticks([1e-12, 1e-9, 1e-6, 1e-3, 1])
    subcaption(ax, "(a) Spatial schemes")

    ax = axes[1]
    dt = d["conv_dt"]
    for tag, st in TIME.items():
        ax.loglog(dt, d[f"conv_time_{tag}"], **mk(st), label=st["label"])
        ax.text(dt[0] * 1.3, d[f"conv_time_{tag}"][0] * (2.2 if tag == "ab2" else 0.45 if tag == "rk2" else 1.0), st["label"],
                ha="left", va="center")
    for tag, p in (("euler", 1), ("ab2", 2), ("rk3", 3), ("rk4", 4)):
        y = d[f"conv_time_{tag}"][4] * (0.3 if tag != "ab2" else 3.5)
        xx = np.array([dt[4], dt[2]])
        ax.loglog(xx, y * (xx / dt[4]) ** p, color=TIME[tag]["color"], lw=LW_REF, ls=DASH, zorder=1.5)
        ax.text(dt[4] * 0.8, y, rf"$\Delta t^{p}$", ha="right", va="center")
    ax.set_xlabel(r"$\Delta t$")
    ax.set_ylabel("Error at $t=0.1$")
    ax.set_xlim(1.2e-5, 5.5e-3)
    ax.set_ylim(1e-14, 1.0)
    ax.set_yticks([1e-12, 1e-9, 1e-6, 1e-3, 1])
    log_minor(ax, "x")
    subcaption(ax, "(b) Time integrators")

    ax = axes[2]
    dts, drift = np.asarray(d["cons_dt"]), np.asarray(d["cons_drift"])
    ax.loglog(dts, drift, **mk(TIME["rk4"]), label="RK4")
    # guide lines: fifth power at the large steps, fourth power (the asymptotic order of RK4) at the small ones
    xx = np.array([dts[2], dts[0]])
    guide(ax, xx, 0.3 * drift[0] * (xx / dts[0]) ** 5, r"$\Delta t^{5}$", at=(dts[1], 0.12 * drift[1]), va="top")
    xx = np.array([dts[-1], dts[-3]])
    guide(ax, xx, 3.0 * drift[-1] * (xx / dts[-1]) ** 4, r"$\Delta t^{4}$", at=(dts[-2], 9.0 * drift[-2]), ls=DOT, ha="right", va="bottom")
    ax.set_xlabel(r"$10^{3}\,\Delta t$")
    ax.set_ylabel("Energy error, $\\max_t|K/K_0-1|$")
    ax.set_xticks(dts)
    ax.set_xticklabels([f"{1e3 * v:g}" for v in dts])
    ax.xaxis.set_minor_locator(NullLocator())
    ax.set_xlim(0.8 * dts.min(), 1.25 * dts.max())
    subcaption(ax, "(c) Energy conservation, RK4")
    savefig(fig, "verif_convergence")


def fig_conservation():
    d = load_npz("verification")
    if d is None:
        return
    fig, axes = figure(1, 2, height=1.80)
    ax = axes[0]
    forms = {"skew": dict(color=RED, marker="o", ms=MS, label="Conservative form"),
             "div": dict(color=BLUE, marker="s", ms=MS - 0.3, label="Divergence form"),
             "adv": dict(color=VIOLET, marker="^", ms=MS + 0.4, label="Advective form")}
    for conv, st in forms.items():
        t, ke = d[f"cons_t_{conv}4"], d[f"cons_ke_{conv}4"]
        ax.semilogy(t, ke, **mk(st), markevery=max(t.size // 9, 1), label=st["label"])
    t = d["cons_t_weno5"]
    ax.semilogy(t, d["cons_ke_weno5"], **mk("weno5"), markevery=max(t.size // 9, 1), label="WENO5")
    saw = (np.pi**2 / (6.0 * (1.0 + t) ** 2)) / 0.25
    ax.semilogy(t[t > 3], saw[t > 3], color=INK, lw=LW_REF, ls=DASH, label="Sawtooth asymptote")
    ax.axvline(1.0, color=INK, lw=0.5)
    ax.text(0.86, 3.4e-2, "shock forms", rotation=90, va="bottom", ha="right")
    ax.set_ylim(3e-2, 30)
    ax.set_xlim(0, 10)
    ax.set_xlabel("$t$")
    ax.set_ylabel("$K(t)/K(0)$")
    key(ax)
    subcaption(ax, "(a) Energy for the forms of the convective term", x=0.78)

    ax = axes[1]
    for order, tag in ((2, "fd2"), (4, "fd4"), (6, "fd6")):
        st = SCHEME[tag]
        t = d[f"cons_t_skew{order}"][1:]
        ax.semilogy(t, np.maximum(np.abs(d[f"cons_ke_skew{order}"][1:] - 1.0), 1e-17), **mk(st),
                    markevery=(order * 3, max(t.size // 8, 1)), label=st["label"])
    ax.set_xlabel("$t$")
    ax.set_ylabel("$|K(t)/K(0)-1|$")
    ax.set_xlim(0, 10)
    ax.set_ylim(1e-16, 1e-9)
    key(ax)
    subcaption(ax, "(b) Energy error of the conservative form", x=0.68)
    savefig(fig, "verif_conservation")


def fig_forcing():
    d = load_npz("verification")
    if d is None:
        return
    fig, axes = figure(1, 2, height=1.80)
    ax = axes[0]
    k = d["forcing_k"][1:-1]
    ax.loglog(k, d["forcing_measured"][1:-1], color=RED, lw=LW, label=f"Sample variance\n({int(d['forcing_nsamp'])} steps)")
    ax.loglog(k, d["forcing_theory"][1:-1], color=INK, lw=LW_REF, ls=DASH, label=r"$(2D/\Delta t)\,k^{\beta}$")
    ax.set_xlabel("$k$")
    ax.set_ylabel(r"$\langle|\hat\eta_k|^2\rangle$")
    key(ax)
    log_minor(ax)
    subcaption(ax, "(a) Spectrum of the force", x=0.75)

    ax = axes[1]
    ax.plot(d["forcing_x8192"], d["forcing_f8192"], color=GREY, lw=0.3, label="$N=8192$")
    ax.plot(d["forcing_x8192"][::16], d["forcing_f8192_filtered"], color=INK, lw=LW_REF, label="$N=8192$, modes\n$|k|\\leq255$")
    ax.plot(d["forcing_x512"][::4], d["forcing_f512"][::4], **mk(SCHEME["fd2"], line=False, ms=MS - 0.6), label="$N=512$, same seed")
    ax.set_xlim(2.0, 3.0)
    lim = 1.25 * np.abs(d["forcing_f512"]).max()
    ax.set_ylim(-2.2 * lim, 2.2 * lim)
    ax.set_xlabel("$x$")
    ax.set_ylabel(r"$\eta(x,t_1)$")
    key(ax)
    subcaption(ax, "(b) One realisation on two grids", x=0.78)
    savefig(fig, "verif_forcing")


# ===========================================================================
# DNS
# ===========================================================================
def refmap():
    """Colour map of the contour plots of the reference."""
    from matplotlib.colors import LinearSegmentedColormap

    return LinearSegmentedColormap.from_list("reference", MAP, N=256)


def fig_dns_fields():
    d = load_npz("dns_fd4")
    if d is None:
        return
    from matplotlib.patches import Rectangle

    from burgulence.filters import filter_cutoff

    fig = plt.figure(figsize=(WIDTH, 3.0), layout="constrained")
    fig.get_layout_engine().set(w_pad=0.025, h_pad=0.03, wspace=0.035, hspace=0.05)
    gs = fig.add_gridspec(2, 2, height_ratios=[1.12, 1.0], width_ratios=[1.35, 1.0])
    ax = fig.add_subplot(gs[0, :])
    vmax = 0.08
    im = ax.imshow(d["st_u"], origin="lower", aspect="auto", cmap=refmap(), vmin=-vmax, vmax=vmax,
                   extent=[0, 2 * np.pi, d["st_t"][0], d["st_t"][-1]], interpolation="nearest", rasterized=True)
    ax.grid(False)
    ax.set_xlabel("$x$")
    ax.set_ylabel("$t$")
    ax.set_xticks(PI_TICKS[0])
    ax.set_xticklabels(PI_TICKS[1])
    ax.tick_params(direction="out", top=False, right=False)
    cb = fig.colorbar(im, ax=ax, pad=0.012, aspect=12, extend="both", extendfrac=0.04)
    cb.set_label("$u$")
    cb.outline.set_linewidth(0.5)
    cb.ax.tick_params(direction="out", right=True)
    subcaption(ax, "(a) Space\u2013time diagram of the velocity")

    ax = fig.add_subplot(gs[1, 0])
    x, u = d["x"], d["u_final"]
    ax.plot(x, u, color=INK, lw=LW)
    ax.set_xlim(0, 2 * np.pi)
    ax.set_xticks(PI_TICKS[0])
    ax.set_xticklabels(PI_TICKS[1])
    ax.set_xlabel("$x$")
    ax.set_ylabel("$u(x, t=200)$")
    subcaption(ax, "(b) Velocity at the final time")

    # detail of the strongest shock, with the field truncated to the baseline LES grid; framed as the details of the reference
    ux = np.gradient(u, x)
    i0 = int(np.argmin(ux))
    half = 0.11
    xc = x[i0]
    sel = (x > xc - half) & (x < xc + half)
    lo, hi = u[sel].min(), u[sel].max()
    pad = 0.08 * (hi - lo)
    ax.add_patch(Rectangle((xc - half, lo - pad), 2 * half, hi - lo + 2 * pad, fill=False, ec=RED, lw=0.7, zorder=5))
    ax2 = fig.add_subplot(gs[1, 1])
    ax2.plot(x[sel], u[sel], color=INK, lw=LW, label="DNS, $N=8192$")
    ub = filter_cutoff(u, N_LES)
    xb = np.arange(N_LES) * 2 * np.pi / N_LES
    selb = (xb > xc - half) & (xb < xc + half)
    ax2.plot(xb[selb], ub[selb], color=INK, lw=0.4, ls=DASH, marker="o", ms=MS, mfc="white", mec=INK, mew=0.5,
             label="Truncated to $N=512$")
    ax2.set_xlim(xc - half, xc + half)
    ax2.set_ylim(lo - pad, hi + 5.5 * pad)
    ax2.set_xlabel("$x$")
    for sp in ax2.spines.values():
        sp.set_edgecolor(RED)
        sp.set_linewidth(0.7)
    key(ax2, outside=False, loc="upper right", handlelength=1.8)
    subcaption(ax2, "(c) Steepest shock at $t=200$")
    savefig(fig, "dns_fields")


def fig_dns_timeseries():
    js = load_json("dns")
    fig, axes = figure(1, 2, height=1.70)
    found = False
    # the reference realisation (seed 1) is drawn last, in black; the other realisations are context
    for seed in (4, 3, 2, 1):
        d = load_npz(f"dns_fd4{seed_tag(seed)}")
        if d is None:
            continue
        found = True
        ref = seed == 1
        style = dict(color=INK if ref else GREY, lw=LW if ref else 0.45, zorder=3 if ref else 2)
        axes[0].plot(d["t_block"], d["ke_block"] * 1e4, **style)
        tb, eb = d["t"], d["eps_visc"]
        nb = (tb.size - 1) // 10
        axes[1].plot(tb[1:1 + 10 * nb].reshape(nb, 10).mean(axis=1), eb[1:1 + 10 * nb].reshape(nb, 10).mean(axis=1) * 1e5,
                     **style)
    if not found:
        plt.close(fig)
        return
    eps_in = js["dns_fd4"]["eps_in"]
    axes[1].axhline(eps_in * 1e5, color=INK, lw=LW_REF, ls=DASH, zorder=4)
    for ax in axes:
        ax.axvspan(T0, T1, color=FILL, lw=0, zorder=0)
        ax.set_xlim(0, 200)
        ax.set_xlabel("$t$")
    axes[0].set_ylabel(r"$10^{4}\,K$")
    axes[1].set_ylabel(r"$10^{5}\,\varepsilon$")
    axes[0].set_ylim(0, None)
    axes[1].set_ylim(0, None)
    figkey(fig, [sample(label="Reference\nrealisation"), sample(color=GREY, lw=0.45, label="Other\nrealisations"),
                 sample(ls=DASH, lw=LW_REF, label=r"Injection rate $\varepsilon_{\rm in}$"),
                 plt.Rectangle((0, 0), 1, 1, fc=FILL, ec="none", label="Averaging\nwindow")])
    subcaption(axes[0], "(a) Kinetic energy")
    subcaption(axes[1], "(b) Viscous dissipation rate")
    savefig(fig, "dns_timeseries")


def _mean_dns(key_, seeds=(1, 2, 3, 4)):
    vals = []
    for s in seeds:
        d = load_npz(f"dns_fd4{seed_tag(s)}")
        if d is not None:
            vals.append(d[key_])
    return np.mean(vals, axis=0), len(vals)


def fig_dns_spectrum():
    d = load_npz("dns_fd4")
    if d is None:
        return
    from burgulence import diagnostics as dg

    k = d["k"]
    e, nseed = _mean_dns("E")
    nu, D, beta = 1e-5, 1e-6, -0.75
    fig, axes = figure(1, 3, height=1.75)
    ax = axes[0]
    # cut-off wavenumbers of three of the LES grids, marked on the upper axis
    for n in (64, 512, 2048):
        ax.axvline(n // 2, color=GREY, lw=0.5, zorder=1)
    for n, lab in ((64, "$N=64$"), (512, "512"), (2048, "2048")):
        ax.text(n // 2, 1.02, lab, transform=ax.get_xaxis_transform(), ha="center", va="bottom")
    ax.loglog(k[1:-1], e[1:-1], color=INK, lw=LW)
    kk = np.array([6.0, 150.0])
    guide(ax, kk, 3.5e-5 * (kk / 6.0) ** -1.5, "$k^{-3/2}$", at=(40, 4.0e-6), va="bottom")
    kk = np.array([200.0, 4000.0])
    guide(ax, kk, 0.35 * D * kk ** (beta - 2) / (2 * nu), r"$\propto k^{\beta-2}$", at=(170, 4.0e-11), ls=DOT, ha="right")
    ax.set_xlabel("$k$")
    ax.set_ylabel("$E(k)$")
    ax.set_xlim(1, 4096)
    ax.set_ylim(1e-12, 2e-4)
    ax.set_yticks([1e-12, 1e-10, 1e-8, 1e-6, 1e-4])
    log_minor(ax)
    subcaption(ax, "(a) Energy spectrum")

    ax = axes[1]
    for seed in (1, 2, 3, 4):
        ds = load_npz(f"dns_fd4{seed_tag(seed)}")
        if ds is not None:
            ax.semilogx(k[1:-1], ds["E"][1:-1] * k[1:-1] ** 1.5 * 1e4, color=GREY, lw=0.35, zorder=1.5)
    ax.semilogx(k[1:-1], e[1:-1] * k[1:-1] ** 1.5 * 1e4, color=INK, lw=LW)
    ax.set_xlabel("$k$")
    ax.set_ylabel(r"$10^{4}\,k^{3/2}E(k)$")
    ax.set_xlim(1, 4096)
    ax.set_ylim(0, 1.6)
    log_minor(ax, "x")
    key(ax, handles=[sample(label="Mean"), sample(color=GREY, lw=0.35, label="Realisations")], outside=False, loc="upper right")
    subcaption(ax, "(b) Compensated spectrum")

    ax = axes[2]
    ls = dg.local_slope(k[1:-1], e[1:-1], 0.2)
    ax.semilogx(k[3:-1], ls[2:], color=INK, lw=LW)
    for val, lab, xpos, ha in ((-1.5, "$-3/2$", 3300, "right"), (-2.0, "$-2$", 3300, "right"), (-2.75, r"$\beta-2$", 1.3, "left")):
        ax.axhline(val, color=INK, lw=LW_REF, ls=DASH, zorder=1.5)
        ax.text(xpos, val + 0.05, lab, ha=ha, va="bottom")
    ax.set_xlabel("$k$")
    ax.set_ylabel(r"${\rm d}\ln E/{\rm d}\ln k$")
    ax.set_xlim(1, 4096)
    ax.set_ylim(-3.4, -0.8)
    log_minor(ax, "x")
    subcaption(ax, "(c) Local slope")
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
    fig, axes = figure(1, 2, height=1.75)
    ax = axes[0]
    ax.semilogx(k[1:], cin[1:] / eps, color=RED, lw=LW, label="Injection")
    ax.semilogx(k[1:], diss[1:] / eps, color=BLUE, lw=LW, label="Dissipation")
    ax.semilogx(k[1:], flux[1:] / eps, color=INK, lw=LW, label=r"Flux $\Pi(k)$")
    ax.semilogx(k[1:], (cin[1:] - diss[1:]) / eps, color=VIOLET, lw=1.3, ls=DOT, label="Injection $-$\ndissipation")
    ax.set_xlabel("$k$")
    ax.set_ylabel(r"Cumulative rate / $\varepsilon_{\rm in}$")
    ax.set_xlim(1, 4096)
    ax.set_ylim(0, 1.05)
    key(ax)
    log_minor(ax, "x")
    subcaption(ax, "(a) Spectral energy budget", x=0.7)

    ax = axes[1]
    sel = slice(2, -1)
    comp = e[sel] * k[sel] ** (5.0 / 3.0) / np.maximum(flux[sel], 1e-30) ** (2.0 / 3.0)
    good = flux[sel] > 0.02 * eps
    ax.loglog(k[sel][good], comp[good], color=INK, lw=LW)
    ax.set_xlabel("$k$")
    ax.set_ylabel(r"$E(k)\,k^{5/3}\,\Pi(k)^{-2/3}$")
    ax.set_xlim(1, 4096)
    ax.set_ylim(0.01, 3)
    log_minor(ax)
    subcaption(ax, "(b) Flux-compensated spectrum")
    savefig(fig, "dns_budget")


def fig_dns_structure():
    d = load_npz("dns_fd4")
    js = load_json("dns")
    if d is None or "sf" not in d:
        return
    ens = load_npz("dns_ensemble")
    if ens is None:
        return
    sf, s3, visc, forc = ens["sf"], ens["s3"], ens["khm_visc"], ens["khm_forc"]
    r = d["r"]
    orders = d["sf_orders"]
    urms = js["dns_fd4"]["urms"]
    fig, axes = figure(1, 3, height=1.80)
    ax = axes[0]
    ax.axvspan(ens["zeta_range"][0], ens["zeta_range"][1], color=FILL, lw=0, zorder=0)
    for i, p in enumerate(orders[:6]):
        ax.loglog(r, sf[i] / urms**p, color=SEQUENCE[i], lw=LW, label=f"${p}$")
    ax.set_xlabel("$r$")
    ax.set_ylabel(r"$S_p(r)/u_{\rm rms}^p$")
    ax.set_xlim(r[0], 2 * np.pi)
    ax.set_ylim(1.5e-4, 3e2)
    key(ax, outside=False, loc="lower right", ncols=3, title="Order $p$", handlelength=1.3, handletextpad=0.4, columnspacing=0.8)
    log_minor(ax)
    subcaption(ax, "(a) Structure functions")

    ax = axes[1]
    rlo, rhi = ens["zeta_range"]
    zeta = ens["zeta"]
    pp = np.linspace(0, 8.4, 200)
    guide(ax, pp, np.minimum(pp / 4.0, 1.0))
    ax.plot(orders, zeta, **mk(dict(color=RED, marker="o", ms=MS), line=False), label=f"${rlo:.3f}<r<{rhi:.1f}$")
    ax.plot(orders, ens["zeta_lo"], **mk(dict(color=BLUE, marker="^", ms=MS + 0.4), line=False, fill=False),
            label=f"${rlo:.3f}<r<0.08$")
    ax.plot(orders, ens["zeta_hi"], **mk(dict(color=VIOLET, marker="v", ms=MS + 0.4), line=False, fill=False),
            label=f"$0.08<r<{rhi:.1f}$")
    handles, labels = ax.get_legend_handles_labels()
    handles.append(sample(ls=DASH, lw=LW_REF))
    labels.append(r"$\min(-\beta p/3,\,1)$")
    key(ax, handles, labels, outside=False, loc="lower right", handlelength=1.8, handletextpad=0.4)
    ax.set_xlabel("$p$")
    ax.set_ylabel(r"$\zeta_p$")
    ax.set_xlim(0, 8.5)
    ax.set_ylim(0, 1.2)
    subcaption(ax, "(b) Scaling exponents")

    ax = axes[2]
    ax.loglog(r, -s3, color=INK, lw=LW, label="DNS")
    ax.loglog(r, -(visc + forc), **mk(dict(color=RED, marker="o", ms=MS), fill=False, line=False),
              markevery=(2, max(r.size // 9, 1)), label="Exact relation")
    ax.loglog(r, -forc, color=BLUE, lw=LW, label="Forcing term")
    xx = np.array([8e-3, 0.5])
    guide(ax, xx, 1.6e-8 * (xx / 8e-3) ** 0.75, r"$r^{-\beta}$", at=(0.09, 4.0e-8), va="top")
    ax.set_xlabel("$r$")
    ax.set_ylabel(r"$-\langle(\delta_r u)^3\rangle$")
    ax.set_xlim(r[0], np.pi)
    ax.set_ylim(3e-10, 6e-1)
    key(ax, outside=False, loc="upper left", handlelength=1.8)
    log_minor(ax)
    subcaption(ax, "(c) Third-order relation")
    savefig(fig, "dns_structure")


def fig_dns_pdfs():
    d = load_npz("dns_ensemble")
    if d is None or "pdf" not in d:
        return
    fig, axes = figure(1, 2, height=1.75)
    ax = axes[0]
    c = d["pdf_centres"]
    h = 2 * np.pi / N_DNS
    for j, s in enumerate(d["pdf_seps"]):
        pdf = d["pdf"][j]
        m = pdf > 0
        ax.semilogy(c[m], pdf[m], color=SEQUENCE[j], lw=LW, label=f"$r={s * h:.2g}$")
    ax.semilogy(c, np.exp(-0.5 * c**2) / np.sqrt(2 * np.pi), color=INK, lw=LW_REF, ls=DASH, label="Gaussian")
    ax.set_xlim(-24, 12)
    ax.set_ylim(1e-7, 2)
    ax.set_xlabel(r"$\delta_r u/\sigma_r$")
    ax.set_ylabel("Probability density")
    key(ax)
    notes = [subcaption(ax, "(a) Velocity increments", x=0.7)]

    ax = axes[1]
    g = d["gpdf_centres"]
    m = d["gpdf_neg"] > 0
    ax.loglog(g[m], d["gpdf_neg"][m], color=RED, lw=LW, label=r"$\xi<0$")
    m = d["gpdf_pos"] > 0
    ax.loglog(g[m], d["gpdf_pos"][m], color=BLUE, lw=LW, label=r"$\xi>0$")
    xx = np.array([5.0, 40.0])
    ax.loglog(xx, 2.5e-3 * (xx / 5.0) ** -3.0, color=INK, lw=LW_REF, ls=DOT, label=r"$|\xi|^{-3}$")
    ax.loglog(xx, 2.5e-3 * (xx / 5.0) ** -3.5, color=INK, lw=LW_REF, ls=DASH, label=r"$|\xi|^{-7/2}$")
    ax.set_xlabel(r"$|\xi|$,  $\xi=u_x/\langle u_x^2\rangle^{1/2}$")
    ax.set_ylabel("Probability density")
    ax.set_xlim(0.1, 100)
    ax.set_ylim(1e-8, 2)
    key(ax)
    log_minor(ax)
    notes.append(subcaption(ax, "(b) Velocity gradient", x=0.65))
    align_subcaptions(fig, notes)
    savefig(fig, "dns_pdfs")


# ===========================================================================
# a priori analysis
# ===========================================================================
AP_MODELS = {
    "smag": dict(STYLE["smag"], label="Smagorinsky"),
    "wl": dict(STYLE["dwl"], label="Wong\u2013Lilly"),
    "grad": dict(STYLE["grad"], label="Gradient"),
    "mixed": dict(STYLE["dgrad"], label="Mixed"),
}


def n_axis(ax, every=2, label="$N$"):
    """Axis of the grid size: one tick per grid of the sweep, every other one labelled."""
    ax.set_xscale("log", base=2)
    ax.set_xticks(SWEEP_N)
    ax.set_xticklabels([str(n) if i % every == 0 else "" for i, n in enumerate(SWEEP_N)])
    ax.xaxis.set_minor_locator(NullLocator())
    ax.set_xlim(SWEEP_N[0] / 1.35, SWEEP_N[-1] * 1.35)
    if label:
        ax.set_xlabel(label)


def fig_apriori_fields():
    d = load_npz("apriori")
    if d is None:
        return
    fig, axes = figure(2, 2, height=3.15)
    x = d["box_x"]
    # window around the largest stress
    i0 = int(np.argmax(d["box_tau"]))
    lo, hi = max(i0 - 28, 0), min(i0 + 28, x.size)
    sl = slice(lo, hi)
    ax = axes[0, 0]
    ax.plot(x[sl], d["box_ubar"][sl], **mk(dict(color=INK, marker="o", ms=MS - 0.8)))
    ax.set_xlabel("$x$")
    ax.set_ylabel(r"$\bar u$")
    subcaption(ax, "(a) Filtered velocity")
    ax = axes[0, 1]
    ax.plot(x[sl], d["box_tau"][sl] * 1e4, color=INK, lw=LW_REF, label="Exact")
    for j, (name, field) in enumerate((("grad", "box_tau_grad"), ("smag", "box_tau_smag"), ("wl", "box_tau_wl"))):
        st = AP_MODELS[name]
        ax.plot(x[sl], d[field][sl] * 1e4, **mk(st, ms=st["ms"] - 0.8), markevery=(j, 3), label=st["label"])
    ax.set_xlabel("$x$")
    ax.set_ylabel(r"$10^{4}\,\tau$")
    key(ax)
    subcaption(ax, "(b) Subgrid stress", x=0.75)

    # conditional mean of the exact stress given the resolved gradient
    ax = axes[1, 0]
    sig, delta = float(d["box_s_std"]), float(d["box_delta"])
    sc = d["box_cond_s"]
    norm = delta**2 * sig**2
    m = np.isfinite(d["box_cond_tau_neg"])
    ax.loglog(sc[m], d["box_cond_tau_neg"][m] / norm, **mk(dict(color=RED, marker="o", ms=MS - 0.4)), label="$S<0$")
    m = np.isfinite(d["box_cond_tau_pos"])
    ax.loglog(sc[m], d["box_cond_tau_pos"][m] / norm, **mk(dict(color=BLUE, marker="s", ms=MS - 0.6), fill=False), label="$S>0$")
    ss = np.array([0.05, 40.0])
    ax.loglog(ss, ss**2 / 12.0, color=INK, lw=LW_REF, ls=DASH, label="Gradient model,\n$S^2/12$")
    js = load_json("apriori")
    c2 = js["cases"]["box_fd4"][str(N_LES)]["cs2_diss"]
    ax.loglog(ss, 2.0 * c2 * ss**2, color=INK, lw=LW_REF, ls=DOT, label=f"Smagorinsky,\n$C_s^2={c2:.2f}$ ($S<0$)")
    ax.set_xlabel(r"$|S|/S_{\rm rms}$")
    ax.set_ylabel(r"$\langle\tau\,|\,S\rangle/(\Delta^2 S_{\rm rms}^2)$")
    ax.set_xlim(0.04, 20)
    ax.set_ylim(2e-3, 1e2)
    key(ax)
    log_minor(ax)
    subcaption(ax, "(c) Conditional mean of the stress", x=0.75)

    ax = axes[1, 1]
    c = d["box_pi_centres"]
    for tag, lsty, lab in (("box", "-", "box"), ("cut", DASH, "cut-off")):
        m = d[f"{tag}_pi_pos"] > 0
        ax.loglog(c[m], d[f"{tag}_pi_pos"][m], color=RED, ls=lsty, lw=LW, label=rf"$\Pi_\Delta>0$, {lab}")
        m = d[f"{tag}_pi_neg"] > 0
        if m.sum() > 2:
            ax.loglog(c[m], d[f"{tag}_pi_neg"][m], color=BLUE, ls=lsty, lw=LW, label=rf"$\Pi_\Delta<0$, {lab}")
    ax.set_xlabel(r"$|\Pi_\Delta|/\langle\Pi_\Delta\rangle$")
    ax.set_ylabel("Probability density")
    ax.set_xlim(1e-2, 3e3)
    key(ax)
    log_minor(ax)
    subcaption(ax, "(d) Subgrid transfer", x=0.75)
    savefig(fig, "apriori_fields")


def fig_apriori_correlations():
    js = load_json("apriori")
    if js is None:
        return
    fig, axes = figure(2, 3, height=2.60, sharex=True, sharey=True)
    levels = (("stress", "Stress"), ("force", "Force"), ("transfer", "Transfer"))
    letters = iter("abcdef")
    for row, (case, lab) in enumerate((("box_fd4", "box filter"), ("cut_spec", "cut-off filter"))):
        for col, (level, title) in enumerate(levels):
            ax = axes[row, col]
            for name, st in AP_MODELS.items():
                y = [js["cases"][case][str(n)][f"corr_{level}_{name}"] for n in SWEEP_N]
                ax.plot(SWEEP_N, y, **mk(st), label=st["label"])
            n_axis(ax, label="$N$" if row == 1 else None)
            ax.set_ylim(0.0, 1.08)
            if col == 0:
                ax.set_ylabel("Correlation")
            subcaption(ax, f"({next(letters)}) {title}, {lab}")
    figkey(fig, *axes[0, 0].get_legend_handles_labels())
    savefig(fig, "apriori_correlations")


def _les_summary():
    return load_json("les") or {}


def fig_coefficients():
    """Model coefficients from the a priori tests, the LES and the single-shock analysis."""
    js = load_json("apriori")
    les = _les_summary()
    shock = load_json("shock") or {}
    if js is None:
        return
    fig, axes = figure(1, 2, height=1.95)
    ax = axes[0]
    c = js["cases"]["box_fd4"]
    cont = js.get("continuum", {})
    black = dict(color=INK, marker="o", ms=MS)
    dyn = dict(STYLE["dsmag"])
    if all("eps_sgs" in cont.get(str(n), {}) for n in SWEEP_N):
        flux = [c[str(n)]["cs2_diss"] * cont[str(n)]["eps_sgs"] / c[str(n)]["eps_sgs"] for n in SWEEP_N]
        ax.plot(SWEEP_N, flux, **mk(black, fill=False), label="A priori,\nflux-matched")
    ax.plot(SWEEP_N, [c[str(n)]["cs2_diss"] for n in SWEEP_N], **mk(black), label="A priori,\ndissipation-matched")
    ax.plot(SWEEP_N, [c[str(n)]["cs2_dyn"] for n in SWEEP_N], **mk(dyn, fill=False), label="A priori,\ndynamic procedure")
    y = [les.get(f"les{n}_fd4rk4_dsmag", {}).get("coef_mean", np.nan) for n in SWEEP_N]
    ax.plot(SWEEP_N, y, **mk(dyn), label="LES, dynamic\nSmagorinsky")
    y = [les.get(f"les{n}_fd4rk4_dgrad", {}).get("coef_mean", np.nan) + 1.0 / 24.0 for n in SWEEP_N]
    ax.plot(SWEEP_N, y, **mk("dgrad"), label="LES, dynamic\nmixed ($C+1/24$)")
    if "fd4_trap" in shock:
        ax.axhline(shock["fd4_trap"]["cs2_fixed"], color=INK, lw=LW_REF, ls=DASH, label="Single-shock\nfixed point")
    ax.axhline(0.16**2, color=INK, lw=LW_REF, ls=DOT, label="$C_s=0.16$")
    n_axis(ax)
    ax.set_ylabel("$C_s^2$")
    ax.set_ylim(0, 0.44)
    key(ax)
    subcaption(ax, "(a) Smagorinsky coefficient", x=0.8)

    ax = axes[1]
    nn = np.array(SWEEP_N, dtype=float)
    wl = dict(STYLE["dwl"])
    ax.loglog(SWEEP_N, [100 * c[str(n)]["cwl_diss"] for n in SWEEP_N], **mk(black), label="A priori,\ndissipation-matched")
    ax.loglog(SWEEP_N, [100 * c[str(n)]["cwl_dyn"] for n in SWEEP_N], **mk(wl, fill=False), label="A priori,\ndynamic procedure")
    y = np.array([100 * les.get(f"les{n}_fd4rk4_dwl", {}).get("coef_mean", np.nan) for n in SWEEP_N])
    ax.loglog(SWEEP_N, y, **mk(wl), label="LES, dynamic\nWong\u2013Lilly")
    if np.isfinite(y).any():
        i = int(np.where(np.isfinite(y))[0][len(np.where(np.isfinite(y))[0]) // 2])
        ax.loglog(nn, y[i] * (nn / nn[i]) ** (1.0 / 3.0), color=INK, lw=LW_REF, ls=DASH, label=r"$\propto N^{1/3}$")
    n_axis(ax)
    ax.set_yticks([0.5, 1, 2, 4])
    ax.set_yticklabels(["0.5", "1", "2", "4"])
    ax.yaxis.set_minor_locator(NullLocator())
    ax.set_ylim(0.4, 6)
    ax.set_ylabel(r"$10^{2}\,C_{\rm WL}$")
    key(ax)
    subcaption(ax, "(b) Wong\u2013Lilly coefficient", x=0.8)
    savefig(fig, "coefficients")


# ===========================================================================
# a posteriori LES
# ===========================================================================
NUMERICS = {"fd2ab2": "FC2, AB2", "fd4rk4": "FC4, RK4"}


def two_lines(label, limit=12):
    """Break a long key entry after its first word."""
    return label.replace(" ", "\n", 1) if len(label) > limit else label


def model_handles(models, **kw):
    return [sample(color=STYLE[m]["color"], marker=STYLE[m]["marker"], ms=STYLE[m]["ms"], ls=STYLE[m]["ls"],
                   label=two_lines(STYLE[m]["label"]), **kw) for m in models]


_LES_CACHE = {}


def les_arrays(name):
    if "all" not in _LES_CACHE:
        _LES_CACHE["all"] = load_npz("les") or {}
    pre = name + "/"
    out = {k[len(pre):]: v for k, v in _LES_CACHE["all"].items() if k.startswith(pre)}
    return out or None


def fig_les_fields():
    fig, axes = figure(2, 1, height=2.45, sharex=True, sharey=True)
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
                ax.plot(x, a["u_final"], color=STYLE[model]["color"], lw=LW)
        ax.plot(x, ref["u_ref_final"], color=INK, lw=LW)
        ax.set_ylabel(r"$\bar u(x, t=200)$")
        ax.set_xlim(0, 2 * np.pi)
        ax.set_xticks(PI_TICKS[0])
        ax.set_xticklabels(PI_TICKS[1])
        if lab == "b":
            ax.set_xlabel("$x$")
        subcaption(ax, f"({lab}) {title}")
    if not ok:
        plt.close(fig)
        return
    figkey(fig, [sample(label="Filtered DNS"), sample(color=STYLE["none"]["color"], label="No closure"),
                 sample(color=STYLE["dsmag"]["color"], label="Dynamic\nSmagorinsky")])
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
    fig, axes = figure(2, 6, height=2.50, sharex=True, sharey=True)
    fig.get_layout_engine().set(wspace=0.0, w_pad=0.015)
    for row, (tag, title) in enumerate(NUMERICS.items()):
        for col, model in enumerate(MODELS):
            ax = axes[row, col]
            ax.plot(xd[seld], ud[seld], color=GREY, lw=0.5, zorder=1)
            ax.plot(x[sel], base["u_ref_final"][sel], color=INK, lw=LW, marker="o", ms=MS - 1.4, zorder=2)
            a = les_arrays(f"les{N_LES}_{tag}_{model}")
            if a is not None:
                st = STYLE[model]
                ax.plot(x[sel], a["u_final"][sel], **mk(st, fill=False, ms=st["ms"] - 0.6, ls="-"), zorder=3)
            if row == 0:
                ax.set_title(two_lines(STYLE[model]["label"], limit=8), linespacing=1.0)
            if row == 1:
                ax.set_xlabel("$x$")
            if col == 0:
                ax.set_ylabel(r"$\bar u$")
            ax.set_xlim(xc - half, xc + half)
            ax.xaxis.set_major_locator(MaxNLocator(2))
            ax.grid(False)
        subcaption(axes[row, 2], f"({'ab'[row]}) {title}", x=1.03, span=True)
    figkey(fig, [sample(color=GREY, lw=0.5, label="DNS"), sample(marker="o", ms=MS - 1.4, label="Filtered\nDNS"),
                 sample(marker="s", fill=False, ms=MS - 0.6, label="LES")])
    savefig(fig, "les_zoom")


def fig_les_energy():
    fig, axes = figure(2, 2, height=2.95, sharex=True, gridspec_kw=dict(height_ratios=[1.15, 1.0]))
    ok = False
    for col, (tag, title) in enumerate(NUMERICS.items()):
        ref = les_arrays(f"les{N_LES}_{tag}_dsmag")
        if ref is None or "ke_block_ref" not in ref:
            continue
        ok = True
        tr, kr = ref["t_block_ref"], ref["ke_block_ref"]
        for j, model in enumerate(MODELS):
            a = les_arrays(f"les{N_LES}_{tag}_{model}")
            if a is None:
                continue
            every = (0.03 + 0.025 * j, 0.16)
            axes[0, col].plot(a["t_block"], a["ke_block"] * 1e4, color=STYLE[model]["color"], lw=LW)
            m = min(a["ke_block"].size, kr.size)
            axes[1, col].plot(a["t_block"][:m], (a["ke_block"][:m] - kr[:m]) / kr[100:].mean() * 100.0,
                              **mk(model, ms=STYLE[model]["ms"] - 0.5), markevery=every)
        axes[0, col].plot(tr, kr * 1e4, color=INK, lw=LW_REF)
        axes[1, col].axhline(0.0, color=INK, lw=LW_REF)
        axes[1, col].set_xlabel("$t$")
        axes[0, col].set_xlim(0, 200)
        subcaption(axes[0, col], f"({'ab'[col]}) {title}: resolved energy")
        subcaption(axes[1, col], f"({'cd'[col]}) {title}: difference from the DNS")
    if not ok:
        plt.close(fig)
        return
    lo = min(axes[1, 0].get_ylim()[0], axes[1, 1].get_ylim()[0])
    hi = max(axes[1, 0].get_ylim()[1], axes[1, 1].get_ylim()[1])
    for ax in axes[1]:
        ax.set_ylim(lo, hi)
    axes[0, 0].set_ylabel(r"$10^{4}\,K^{R}$")
    axes[1, 0].set_ylabel(r"$(K^{R}-K^{R}_{\rm DNS})/\langle K^{R}_{\rm DNS}\rangle$  (%)")
    figkey(fig, model_handles(MODELS) + [sample(lw=LW_REF, label="Filtered\nDNS")])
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
    fig, axes = figure(2, 2, height=3.05, sharex=True, gridspec_kw=dict(height_ratios=[1.25, 1.0]))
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
        ax.loglog(dns["k"][1:1200], dns["E"][1:1200], color=GREY, lw=LW)
        for j, model in enumerate(MODELS):
            a = les_arrays(f"les{N_LES}_{tag}_{model}")
            if a is None or "E" not in a:
                continue
            kb, eb = logbin(k, a["E"][1:-1])
            every = (12 + j, 6)
            ax.loglog(kb, eb, **mk(model, ms=STYLE[model]["ms"] - 0.5), markevery=every)
            axes[1, col].loglog(kb, eb / erb, **mk(model, ms=STYLE[model]["ms"] - 0.5), markevery=every)
        ax.loglog(kb, erb, color=INK, lw=LW_REF)
        ax.set_xlim(1, 400)
        ax.set_ylim(5e-9, 1e-4)
        axes[1, col].axhline(1.0, color=INK, lw=LW_REF)
        axes[1, col].set_ylim(0.45, 12)
        axes[1, col].set_yticks([0.5, 1, 2, 5, 10])
        axes[1, col].set_yticklabels(["0.5", "1", "2", "5", "10"])
        axes[1, col].yaxis.set_minor_locator(NullLocator())
        axes[1, col].set_xlabel("$k$")
        log_minor(ax)
        log_minor(axes[1, col], "x")
        subcaption(ax, f"({'ab'[col]}) {title}: spectra")
        subcaption(axes[1, col], f"({'cd'[col]}) {title}: ratio to the DNS")
    if not ok:
        plt.close(fig)
        return
    axes[0, 0].set_ylabel("$E(k)$")
    axes[1, 0].set_ylabel(r"$E_{\rm LES}(k)/E_{\rm DNS}(k)$")
    figkey(fig, model_handles(MODELS) + [sample(lw=LW_REF, label="Filtered\nDNS"), sample(color=GREY, label="DNS")])
    savefig(fig, "les_spectra")


def fig_les_coefficients():
    """Dynamic coefficients against time, and the Wong-Lilly coefficient against the shock amplitude."""
    shock = load_json("shock") or {}
    les = load_json("les") or {}
    fig, axes = figure(2, 2, height=3.20)
    spec = (("dsmag", "$C_s^2$", 1.0, axes[0, 0]), ("dgrad", "$C$", 1.0, axes[0, 1]),
            ("dwl", r"$10^{2}\,C_{\rm WL}$", 100.0, axes[1, 0]))
    ok = False
    nblock = 50
    for model, ylabel, fac, ax in spec:
        for tag, scheme in (("fd2ab2", "fd2"), ("fd4rk4", "fd4")):
            a = les_arrays(f"les{N_LES}_{tag}_{model}")
            if a is None:
                continue
            ok = True
            st = SCHEME[scheme]
            t, c = a["t"], a["coef"]
            ax.plot(t[1:], c[1:] * fac, color=st["color"], lw=0.3, alpha=0.35)
            nb = (t.size - 1) // nblock
            ax.plot(t[1:1 + nblock * nb].reshape(nb, nblock).mean(axis=1), c[1:1 + nblock * nb].reshape(nb, nblock).mean(axis=1) * fac,
                    color=st["color"], lw=LW_REF)
            fp = shock.get(f"{scheme}_trap", {}).get("cs2_fixed")
            if fp is not None and model in ("dsmag", "dgrad"):
                val = fp if model == "dsmag" else fp - 1.0 / 24.0
                ax.axhline(val, color=st["color"], lw=LW_REF, ls=DASH)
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
        ax.plot(tb, 100.0 * theta * ab * h ** (-1.0 / 3.0), color=INK, lw=LW_REF, ls=DOT)
    for tag, scheme in (("fd2ab2", "fd2"), ("fd4rk4", "fd4")):
        a = les_arrays(f"les{N_LES}_{tag}_dwl")
        if a is None:
            continue
        st = SCHEME[scheme]
        cs = np.interp(a["amp_t"], a["t"], a["coef"])
        sel = a["amp_t"] >= 5.0
        ax2.plot(100.0 * a["amp"][sel], 100.0 * cs[sel], ls="none", marker="o", ms=1.4, color=st["color"], alpha=0.35,
                 mec="none", rasterized=True)
    # all points lie inside the axes; the two lines are explained in the key of the figure and in the caption
    amax = 0.14
    aa = np.array([0.0, amax])
    if theta_fp is not None:
        ax2.plot(100.0 * aa, 100.0 * theta_fp * aa * h ** (-1.0 / 3.0), color=INK, lw=LW_REF, ls=DASH)
    if name in les:
        ax2.plot(100.0 * aa, 100.0 * les[name]["theta_ratio"] * aa * h ** (-1.0 / 3.0), color=INK, lw=LW_REF, ls=DOT)
    ax2.set_xlabel(r"$10^{2}\,a_{\rm eff}$")
    ax2.set_ylabel(r"$10^{2}\,C_{\rm WL}$")
    ax2.set_xlim(0, 100.0 * amax)
    ax2.set_ylim(0, None)
    subcaption(axes[0, 0], "(a) Dynamic Smagorinsky")
    subcaption(axes[0, 1], "(b) Dynamic mixed")
    subcaption(axes[1, 0], "(c) Dynamic Wong\u2013Lilly")
    subcaption(axes[1, 1], "(d) Coefficient and shock amplitude")
    figkey(fig, [sample(color=SCHEME["fd2"]["color"], lw=LW_REF, label="FC2, AB2"),
                 sample(color=SCHEME["fd4"]["color"], lw=LW_REF, label="FC4, RK4"),
                 sample(lw=LW_REF, ls=DASH, label="Single-shock\nfixed point"),
                 sample(lw=LW_REF, ls=DOT, label=r"$\theta\,a_{\rm eff}\,h^{-1/3}$," + "\nLES mean " + r"$\theta$")])
    savefig(fig, "les_coefficients")


def fig_les_errors():
    les = _les_summary()
    if not les:
        return
    rows = list(MODELS)
    numerics = (("fd2rk4", SCHEME["fd2"]), ("fd4rk4", SCHEME["fd4"]), ("fd6rk4", SCHEME["fd6"]), ("specrk4", SCHEME["spec"]))
    metrics = (("err_l2", "$e_u$", "Pointwise error"), ("spec_err", "$e_E$", "Spectral error"),
               ("ke_ratio", r"$K^R/K^R_{\rm DNS}$", "Resolved energy"))
    fig, axes = figure(1, 3, height=1.95, sharey=True)
    notes = []
    for ax, (metric, xlabel, title), lab in zip(axes, metrics, "abc"):
        for j, model in enumerate(rows):
            for i, (tag, st) in enumerate(numerics):
                yy = j + (i - 1.5) * 0.2
                r = les.get(f"les{N_LES}_{tag}_{model}", {})
                if metric in r:
                    ax.plot(r[metric], yy, **mk(st, line=False), zorder=3)
                r = les.get(f"les{N_LES}_{tag}_{model}_stag", {})
                if metric in r:
                    ax.plot(r[metric], yy, **mk(st, line=False, fill=False), zorder=3)
        ax.set_yticks(range(len(rows)))
        ax.set_yticklabels([two_lines(STYLE[m]["label"]) for m in rows])
        for text in ax.get_yticklabels():
            text.set_multialignment("right")
        ax.set_ylim(len(rows) - 0.5, -0.5)
        ax.set_xlabel(xlabel)
        ax.grid(axis="y", visible=False)
        ax.tick_params(axis="y", length=0)
        for j in range(len(rows) - 1):
            ax.axhline(j + 0.5, color=INK, lw=0.3, zorder=1)
        if metric == "ke_ratio":
            ax.axvline(1.0, color=INK, lw=LW_REF, ls=DASH, zorder=2)
            ax.xaxis.set_major_locator(MaxNLocator(4))
        else:
            ax.set_xlim(0, None)
        notes.append(subcaption(ax, f"({lab}) {title}"))
    align_subcaptions(fig, notes)
    handles = [sample(color=st["color"], marker=st["marker"], ms=st["ms"], ls="none", label=st["label"]) for _, st in numerics]
    handles += [sample(marker="o", ls="none", label="Wide SGS\nstencil"), sample(marker="o", ls="none", fill=False, label="Compact SGS\nstencil")]
    figkey(fig, handles)
    savefig(fig, "les_errors")


def _seed_stats(les, n, model, key_, tag="fd4rk4"):
    vals = []
    for seed in (1, 2, 3, 4):
        r = les.get(f"les{n}_{tag}_{model}{seed_tag(seed)}", {})
        if key_ in r:
            vals.append(r[key_])
    return np.array(vals)


def fig_sweep():
    les = _les_summary()
    if not les:
        return
    metrics = (("err_l2", "$e_u$", True, "Pointwise error"), ("spec_err", "$e_E$", True, "Spectral error"),
               ("ke_ratio", r"$K^R/K^R_{\rm DNS}$", False, "Resolved energy"))
    fig, axes = figure(1, 3, height=1.85)
    for ax, (metric, ylabel, logy, title), lab in zip(axes, metrics, "abc"):
        for model in MODELS + ("weno5",):
            st = STYLE[model]
            xs, ys = [], []
            for n in SWEEP_N:
                name = f"les{n}_weno5_none" if model == "weno5" else f"les{n}_fd4rk4_{model}"
                r = les.get(name, {})
                if metric in r:
                    xs.append(n)
                    ys.append(r[metric])
            if xs:
                ax.plot(xs, ys, **mk(model))
            if model == "dsmag":  # the same closure with the compact stencil of the SGS term
                pts = [(n, les[f"les{n}_fd4rk4_dsmag_stag"][metric]) for n in SWEEP_N
                       if metric in les.get(f"les{n}_fd4rk4_dsmag_stag", {})]
                if pts:
                    ax.plot(*zip(*pts), **mk(model, fill=False, ls=DASH))
            if model != "weno5":  # range over the four realisations of the force
                for n in (128, 512):
                    v = _seed_stats(les, n, model, metric)
                    if v.size >= 2:
                        ax.plot([n, n], [v.min(), v.max()], color=st["color"], lw=0.5, marker="_", ms=5.0, mew=0.5)
        n_axis(ax)
        ax.set_ylabel(ylabel)
        ax.set_yscale("log")
        if not logy:  # energy ratio: logarithmic axis with plain tick labels, so that values near one stay legible
            ax.axhline(1.0, color=INK, lw=LW_REF, ls=DASH)
            ticks = [0.8, 1.0, 1.5, 2.0, 3.0, 4.0, 6.0]
            ax.set_yticks(ticks)
            ax.set_yticklabels([f"{v:g}" for v in ticks])
            ax.yaxis.set_minor_locator(NullLocator())
            ax.set_ylim(0.78, 7.0)
        subcaption(ax, f"({lab}) {title}")
    handles = model_handles(MODELS + ("weno5",))
    st = STYLE["dsmag"]
    handles.insert(MODELS.index("dsmag") + 1, sample(color=st["color"], marker=st["marker"], ms=st["ms"], ls=DASH, fill=False,
                                                     label="Same, compact\nSGS stencil"))
    figkey(fig, handles)
    savefig(fig, "les_sweep")


def fig_budget():
    les = _les_summary()
    ap = load_json("apriori")
    if not les or ap is None:
        return
    fig, axes = figure(1, 2, height=1.85)
    ax = axes[0]
    for model in ("smag", "dsmag", "dwl", "tke", "dgrad"):
        xs, ys = [], []
        for n in SWEEP_N:
            r = les.get(f"les{n}_fd4rk4_{model}", {})
            if "eps_sgs" in r:
                xs.append(n)
                ys.append(r["eps_sgs"] / r["eps_in"])
        if xs:
            ax.plot(xs, ys, **mk(model))
    d1 = load_npz("dns_fd4")
    if d1 is not None:
        frac = [d1["flux"][n // 2 - 1] / d1["cum_in"][n // 2 - 1] for n in SWEEP_N]
        ax.plot(SWEEP_N, frac, **mk(dict(color=INK, marker="o", ms=MS), fill=False))
    xs, ys = [], []
    for n in SWEEP_N:
        r = les.get(f"les{n}_weno5_none", {})
        if "eps_conv" in r:
            xs.append(n)
            ys.append(r["eps_conv"] / r["eps_in"])
    if xs:
        ax.plot(xs, ys, **mk("weno5"))
    n_axis(ax)
    ax.set_ylabel(r"Modelled dissipation / $\varepsilon_{\rm in}^R$")
    ax.set_ylim(0, 1.05)
    subcaption(ax, "(a) Share of the dissipation that is modelled")

    ax = axes[1]
    for model in MODELS:
        xs, ys = [], []
        for n in SWEEP_N:
            r = les.get(f"les{n}_fd4rk4_{model}", {})
            if "grad_variance_ratio" in r:
                xs.append(n)
                ys.append(r["grad_variance_ratio"])
        if xs:
            ax.plot(xs, ys, **mk(model))
    xs = [n for n in SWEEP_N if "grad_variance_ratio" in les.get(f"les{n}_weno5_none", {})]
    if xs:
        ax.plot(xs, [les[f"les{n}_weno5_none"]["grad_variance_ratio"] for n in xs], **mk("weno5"))
    ax.axhline(1.0, color=INK, lw=LW_REF, ls=DASH)
    n_axis(ax)
    ax.set_yscale("log")
    ax.set_ylabel(r"$\langle(\delta_x\bar u)^2\rangle\,/\,\langle(\delta_x\bar u)^2\rangle_{\rm DNS}$")
    subcaption(ax, "(b) Variance of the resolved gradient")
    handles = model_handles(MODELS)
    handles.append(sample(color=STYLE["weno5"]["color"], marker="*", ms=STYLE["weno5"]["ms"], ls=DASH, label="WENO5\n(implicit LES)"))
    handles.append(sample(marker="o", fill=False, label="DNS: flux\nthrough $k_c$"))
    figkey(fig, handles)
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
    fig, axes = figure(1, 3, height=1.90)
    dyn = les.get(f"les{N_LES}_fd4rk4_dsmag", {})
    none = les.get(f"les{N_LES}_fd4rk4_none", {})
    for ax, (metric, ylabel, title), lab in zip(axes, (("err_l2", "$e_u$", "Pointwise error"), ("spec_err", "$e_E$", "Spectral error"),
                                                       ("ke_ratio", r"$K^R/K^R_{\rm DNS}$", "Resolved energy")), "abc"):
        ax.plot(xs, [r[metric] for r in rows], **mk("smag"))
        if metric in none:
            ax.plot([0.0], [none[metric]], **mk("none", line=False))
        if metric in dyn:
            ax.plot([np.sqrt(dyn["coef_mean"])], [dyn[metric]], **mk("dsmag", line=False, ms=STYLE["dsmag"]["ms"] + 1.0), zorder=4)
        xk, yk = [], []
        for ck, name in ((0.1, f"les{N_LES}_fd4rk4_tke"), (0.25, f"les{N_LES}_fd4rk4_tke_ck025")):
            r = les.get(name, {})
            if metric in r:
                xk.append((ck**3 / 0.7) ** 0.25)  # Smagorinsky constant of the model in local equilibrium
                yk.append(r[metric])
        if xk:
            ax.plot(xk, yk, **mk("tke", line=False, ms=STYLE["tke"]["ms"] + 0.8), zorder=4)
        if "fd4_trap" in shock:
            ax.axvline(shock["fd4_trap"]["cs_fixed"], color=INK, lw=LW_REF, ls=DASH)
        if metric == "ke_ratio":
            ax.axhline(1.0, color=INK, lw=0.5)
        else:
            ax.set_ylim(0, None)
        ax.set_xlabel("$C_s$")
        ax.set_ylabel(ylabel)
        ax.set_xlim(-0.03, 0.63)
        subcaption(ax, f"({lab}) {title}")
    figkey(fig, [sample(color=STYLE["none"]["color"], marker="o", ls="none", label="No closure"),
                 sample(color=STYLE["smag"]["color"], marker="s", ms=STYLE["smag"]["ms"], label="Smagorinsky,\nfixed $C_s$"),
                 sample(color=STYLE["dsmag"]["color"], marker="^", ms=STYLE["dsmag"]["ms"] + 1.0, ls="none", label="Dynamic\nSmagorinsky"),
                 sample(color=STYLE["tke"]["color"], marker="D", ms=STYLE["tke"]["ms"] + 0.8, ls="none", label="Deardorff, $C_k=0.1$\nand $0.25$"),
                 sample(lw=LW_REF, ls=DASH, label="Single-shock\nfixed point")])
    savefig(fig, "les_cs_sweep")


def fig_schemes():
    """Effect of the discretisation on the spectrum (no model and dynamic Smagorinsky)."""
    fig, axes = figure(1, 3, height=1.85, sharey=True)
    numerics = (("fd2rk4", SCHEME["fd2"]), ("fd4rk4", SCHEME["fd4"]), ("fd6rk4", SCHEME["fd6"]), ("specrk4", SCHEME["spec"]))
    ok = False
    for ax, (model, suffix, title), lab in zip(axes, (("none", "", "No closure"), ("dsmag", "", "Dynamic Smagorinsky"),
                                                       ("dsmag", "_stag", "Same, compact stencil")), "abc"):
        for j, (tag, st) in enumerate(numerics):
            a = les_arrays(f"les{N_LES}_{tag}_{model}{suffix}")
            if a is None or "E_ref" not in a:
                continue
            ok = True
            kb, eb = logbin(a["k"][1:-1], a["E"][1:-1], per_decade=20)
            kb, erb = logbin(a["k"][1:-1], a["E_ref"][1:-1], per_decade=20)
            ax.loglog(kb, eb / erb, **mk(st, ms=st["ms"] - 0.5), markevery=(12 + 2 * j, 8))
        ax.axhline(1.0, color=INK, lw=LW_REF, ls=DASH)
        ax.set_xlabel("$k$")
        ax.set_xlim(1, 256)
        ax.set_ylim(0.3, 20)
        log_minor(ax)
        subcaption(ax, f"({lab}) {title}")
    if not ok:
        plt.close(fig)
        return
    axes[0].set_ylabel(r"$E_{\rm LES}(k)/E_{\rm DNS}(k)$")
    figkey(fig, [sample(color=st["color"], marker=st["marker"], ms=st["ms"] - 0.5, label=st["label"]) for _, st in numerics])
    savefig(fig, "les_schemes")


def fig_forms():
    """Energy history and dynamic coefficient for the three forms of the convective term."""
    forms = (("", "-", "Conservative"), ("_div", DASH, "Divergence"), ("_adv", DOT, "Advective"))
    fig, axes = figure(1, 2, height=1.85)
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
            ax.semilogy(t[good], 1e4 * ke[good], color=col, ls=lsty, lw=LW if lsty == "-" else LW_REF)
            if t[good][-1] < T1 - 1.0:  # the run diverged: mark where it stops
                ax.plot(t[good][-1], 1e4 * ke[good][-1], marker="x", color=col, ms=4.5, mew=0.9)
    if not ok:
        plt.close(fig)
        return
    ax.set_xlabel("$t$")
    ax.set_ylabel("$10^4\\,K^R$")
    ax.set_xlim(0, 200)
    ax.set_ylim(0.1, None)
    log_minor(ax, "y")
    subcaption(ax, "(a) Resolved energy")

    ax = axes[1]
    for suffix, lsty, _ in forms[:2]:
        a = les_arrays(f"les{N_LES}_fd4rk4_dsmag{suffix}")
        if a is None or "coef" not in a:
            continue
        # averages over one time unit (ten samples)
        m = (a["coef"].size - 1) // 10
        tb = a["t"][1 : 10 * m + 1].reshape(m, 10).mean(axis=1)
        cb = a["coef"][1 : 10 * m + 1].reshape(m, 10).mean(axis=1)
        ax.plot(tb, cb, color=STYLE["dsmag"]["color"], ls=lsty, lw=LW if lsty == "-" else LW_REF)
    ax.set_xlabel("$t$")
    ax.set_ylabel("$C_s^2$")
    ax.set_xlim(0, 200)
    ax.set_ylim(0, None)
    subcaption(ax, "(b) Dynamic Smagorinsky coefficient")
    handles = [sample(color=STYLE[m]["color"], label=two_lines(STYLE[m]["label"])) for m in ("none", "dsmag")]
    handles += [sample(ls=lsty, lw=LW if lsty == "-" else LW_REF, label=lab) for _, lsty, lab in forms]
    handles.append(sample(marker="x", ls="none", ms=4.5, mew=0.9, label="Simulation\ndiverges"))
    figkey(fig, handles)
    savefig(fig, "les_forms")


def fig_sync():
    d = load_npz("sync")
    if d is None:
        return
    fig, ax = figure(1, 1, height=1.70, width=4.2)
    items = (("dns", INK, "DNS, $N=8192$"), ("les_dsmag", STYLE["dsmag"]["color"], "LES, dynamic\nSmagorinsky"),
             ("les_none", STYLE["none"]["color"], "LES, no closure"))
    for tag, col, lab in items:
        if f"{tag}_t" in d:
            ax.semilogy(d[f"{tag}_t"], d[f"{tag}_dist"] / d[f"{tag}_norm"], color=col, lw=LW, label=lab)
    ax.set_xlabel("$t$")
    ax.set_ylabel(r"$\|u_A-u_B\|_2\,/\,u_{\rm rms}$")
    ax.set_xlim(0, 200)
    ax.set_ylim(0.3, 2.2)
    ticks = [0.3, 0.5, 1.0, 2.0]
    ax.set_yticks(ticks)
    ax.set_yticklabels([f"{v:g}" for v in ticks])
    ax.yaxis.set_minor_locator(NullLocator())
    key(ax)
    savefig(fig, "sync")


def fig_shock():
    """Single-shock analysis: analytic profiles, numerical experiment and the dynamic coefficient."""
    d = load_npz("single_shock")
    js = load_json("single_shock")
    th = load_json("shock")
    if d is None or js is None or th is None:
        return
    les = _les_summary()
    c4 = SCHEME["fd4"]["color"]
    fig, axes = figure(2, 2, height=3.15)

    # (a) resolved Smagorinsky shock against the closed-form profile
    ax = axes[0, 0]
    for cs, fill in ((0.16, True), (0.40, False)):
        name = f"smag_wide_cs{int(100 * cs):03d}"
        xi = (d[f"{name}/xi"] - js[name]["shift_cells"]) / 8.0
        ax.plot(xi[::24], d[f"{name}/profile"][::24], **mk("smag", fill=fill, line=False), label=f"LES, $C_s={cs:.2f}$", zorder=3)
        xx = np.linspace(-2.2, 2.2, 400)
        w = np.sqrt(2.0) * cs
        ax.plot(xx, -0.5 * np.sin(np.clip(xx / w, -np.pi / 2, np.pi / 2)), color=INK, lw=LW, zorder=1.5,
                label="Analytic\nprofile" if cs > 0.2 else None)
    ax.set_xlim(-1.6, 1.6)
    ax.set_xlabel(r"$(x-x_s)/\Delta$")
    ax.set_ylabel("$(u-c)/a$")
    key(ax)
    subcaption(ax, r"(a) Resolved shock, $\Delta=8h$", x=0.72)

    # (b) the shock of an LES (Delta = h)
    ax = axes[0, 1]
    for name, lsty, lab in (("dsmag_fd4_trap", "-", "Wide SGS\nstencil"), ("dsmag_fd4_trap_stag", DASH, "Compact SGS\nstencil")):
        xi = d[f"{name}/xi"] - js[name]["shift_cells"]
        pr, rms = d[f"{name}/profile"], d[f"{name}/profile_rms"]
        ax.fill_between(xi, pr - rms, pr + rms, color=c4, alpha=0.15, lw=0)
        ax.plot(xi, pr, color=c4, ls=lsty, lw=LW if lsty == "-" else LW_REF, label=lab)
    xx = np.linspace(-9, 5, 600)
    w = np.sqrt(2.0) * th["fd4_trap"]["cs_fixed"]
    ax.plot(xx, -0.5 * np.sin(np.clip(xx / w, -np.pi / 2, np.pi / 2)), color=INK, lw=LW, label="Fixed-point\nprofile")
    ax.set_xlim(-8.5, 4.5)
    ax.set_ylim(-0.72, 0.9)
    ax.set_xlabel("$(x-x_s)/h$")
    ax.set_ylabel("$(u-c)/a$")
    key(ax)
    subcaption(ax, r"(b) Dynamic Smagorinsky, $\Delta=h$", x=0.72)

    # (c) dynamic coefficient against the speed of the shock relative to the grid
    ax = axes[1, 0]
    import single_shock as ss

    ratios = np.array(ss.SPEED_RATIOS)
    for order, tag in ((2, "fd2"), (4, "fd4")):
        st = SCHEME[tag]
        for stag, lsty, fill in (("", "-", True), ("_stag", DASH, False)):
            y = [js[f"dsmag_fd{order}_trap{stag}_c{r:g}"]["coef_mean"] for r in ratios]
            ax.semilogx(ratios, y, **mk(st, fill=fill, ls=lsty),
                        label=f"FC{order}, {'compact' if stag else 'wide'}\nstencil")
        ax.axhline(th[f"fd{order}_trap"]["cs2_fixed"], color=st["color"], lw=LW_REF, ls=DOT)
    # turbulent LES at the right margin
    xr = 9.0
    for run, tag, fill in ((f"les{N_LES}_fd2rk4_dsmag", "fd2", True), (f"les{N_LES}_fd2rk4_dsmag_stag", "fd2", False),
                           (f"les{N_LES}_fd4rk4_dsmag", "fd4", True), (f"les{N_LES}_fd4rk4_dsmag_stag", "fd4", False)):
        r = les.get(run, {})
        col = SCHEME[tag]["color"]
        if "coef_mean" in r:
            ax.errorbar([xr], [r["coef_mean"]], yerr=[r["coef_std"]], color=col, marker="D", ms=MS - 0.3, mfc=col if fill else "white",
                        mec=col, mew=0.5, capsize=1.5, lw=0.5)
            xr *= 1.25
    ax.axvline(6.3, color=INK, lw=0.5)
    ax.text(12.3, 0.495, "LES", ha="center", va="top")
    ax.set_xlim(0.04, 24)
    ax.set_ylim(0, 0.52)
    ax.set_xticks([0.1, 1, 10])
    ax.set_xticklabels(["0.1", "1", ""])
    ax.set_xlabel("Shock speed / half jump, $2|c|/a$")
    ax.set_ylabel("Dynamic $C_s^2$")
    handles, labels = ax.get_legend_handles_labels()
    handles.append(sample(lw=LW_REF, ls=DOT))
    labels.append("Fixed point")
    key(ax, handles, labels)
    subcaption(ax, "(c) Dynamic coefficient", x=0.72)

    # (d) overshoot against the Smagorinsky constant
    ax = axes[1, 1]
    cs_list = (0.05, 0.10, 0.16, 0.20, 0.25, 0.30, 0.35, 0.40, 0.45, 0.50, 0.60, 0.70)
    for stag, lsty, fill, lab in (("", "-", True, "Smagorinsky,\nwide stencil"), ("_stag", DASH, False, "Smagorinsky,\ncompact stencil")):
        y = [js[f"smag_fd4_cs{int(round(100 * c)):03d}{stag}"]["overshoot"] for c in cs_list]
        ax.semilogy(cs_list, y, **mk("smag", fill=fill, ls=lsty), label=lab)
    for name, lab in (("dsmag_fd4_trap", "Dynamic\nSmagorinsky"), ("dsmag_fd4_trap_stag", None)):
        r = js[name]
        ax.plot([np.sqrt(r["coef_mean"])], [r["overshoot"]], **mk("dsmag", fill="stag" not in name, line=False, ms=STYLE["dsmag"]["ms"] + 1.0),
                label=lab, zorder=4)
    cs_tke = (0.1**3 / 0.7) ** 0.25
    for name in ("tke_fd4", "tke_fd4_stag"):
        r = js[name]
        ax.plot([cs_tke], [r["overshoot"]], **mk("tke", fill="stag" not in name, line=False, ms=STYLE["tke"]["ms"] + 0.8),
                label="Deardorff" if name == "tke_fd4" else None, zorder=4)
    ax.axvline(th["fd4_trap"]["cs_fixed"], color=INK, lw=LW_REF, ls=DOT)
    ax.set_xlabel("$C_s$")
    ax.set_ylabel("Overshoot / jump")
    ax.set_xlim(0, 0.74)
    ax.set_ylim(0.03, 1.5)
    ax.set_yticks([0.05, 0.1, 0.2, 0.5, 1.0])
    ax.set_yticklabels(["0.05", "0.1", "0.2", "0.5", "1"])
    ax.yaxis.set_minor_locator(NullLocator())
    handles, labels = ax.get_legend_handles_labels()
    handles.append(sample(lw=LW_REF, ls=DOT))
    labels.append("Fixed point")
    key(ax, handles, labels)
    subcaption(ax, "(d) Grid-scale oscillations", x=0.72)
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
