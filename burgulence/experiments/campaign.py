#!/usr/bin/env python
"""Definition and execution of the simulation campaign of the paper.

Every simulation has a unique name and a :class:`burgulence.Config`.  Raw
results are written to ``results/raw/<name>.npz`` (large; not version
controlled) and are skipped when they already exist.

Usage
-----
    python experiments/campaign.py list [PATTERN ...]
    python experiments/campaign.py run PATTERN [PATTERN ...] [--jobs 4] [--force] [--share] [--reverse]

``PATTERN`` is a shell-style wildcard matched against the run names, e.g.
``'les512_*'`` or ``dns_fd4``.  Several runners can work on the same list when
the later ones are started with ``--share`` (and, preferably, ``--reverse``).
"""
from __future__ import annotations

import argparse
import fnmatch
import multiprocessing as mp
import os
import sys
import time
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "src"))
RAW = ROOT / "results" / "raw"

import numpy as np  # noqa: E402

import burgulence as bg  # noqa: E402

# ---------------------------------------------------------------------------
# baseline parameters (Basu 2009; LES course project)
# ---------------------------------------------------------------------------
BASE = dict(nu=1.0e-5, D=1.0e-6, beta=-0.75, dt=1.0e-4, t_end=200.0, sample_every=1000)
N_DNS = 8192
N_LES = 512
MODELS = ("none", "smag", "dsmag", "dwl", "tke", "dgrad")
SEEDS = (1, 2, 3, 4)
SWEEP_N = (64, 128, 256, 512, 1024, 2048)
BETAS = {-0.5: "b050", -1.0: "b100", -1.5: "b150"}  # forcing exponents besides the baseline -3/4


def _seed_tag(seed):
    return "" if seed == 1 else f"_s{seed}"


def build_registry():
    """Return the dictionary ``name -> Config`` of all simulations."""
    runs = {}

    def add(name, **kw):
        cfg = bg.Config(name=name, **{**BASE, **kw})
        if name in runs:
            raise KeyError(f"duplicate run name {name}")
        runs[name] = cfg

    # ---- reference DNS ----------------------------------------------------
    for seed in SEEDS:
        add(f"dns_fd4{_seed_tag(seed)}", n=N_DNS, order=4, scheme="rk4", seed=seed)
    add("dns_spec", n=N_DNS, method="spectral", scheme="rk4")
    add("dns_fd2", n=N_DNS, order=2, scheme="rk4")
    add("dns_fd6", n=N_DNS, order=6, scheme="rk4")
    # grid-convergence check: twice the resolution, same forced band
    add("dns_fd4_n16384", n=2 * N_DNS, order=4, scheme="rk4", kmax_force=N_DNS // 2 - 1, snapshot_every=10)

    # ---- LES at the baseline resolution: discretisation x closure ----------
    numerics = {
        "fd2ab2": dict(order=2, scheme="ab2"),
        "fd2rk4": dict(order=2, scheme="rk4"),
        "fd4rk4": dict(order=4, scheme="rk4"),
        "fd6rk4": dict(order=6, scheme="rk4"),
    }
    for tag, num in numerics.items():
        for model in MODELS:
            add(f"les{N_LES}_{tag}_{model}", n=N_LES, model=model, **num)
    add(f"les{N_LES}_fd4rk4_grad", n=N_LES, model="grad", order=4, scheme="rk4")
    for model in ("none", "smag", "dsmag", "dwl"):
        add(f"les{N_LES}_specrk4_{model}", n=N_LES, model=model, method="spectral", scheme="rk4", test_filter="cutoff")
    add(f"les{N_LES}_specrk4_dsmag_trap", n=N_LES, model="dsmag", method="spectral", scheme="rk4", test_filter="trapezoid")

    # ---- implicit LES with an upwind-biased scheme ----------------------------
    for n in SWEEP_N:
        add(f"les{n}_weno5_none", n=n, convection="weno5", order=4, scheme="rk4")

    # ---- non-conservative convective forms (no model and dynamic model) ----------
    for form in ("div", "adv"):
        for model in ("none", "dsmag"):
            add(f"les{N_LES}_fd4rk4_{model}_{form}", n=N_LES, model=model, order=4, scheme="rk4", convection=form)

    # ---- compact (staggered) discretisation of the SGS term -----------------------
    for tag in ("fd2rk4", "fd4rk4"):
        for model in ("smag", "dsmag", "dwl", "tke", "dgrad"):
            add(f"les{N_LES}_{tag}_{model}_stag", n=N_LES, model=model, sgs_stencil="staggered", **numerics[tag])

    # ---- test filter and filter-width ratio of the dynamic procedure -----------------
    for model in ("dsmag", "dwl", "dgrad"):
        add(f"les{N_LES}_fd4rk4_{model}_simp", n=N_LES, model=model, order=4, scheme="rk4", test_filter="simpson")
        add(
            f"les{N_LES}_fd4rk4_{model}_trap6",
            n=N_LES,
            model=model,
            order=4,
            scheme="rk4",
            test_filter="trapezoid",
            alpha=float(np.sqrt(6.0)),
        )

    # ---- resolution sweep (fourth order, RK4) -----------------------------------------
    for n in SWEEP_N:
        if n == N_LES:
            continue
        for model in MODELS:
            add(f"les{n}_fd4rk4_{model}", n=n, model=model, order=4, scheme="rk4")
    for n in SWEEP_N:
        if n == N_LES:
            continue
        for model in ("none", "dsmag"):
            add(f"les{n}_fd2rk4_{model}", n=n, model=model, order=2, scheme="rk4")
    # the dynamic Smagorinsky model with the compact stencil on the other grids
    for n in SWEEP_N:
        if n == N_LES:
            continue
        add(f"les{n}_fd4rk4_dsmag_stag", n=n, model="dsmag", order=4, scheme="rk4", sgs_stencil="staggered")

    # ---- other forcing realisations ----------------------------------------------------
    for seed in SEEDS[1:]:
        for n in (128, N_LES):
            for model in MODELS:
                add(f"les{n}_fd4rk4_{model}_s{seed}", n=n, model=model, order=4, scheme="rk4", seed=seed)

    # ---- static Smagorinsky constant ------------------------------------------------------
    for cs in (0.1, 0.2, 0.3, 0.4, 0.5, 0.6):
        add(f"les{N_LES}_fd4rk4_smag_cs{int(round(100 * cs)):03d}", n=N_LES, model="smag", cs=cs, order=4, scheme="rk4")

    # ---- synchronisation ("one force, one solution"): same forcing, other initial data --------
    sync = dict(order=4, scheme="rk4", ic="random", ic_amplitude=0.05)
    add("sync_dns_fd4", n=N_DNS, snapshot_every=5, **sync)
    for model in ("none", "dsmag"):
        add(f"sync_les{N_LES}_fd4rk4_{model}", n=N_LES, model=model, **sync)

    # ---- other forcing exponents ----------------------------------------------------------------
    for beta, tag in BETAS.items():
        add(f"dns_fd4_{tag}", n=N_DNS, order=4, scheme="rk4", beta=beta, snapshot_every=2)
        for model in ("none", "dsmag", "dwl"):
            add(f"les{N_LES}_fd4rk4_{model}_{tag}", n=N_LES, model=model, order=4, scheme="rk4", beta=beta)

    # ---- Deardorff model with first-order upwind transport of the SGS energy -----------------------
    for stencil, tag in (("collocated", ""), ("staggered", "_stag")):
        add(f"les{N_LES}_fd4rk4_tke{tag}_upw", n=N_LES, model="tke", order=4, scheme="rk4", sgs_stencil=stencil,
            tke_advection="upwind")
        # constant for which the equilibrium Smagorinsky coefficient (C_k^3/C_eps)^(1/4) is 0.39,
        # the fixed point of the dynamic procedure at a shock
        add(f"les{N_LES}_fd4rk4_tke{tag}_ck025", n=N_LES, model="tke", order=4, scheme="rk4", sgs_stencil=stencil, ck=0.25)
        # the same with donor-cell transport, which needs no limiter of the SGS energy
        add(f"les{N_LES}_fd4rk4_tke{tag}_upw_ck025", n=N_LES, model="tke", order=4, scheme="rk4", sgs_stencil=stencil,
            tke_advection="upwind", ck=0.25)
    return runs


RUNS = build_registry()


# ---------------------------------------------------------------------------
# execution
# ---------------------------------------------------------------------------
def result_path(name) -> Path:
    return RAW / f"{name}.npz"


def _claimed(log_path, max_age=900.0) -> bool:
    """True if the log file belongs to a runner that is still alive.

    A log starts with the process id of its runner.  Logs without that line
    count as claimed for ``max_age`` seconds after their last update.
    """
    try:
        first = log_path.read_text().splitlines()[:1]
    except OSError:
        return False
    if first and first[0].startswith("pid="):
        try:
            os.kill(int(first[0][4:]), 0)
        except (OSError, ValueError):
            return False
        return True
    return time.time() - log_path.stat().st_mtime < max_age


def execute(name, force=False, share=False):
    """Run one simulation of the registry and store its result.

    With ``share`` a run that another live runner is working on is left
    alone; the log of a runner that has died is taken over.
    """
    out = result_path(name)
    if out.exists() and not force:
        return name, 0.0, "cached"
    cfg = RUNS[name]
    RAW.mkdir(parents=True, exist_ok=True)
    log_path = RAW / f"{name}.log"
    if share and log_path.exists() and _claimed(log_path):
        return name, 0.0, "claimed"
    log = log_path.open("w")
    log.write(f"pid={os.getpid()}\n")
    log.flush()
    last = [0]

    def progress(done, total):
        pct = int(100 * done / total)
        if pct >= last[0] + 5:
            last[0] = pct
            log.write(f"{pct:3d}%  t={done * cfg.dt:8.2f}  wall={time.perf_counter() - t0:8.1f}s\n")
            log.flush()

    t0 = time.perf_counter()
    res = bg.run(cfg, progress=progress)
    res.save(out)
    wall = time.perf_counter() - t0
    status = "DIVERGED" if res.diverged else "ok"
    log.write(f"done: {status}, wall={wall:.1f}s\n")
    log.close()
    return name, wall, status


def select(patterns):
    names = []
    for pat in patterns:
        hits = [n for n in RUNS if fnmatch.fnmatch(n, pat)]
        if not hits:
            raise SystemExit(f"no run matches {pat!r}")
        names.extend(h for h in hits if h not in names)
    return names


def cost(name):
    """Rough relative cost used to start the most expensive runs first."""
    cfg = RUNS[name]
    weight = 4.0 if cfg.method == "spectral" else 1.0
    weight *= 3.0 if cfg.model in ("dsmag", "dgrad", "dwl") else 1.0
    return cfg.n * cfg.nsteps * weight


def main(argv=None):
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    sub = parser.add_subparsers(dest="command", required=True)
    p_list = sub.add_parser("list", help="list runs")
    p_list.add_argument("patterns", nargs="*", default=["*"])
    p_run = sub.add_parser("run", help="execute runs")
    p_run.add_argument("patterns", nargs="+")
    p_run.add_argument("--jobs", type=int, default=max(1, (os.cpu_count() or 2) - 1))
    p_run.add_argument("--force", action="store_true", help="re-run even if a result exists")
    p_run.add_argument("--share", action="store_true",
                       help="skip runs already started by another runner (their log file exists)")
    p_run.add_argument("--reverse", action="store_true", help="start with the cheapest runs instead of the most expensive")
    args = parser.parse_args(argv)

    names = select(args.patterns)
    if args.command == "list":
        for name in names:
            cfg = RUNS[name]
            done = "x" if result_path(name).exists() else " "
            print(f"[{done}] {name:34s} n={cfg.n:<6d} {cfg.method:8s} order={cfg.order} {cfg.scheme:4s} "
                  f"{cfg.convection:5s} model={cfg.model:6s} seed={cfg.seed}")
        print(f"{len(names)} runs")
        return

    names.sort(key=cost, reverse=not args.reverse)
    # warm the JIT cache in the parent so that workers do not compile concurrently
    bg.run(bg.Config(n=64, t_end=1.0e-3, sample_every=5, model="tke"))
    t0 = time.perf_counter()
    if args.jobs == 1:
        for name in names:
            print(*execute(name, args.force, args.share), flush=True)
    else:
        with mp.Pool(args.jobs, maxtasksperchild=1) as pool:
            jobs = [pool.apply_async(execute, (name, args.force, args.share)) for name in names]
            for job in jobs:
                name, wall, status = job.get()
                print(f"{name:34s} {status:8s} {wall:8.1f}s", flush=True)
    print(f"total wall time {time.perf_counter() - t0:.1f}s")


if __name__ == "__main__":
    main()
