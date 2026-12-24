"""Command-line interface.

Examples
--------
Run a simulation described by a JSON namelist and store the result::

    burgulence run configs/les_dsmag_fd4.json -o results/les.npz

Override individual parameters on the command line::

    burgulence run configs/les_dsmag_fd4.json --set model=dwl --set n=256

Write a namelist with the default parameters::

    burgulence defaults > namelist.json

Summarise a stored result::

    burgulence info results/les.npz
"""
from __future__ import annotations

import argparse
import json
import sys
import time
from dataclasses import fields

import numpy as np

from . import __version__
from ._jit import HAVE_NUMBA
from .config import Config
from .solver import Result, run


def _parse_overrides(pairs):
    types = {f.name: f.type for f in fields(Config)}
    out = {}
    for pair in pairs or []:
        if "=" not in pair:
            raise SystemExit(f"--set expects key=value, got {pair!r}")
        key, value = pair.split("=", 1)
        if key not in types:
            raise SystemExit(f"unknown parameter {key!r}")
        try:
            out[key] = json.loads(value)
        except json.JSONDecodeError:
            out[key] = value
    return out


def _cmd_run(args):
    data = json.loads(open(args.namelist).read()) if args.namelist else {}
    data.update(_parse_overrides(args.set))
    cfg = Config.from_dict(data)
    print(f"burgulence {__version__}  (numba: {'yes' if HAVE_NUMBA else 'no'})")
    print(f"  n={cfg.n}  method={cfg.method}  order={cfg.order}  convection={cfg.convection}  scheme={cfg.scheme}")
    print(f"  model={cfg.model}  nu={cfg.nu:g}  dt={cfg.dt:g}  t_end={cfg.t_end:g}  steps={cfg.nsteps}")
    last = [time.perf_counter()]

    def progress(done, total):
        now = time.perf_counter()
        if now - last[0] > args.report or done == total:
            last[0] = now
            print(f"  step {done:>9d}/{total}  t = {done * cfg.dt:9.3f}", flush=True)

    res = run(cfg, progress=None if args.quiet else progress)
    status = "DIVERGED" if res.diverged else "finished"
    print(f"{status} at t = {res.t[-1]:g} in {res.walltime:.1f} s;  <u^2>/2 = {res.ke[-1]:.6e}")
    if args.output:
        res.save(args.output)
        print(f"result written to {args.output}")
    return 1 if res.diverged else 0


def _cmd_defaults(args):
    print(Config().to_json())
    return 0


def _cmd_info(args):
    res = Result.load(args.result)
    cfg = res.config
    print(cfg.to_json())
    t0 = args.t0 if args.t0 is not None else 0.5 * res.t[-1]
    sel = res.t >= t0
    print(f"samples: {res.t.size}, snapshots: {res.snap_t.size}, diverged: {res.diverged}, wall time: {res.walltime:.1f} s")
    print(f"averages over t >= {t0:g}:")
    print(f"  kinetic energy       {np.mean(res.ke[sel]):.6e}")
    print(f"  viscous dissipation  {np.mean(res.eps_visc[sel]):.6e}")
    print(f"  SGS dissipation      {np.mean(res.eps_sgs[sel]):.6e}")
    print(f"  numerical dissipation {np.mean(res.eps_conv[sel]):.6e}")
    print(f"  energy injection     {res.eps_in:.6e}")
    if cfg.model in ("dsmag", "dwl", "dgrad"):
        print(f"  model coefficient    {np.mean(res.coef_mean[sel]):.6e}  (clipped {100 * np.mean(res.clip_frac[sel]):.1f}% of steps)")
    return 0


def main(argv=None):
    parser = argparse.ArgumentParser(prog="burgulence", description=__doc__,
                                     formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("--version", action="version", version=__version__)
    sub = parser.add_subparsers(dest="command", required=True)

    p_run = sub.add_parser("run", help="run a simulation")
    p_run.add_argument("namelist", nargs="?", help="JSON namelist (defaults are used when omitted)")
    p_run.add_argument("-o", "--output", help="file (.npz) in which the result is stored")
    p_run.add_argument("--set", action="append", metavar="KEY=VALUE", help="override a parameter")
    p_run.add_argument("--report", type=float, default=10.0, help="seconds between progress reports")
    p_run.add_argument("--quiet", action="store_true")
    p_run.set_defaults(func=_cmd_run)

    p_def = sub.add_parser("defaults", help="print the default namelist")
    p_def.set_defaults(func=_cmd_defaults)

    p_info = sub.add_parser("info", help="summarise a stored result")
    p_info.add_argument("result")
    p_info.add_argument("--t0", type=float, help="start of the averaging window")
    p_info.set_defaults(func=_cmd_info)

    args = parser.parse_args(argv)
    return args.func(args)


if __name__ == "__main__":
    sys.exit(main())
