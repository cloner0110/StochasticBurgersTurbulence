"""Simulation driver.

:func:`run` integrates the (filtered) stochastic Burgers equation described by
a :class:`~burgulence.config.Config` and returns a :class:`Result` holding the
time series of the diagnostics and the stored snapshots.
"""
from __future__ import annotations

import json
import time
from pathlib import Path

import numpy as np

from . import kernels as K
from .config import Config
from .forcing import Forcing

__all__ = ["Result", "run", "initial_condition"]


# ---------------------------------------------------------------------------
# result container
# ---------------------------------------------------------------------------
class Result:
    """Output of a simulation.

    Attributes
    ----------
    config : Config
    t : ndarray (ns,)
        Sample times.
    ke, eps_visc, eps_sgs, eps_conv : ndarray (ns,)
        Resolved kinetic energy ``<u^2>/2`` and the instantaneous budget terms
        (see :func:`burgulence.kernels.energy_rates`).
    coef : ndarray (ns,)
        SGS coefficient evaluated on the sampled field (``C_s^2`` for the
        Smagorinsky family, ``C_WL`` for the Wong-Lilly model).
    coef_mean, coef_min, coef_max, clip_frac : ndarray (ns,)
        Statistics of the coefficient over all time steps of the sampling
        interval that ends at the sample (``clip_frac`` is the fraction of
        steps on which the coefficient was zero, i.e. clipped).
    ksgs_mean : ndarray (ns,)
        Mean SGS kinetic energy (Deardorff model, zero otherwise).
    umax : ndarray (ns,)
        Maximum of ``|u|``.
    snap_t : ndarray (nsnap,);  snap_u : ndarray (nsnap, n)
        Stored snapshots of the velocity (``snap_k`` holds the SGS kinetic
        energy of the Deardorff model).
    eps_in : float
        Theoretical mean energy-injection rate of the forcing.
    diverged : bool
        True when the run was stopped because the solution blew up.
    walltime : float
        Wall-clock time of the run in seconds.
    """

    _series = (
        "t",
        "ke",
        "eps_visc",
        "eps_sgs",
        "eps_conv",
        "coef",
        "coef_mean",
        "coef_min",
        "coef_max",
        "clip_frac",
        "ksgs_mean",
        "umax",
    )

    def __init__(self, config: Config):
        self.config = config
        for name in self._series:
            setattr(self, name, np.zeros(0))
        self.snap_t = np.zeros(0)
        self.snap_u = np.zeros((0, config.n))
        self.snap_k = np.zeros((0, config.n))
        self.eps_in = 0.0
        self.diverged = False
        self.walltime = 0.0

    # -- convenience ----------------------------------------------------
    @property
    def x(self) -> np.ndarray:
        """Grid coordinates."""
        return np.arange(self.config.n) * self.config.h

    @property
    def u(self) -> np.ndarray:
        """Last stored velocity field."""
        return self.snap_u[-1]

    def window(self, t0: float, t1: float = np.inf) -> np.ndarray:
        """Snapshots with ``t0 <= t <= t1``."""
        sel = (self.snap_t >= t0 - 1e-9) & (self.snap_t <= t1 + 1e-9)
        return self.snap_u[sel]

    # -- persistence -----------------------------------------------------
    def save(self, path) -> None:
        path = Path(path)
        path.parent.mkdir(parents=True, exist_ok=True)
        data = {name: getattr(self, name) for name in self._series}
        data.update(
            snap_t=self.snap_t,
            snap_u=self.snap_u,
            snap_k=self.snap_k,
            eps_in=np.array(self.eps_in),
            diverged=np.array(self.diverged),
            walltime=np.array(self.walltime),
            config=np.array(self.config.to_json()),
        )
        np.savez(path, **data)

    @classmethod
    def load(cls, path, snapshots: bool = True) -> "Result":
        with np.load(Path(path), allow_pickle=False) as data:
            res = cls(Config.from_dict(json.loads(str(data["config"]))))
            for name in cls._series:
                setattr(res, name, data[name])
            res.snap_t = data["snap_t"]
            if snapshots:
                res.snap_u = data["snap_u"]
                res.snap_k = data["snap_k"]
            res.eps_in = float(data["eps_in"])
            res.diverged = bool(data["diverged"])
            res.walltime = float(data["walltime"])
        return res


class _Recorder:
    """Accumulates samples and snapshots during a run."""

    def __init__(self, cfg: Config):
        self.cfg = cfg
        self.rows = []
        self.snap_t = []
        self.snap_u = []
        self.snap_k = []
        self._isample = 0

    def sample(self, t, u, ksgs, rates, coef_stats):
        ke, eps_visc, eps_sgs, eps_conv, coef = rates
        cmean, cmin, cmax, cfrac = coef_stats
        kmean = float(np.mean(ksgs)) if ksgs is not None else 0.0
        self.rows.append(
            (t, ke, eps_visc, eps_sgs, eps_conv, coef, cmean, cmin, cmax, cfrac, kmean, float(np.max(np.abs(u))))
        )
        cfg = self.cfg
        if cfg.snapshot_every > 0 and self._isample % cfg.snapshot_every == 0 and t >= cfg.snapshot_start - 1e-9:
            self.snap_t.append(t)
            self.snap_u.append(np.array(u, dtype=np.float64))
            if ksgs is not None:
                self.snap_k.append(np.array(ksgs, dtype=np.float64))
        self._isample += 1

    def finish(self, res: Result) -> Result:
        table = np.array(self.rows).reshape(-1, len(Result._series))
        for j, name in enumerate(Result._series):
            setattr(res, name, table[:, j].copy())
        n = self.cfg.n
        res.snap_t = np.array(self.snap_t)
        res.snap_u = np.array(self.snap_u).reshape(-1, n)
        res.snap_k = np.array(self.snap_k).reshape(-1, n)
        return res


# ---------------------------------------------------------------------------
# helpers
# ---------------------------------------------------------------------------
def initial_condition(cfg: Config) -> np.ndarray:
    """Initial velocity field."""
    x = np.arange(cfg.n) * cfg.h
    if cfg.ic == "zero":
        return np.zeros(cfg.n)
    if cfg.ic == "sine":
        return cfg.ic_amplitude * np.sin(2.0 * np.pi * x / cfg.length)
    # smooth random field: modes 1..8 with random phases, prescribed rms
    rng = np.random.default_rng(cfg.ic_seed)
    u = np.zeros(cfg.n)
    for m in range(1, 9):
        a, b = rng.standard_normal(2)
        u += (a * np.cos(2.0 * np.pi * m * x / cfg.length) + b * np.sin(2.0 * np.pi * m * x / cfg.length)) / m
    return cfg.ic_amplitude * u / np.sqrt(np.mean(u * u))


def _make_forcing(cfg: Config):
    if not cfg.forcing:
        return None
    return Forcing(cfg.n, cfg.dt, D=cfg.D, beta=cfg.beta, seed=cfg.seed, length=cfg.length, kmax=cfg.kmax_force)


def _chunk_size(cfg: Config) -> int:
    """Number of steps of forcing generated at once (about 8 MB)."""
    return max(1, min(cfg.sample_every, (1 << 20) // cfg.n))


def _coef_stats(coefs):
    if len(coefs) == 0:
        return 0.0, 0.0, 0.0, 0.0
    c = np.concatenate(coefs)
    return float(c.mean()), float(c.min()), float(c.max()), float(np.mean(c <= 0.0))


# ---------------------------------------------------------------------------
# finite-difference driver
# ---------------------------------------------------------------------------
def _run_fd(cfg: Config, progress=None) -> Result:
    prm = cfg.params()
    scheme = cfg.scheme_code
    forcing = _make_forcing(cfg)
    n = cfg.n

    y = np.zeros((cfg.nvar, n))
    y[0] = initial_condition(cfg)
    if cfg.model == "tke":
        y[1] = cfg.tke_init
    rprev = np.zeros_like(y)
    have_prev = False
    dynamic = cfg.model in ("dsmag", "dwl", "dgrad")

    rec = _Recorder(cfg)
    res = Result(cfg)
    res.eps_in = forcing.injection_rate() if forcing is not None else 0.0

    def ksgs_of(state):
        return state[1] if cfg.model == "tke" else None

    rec.sample(0.0, y[0], ksgs_of(y), K.energy_rates(y, prm), (0.0, 0.0, 0.0, 0.0))

    nsteps = cfg.nsteps
    chunk = _chunk_size(cfg)
    zero_block = np.zeros((chunk, n))
    done = 0
    t_start = time.perf_counter()
    while done < nsteps:
        target = min(done + cfg.sample_every, nsteps)
        coefs = []
        while done < target:
            nb = min(chunk, target - done)
            f = forcing.block(nb) if forcing is not None else zero_block[:nb]
            y, c, rprev, have_prev = K.advance(y, f, cfg.dt, scheme, prm, rprev, have_prev)
            if dynamic:
                coefs.append(c)
            done += nb
        if not np.all(np.isfinite(y)) or np.max(np.abs(y[0])) > 1.0e6:
            res.diverged = True
            break
        rec.sample(done * cfg.dt, y[0], ksgs_of(y), K.energy_rates(y, prm), _coef_stats(coefs))
        if progress is not None:
            progress(done, nsteps)
    res.walltime = time.perf_counter() - t_start
    return rec.finish(res)


# ---------------------------------------------------------------------------
# public entry point
# ---------------------------------------------------------------------------
def run(cfg: Config, progress=None) -> Result:
    """Run the simulation described by ``cfg``.

    Parameters
    ----------
    cfg : Config
    progress : callable, optional
        Called as ``progress(steps_done, steps_total)`` after every sample.
    """
    if cfg.method == "spectral":
        from .spectral import run_spectral

        return run_spectral(cfg, progress=progress)
    return _run_fd(cfg, progress=progress)
