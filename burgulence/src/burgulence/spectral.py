"""Dealiased Fourier pseudo-spectral reference solver.

This solver plays the role of an "infinite-order" discretisation against
which the finite-difference schemes are compared.  It integrates

    du/dt + (1/2) d(u^2)/dx = nu d2u/dx2 - (1/2) d(tau)/dx + eta

in Fourier space.  Quadratic (and the Smagorinsky ``|s| s``) products are
evaluated on a grid refined by the 3/2 rule, and the Nyquist mode is kept at
zero.  It is written in plain NumPy and is slower than the compiled
finite-difference path; it supports the closures ``none``, ``smag``,
``dsmag`` and ``dwl`` and, in addition to the discrete three-point test
filters, the sharp spectral cut-off test filter.
"""
from __future__ import annotations

import time

import numpy as np

from .config import Config
from .filters import transfer_function
from .solver import Result, _Recorder, _chunk_size, _coef_stats, _make_forcing, initial_condition

__all__ = ["SpectralOperator", "run_spectral"]


class SpectralOperator:
    """Right-hand side of the filtered Burgers equation in Fourier space.

    Spectral arrays follow the ``numpy.fft.rfft`` convention of the ``n``-point
    grid (coefficients equal ``n`` times the Fourier-series coefficients).
    """

    def __init__(self, cfg: Config):
        self.cfg = cfg
        n = cfg.n
        self.n = n
        self.nk = n // 2 + 1
        self.npad = 2 * int(np.ceil(0.75 * n))  # even length >= 3n/2
        m = np.arange(self.nk)
        self.k = 2.0 * np.pi * m / cfg.length
        self.k2 = self.k**2
        self.ik = 1j * self.k
        self.nu = cfg.nu
        self.model = cfg.model
        self.delta = cfg.delta
        self.alpha = cfg.alpha
        self.clip = cfg.clip
        self.cs2 = cfg.cs**2
        self.G = transfer_function(cfg.test_filter, self.k, cfg.h, alpha=cfg.alpha, kcut=self.k[-1])

    # -- transforms ---------------------------------------------------------
    def phys(self, fh):
        """Spectral coefficients -> values on the refined (3/2) grid."""
        buf = np.zeros(self.npad // 2 + 1, dtype=np.complex128)
        buf[: self.nk] = fh
        return np.fft.irfft(buf, n=self.npad) * (self.npad / self.n)

    def spec(self, fp):
        """Values on the refined grid -> truncated spectral coefficients."""
        out = np.fft.rfft(fp)[: self.nk] * (self.n / self.npad)
        out[-1] = 0.0
        return out

    def grid(self, fh):
        """Spectral coefficients -> values on the ``n``-point grid."""
        return np.fft.irfft(fh, n=self.n)

    # -- closure ----------------------------------------------------------------
    def coefficient(self, uh, up=None):
        """Model coefficient (``C_s^2`` or ``C_WL``) for the state ``uh``."""
        if self.model == "none":
            return 0.0
        if self.model == "smag":
            return self.cs2
        if up is None:
            up = self.phys(uh)
        d, a, G = self.delta, self.alpha, self.G
        uf = self.phys(G * uh)
        lm = self.phys(G * self.spec(up * up)) - uf * uf
        sh = self.ik * uh
        sf = self.phys(G * sh)
        if self.model == "dsmag":
            sp = self.phys(sh)
            m = 2.0 * d * d * (self.phys(G * self.spec(np.abs(sp) * sp)) - a * a * np.abs(sf) * sf)
        else:  # dwl
            m = 2.0 * d ** (4.0 / 3.0) * (1.0 - a ** (4.0 / 3.0)) * sf
        den = np.mean(m * m)
        coef = float(np.mean(lm * m) / den) if den > 1.0e-300 else 0.0
        if self.clip and coef < 0.0:
            coef = 0.0
        return coef

    def stress(self, uh, coef):
        """Spectral coefficients of the SGS stress."""
        sh = self.ik * uh
        if self.model in ("smag", "dsmag"):
            sp = self.phys(sh)
            return self.spec(-2.0 * coef * self.delta**2 * np.abs(sp) * sp)
        return -2.0 * coef * self.delta ** (4.0 / 3.0) * sh

    # -- right-hand side ------------------------------------------------------------
    def rhs(self, uh, fh):
        up = self.phys(uh)
        duh = -self.ik * self.spec(0.5 * up * up) - self.nu * self.k2 * uh + fh
        coef = 0.0
        if self.model != "none":
            coef = self.coefficient(uh, up)
            duh = duh - 0.5 * self.ik * self.stress(uh, coef)
        duh[-1] = 0.0
        return duh, coef

    def energy_rates(self, uh):
        """Same quantities as :func:`burgulence.kernels.energy_rates`."""
        n = self.n
        w = np.full(self.nk, 2.0)
        w[0] = 1.0
        w[-1] = 1.0
        e = w * np.abs(uh / n) ** 2  # <u^2> = sum of e
        ke = 0.5 * np.sum(e)
        eps_visc = self.nu * np.sum(self.k2 * e)
        eps_sgs = 0.0
        coef = 0.0
        if self.model != "none":
            coef = self.coefficient(uh)
            fh = -0.5 * self.ik * self.stress(uh, coef)
            eps_sgs = -float(np.sum(w * np.real(np.conj(uh) * fh)) / n**2)
        return ke, eps_visc, eps_sgs, 0.0, coef


def run_spectral(cfg: Config, progress=None) -> Result:
    """Integrate with the pseudo-spectral reference solver."""
    op = SpectralOperator(cfg)
    forcing = _make_forcing(cfg)
    n = cfg.n
    dt = cfg.dt

    uh = np.fft.rfft(initial_condition(cfg))
    uh[-1] = 0.0
    dynamic = cfg.model in ("dsmag", "dwl")

    rec = _Recorder(cfg)
    res = Result(cfg)
    res.eps_in = forcing.injection_rate() if forcing is not None else 0.0
    rec.sample(0.0, op.grid(uh), None, op.energy_rates(uh), (0.0, 0.0, 0.0, 0.0))

    nsteps = cfg.nsteps
    chunk = _chunk_size(cfg)
    zero = np.zeros(op.nk, dtype=np.complex128)
    rprev = None
    done = 0
    t_start = time.perf_counter()
    while done < nsteps:
        target = min(done + cfg.sample_every, nsteps)
        coefs = []
        while done < target:
            nb = min(chunk, target - done)
            fblock = forcing.spectral_block(nb) if forcing is not None else None
            cblock = np.empty(nb)
            for it in range(nb):
                fh = fblock[it] if fblock is not None else zero
                if cfg.scheme == "rk4":
                    k1, c = op.rhs(uh, fh)
                    k2, _ = op.rhs(uh + 0.5 * dt * k1, fh)
                    k3, _ = op.rhs(uh + 0.5 * dt * k2, fh)
                    k4, _ = op.rhs(uh + dt * k3, fh)
                    uh = uh + (dt / 6.0) * (k1 + 2.0 * k2 + 2.0 * k3 + k4)
                else:  # ab2 with Euler-Maruyama forcing
                    r, c = op.rhs(uh, zero)
                    if rprev is None:
                        uh = uh + dt * r + dt * fh
                    else:
                        uh = uh + dt * (1.5 * r - 0.5 * rprev) + dt * fh
                    rprev = r
                cblock[it] = c
            if dynamic:
                coefs.append(cblock)
            done += nb
        if not np.all(np.isfinite(uh)) or np.max(np.abs(uh)) / n > 1.0e6:
            res.diverged = True
            break
        rec.sample(done * dt, op.grid(uh), None, op.energy_rates(uh), _coef_stats(coefs))
        if progress is not None:
            progress(done, nsteps)
    res.walltime = time.perf_counter() - t_start
    return rec.finish(res)
