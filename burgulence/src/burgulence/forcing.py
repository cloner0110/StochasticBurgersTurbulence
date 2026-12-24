"""Stochastic forcing of the Burgers equation.

The forcing is white in time and power-law correlated in space,

    eta(x, t) = sqrt(2 D / dt) * F^{-1}{ |k|^(beta/2) f_hat(k) },

where ``f`` is a field of independent Gaussian variates with zero mean and
variance ``N`` (the number of grid points).  With this normalisation the
Fourier-*series* coefficients of the forcing, ``eta_k`` (such that
``eta(x) = sum_k eta_k exp(i k x)``), satisfy

    < |eta_k|^2 > = (2 D / dt) |k|^beta        (k != 0),

independently of the resolution, and the mean rate of energy injection is

    eps_in = D * sum_{k != 0} |k|^beta = 2 D * sum_{k=1}^{K} k^beta .

Implementation
--------------
Instead of drawing ``f`` in physical space the complex Fourier coefficients
are drawn directly.  Each octave band ``2^b <= k < 2^(b+1)`` owns an
independent random stream whose seed depends only on ``(seed, b)``.  Two
simulations that share ``seed`` and ``dt`` are therefore driven by *exactly
the same realisation* of the forcing on all wavenumbers they both resolve,
whatever their resolutions: the forcing of an LES is the sharp-spectral
truncation of the forcing of the DNS.  Because differences between solutions
of the forced Burgers equation that share the force decay instead of growing
("one force, one solution"), an LES and a DNS that start from the same state
can be compared pointwise.
"""
from __future__ import annotations

import numpy as np

__all__ = ["Forcing"]


class Forcing:
    """Generator of the stochastic forcing.

    Parameters
    ----------
    n : int
        Number of grid points.
    dt : float
        Time step over which each realisation is held constant.
    D : float
        Noise amplitude.
    beta : float
        Spectral exponent of the noise variance, ``<|eta_k|^2> ~ |k|^beta``.
    seed : int
        Master seed of the realisation.
    length : float
        Domain length (wavenumbers are ``k = 2 pi m / length``; for the
        default ``2 pi`` they are the integers ``m``).
    kmax : int, optional
        Highest forced mode index.  Defaults to ``n//2 - 1`` (all resolved
        modes except the Nyquist mode).
    kmin : int
        Lowest forced mode index (default 1).
    """

    def __init__(self, n, dt, D=1.0e-6, beta=-0.75, seed=1, length=2.0 * np.pi, kmax=None, kmin=1):
        self.n = int(n)
        self.dt = float(dt)
        self.D = float(D)
        self.beta = float(beta)
        self.seed = int(seed)
        self.length = float(length)
        kres = self.n // 2 - 1
        self.kmax = kres if kmax is None else min(int(kmax), kres)
        self.kmin = max(int(kmin), 1)
        m = np.arange(self.n // 2 + 1)
        self.k = 2.0 * np.pi * m / self.length
        amp = np.zeros(self.n // 2 + 1)
        sel = (m >= self.kmin) & (m <= self.kmax)
        # irfft divides by n, hence the factor n; 1/sqrt(2) splits the unit
        # variance between real and imaginary parts.
        amp[sel] = self.n * np.sqrt(2.0 * self.D / self.dt) * self.k[sel] ** (0.5 * self.beta) / np.sqrt(2.0)
        self._amp = amp
        self._nbands = int(np.floor(np.log2(self.kmax))) + 1 if self.kmax >= 1 else 0
        self._rngs = [
            np.random.Generator(np.random.PCG64(np.random.SeedSequence(entropy=self.seed, spawn_key=(b,))))
            for b in range(self._nbands)
        ]

    # ------------------------------------------------------------------
    def spectral_block(self, nsteps):
        """Fourier coefficients (``numpy.fft.rfft`` convention, i.e. multiplied
        by ``n``) of the forcing for the next ``nsteps`` time steps."""
        coef = np.zeros((nsteps, self.n // 2 + 1), dtype=np.complex128)
        for b, rng in enumerate(self._rngs):
            k0 = 1 << b
            width = 1 << b
            z = rng.standard_normal((nsteps, 2 * width))
            k1 = min(k0 + width, self.kmax + 1)
            w = k1 - k0
            if w > 0:
                coef[:, k0:k1] = (z[:, :w] + 1j * z[:, width : width + w]) * self._amp[k0:k1]
        return coef

    def block(self, nsteps):
        """Physical-space forcing, array of shape ``(nsteps, n)``."""
        return np.fft.irfft(self.spectral_block(nsteps), n=self.n, axis=1)

    # ------------------------------------------------------------------
    def variance_spectrum(self):
        """Theoretical ``<|eta_k|^2>`` for mode indices ``0 .. n/2``."""
        return 2.0 * (self._amp / self.n) ** 2

    def injection_rate(self, kmax=None):
        """Mean energy-injection rate ``2 D sum_k k^beta`` (optionally only up
        to mode index ``kmax``)."""
        m = np.arange(self.n // 2 + 1)
        hi = self.kmax if kmax is None else min(kmax, self.kmax)
        sel = (m >= self.kmin) & (m <= hi)
        return float(2.0 * self.D * np.sum(self.k[sel] ** self.beta))

    def cumulative_injection(self):
        """Cumulative injection ``Pi_in(m) = 2 D sum_{m' <= m} k^beta``."""
        m = np.arange(self.n // 2 + 1)
        sel = (m >= self.kmin) & (m <= self.kmax)
        rate = np.zeros(self.n // 2 + 1)
        rate[sel] = 2.0 * self.D * self.k[sel] ** self.beta
        return np.cumsum(rate)
