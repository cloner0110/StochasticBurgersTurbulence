"""Filters used for the dynamic procedure and for filtering DNS data.

Two families are provided:

* *test filters* acting on a field without changing its grid (transfer
  functions for the spectral solver; the three-point physical-space versions
  live in :mod:`burgulence.kernels`);
* *grid filters* that map a fine (DNS) field onto a coarse (LES) grid, either
  by a sharp spectral cut-off or by a box (top-hat) average followed by
  sampling.
"""
from __future__ import annotations

import numpy as np

__all__ = [
    "transfer_function",
    "test_filter",
    "filter_cutoff",
    "filter_box",
    "filter_to_grid",
    "effective_width",
]


def transfer_function(kind, k, h, alpha=2.0, kcut=None):
    """Fourier transfer function ``G(k)`` of a test filter on a grid of spacing ``h``.

    Parameters
    ----------
    kind : {"trapezoid", "simpson", "cutoff", "box", "gaussian"}
        ``trapezoid`` and ``simpson`` are the three-point discrete filters with
        weights (1/4, 1/2, 1/4) and (1/6, 2/3, 1/6).  ``cutoff`` removes all
        wavenumbers above ``kcut / alpha``.  ``box`` and ``gaussian`` are the
        continuous filters of width ``alpha * h``.
    k : ndarray
        Wavenumbers.
    h : float
        Grid spacing.
    alpha : float
        Filter-width ratio (used by ``cutoff``, ``box`` and ``gaussian``).
    kcut : float, optional
        Grid cut-off wavenumber (default ``pi / h``).
    """
    k = np.asarray(k, dtype=float)
    if kind == "trapezoid":
        return 0.5 * (1.0 + np.cos(k * h))
    if kind == "simpson":
        return (2.0 + np.cos(k * h)) / 3.0
    if kind == "cutoff":
        kc = (np.pi / h if kcut is None else kcut) / alpha
        return (np.abs(k) <= kc + 1e-12).astype(float)
    width = alpha * h
    if kind == "box":
        return np.sinc(k * width / (2.0 * np.pi))
    if kind == "gaussian":
        return np.exp(-((k * width) ** 2) / 24.0)
    raise ValueError(f"unknown filter {kind!r}")


def effective_width(kind, h=1.0):
    """Second-moment width of the discrete three-point filters.

    The width is defined through the second moment of the filter kernel,
    ``Delta^2 = 12 * sum_j w_j (j h)^2`` (so that a box filter of width
    ``Delta`` returns ``Delta``).  The trapezoidal filter has width
    ``sqrt(6) h`` and the Simpson filter ``2 h``.
    """
    if kind == "trapezoid":
        return np.sqrt(6.0) * h
    if kind == "simpson":
        return 2.0 * h
    raise ValueError(f"unknown discrete filter {kind!r}")


def test_filter(f, kind, alpha=2.0, length=2.0 * np.pi):
    """Apply a test filter to the periodic field(s) ``f`` (last axis) spectrally."""
    f = np.asarray(f, dtype=float)
    n = f.shape[-1]
    h = length / n
    k = 2.0 * np.pi * np.arange(n // 2 + 1) / length
    g = transfer_function(kind, k, h, alpha=alpha, kcut=k[-1])
    return np.fft.irfft(np.fft.rfft(f, axis=-1) * g, n=n, axis=-1)


# keep pytest from collecting the function above as a test
test_filter.__test__ = False


def filter_cutoff(u, n_out):
    """Sharp spectral cut-off filter followed by sampling on ``n_out`` points.

    All Fourier modes with index ``|m| < n_out/2`` are retained unchanged; the
    Nyquist mode of the coarse grid is set to zero.  Works along the last axis.
    """
    u = np.asarray(u, dtype=float)
    n = u.shape[-1]
    if n_out > n:
        raise ValueError("n_out must not exceed the input resolution")
    uh = np.fft.rfft(u, axis=-1)
    out = uh[..., : n_out // 2 + 1] * (n_out / n)
    out[..., -1] = 0.0
    return np.fft.irfft(out, n=n_out, axis=-1)


def filter_box(u, n_out):
    """Box (top-hat) filter of width ``Delta = L / n_out`` followed by sampling.

    The filtered value at the coarse node ``x_j`` is the average of the fine
    field over ``[x_j - Delta/2, x_j + Delta/2]``, evaluated with the
    trapezoidal rule on the fine grid.  ``n / n_out`` must be an even integer
    (or one, in which case the field is returned unchanged).
    """
    u = np.asarray(u, dtype=float)
    n = u.shape[-1]
    r, rem = divmod(n, n_out)
    if rem:
        raise ValueError("the fine resolution must be a multiple of n_out")
    if r == 1:
        return u.copy()
    if r % 2:
        raise ValueError("n / n_out must be even")
    half = r // 2
    acc = np.zeros_like(u)
    for s in range(-half, half + 1):
        w = 0.5 if abs(s) == half else 1.0
        acc += w * np.roll(u, -s, axis=-1)
    return (acc / r)[..., ::r]


def filter_to_grid(u, n_out, kind="cutoff"):
    """Filter a fine field to an ``n_out``-point grid (``cutoff`` or ``box``)."""
    if kind == "cutoff":
        return filter_cutoff(u, n_out)
    if kind == "box":
        return filter_box(u, n_out)
    raise ValueError("kind must be 'cutoff' or 'box'")
