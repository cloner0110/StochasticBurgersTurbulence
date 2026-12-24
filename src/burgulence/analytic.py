"""Exact solutions of the viscous Burgers equation.

The Cole-Hopf transformation ``u = -2 nu phi_x / phi`` maps the Burgers
equation ``u_t + u u_x = nu u_xx`` onto the heat equation ``phi_t = nu phi_xx``.
For the periodic initial condition ``u(x, 0) = A sin(x)`` the transformed
initial data are ``phi(x, 0) ~ exp(z cos x)`` with ``z = A / (2 nu)``, whose
Fourier series is given by the modified Bessel functions ``I_n(z)``
(Jacobi-Anger expansion).  Hence (Cole, 1951)

    u(x, t) = 4 nu  sum_{n>=1} n I_n(z) exp(-nu n^2 t) sin(n x)
              -----------------------------------------------------
              I_0(z) + 2 sum_{n>=1} I_n(z) exp(-nu n^2 t) cos(n x)

This is the solution shown in Example 6.8 / Fig. 6.10 of Moin (2010) for
``A = 10`` and ``nu = 1`` (``z = 5``).

The denominator is an alternating series that sums to ``exp(z cos x)``; near
``x = pi`` and ``t = 0`` it suffers from cancellation, so that the relative
accuracy degrades roughly like ``1e-16 * exp(2 z)`` (about 1e-11 for ``z = 5``
and 1e-8 for ``z = 10``).  The routine is therefore intended for moderate
``z``; the loss of accuracy disappears quickly as ``t`` increases.
"""
from __future__ import annotations

import numpy as np
from scipy.special import ive

__all__ = ["cole_hopf_sine"]


def cole_hopf_sine(x, t, amplitude=10.0, nu=1.0, nterms=None):
    """Exact solution for ``u(x, 0) = amplitude * sin(x)`` on ``[0, 2 pi)``.

    Parameters
    ----------
    x : array_like
        Positions.
    t : float
        Time (``t >= 0``).
    amplitude, nu : float
        Initial amplitude and viscosity.
    nterms : int, optional
        Number of Fourier terms; chosen automatically when omitted.
    """
    x = np.asarray(x, dtype=float)
    z = amplitude / (2.0 * nu)
    if nterms is None:
        nterms = int(max(60, 6.0 * abs(z) + 40))
    n = np.arange(1, nterms + 1)
    # exponentially scaled Bessel functions avoid overflow for large z; the
    # common factor exp(-|z|) cancels between numerator and denominator.
    i0 = ive(0, z)
    coef = ive(n, z) * np.exp(-nu * n**2 * t)
    nx = np.multiply.outer(x, n)
    num = 4.0 * nu * np.sum(n * coef * np.sin(nx), axis=-1)
    den = i0 + 2.0 * np.sum(coef * np.cos(nx), axis=-1)
    return num / den
