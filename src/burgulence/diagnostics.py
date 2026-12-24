"""Post-processing: spectra, fluxes, structure functions, PDFs and error norms.

All functions operate on arrays whose *last* axis is the periodic space
coordinate, so that a stack of snapshots ``(nsnap, n)`` can be processed at
once.
"""
from __future__ import annotations

import numpy as np

__all__ = [
    "wavenumbers",
    "energy_spectrum",
    "mean_spectrum",
    "block_average",
    "jump_across",
    "shock_speed_ratio",
    "weighted_quantile",
    "spectral_derivative",
    "energy_flux",
    "structure_functions",
    "third_order_structure_function",
    "khm_third_order",
    "increment_pdf",
    "gradient_moments",
    "fit_power_law",
    "local_slope",
    "pointwise_error",
    "spectrum_error",
]


# ---------------------------------------------------------------------------
# spectra
# ---------------------------------------------------------------------------
def wavenumbers(n, length=2.0 * np.pi):
    """Wavenumbers ``k = 2 pi m / L`` for ``m = 0 .. n/2``."""
    return 2.0 * np.pi * np.arange(n // 2 + 1) / length


def energy_spectrum(u):
    """Energy spectrum ``E(k) = |u_k|^2 / 2`` for ``k = 0 .. n/2``.

    ``u_k`` are the Fourier-series coefficients (``fft(u)/n``).  With this
    definition, taken from the problem statement, the kinetic energy is
    ``<u^2>/2 = E(0) + 2 sum_{0<k<n/2} E(k) + E(n/2)``.
    """
    u = np.asarray(u, dtype=float)
    uh = np.fft.rfft(u, axis=-1) / u.shape[-1]
    return 0.5 * np.abs(uh) ** 2


def mean_spectrum(snapshots):
    """Spectrum averaged over a stack of snapshots, with its standard error."""
    e = energy_spectrum(snapshots)
    return e.mean(axis=0), e.std(axis=0) / np.sqrt(max(e.shape[0], 1))


def block_average(t, q, width=1.0):
    """Average a time series over consecutive intervals of length ``width``.

    Samples at ``t = 0`` are skipped; the block ``(j width, (j+1) width]`` is
    attributed to its end time.  With samples every 0.1 and ``width = 1`` each
    block contains ten samples.

    Returns ``(t_block, q_block)``.
    """
    t = np.asarray(t)
    q = np.asarray(q)
    idx = np.ceil(t / width - 1e-9).astype(int)
    nb = int(idx.max())
    tb = width * np.arange(1, nb + 1)
    qb = np.array([q[idx == j].mean(axis=0) for j in range(1, nb + 1)])
    return tb, qb


def jump_across(u, i, cells=8, gap=2):
    """Velocity drop across grid point ``i`` of a periodic field.

    The drop is the difference between the averages of ``u`` over ``cells``
    points on either side of ``i``, leaving out ``gap`` points next to it, so
    that neither the transition itself nor the grid-scale oscillations next
    to a shock that is thinner than the grid spacing enter.  It is positive
    for a shock (a compression).
    """
    u = np.asarray(u, dtype=float)
    n = u.size
    left = u[(i - gap - np.arange(1, cells + 1)) % n].mean()
    right = u[(i + gap + np.arange(1, cells + 1)) % n].mean()
    return float(left - right)


def shock_speed_ratio(snapshots, threshold, near=(2, 4)):
    """Speed of the shocks of periodic fields relative to the grid, in units of half their jump.

    A shock is a local minimum of the velocity difference over two cells,
    ``u[i+1] - u[i-1]``, that lies below ``-threshold``.  Its outer states are
    the averages of ``u`` over the cells ``near[0]`` to ``near[1]`` on either
    side, its amplitude ``a`` is their difference and its speed ``c`` their
    mean (the Rankine-Hugoniot condition of the Burgers equation).

    Returns the arrays ``2|c|/a`` and ``a`` of all shocks of all fields.
    """
    u = np.atleast_2d(np.asarray(snapshots, dtype=float))
    two = np.roll(u, -1, axis=-1) - np.roll(u, 1, axis=-1)
    is_shock = (two < np.roll(two, 1, axis=-1)) & (two <= np.roll(two, -1, axis=-1)) & (two < -threshold)
    cells = range(near[0], near[1] + 1)
    left = sum(np.roll(u, k, axis=-1) for k in cells) / len(cells)
    right = sum(np.roll(u, -k, axis=-1) for k in cells) / len(cells)
    amp = (left - right)[is_shock]
    speed = 0.5 * (left + right)[is_shock]
    ok = amp > 0.0
    return 2.0 * np.abs(speed[ok]) / amp[ok], amp[ok]


def weighted_quantile(x, weights, q):
    """Quantile ``q`` (0 to 1) of the values ``x`` with the given weights.

    Each value sits at the middle of its share of the total weight, and the
    quantile is interpolated linearly between the values; for equal weights
    the median of an odd number of values is the middle one.
    """
    x, weights = np.asarray(x, dtype=float), np.asarray(weights, dtype=float)
    order = np.argsort(x)
    w = weights[order]
    position = np.cumsum(w) - 0.5 * w
    return float(np.interp(q * w.sum(), position, x[order]))


def spectral_derivative(u, length=2.0 * np.pi, order=1):
    """Exact (Fourier) derivative of a periodic field along the last axis."""
    u = np.asarray(u, dtype=float)
    n = u.shape[-1]
    k = wavenumbers(n, length)
    uh = np.fft.rfft(u, axis=-1) * (1j * k) ** order
    if order % 2:
        uh[..., -1] = 0.0
    return np.fft.irfft(uh, n=n, axis=-1)


def laplacian_symbol(k, h, order):
    """Fourier symbol ``k_mod^2 >= 0`` of the central second-derivative stencil
    of order 2, 4 or 6 (``-k_mod^2`` is its eigenvalue for ``exp(i k x)``)."""
    c1, c2, c3 = np.cos(k * h), np.cos(2.0 * k * h), np.cos(3.0 * k * h)
    if order == 2:
        return (2.0 - 2.0 * c1) / h**2
    if order == 4:
        return (30.0 - 32.0 * c1 + 2.0 * c2) / (12.0 * h**2)
    if order == 6:
        return (490.0 - 540.0 * c1 + 54.0 * c2 - 4.0 * c3) / (180.0 * h**2)
    raise ValueError("order must be 2, 4 or 6")


def energy_flux(snapshots, nu, length=2.0 * np.pi, visc_symbol=None):
    """Spectral energy budget of the Burgers equation.

    For each mode index ``m`` the routine returns the snapshot averages of

    * ``transfer``: non-linear transfer ``T(k) = -Re[conj(u_k) (u u_x)_k]``
      summed over ``+k`` and ``-k``,
    * ``flux``: energy flux through ``k``, ``Pi(k) = -sum_{k' <= k} T(k')``,
    * ``dissipation``: cumulative viscous dissipation
      ``2 nu sum_{k' <= k} k'^2 E_tot(k')`` with ``E_tot = |u_k|^2`` (both signs).

    The non-linear term is evaluated pseudo-spectrally with 3/2 padding.  If
    ``visc_symbol`` is given it replaces ``k^2`` in the dissipation, e.g. the
    symbol of the finite-difference Laplacian with which the fields were
    computed (:func:`laplacian_symbol`).
    """
    u = np.asarray(snapshots, dtype=float)
    n = u.shape[-1]
    nk = n // 2 + 1
    k = wavenumbers(n, length)
    npad = 2 * int(np.ceil(0.75 * n))
    uh = np.fft.rfft(u, axis=-1)
    buf = np.zeros(u.shape[:-1] + (npad // 2 + 1,), dtype=np.complex128)
    buf[..., :nk] = uh
    up = np.fft.irfft(buf, n=npad, axis=-1) * (npad / n)
    nl = np.fft.rfft(0.5 * up * up, axis=-1)[..., :nk] * (n / npad) * (1j * k)
    w = np.full(nk, 2.0)
    w[0] = 1.0
    w[-1] = 1.0
    transfer = -(w * np.real(np.conj(uh) * nl) / n**2)
    etot = w * np.abs(uh / n) ** 2 / 2.0  # energy per mode index, both signs
    if transfer.ndim > 1:
        transfer = transfer.mean(axis=tuple(range(transfer.ndim - 1)))
        etot = etot.mean(axis=tuple(range(etot.ndim - 1)))
    flux = -np.cumsum(transfer)
    k2 = k**2 if visc_symbol is None else np.asarray(visc_symbol, dtype=float)
    dissipation = np.cumsum(2.0 * nu * k2 * etot)
    return {"k": k, "transfer": transfer, "flux": flux, "dissipation": dissipation, "energy": etot}


# ---------------------------------------------------------------------------
# two-point statistics
# ---------------------------------------------------------------------------
def structure_functions(snapshots, separations, orders=(1, 2, 3, 4, 5, 6)):
    """Structure functions of the absolute velocity increments.

    ``S_p(r) = < |u(x + r) - u(x)|^p >`` for the separations ``r = s h`` given
    as integer numbers of grid spacings.  Returns an array of shape
    ``(len(orders), len(separations))``.
    """
    u = np.asarray(snapshots, dtype=float)
    out = np.zeros((len(orders), len(separations)))
    for j, s in enumerate(separations):
        du = np.abs(np.roll(u, -int(s), axis=-1) - u)
        for i, p in enumerate(orders):
            out[i, j] = np.mean(du**p)
    return out


def third_order_structure_function(snapshots, separations):
    """Signed third-order structure function ``< (u(x + r) - u(x))^3 >``."""
    u = np.asarray(snapshots, dtype=float)
    out = np.zeros(len(separations))
    for j, s in enumerate(separations):
        du = np.roll(u, -int(s), axis=-1) - u
        out[j] = np.mean(du**3)
    return out


def khm_third_order(r, nu, D, beta, kmax, spectrum=None, s2=None, length=2.0 * np.pi):
    """Exact third-order relation for the stochastically forced Burgers equation.

    In a statistically stationary, homogeneous state the Karman-Howarth-Monin
    balance of the Burgers equation gives

        S_3(r) = 6 nu dS_2/dr - 12 int_0^r B(r') dr' ,

    where ``B(r) = sum_{k != 0} D |k|^beta exp(i k r)`` is the spatial
    correlation of the forcing (``B(0)`` equals the energy-injection rate).
    For large-scale forcing this reduces to the classical ``S_3 = -12 eps r``.

    Parameters
    ----------
    r : ndarray
        Separations.
    nu : float
    D, beta : float
        Forcing parameters.
    kmax : int
        Highest forced mode index.
    spectrum : ndarray, optional
        Mean energy spectrum ``E(k)`` as returned by :func:`energy_spectrum`.
        If given, the viscous term is evaluated exactly from
        ``dS_2/dr = 8 sum_k k E(k) sin(k r)``.
    s2 : ndarray, optional
        Second-order structure function at ``r``; used (with a numerical
        derivative) when no spectrum is supplied.

    Returns ``(viscous_term, forcing_term)``; their sum is the prediction for
    ``S_3``.
    """
    r = np.asarray(r, dtype=float)
    k = 2.0 * np.pi * np.arange(1, kmax + 1) / length
    forcing = -24.0 * D * np.sum(k[None, :] ** (beta - 1.0) * np.sin(np.multiply.outer(r, k)), axis=1)
    if spectrum is not None:
        e = np.asarray(spectrum, dtype=float)
        kk = 2.0 * np.pi * np.arange(e.size) / length
        w = np.ones(e.size)
        w[-1] = 0.5  # the Nyquist mode has no conjugate partner
        ds2 = 8.0 * np.sum((w * kk * e)[None, :] * np.sin(np.multiply.outer(r, kk)), axis=1)
    elif s2 is not None:
        ds2 = np.gradient(np.asarray(s2, dtype=float), r)
    else:
        raise ValueError("either spectrum or s2 is required")
    return 6.0 * nu * ds2, forcing


def increment_pdf(snapshots, separation, bins=201, span=12.0):
    """PDF of the velocity increment normalised by its standard deviation.

    Returns ``(centres, pdf, sigma)``.
    """
    u = np.asarray(snapshots, dtype=float)
    du = (np.roll(u, -int(separation), axis=-1) - u).ravel()
    sigma = du.std()
    edges = np.linspace(-span, span, bins + 1)
    pdf, _ = np.histogram(du / sigma, bins=edges, density=True)
    return 0.5 * (edges[1:] + edges[:-1]), pdf, sigma


def gradient_moments(snapshots, length=2.0 * np.pi):
    """Variance, skewness and flatness of the velocity gradient.

    The gradient is evaluated with the first-order two-point difference
    ``(u[i+1] - u[i]) / h`` so that the result is comparable between fields
    defined on the same grid.
    """
    u = np.asarray(snapshots, dtype=float)
    h = length / u.shape[-1]
    g = (np.roll(u, -1, axis=-1) - u) / h
    var = np.mean(g**2)
    return {
        "variance": float(var),
        "skewness": float(np.mean(g**3) / var**1.5),
        "flatness": float(np.mean(g**4) / var**2),
    }


# ---------------------------------------------------------------------------
# fits
# ---------------------------------------------------------------------------
def fit_power_law(x, y, xmin, xmax):
    """Least-squares fit of ``y = a x^p`` in log-log coordinates on ``[xmin, xmax]``.

    Returns ``(p, a, stderr_p)``.
    """
    x = np.asarray(x, dtype=float)
    y = np.asarray(y, dtype=float)
    sel = (x >= xmin) & (x <= xmax) & (y > 0)
    lx, ly = np.log(x[sel]), np.log(y[sel])
    a = np.vstack([lx, np.ones_like(lx)]).T
    coef, res, _, _ = np.linalg.lstsq(a, ly, rcond=None)
    dof = max(len(lx) - 2, 1)
    sigma2 = float(res[0]) / dof if len(res) else 0.0
    cov = sigma2 * np.linalg.inv(a.T @ a)
    return float(coef[0]), float(np.exp(coef[1])), float(np.sqrt(cov[0, 0]))


def local_slope(x, y, half_width=0.25):
    """Logarithmic slope ``d ln y / d ln x`` from fits in a sliding window.

    ``half_width`` is the half-width of the window in decades.
    """
    x = np.asarray(x, dtype=float)
    y = np.asarray(y, dtype=float)
    lx = np.log10(np.where(x > 0, x, np.nan))
    out = np.full(x.shape, np.nan)
    for i in range(len(x)):
        if not np.isfinite(lx[i]):
            continue
        sel = np.isfinite(lx) & (np.abs(lx - lx[i]) <= half_width) & (y > 0)
        if sel.sum() >= 3:
            out[i] = np.polyfit(lx[sel], np.log10(y[sel]), 1)[0]
    return out


# ---------------------------------------------------------------------------
# error measures (LES versus filtered DNS)
# ---------------------------------------------------------------------------
def pointwise_error(u, ref):
    """Relative L2 error and correlation coefficient between fields.

    Both are evaluated along the last axis, so that stacks of snapshots yield
    time series.
    """
    u = np.asarray(u, dtype=float)
    ref = np.asarray(ref, dtype=float)
    err = np.sqrt(np.mean((u - ref) ** 2, axis=-1) / np.mean(ref**2, axis=-1))
    du = u - u.mean(axis=-1, keepdims=True)
    dr = ref - ref.mean(axis=-1, keepdims=True)
    corr = np.mean(du * dr, axis=-1) / np.sqrt(np.mean(du**2, axis=-1) * np.mean(dr**2, axis=-1))
    return err, corr


def spectrum_error(e, e_ref, kmin=1, kmax=None):
    """Root-mean-square logarithmic error of a spectrum.

    ``sqrt(< (log10 E - log10 E_ref)^2 >)`` over mode indices
    ``kmin .. kmax``; a value of 0.1 corresponds to a typical factor of 1.26.
    """
    e = np.asarray(e, dtype=float)
    e_ref = np.asarray(e_ref, dtype=float)
    if kmax is None:
        kmax = min(len(e), len(e_ref)) - 2
    sl = slice(kmin, kmax + 1)
    d = np.log10(e[sl]) - np.log10(e_ref[sl])
    return float(np.sqrt(np.mean(d**2)))
