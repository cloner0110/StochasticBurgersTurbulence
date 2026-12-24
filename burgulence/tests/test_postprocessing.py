"""Filters, diagnostics and a priori tools."""
import numpy as np
import pytest

from burgulence import diagnostics as dg
from burgulence.apriori import apriori_fields, apriori_statistics, correlation, fd_derivative
from burgulence.filters import effective_width, filter_box, filter_cutoff, test_filter, transfer_function


def _random_field(n, kmax, seed=0, nsnap=1):
    rng = np.random.default_rng(seed)
    x = np.arange(n) * 2.0 * np.pi / n
    u = np.zeros((nsnap, n))
    for m in range(1, kmax + 1):
        a = rng.standard_normal((nsnap, 2)) / m
        u += a[:, :1] * np.cos(m * x) + a[:, 1:] * np.sin(m * x)
    return x, u


def test_energy_spectrum_parseval():
    _, u = _random_field(128, 40, nsnap=3)
    e = dg.energy_spectrum(u)
    ke = e[:, 0] + 2.0 * e[:, 1:-1].sum(axis=1) + e[:, -1]
    assert np.allclose(ke, 0.5 * np.mean(u**2, axis=1))
    mean, err = dg.mean_spectrum(u)
    assert mean.shape == (65,) and np.all(err >= 0)


def test_cutoff_filter_keeps_low_modes_exactly():
    x, u = _random_field(256, 100)
    ub = filter_cutoff(u, 64)
    uh, ubh = np.fft.rfft(u[0]) / 256, np.fft.rfft(ub[0]) / 64
    assert np.allclose(ubh[:32], uh[:32])
    assert abs(ubh[32]) < 1e-14
    assert np.allclose(filter_cutoff(u, 256)[0, :], np.fft.irfft(np.r_[np.fft.rfft(u[0])[:-1], 0], 256))


def test_box_filter_transfer_function():
    n, nc = 256, 32
    r = n // nc
    x = np.arange(n) * 2.0 * np.pi / n
    hf = 2.0 * np.pi / n
    for m in (1, 3, 7):
        ub = filter_box(np.cos(m * x), nc)
        s = np.arange(-r // 2, r // 2 + 1)
        w = np.ones(s.size)
        w[[0, -1]] = 0.5
        g = np.sum(w * np.cos(m * s * hf)) / r
        assert np.allclose(ub, g * np.cos(m * x[::r]), atol=1e-13)
        # close to the continuous top-hat transfer function (trapezoidal-rule error ~ (k h)^2 / 12)
        assert g == pytest.approx(np.sinc(m * (2 * np.pi / nc) / (2 * np.pi)), abs=5e-3)
    assert np.allclose(filter_box(np.ones(n), nc), 1.0)
    with pytest.raises(ValueError):
        filter_box(np.ones(90), 30)


def test_effective_widths_of_discrete_filters():
    """Second-moment widths: sqrt(6) h (trapezoid) and 2 h (Simpson)."""
    h = 0.1
    k = 1e-3
    for kind in ("trapezoid", "simpson"):
        g = transfer_function(kind, np.array([k]), h)[0]
        width = np.sqrt(24.0 * (1.0 - g)) / k  # G = 1 - k^2 Delta^2 / 24 + ...
        assert width == pytest.approx(effective_width(kind, h), rel=1e-4)
    assert effective_width("trapezoid") == pytest.approx(np.sqrt(6.0))
    assert effective_width("simpson") == pytest.approx(2.0)


def test_spectral_test_filter_cutoff():
    x, u = _random_field(64, 30)
    v = test_filter(u, "cutoff", alpha=2.0)
    vh = np.fft.rfft(v[0])
    assert np.all(np.abs(vh[17:]) < 1e-12) and np.allclose(vh[:17], np.fft.rfft(u[0])[:17])


def test_block_average_matches_problem_statement():
    t = np.arange(0, 2001) * 0.1
    q = t.copy()
    tb, qb = dg.block_average(t, q, 1.0)
    assert tb.size == 200 and tb[0] == 1.0 and tb[-1] == 200.0
    assert qb[0] == pytest.approx(np.mean(np.arange(1, 11) * 0.1))  # ten samples per block


def test_structure_functions_of_a_sine():
    n = 256
    x = np.arange(n) * 2.0 * np.pi / n
    u = np.sin(x)[None, :]
    seps = np.array([1, 4, 16])
    s = dg.structure_functions(u, seps, orders=(2, 4))
    r = seps * 2.0 * np.pi / n
    assert np.allclose(s[0], 2.0 * np.sin(r / 2.0) ** 2)  # <(delta u)^2> = 1 - cos r
    assert np.allclose(dg.third_order_structure_function(u, seps), 0.0, atol=1e-15)


def test_gradient_moments_and_increment_pdf():
    rng = np.random.default_rng(0)
    u = rng.standard_normal((50, 4096))  # periodic white noise: Gaussian increments of variance 2
    mom = dg.gradient_moments(u)
    assert mom["skewness"] == pytest.approx(0.0, abs=0.05)
    assert mom["flatness"] == pytest.approx(3.0, abs=0.1)
    c, pdf, sigma = dg.increment_pdf(u, 1)
    assert np.trapezoid(pdf, c) == pytest.approx(1.0, abs=1e-3)
    assert sigma == pytest.approx(np.sqrt(2.0), rel=0.02)
    assert pdf[np.argmin(np.abs(c))] == pytest.approx(1.0 / np.sqrt(2.0 * np.pi), rel=0.05)


def test_power_law_fit_and_local_slope():
    k = np.arange(1.0, 200.0)
    e = 3.0 * k**-1.5
    p, a, err = dg.fit_power_law(k, e, 2, 100)
    assert p == pytest.approx(-1.5) and a == pytest.approx(3.0) and err < 1e-10
    assert np.nanmax(np.abs(dg.local_slope(k, e) + 1.5)) < 1e-10


def test_energy_flux_budget_of_a_single_triad_free_field():
    """The non-linear transfer sums to zero and the flux of a smooth field vanishes at large k."""
    _, u = _random_field(128, 10, nsnap=4)
    out = dg.energy_flux(u, nu=1e-3)
    assert abs(out["transfer"].sum()) < 1e-12 * np.abs(out["transfer"]).max()
    assert abs(out["flux"][-1]) < 1e-12 * np.abs(out["flux"]).max()
    # cumulative dissipation equals nu <u_x^2>
    ux = dg.spectral_derivative(u)
    assert out["dissipation"][-1] == pytest.approx(1e-3 * np.mean(ux**2))


def test_pointwise_and_spectrum_errors():
    _, u = _random_field(64, 20, nsnap=2)
    err, corr = dg.pointwise_error(u, u)
    assert np.allclose(err, 0.0) and np.allclose(corr, 1.0)
    err, corr = dg.pointwise_error(-u, u)
    assert np.allclose(err, 2.0) and np.allclose(corr, -1.0)
    e = dg.energy_spectrum(u[0])
    assert dg.spectrum_error(e * 10.0, e, 1, 20) == pytest.approx(1.0)


def test_fd_derivative_matches_kernels():
    from burgulence import kernels as K

    _, u = _random_field(64, 10)
    h = 2.0 * np.pi / 64
    for order in (2, 4, 6):
        assert np.allclose(fd_derivative(u, h, order)[0], K.ddx(K.pad(u[0], K.G), 64, h, order))


def test_apriori_stress_properties():
    _, u = _random_field(1024, 300, nsnap=4, seed=2)
    box = apriori_fields(u, 64, filt="box")
    assert box["tau"].min() > -1e-12  # tau = 2 k_sgs >= 0 for a positive filter
    cut = apriori_fields(u, 64, filt="cutoff")
    assert cut["tau"].shape == (4, 64)
    # gradient model: leading term of the box-filtered stress for well-resolved fields
    _, smooth = _random_field(1024, 4, nsnap=4, seed=3)
    f = apriori_fields(smooth, 128, filt="box")
    assert correlation(f["tau"], f["grad"]) > 0.999
    # the trapezoidal-rule box average over r fine cells has second moment (Delta^2/12)(1 + 2/r^2)
    r = 1024 // 128
    assert np.mean(f["tau"]) == pytest.approx((1.0 + 2.0 / r**2) * np.mean(f["grad"]) / 12.0, rel=0.01)


def test_apriori_statistics_are_consistent():
    _, u = _random_field(1024, 300, nsnap=6, seed=4)
    st = apriori_statistics(u, 64, nu=1e-3, filt="box", deriv=4)
    f = apriori_fields(u, 64, filt="box", deriv=4)
    # the dissipation-matched coefficients reproduce the mean transfer
    assert st["cs2_diss"] * np.mean(-0.5 * f["smag"] * f["s"]) == pytest.approx(st["eps_sgs"])
    assert st["cwl_diss"] * np.mean(-0.5 * f["wl"] * f["s"]) == pytest.approx(st["eps_sgs"])
    assert 0.0 <= st["backscatter_fraction"] <= 1.0
    for key, value in st.items():
        if key.startswith("corr_"):
            assert -1.0 <= value <= 1.0


def test_cutoff_sgs_dissipation_equals_spectral_flux():
    """For the sharp cut-off filter <Pi> is the energy flux through the cut-off."""
    _, u = _random_field(512, 120, nsnap=8, seed=5)
    nc = 64
    st = apriori_statistics(u, nc, nu=0.0, filt="cutoff", deriv="spectral")
    flux = dg.energy_flux(u, nu=0.0)["flux"]
    assert st["eps_sgs"] == pytest.approx(flux[nc // 2 - 1], rel=1e-8, abs=1e-14)


def test_khm_viscous_term_from_spectrum_matches_structure_function():
    _, u = _random_field(256, 20, nsnap=5, seed=7)
    h = 2.0 * np.pi / 256
    seps = np.arange(1, 100)
    r = seps * h
    s2 = dg.structure_functions(u, seps, orders=(2,))[0]
    e, _ = dg.mean_spectrum(u)
    visc_spec, forc = dg.khm_third_order(r, 0.01, 1e-6, -0.75, 100, spectrum=e)
    visc_fd, _ = dg.khm_third_order(r, 0.01, 1e-6, -0.75, 100, s2=s2)
    # the numerical derivative of S_2 carries a second-order error of a few per cent
    assert np.allclose(visc_spec[2:-2], visc_fd[2:-2], rtol=0.0, atol=0.02 * np.abs(visc_spec).max())
    # small-separation limit of the forcing term: -12 eps_in r
    eps_in = 2e-6 * np.sum(np.arange(1, 101.0) ** -0.75)
    _, forc0 = dg.khm_third_order(np.array([1e-4]), 0.01, 1e-6, -0.75, 100, spectrum=e)
    assert forc0[0] == pytest.approx(-12.0 * eps_in * 1e-4, rel=1e-3)
    with pytest.raises(ValueError):
        dg.khm_third_order(r, 0.01, 1e-6, -0.75, 100)


def test_jump_and_speed_of_a_moving_shock():
    """A sawtooth with a single shock: jump, speed ratio and weighted quantile."""
    n, amp, speed = 256, 0.8, 0.3
    x = np.arange(n) * 2.0 * np.pi / n
    # u = c + A*phi/pi on (-pi, pi]: one shock of jump 2A at phi = pi, moving at the speed c
    u = speed + amp * (((x + np.pi) % (2.0 * np.pi)) - np.pi) / np.pi
    i_shock = int(np.argmin(np.roll(u, -1) - np.roll(u, 1)))
    jump = dg.jump_across(u, i_shock, cells=8, gap=2)
    slope = 2.0 * amp / n
    # the averages lie 2 + 4.5 cells from the shock on either side of it
    assert jump == pytest.approx(2.0 * amp - slope * 13.0, abs=slope)

    ratio, a = dg.shock_speed_ratio(u, threshold=0.5 * amp)
    assert ratio.size == 1 and a.size == 1
    assert a[0] == pytest.approx(2.0 * amp - slope * 6.0, abs=slope)
    # the ratio of the sawtooth itself, 2|c|/(2A), to within the slope of the ramps over a few cells
    assert ratio[0] == pytest.approx(speed / amp, rel=0.02)
    # no shock above the threshold: nothing is returned
    assert dg.shock_speed_ratio(u, threshold=4.0 * amp)[0].size == 0
    # several snapshots are treated independently
    ratio2, _ = dg.shock_speed_ratio(np.vstack([u, u - speed]), threshold=0.5 * amp)
    assert ratio2.size == 2 and ratio2[1] == pytest.approx(0.0, abs=0.02)

    values = np.array([3.0, 1.0, 2.0, 5.0, 4.0])
    assert dg.weighted_quantile(values, np.ones(5), 0.5) == pytest.approx(np.median(values))
    assert dg.weighted_quantile(values, np.ones(5), 0.3) == pytest.approx(2.0)
    # all the weight on one value; a heavier value pulls the median towards it; the scale of the weights is immaterial
    assert dg.weighted_quantile(values, np.array([0.0, 0.0, 1.0, 0.0, 0.0]), 0.5) == pytest.approx(2.0)
    weights = np.array([1.0, 1.0, 1.0, 4.0, 1.0])
    heavy = dg.weighted_quantile(values, weights, 0.5)
    assert 3.0 < heavy <= 5.0
    assert dg.weighted_quantile(values, 7.0 * weights, 0.5) == pytest.approx(heavy)
    assert dg.weighted_quantile(values, weights, 0.0) == 1.0 and dg.weighted_quantile(values, weights, 1.0) == 5.0
