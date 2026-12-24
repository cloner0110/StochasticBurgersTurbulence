"""Statistics and reproducibility of the stochastic forcing."""
import numpy as np
import pytest

import burgulence as bg


def test_variance_spectrum_and_injection_rate():
    n, dt = 256, 1.0e-4
    f = bg.Forcing(n, dt, D=1e-6, beta=-0.75, seed=11)
    coef = f.spectral_block(6000) / n  # Fourier-series coefficients
    measured = (np.abs(coef) ** 2).mean(axis=0)
    theory = f.variance_spectrum()
    k = np.arange(n // 2 + 1)
    assert measured[0] == 0.0 and measured[-1] == 0.0  # mean and Nyquist modes are not forced
    ratio = measured[1:-1] / theory[1:-1]
    assert np.all(np.abs(ratio - 1.0) < 0.12)
    assert ratio.mean() == pytest.approx(1.0, abs=0.01)
    assert np.allclose(theory[1:-1], 2e-6 / dt * k[1:-1] ** -0.75)
    # energy injected per unit time by increments dt * eta
    eps = 0.5 * np.sum(2.0 * measured[1:-1]) * dt
    assert eps == pytest.approx(f.injection_rate(), rel=0.01)
    assert f.injection_rate() == pytest.approx(2e-6 * np.sum(k[1:-1] ** -0.75))


def test_physical_block_is_real_zero_mean_and_matches_spectral_block():
    f1 = bg.Forcing(64, 1e-3, seed=5)
    f2 = bg.Forcing(64, 1e-3, seed=5)
    phys = f1.block(7)
    spec = f2.spectral_block(7)
    assert phys.shape == (7, 64)
    assert np.allclose(phys.mean(axis=1), 0.0, atol=1e-14)
    assert np.allclose(np.fft.rfft(phys, axis=1), spec, atol=1e-10)


def test_realisation_is_independent_of_resolution_and_block_size():
    a = bg.Forcing(128, 1e-4, seed=7).spectral_block(6) / 128
    b = bg.Forcing(1024, 1e-4, seed=7).spectral_block(6) / 1024
    assert np.array_equal(a[:, :64], b[:, :64])
    f = bg.Forcing(128, 1e-4, seed=7)
    c = np.concatenate([f.spectral_block(1), f.spectral_block(2), f.spectral_block(3)]) / 128
    assert np.array_equal(a, c)
    d = bg.Forcing(128, 1e-4, seed=8).spectral_block(6) / 128
    assert not np.allclose(a, d)


def test_forcing_band_limits():
    f = bg.Forcing(256, 1e-4, seed=1, kmax=20)
    coef = f.spectral_block(3)
    assert np.all(coef[:, 21:] == 0.0)
    assert np.all(np.abs(coef[:, 1:21]) > 0.0)
    # low modes do not depend on the cut-off
    g = bg.Forcing(256, 1e-4, seed=1).spectral_block(3)
    assert np.array_equal(coef[:, :21], g[:, :21])
    assert f.injection_rate() == pytest.approx(g_rate := 2e-6 * np.sum(np.arange(1, 21) ** -0.75))
    assert f.cumulative_injection()[-1] == pytest.approx(g_rate)


def test_les_forcing_is_truncated_dns_forcing():
    """An LES is driven by the sharp-spectral truncation of the DNS forcing."""
    from burgulence.filters import filter_cutoff

    fine = bg.Forcing(512, 1e-4, seed=3).block(4)
    coarse = bg.Forcing(64, 1e-4, seed=3).block(4)
    assert np.allclose(filter_cutoff(fine, 64), coarse, atol=1e-12)


def test_mean_energy_growth_in_the_linear_regime():
    """Without viscosity and with negligible non-linearity <u^2>/2 grows as eps_in * t."""
    growth = []
    for seed in range(40):
        cfg = bg.Config(n=64, nu=0.0, D=1e-12, dt=1e-3, t_end=0.2, seed=seed, sample_every=200, scheme="rk4")
        res = bg.run(cfg)
        growth.append(res.ke[-1] / (res.eps_in * res.t[-1]))
    assert np.mean(growth) == pytest.approx(1.0, abs=0.12)
