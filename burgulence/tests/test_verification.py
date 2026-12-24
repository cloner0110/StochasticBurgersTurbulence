"""Verification against the exact Cole-Hopf solution (Moin, Example 6.8)."""
import numpy as np
import pytest

import burgulence as bg


def test_cole_hopf_reproduces_initial_condition():
    x = np.linspace(0.0, 2.0 * np.pi, 50, endpoint=False)
    assert np.allclose(bg.cole_hopf_sine(x, 0.0, amplitude=10.0, nu=1.0), 10.0 * np.sin(x), atol=1e-10)
    # z = 10: cancellation in the alternating series limits the accuracy near x = pi
    assert np.allclose(bg.cole_hopf_sine(x, 0.0, amplitude=1.0, nu=0.05), np.sin(x), atol=1e-6)


def test_cole_hopf_satisfies_burgers_equation():
    nu, amp = 1.0, 10.0
    n = 256
    x = np.arange(n) * 2.0 * np.pi / n
    k = np.fft.rfftfreq(n, 1.0 / n)
    for t in (0.05, 0.2, 0.6):
        dt = 1e-5
        u = bg.cole_hopf_sine(x, t, amp, nu)
        ut = (bg.cole_hopf_sine(x, t + dt, amp, nu) - bg.cole_hopf_sine(x, t - dt, amp, nu)) / (2 * dt)
        uh = np.fft.rfft(u)
        ux = np.fft.irfft(1j * k * uh, n)
        uxx = np.fft.irfft(-(k**2) * uh, n)
        residual = ut + u * ux - nu * uxx
        assert np.abs(residual).max() < 1e-5 * np.abs(u * ux).max()


def _error(order, scheme, n, dt, t_end=0.4, method="fd"):
    cfg = bg.Config(n=n, nu=1.0, dt=dt, t_end=t_end, order=order, scheme=scheme, method=method,
                    forcing=False, ic="sine", ic_amplitude=10.0, sample_every=int(round(t_end / dt)))
    res = bg.run(cfg)
    return np.abs(res.u - bg.cole_hopf_sine(res.x, res.t[-1])).max()


def test_moin_example_6_8():
    """N = 32, dt = 0.005, nu = 1, u0 = 10 sin x: both schemes follow the exact solution."""
    amplitude = 10.0
    assert _error(2, "rk2", 32, 0.005, t_end=1.0) < 0.05 * amplitude
    assert _error(4, "rk4", 32, 0.005, t_end=1.0) < 0.01 * amplitude
    # the fourth-order scheme is more accurate at the time of steepest gradients
    assert _error(4, "rk4", 32, 0.005, t_end=0.2) < 0.5 * _error(2, "rk2", 32, 0.005, t_end=0.2)


@pytest.mark.parametrize("order", (2, 4, 6))
def test_spatial_convergence_order(order):
    errs = [_error(order, "rk4", n, 2.0e-5) for n in (64, 128)]
    assert np.log2(errs[0] / errs[1]) == pytest.approx(order, abs=0.4)


@pytest.mark.parametrize("scheme,expected", [("euler", 1), ("ab2", 2), ("rk2", 2), ("rk3", 3), ("rk4", 4)])
def test_temporal_convergence_order(scheme, expected):
    # the spatial error is removed by comparing with a fine-time-step solution
    n, order, t_end = 64, 6, 0.1

    def sol(dt):
        cfg = bg.Config(n=n, nu=1.0, dt=dt, t_end=t_end, order=order, scheme=scheme, forcing=False,
                        ic="sine", ic_amplitude=10.0, sample_every=int(round(t_end / dt)))
        return bg.run(cfg).u

    ref = bg.run(bg.Config(n=n, nu=1.0, dt=1.0e-5, t_end=t_end, order=order, scheme="rk4", forcing=False,
                           ic="sine", ic_amplitude=10.0, sample_every=10000)).u
    dts = (1.0e-3, 5.0e-4)
    errs = [np.abs(sol(dt) - ref).max() for dt in dts]
    assert np.log2(errs[0] / errs[1]) == pytest.approx(expected, abs=0.35)


def test_spectral_solver_matches_exact_solution():
    assert _error(4, "rk4", 64, 1.0e-4, t_end=0.5, method="spectral") < 1e-6


def test_finite_differences_converge_to_spectral_solution():
    kw = dict(n=128, nu=0.05, dt=5.0e-4, t_end=1.0, forcing=False, ic="sine", ic_amplitude=1.0,
              scheme="rk4", sample_every=2000)
    ref = bg.run(bg.Config(method="spectral", **kw)).u
    e4 = np.abs(bg.run(bg.Config(order=4, **kw)).u - ref).max()
    e6 = np.abs(bg.run(bg.Config(order=6, **kw)).u - ref).max()
    assert e6 < e4 < 1e-2
