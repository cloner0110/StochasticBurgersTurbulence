"""Solver-level properties: conservation, reproducibility, persistence."""
import os
import subprocess
import sys
import textwrap
from pathlib import Path

import numpy as np
import pytest

import burgulence as bg

SRC = Path(__file__).resolve().parents[1] / "src"


def test_config_validation_and_json_roundtrip(tmp_path):
    cfg = bg.Config(n=256, model="dwl", order=6, alpha=2.5, name="x")
    path = tmp_path / "namelist.json"
    cfg.save(path)
    assert bg.Config.from_json(path) == cfg
    for bad in (dict(model="foo"), dict(order=3), dict(scheme="rk5"), dict(n=33), dict(convection="upwind"),
                dict(method="spectral", model="tke")):
        with pytest.raises(ValueError):
            bg.Config(**bad)
    with pytest.raises(ValueError):
        bg.Config.from_dict({"n": 64, "typo": 1})


@pytest.mark.parametrize("order", (2, 4, 6))
def test_inviscid_energy_conservation(order):
    """The conservative form keeps <u^2> up to the (tiny) time-integration error."""
    kw = dict(n=64, nu=0.0, dt=2.0e-4, t_end=2.0, forcing=False, ic="sine", ic_amplitude=1.0,
              order=order, scheme="rk4", sample_every=1000)
    res = bg.run(bg.Config(convection="skew", **kw))
    drift = np.abs(res.ke / res.ke[0] - 1.0).max()
    assert drift < 1e-8
    # the divergence form does not conserve energy once the profile steepens
    div = bg.run(bg.Config(convection="div", **kw))
    drift_div = np.abs(div.ke / div.ke[0] - 1.0).max() if not div.diverged else np.inf
    assert drift_div > 1e3 * drift


@pytest.mark.parametrize("model", ("none", "dsmag", "tke", "dgrad"))
@pytest.mark.parametrize("stencil", ("collocated", "staggered"))
def test_momentum_is_conserved(model, stencil):
    cfg = bg.Config(n=64, model=model, sgs_stencil=stencil, t_end=0.5, sample_every=500, ic="random",
                    ic_amplitude=0.1, forcing=True)
    res = bg.run(cfg)
    assert np.abs(res.snap_u.mean(axis=1)).max() < 1e-14


def test_same_seed_is_reproducible_and_seeds_differ():
    cfg = bg.Config(n=64, model="dsmag", t_end=0.2, sample_every=500)
    a, b = bg.run(cfg), bg.run(cfg)
    assert np.array_equal(a.snap_u, b.snap_u)
    c = bg.run(cfg.replace(seed=2))
    assert not np.allclose(a.u, c.u)


def test_sampling_and_snapshots():
    cfg = bg.Config(n=64, t_end=0.35, dt=1e-3, sample_every=100, snapshot_every=2, snapshot_start=0.1)
    res = bg.run(cfg)
    assert np.allclose(res.t, [0.0, 0.1, 0.2, 0.3, 0.35])
    assert np.allclose(res.snap_t, [0.2, 0.35])
    assert res.snap_u.shape == (2, 64)
    assert res.window(0.3).shape == (1, 64)


def test_result_roundtrip(tmp_path):
    res = bg.run(bg.Config(n=64, model="tke", t_end=0.1, sample_every=500, name="roundtrip"))
    path = tmp_path / "out" / "roundtrip.npz"
    res.save(path)
    back = bg.Result.load(path)
    assert back.config == res.config
    for name in bg.Result._series + ("snap_t", "snap_u", "snap_k"):
        assert np.array_equal(getattr(back, name), getattr(res, name))
    assert back.eps_in == res.eps_in and back.diverged == res.diverged
    light = bg.Result.load(path, snapshots=False)
    assert light.snap_u.shape[0] == 0 and light.snap_t.size == res.snap_t.size


def test_blow_up_is_detected():
    # explicit Euler far beyond the diffusive stability limit
    cfg = bg.Config(n=64, nu=1.0, dt=0.1, t_end=20.0, scheme="euler", forcing=False, ic="sine",
                    ic_amplitude=1.0, sample_every=10)
    res = bg.run(cfg)
    assert res.diverged
    assert res.t[-1] < 20.0


def test_spectral_and_finite_difference_les_agree_statistically():
    kw = dict(n=128, model="smag", t_end=2.0, sample_every=1000)
    fd = bg.run(bg.Config(order=6, **kw))
    sp = bg.run(bg.Config(method="spectral", test_filter="cutoff", **kw))
    assert sp.ke[-1] == pytest.approx(fd.ke[-1], rel=0.05)


def test_energy_budget_closes_in_time():
    """d(ke)/dt = eps_in - eps_visc - eps_sgs for an ensemble of forcings (short time)."""
    cfg = bg.Config(n=64, nu=5e-3, D=1e-4, dt=1e-3, t_end=4.0, sample_every=20, model="smag", order=4)
    dke, lost = [], []
    for seed in range(24):
        r = bg.run(cfg.replace(seed=seed))
        dke.append(r.ke[-1] - r.ke[0])
        lost.append(np.trapezoid(r.eps_visc + r.eps_sgs + r.eps_conv, r.t))
    injected = r.eps_in * r.t[-1]
    assert np.mean(dke) + np.mean(lost) == pytest.approx(injected, rel=0.1)


def test_jit_and_pure_numpy_paths_agree(tmp_path):
    """The compiled kernels and the plain NumPy code give the same result."""
    script = textwrap.dedent(
        f"""
        import sys
        sys.path.insert(0, {str(SRC)!r})
        import numpy as np, burgulence as bg
        out = {{}}
        for model in ("none", "dsmag", "dwl", "tke", "dgrad"):
            for stencil in ("collocated", "staggered"):
                cfg = bg.Config(n=64, model=model, sgs_stencil=stencil, t_end=0.05, sample_every=250, scheme="rk4")
                out[f"{{model}}_{{stencil}}"] = bg.run(cfg).u
        out["weno"] = bg.run(bg.Config(n=64, convection="weno5", t_end=0.05, sample_every=250)).u
        out["ab2"] = bg.run(bg.Config(n=64, scheme="ab2", order=2, model="dsmag", t_end=0.05, sample_every=250)).u
        np.savez(sys.argv[1], jit=np.array(bg.HAVE_NUMBA), **out)
        """
    )
    results = {}
    for tag, flag in (("jit", "0"), ("numpy", "1")):
        out = tmp_path / f"{tag}.npz"
        env = dict(os.environ, BURGULENCE_DISABLE_JIT=flag)
        subprocess.run([sys.executable, "-c", script, str(out)], check=True, env=env)
        results[tag] = dict(np.load(out))
    assert not bool(results["numpy"]["jit"])
    if not bool(results["jit"]["jit"]):
        pytest.skip("numba is not installed")
    for key, value in results["jit"].items():
        if key == "jit":
            continue
        scale = np.abs(value).max()
        assert np.allclose(value, results["numpy"][key], rtol=0.0, atol=1e-10 * scale), key
