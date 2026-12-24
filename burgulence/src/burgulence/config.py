"""Simulation configuration ("namelist")."""
from __future__ import annotations

import json
from dataclasses import asdict, dataclass, fields, replace
from pathlib import Path
from typing import Optional

import numpy as np

from . import kernels as K

__all__ = ["Config", "MODEL_LABELS"]

_SCHEMES = {
    "euler": K.SCHEME_EULER,
    "ab2": K.SCHEME_AB2,
    "rk2": K.SCHEME_RK2,
    "rk3": K.SCHEME_RK3,
    "rk4": K.SCHEME_RK4,
}
_CONVECTION = {
    "skew": K.CONV_SKEW,
    "div": K.CONV_DIV,
    "adv": K.CONV_ADV,
    "weno5": K.CONV_WENO5,
}
_MODELS = {
    "none": K.MODEL_NONE,
    "smag": K.MODEL_SMAG,
    "dsmag": K.MODEL_DSMAG,
    "dwl": K.MODEL_DWL,
    "tke": K.MODEL_TKE,
    "grad": K.MODEL_GRAD,
    "dgrad": K.MODEL_DGRAD,
}
_FILTERS = {"trapezoid": K.FILTER_TRAPEZOID, "simpson": K.FILTER_SIMPSON}
_STENCILS = {"collocated": K.STENCIL_COLLOCATED, "staggered": K.STENCIL_STAGGERED}

#: Human-readable names of the closures (used in tables and figure legends).
MODEL_LABELS = {
    "none": "No model",
    "smag": "Smagorinsky",
    "dsmag": "Dynamic Smagorinsky",
    "dwl": "Dynamic Wong-Lilly",
    "tke": "Deardorff TKE",
    "grad": "Gradient",
    "dgrad": "Dynamic mixed (gradient)",
}


@dataclass(frozen=True)
class Config:
    """All parameters of a simulation.

    The defaults describe a large-eddy simulation of the stochastically forced
    Burgers equation (the problem studied by Basu, 2009) on 512 points with
    fourth-order fully conservative differences and classical Runge-Kutta
    time stepping, without a subgrid-scale closure.
    """

    # -- identification ---------------------------------------------------
    name: str = "run"

    # -- grid and physics ---------------------------------------------------
    n: int = 512  #: number of grid points
    length: float = 2.0 * np.pi  #: domain length
    nu: float = 1.0e-5  #: molecular viscosity

    # -- time integration -----------------------------------------------------
    dt: float = 1.0e-4  #: time step
    t_end: float = 200.0  #: final time
    scheme: str = "rk4"  #: euler | ab2 | rk2 | rk3 | rk4

    # -- spatial discretisation -------------------------------------------------
    method: str = "fd"  #: fd (finite differences) | spectral (Fourier, dealiased)
    order: int = 4  #: order of the first-derivative / convective stencils (2, 4, 6)
    visc_order: Optional[int] = None  #: order of the viscous stencil (default: ``order``)
    convection: str = "skew"  #: skew | div | adv | weno5

    # -- stochastic forcing -------------------------------------------------------
    forcing: bool = True
    D: float = 1.0e-6  #: noise amplitude
    beta: float = -0.75  #: spectral exponent of the noise variance
    seed: int = 1  #: seed of the forcing realisation
    kmax_force: Optional[int] = None  #: highest forced mode (default: all resolved modes)

    # -- initial condition -----------------------------------------------------------
    ic: str = "zero"  #: zero | sine | random
    ic_amplitude: float = 10.0  #: amplitude of the sine / rms of the random field
    ic_seed: int = 0

    # -- subgrid-scale closure -----------------------------------------------------
    model: str = "none"  #: none | smag | dsmag | dwl | tke | grad | dgrad
    filter_ratio: float = 1.0  #: Delta / h
    test_filter: str = "trapezoid"  #: trapezoid | simpson | cutoff (spectral method only)
    alpha: float = 2.0  #: test-filter to grid-filter width ratio
    cs: float = 0.16  #: Smagorinsky constant of the static model
    ck: float = 0.1  #: Deardorff eddy-viscosity constant
    ceps: float = 0.7  #: Deardorff dissipation constant
    tke_advection: str = "central"  #: transport of the SGS energy (Deardorff): central | upwind
    cgrad: float = 1.0 / 12.0  #: gradient-model constant
    clip: bool = True  #: clip negative dynamic coefficients
    sgs_stencil: str = "collocated"  #: collocated | staggered
    tke_init: float = 1.0e-8  #: initial SGS kinetic energy (Deardorff model)

    # -- output -----------------------------------------------------------------------
    sample_every: int = 1000  #: steps between samples of the diagnostics
    snapshot_every: int = 1  #: samples between stored snapshots (0: none)
    snapshot_start: float = 0.0  #: first time at which snapshots are stored

    # ------------------------------------------------------------------
    def __post_init__(self):
        if self.scheme not in _SCHEMES:
            raise ValueError(f"unknown scheme {self.scheme!r}; choose from {sorted(_SCHEMES)}")
        if self.method not in ("fd", "spectral"):
            raise ValueError("method must be 'fd' or 'spectral'")
        if self.convection not in _CONVECTION:
            raise ValueError(f"unknown convection {self.convection!r}; choose from {sorted(_CONVECTION)}")
        if self.model not in _MODELS:
            raise ValueError(f"unknown model {self.model!r}; choose from {sorted(_MODELS)}")
        if self.order not in (2, 4, 6):
            raise ValueError("order must be 2, 4 or 6")
        if self.visc_order not in (None, 2, 4, 6):
            raise ValueError("visc_order must be 2, 4 or 6")
        if self.sgs_stencil not in _STENCILS:
            raise ValueError("sgs_stencil must be 'collocated' or 'staggered'")
        if self.tke_advection not in ("central", "upwind"):
            raise ValueError("tke_advection must be 'central' or 'upwind'")
        if self.method == "fd" and self.test_filter not in _FILTERS:
            raise ValueError("test_filter must be 'trapezoid' or 'simpson' for the fd method")
        if self.method == "spectral" and self.test_filter not in ("trapezoid", "simpson", "cutoff"):
            raise ValueError("test_filter must be 'trapezoid', 'simpson' or 'cutoff'")
        if self.method == "spectral" and self.model not in ("none", "smag", "dsmag", "dwl"):
            raise ValueError("the spectral solver supports the models none, smag, dsmag and dwl")
        if self.method == "spectral" and self.scheme not in ("rk4", "ab2"):
            raise ValueError("the spectral solver supports the schemes rk4 and ab2")
        if self.ic not in ("zero", "sine", "random"):
            raise ValueError("ic must be 'zero', 'sine' or 'random'")
        if self.n < 8 or self.n % 2:
            raise ValueError("n must be an even number >= 8")
        if self.dt <= 0 or self.t_end < 0:
            raise ValueError("dt must be positive and t_end non-negative")

    # ------------------------------------------------------------------
    @property
    def h(self) -> float:
        """Grid spacing."""
        return self.length / self.n

    @property
    def delta(self) -> float:
        """Filter width."""
        return self.filter_ratio * self.h

    @property
    def nsteps(self) -> int:
        """Total number of time steps."""
        return int(round(self.t_end / self.dt))

    @property
    def nvar(self) -> int:
        """Number of prognostic fields."""
        return 2 if self.model == "tke" else 1

    def params(self) -> K.Params:
        """Scalar parameters in the form expected by the compiled kernels."""
        return K.Params(
            h=float(self.h),
            nu=float(self.nu),
            order=int(self.order),
            vorder=int(self.visc_order or self.order),
            conv=_CONVECTION[self.convection],
            model=_MODELS[self.model],
            stencil=_STENCILS[self.sgs_stencil],
            filt=_FILTERS.get(self.test_filter, K.FILTER_TRAPEZOID),
            delta=float(self.delta),
            alpha=float(self.alpha),
            cs=float(self.cs),
            ck=float(self.ck),
            ceps=float(self.ceps),
            cgrad=float(self.cgrad),
            clip=bool(self.clip),
            kmin=1.0e-14,
            kadv=K.KADV_UPWIND if self.tke_advection == "upwind" else K.KADV_CENTRAL,
        )

    @property
    def scheme_code(self) -> int:
        return _SCHEMES[self.scheme]

    # ------------------------------------------------------------------
    def replace(self, **changes) -> "Config":
        """Return a copy with some fields changed."""
        return replace(self, **changes)

    def to_dict(self) -> dict:
        return asdict(self)

    def to_json(self, indent: int = 2) -> str:
        return json.dumps(self.to_dict(), indent=indent)

    @classmethod
    def from_dict(cls, data: dict) -> "Config":
        known = {f.name for f in fields(cls)}
        unknown = set(data) - known
        if unknown:
            raise ValueError(f"unknown configuration keys: {sorted(unknown)}")
        return cls(**data)

    @classmethod
    def from_json(cls, path) -> "Config":
        """Read a configuration from a JSON namelist."""
        return cls.from_dict(json.loads(Path(path).read_text()))

    def save(self, path) -> None:
        Path(path).write_text(self.to_json() + "\n")
