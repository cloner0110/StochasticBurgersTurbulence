"""burgulence -- DNS and LES of stochastically forced Burgers turbulence.

The package integrates the one-dimensional Burgers equation driven by a
white-in-time, power-law-in-space random force with fully conservative
finite-difference schemes of order two, four and six (or a dealiased Fourier
method), and provides a set of subgrid-scale closures for large-eddy
simulation together with the tools needed for *a priori* and *a posteriori*
assessments.

The name is borrowed from U. Frisch and J. Bec's coinage for Burgers
turbulence ("Burgulence", Les Houches lectures, 2001).

Quick start
-----------
>>> import burgulence as bg
>>> cfg = bg.Config(n=512, model="dsmag", t_end=1.0)
>>> res = bg.run(cfg)
>>> res.ke[-1]            # resolved kinetic energy at the final time
"""
from __future__ import annotations

from ._jit import HAVE_NUMBA
from .analytic import cole_hopf_sine
from .config import MODEL_LABELS, Config
from .forcing import Forcing
from .solver import Result, initial_condition, run

__version__ = "0.1.0"

__all__ = [
    "Config",
    "Forcing",
    "Result",
    "run",
    "initial_condition",
    "cole_hopf_sine",
    "MODEL_LABELS",
    "HAVE_NUMBA",
    "__version__",
]
