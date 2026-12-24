"""Optional just-in-time compilation.

All numerical kernels in :mod:`burgulence.kernels` are written in plain,
vectorised NumPy that also lies inside the subset understood by Numba's
``nopython`` mode.  When Numba is installed the kernels (and the time loop that
calls them) are compiled, which removes the Python interpreter overhead that
otherwise dominates small-grid simulations; without Numba exactly the same
source runs as ordinary NumPy code.  There is therefore a single
implementation of every scheme.

Set the environment variable ``BURGULENCE_DISABLE_JIT=1`` to force the pure
NumPy path (used by the test-suite to check that both paths agree).
"""
from __future__ import annotations

import os

__all__ = ["njit", "HAVE_NUMBA"]

_disabled = os.environ.get("BURGULENCE_DISABLE_JIT", "0") not in ("", "0", "false", "False")

try:  # pragma: no cover - exercised implicitly
    if _disabled:
        raise ImportError("JIT disabled by BURGULENCE_DISABLE_JIT")
    import numba as _numba

    HAVE_NUMBA = True

    def njit(*args, **kwargs):
        """``numba.njit`` with on-disk caching enabled by default."""
        kwargs.setdefault("cache", True)
        return _numba.njit(*args, **kwargs)

except ImportError:  # pragma: no cover
    HAVE_NUMBA = False

    def njit(*args, **kwargs):
        """No-op replacement for ``numba.njit``."""
        if len(args) == 1 and callable(args[0]) and not kwargs:
            return args[0]

        def decorator(func):
            return func

        return decorator
