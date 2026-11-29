"""Betti numbers of Hurwitz spaces via minimal free resolutions.

For a finite rack ``c`` and the signed quantum shuffle algebra ``A`` on
``V = k[c]`` (braiding ``x (x) y -> -y (x) x^y``),

    dim_k H_j(Hur^c_n; k) = dim_k Tor^A_{n-j, n}(k, k)

(Ma, "Optimal homological stability", Section 2).  The computation is done by
the native solver in ``native/`` (see :mod:`hurwitz_homology.native`): it builds
the minimal resolution in the bounded defect strip ``w - p <= j`` sector by
sector, over F_p with p = 31 by default.
"""

from __future__ import annotations

from typing import Optional

from . import native
from .betti import BettiTable
from .racks import Rack

DEFAULT_PRIME = 31


def hurwitz_betti_numbers(rack: Rack, max_weight: int, max_degree: Optional[int] = None,
                          prime: int = DEFAULT_PRIME, verbose: bool = False,
                          workers: Optional[int] = None, memory_gb: Optional[float] = None,
                          checkpoint_dir: Optional[str] = None, space: str = "whole",
                          multigrade: bool = False) -> BettiTable:
    """Betti numbers ``dim H_j(Hur^c_n; F_prime)`` for ``n <= max_weight``.

    If ``max_degree`` is omitted every degree ``j <= n - 1`` is computed.  Racks with a
    tuned native instance (sym, dihedral, gdih, a4, catalogued affine) use it; any other
    rack is passed to the solver as a rack file (grading group of order at most
    ``native.MAX_GROUP``).  ``checkpoint_dir`` keeps the solver state so that a rerun
    with a larger ``max_weight`` resumes.  ``space="full"`` gives CHur^c_n (full monodromy)
    instead of Hur^c_n, and ``prime=0`` certified rational Betti numbers.
    ``multigrade=True`` also splits each row by the number of letters from each
    rack component, in ``table.multigrade[n][(n_1, ..., n_k)]``.
    """
    if max_degree is None:
        max_degree = max(max_weight - 1, 0)
    return native.native_betti_numbers(rack, max_weight, max_degree, prime, verbose,
                                       workers, memory_gb, checkpoint_dir, space,
                                       multigrade)
