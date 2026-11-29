"""Explicit stability lines from finite homology computations.

Implements, from Z. Y. Ma, *Optimal homological stability* (arXiv:2611.23721):

* Theorem 1.2: stabilization in an ``(N, I)`` staircase implies stability with
  slope ``(I+1)/(N+1)`` and an explicit range (:func:`stable_range`).
* The resulting secondary-term exponent bound ``1 - s/2``.
* A dimension-based check, following Section 8 / the proof of Corollary 1.4,
  of which ``(N, I)`` staircases a computed Betti table certifies
  (:func:`find_staircases`).
* The recurrence of Section 7.4 for the ``S_d`` staircase constants
  ``N(d, I)`` and the inverse slopes ``a_d`` (:func:`sd_staircase_constant`).
"""

from __future__ import annotations

from dataclasses import dataclass
from fractions import Fraction
from functools import lru_cache
from typing import Dict, List, Optional, Sequence, Tuple

from .betti import BettiTable


# ---------------------------------------------------------------------------
# Theorem 1.2
# ---------------------------------------------------------------------------


def stable_range(N: int, I: int, n: int) -> Tuple[int, int]:
    """For ``n >= N``, return ``(iso_max, surj)`` from Theorem 1.2.

    The stabilization map ``H_i(Hur_n) -> H_i(Hur_{n+a})`` is an isomorphism
    for ``i <= iso_max`` and a surjection for ``i == surj`` (``= iso_max + 1``).
    """
    if not (N >= 1 and 0 <= I < N):
        raise ValueError("need N >= 1 and 0 <= I < N")
    if n < N:
        raise ValueError("Theorem 1.2 applies for n >= N")
    q, r = divmod(n + 1, N + 1)
    surj = (I + 1) * q + max(I + r - N, 0)
    return surj - 1, surj


def slope(N: int, I: int) -> Fraction:
    return Fraction(I + 1, N + 1)


def exponent_bound(s: Fraction) -> Fraction:
    """Upper bound ``1 - s/2`` on the exponent of the secondary term."""
    return 1 - Fraction(s) / 2


def stabilization_onset(N: int, I: int, i: int) -> int:
    """Smallest ``n0 >= N`` with ``H_i`` stable (isomorphisms) for all ``n >= n0``."""
    n = N
    # iso_max is non-decreasing in n, so the first hit is the onset.
    while stable_range(N, I, n)[0] < i:
        n += 1
    return n


# ---------------------------------------------------------------------------
# Certifying staircases from a Betti table
# ---------------------------------------------------------------------------


@dataclass
class StaircaseReport:
    N: int
    I: int

    @property
    def slope(self) -> Fraction:
        return slope(self.N, self.I)

    @property
    def exponent(self) -> Fraction:
        return exponent_bound(self.slope)


class CellCertifier:
    """Decides, from dimensions only, whether ``U^e`` (``e >> 0``) is a
    surjection / isomorphism out of ``H_i(Hur_n)``.

    This follows the arguments used in the paper for a *non-splitting* rack
    whose stable homology is ``S`` copies of ``H_*(Conf_n)``, i.e.
    ``stable = (S, S, 0, 0, ...)``:

    * ``i = 0``: isomorphism once ``H_0`` has stabilized (``n >= h0_onset``);
    * ``i = 1``: surjection once ``H_0`` has stabilized (finite etale cover of
      ``S`` copies of ``Conf_n``), isomorphism if moreover ``b_1(n) = S``;
    * ``i >= 2``: always a surjection (the target is ``0``), an isomorphism
      iff ``b_i(n) = 0``.

    A different stable homology can be supplied via ``stable``; then for
    ``i >= 2`` with nonzero stable value nothing is certified.
    """

    def __init__(self, table: BettiTable, stable: Optional[Sequence[int]] = None,
                 h0_onset: Optional[int] = None):
        self.table = table
        top = table.max_weight
        if stable is None:
            s = table.get(top, 0)
            stable = [s, s]
        self.stable = list(stable)
        if h0_onset is None:
            h0_onset = top
            while h0_onset - 1 >= 1 and table.get(h0_onset - 1, 0) == self.stable[0]:
                h0_onset -= 1
        self.h0_onset = h0_onset

    def stable_dim(self, i: int) -> int:
        return self.stable[i] if i < len(self.stable) else 0

    def surjective(self, n: int, i: int) -> Optional[bool]:
        if i < 0:
            return True
        if i == 0:
            return n >= self.h0_onset
        if i == 1:
            return n >= self.h0_onset
        if self.stable_dim(i) == 0:
            return True
        return False

    def isomorphism(self, n: int, i: int) -> Optional[bool]:
        if i < 0:
            return True
        if not self.surjective(n, i):
            return False
        if i == 0:
            return True
        b = self.table.get(n, i)
        if b is None:
            return None
        return b == self.stable_dim(i)

    def staircase_holds(self, N: int, I: int) -> Optional[bool]:
        """Definition 1.1: for ``n <= N``, iso for ``i <= I-N+n``, surj for ``i = I-N+n+1``."""
        for n in range(1, N + 1):
            top = I - N + n
            for i in range(0, top + 1):
                ok = self.isomorphism(n, i)
                if ok is None:
                    return None
                if not ok:
                    return False
            if top + 1 >= 0:
                ok = self.surjective(n, top + 1)
                if not ok:
                    return False
        return True


def find_staircases(table: BettiTable, stable: Optional[Sequence[int]] = None,
                    h0_onset: Optional[int] = None) -> List[StaircaseReport]:
    """For each ``N`` the largest certified ``I``, sorted by decreasing slope."""
    cert = CellCertifier(table, stable, h0_onset)
    found = []
    for N in range(1, table.max_weight + 1):
        best = None
        for I in range(0, N):
            if I + 1 > table.max_degree:
                break
            if cert.staircase_holds(N, I):
                best = I
        if best is not None:
            found.append(StaircaseReport(N, best))
    found.sort(key=lambda r: (-r.slope, r.N))
    return found


# ---------------------------------------------------------------------------
# S_d recurrence (Section 7.4)
# ---------------------------------------------------------------------------


def _multisets(d: int, minimum: int = 2):
    """Non-increasing tuples of integers ``>= 2`` with sum ``<= d``."""
    def rec(remaining: int, maximum: int):
        yield ()
        for x in range(min(maximum, remaining), minimum - 1, -1):
            for rest in rec(remaining - x, x):
                yield (x,) + rest
    for t in rec(d, d):
        if t:
            yield t


@lru_cache(maxsize=None)
def _n_tilde(d: int, I: int) -> int:
    """Equation (7.1): staircase for all proper subracks of ``c_{S_d}``."""
    best = None
    for parts in _multisets(d):
        j = len(parts)
        if j == 1 and parts[0] == d:
            continue
        val = -j + 1 + sum(sd_staircase_constant(di, I + j - 1) for di in parts)
        best = val if best is None else max(best, val)
    if best is None:
        raise ValueError("no proper subracks")
    return best


@lru_cache(maxsize=None)
def _n_zero(d: int) -> int:
    """``N`` with ``A_c`` stable in an ``(N, 0)`` staircase: ``max(2d-2, Ntilde(d,0))``."""
    if d == 2:
        return 2
    return max(2 * d - 2, _n_tilde(d, 0))


@lru_cache(maxsize=None)
def sd_staircase_constant(d: int, I: int) -> int:
    """``N(d, I)`` from Equation (7.2): ``MA_{c_1|c_2}`` with ``c_1 = c_{S_d}``
    stabilizes strongly in an ``(N(d,I), I)`` staircase."""
    if d < 2 or I < 0:
        raise ValueError("need d >= 2, I >= 0")
    if I == 0:
        return 2 * d - 2
    if d == 2:
        return 2 + 3 * I
    return max((I + 1) * (_n_zero(d) + 1) - 1, _n_tilde(d, I + 1))


def sd_inverse_slope(d: int) -> int:
    """``a_d``: the S_d Hurwitz spaces are stable with slope ``1/a_d``."""
    return _n_zero(d) + 1


def sd_exponent(d: int) -> Fraction:
    """``c_d = 1 - 1/(2 a_d)``: bound on the secondary exponent for squarefree
    ``S_d``-extensions of ``F_q(t)``."""
    return 1 - Fraction(1, 2 * sd_inverse_slope(d))
