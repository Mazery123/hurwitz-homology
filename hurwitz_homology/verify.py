"""Independent (exponential-time) checks used by the test-suite.

* :func:`bar_complex_betti` computes ``Tor^A_{p,n}(k,k)`` from the normalized
  bar complex of the quantum shuffle algebra, i.e. the cellular
  (Fox-Neuwirth/Fuks) chain complex of ``Hur^c_n``.
* :func:`braid_orbit_count` computes ``b_0(n)`` as the number of braid-group
  orbits on ``c^n``.
"""

from __future__ import annotations

from itertools import product as iproduct
from typing import Dict, List, Tuple

import flint

from .racks import Rack
from .shuffle import QuantumShuffleAlgebra


def _compositions(n: int, parts: int):
    if parts == 1:
        yield (n,)
        return
    for first in range(1, n - parts + 2):
        for rest in _compositions(n - first, parts - 1):
            yield (first,) + rest


def bar_complex_betti(rack: Rack, n: int, prime: int = 32003) -> List[int]:
    """``[b_0(n), ..., b_{n-1}(n)]`` via the bar complex ``B_p = (A_+)^{(x)p}``."""
    alg = QuantumShuffleAlgebra(rack, prime)
    words_all = {L: [w for ws in alg.words(L).values() for w in ws] for L in range(1, n + 1)}

    def basis(p: int) -> Dict[Tuple, int]:
        idx: Dict[Tuple, int] = {}
        for comp in _compositions(n, p):
            for ws in iproduct(*[words_all[L] for L in comp]):
                idx[ws] = len(idx)
        return idx

    bases = {p: basis(p) for p in range(1, n + 1)}

    def rank_d(p: int) -> int:
        # d_p : B_p -> B_{p-1},  sum_i (-1)^i (.. | a_i * a_{i+1} | ..)
        if p <= 1:
            return 0
        src, tgt = bases[p], bases[p - 1]
        rows, cols = len(tgt), len(src)
        flat = [0] * (rows * cols)
        for ws, j in src.items():
            for i in range(p - 1):
                sign = -1 if i % 2 == 0 else 1
                for w, c in alg.mul_word(ws[i], ws[i + 1]):
                    t = ws[:i] + (w,) + ws[i + 2:]
                    r = tgt[t]
                    flat[r * cols + j] = (flat[r * cols + j] + sign * c) % prime
        return flint.nmod_mat(rows, cols, flat, prime).rank()

    ranks = {p: rank_d(p) for p in range(1, n + 2) if p <= n}
    ranks[n + 1] = 0
    tor = {p: len(bases[p]) - ranks[p] - ranks[p + 1] for p in range(1, n + 1)}
    return [tor[n - j] for j in range(n)]


def braid_orbit_count(rack: Rack, n: int) -> int:
    """Number of connected components of ``Hur^c_n`` (orbits of ``B_n`` on ``c^n``)."""
    seen = set()
    orbits = 0
    for start in iproduct(range(len(rack)), repeat=n):
        if start in seen:
            continue
        orbits += 1
        seen.add(start)
        stack = [start]
        while stack:
            w = stack.pop()
            for i in range(n - 1):
                v = rack.braid_action(w, i)
                if v not in seen:
                    seen.add(v)
                    stack.append(v)
    return orbits
