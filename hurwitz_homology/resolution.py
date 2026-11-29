"""Minimal free resolution of k over the quantum shuffle algebra.

The resolution ``P_p = (+)_w A(-w) (x) E_{p,w}`` is built one internal weight
``w`` at a time.  Since ``Tor^A_{p,w}(k,k) = E_{p,w}`` for a minimal
resolution, ``dim H_j(Hur^c_n; k) = dim E_{n-j, n}``.

Only generators of *defect* ``w - p <= max_degree`` are ever needed to obtain
``H_j`` for ``j <= max_degree``: a term ``[v] f`` in the differential of ``e``
satisfies ``defect(f) = defect(e) + 1 - |v| <= defect(e)``.  So the
algorithm works in a strip of width ``max_degree + 1`` and only ever multiplies
words of length ``<= max_degree + 2``, avoiding the ``|c|^n``-dimensional bar
complex.  This is the method described in Section 8 of Z. Y. Ma, *Optimal
homological stability* (arXiv:2611.23721).
"""

from __future__ import annotations

import time
from dataclasses import dataclass
from typing import Dict, List, Optional, Tuple

import flint

from .betti import BettiTable
from .racks import Rack
from .shuffle import Key, QuantumShuffleAlgebra, Word

from . import native

try:
    from . import _core
except ImportError:  # extension not built
    _core = None

DEFAULT_PRIME = 31
BACKENDS = ("auto", "native", "cpp", "python")


def have_cpp() -> bool:
    return _core is not None


@dataclass
class Generator:
    p: int
    weight: int
    key: Key
    # d(e) = sum coeff * [word] f   (f = generator id in P_{p-1})
    diff: List[Tuple[Word, int, int]]


class MinimalResolution:
    """Compute Betti numbers of Hurwitz spaces ``Hur^c_n`` over ``F_prime``.

    Parameters
    ----------
    rack:
        The rack ``c``.
    max_degree:
        Largest homological degree ``j`` to compute.
    prime:
        Characteristic of the coefficient field.  Betti numbers over ``F_p``
        are upper bounds for the rational ones (and equal to them for all but
        finitely many ``p``).
    """

    def __init__(self, rack: Rack, max_degree: int, prime: int = DEFAULT_PRIME, verbose: bool = False):
        if max_degree < 0:
            raise ValueError("max_degree must be >= 0")
        self.rack = rack
        self.max_degree = max_degree
        self.prime = prime
        self.verbose = verbose
        self.algebra = QuantumShuffleAlgebra(rack, prime)
        # Generator 0 is e_0 spanning P_0 = A.
        self.gens: List[Generator] = [Generator(0, 0, self.algebra.identity_key, [])]
        self.gens_by_p: Dict[int, List[int]] = {0: [0]}
        self.weight_done = 0
        self.table = BettiTable(rack.name, prime, max_degree)
        self.sector_table: Dict[Tuple[int, Key], List[int]] = {}

    # ------------------------------------------------------------------
    def _basis(self, q: int, n: int, key: Key) -> List[Tuple[Word, int]]:
        """Basis ``([u], f)`` of the weight-``n``, sector-``key`` part of the
        span of generators of ``P_q`` of weight ``< n``."""
        alg = self.algebra
        basis: List[Tuple[Word, int]] = []
        for f in self.gens_by_p.get(q, []):
            g = self.gens[f]
            if g.weight >= n:
                continue
            ukey = alg.key_rdiv(key, g.key)
            if ukey is None:
                continue
            for u in alg.words(n - g.weight).get(ukey, ()):
                basis.append((u, f))
        return basis

    def _boundary_matrix(self, source, target_index, lazy: bool):
        """Matrix of ``D`` (rows = target, cols = source) as a dense nmod_mat."""
        p = self.prime
        mul = self.algebra.mul_word
        cols: List[Dict[int, int]] = []
        for u, f in source:
            col: Dict[int, int] = {}
            for v, f2, lam in self.gens[f].diff:
                for w, mu in mul(u, v):
                    t = (w, f2)
                    r = target_index.get(t)
                    if r is None:
                        if not lazy:
                            raise AssertionError("boundary left the target basis")
                        r = target_index[t] = len(target_index)
                    col[r] = (col.get(r, 0) + lam * mu) % p
            cols.append(col)
        nrows = len(target_index)
        flat = [0] * (nrows * len(cols))
        ncols = len(cols)
        for j, col in enumerate(cols):
            for r, v in col.items():
                flat[r * ncols + j] = v
        return flint.nmod_mat(nrows, ncols, flat, p)

    def _new_generators(self, p: int, n: int, key: Key) -> int:
        """Attach generators of ``E_{p,n}`` in sector ``key``; return their number."""
        prime = self.prime
        c_prev = self._basis(p - 1, n, key)  # C_{p-1}
        if not c_prev:
            return 0
        prev_index = {b: i for i, b in enumerate(c_prev)}
        dim = len(c_prev)

        # Cycles: kernel of D_{p-1}: C_{p-1} -> C_{p-2}  (D_0 = 0).
        if p - 1 == 0:
            kernel = None
            nullity = dim
        else:
            d_prev = self._boundary_matrix(c_prev, {}, lazy=True)
            if d_prev.nrows() == 0:
                kernel, nullity = None, dim
            else:
                x, nullity = d_prev.nullspace()
                kernel = x
        if nullity == 0:
            return 0

        # Boundaries: image of D_p: C_p -> C_{p-1}.
        c_cur = self._basis(p, n, key)
        d_cur = self._boundary_matrix(c_cur, prev_index, lazy=False) if c_cur else None
        rank_im = d_cur.rank() if d_cur is not None else 0
        count = nullity - rank_im
        if count < 0:
            raise AssertionError("image larger than kernel: d^2 != 0")
        if count == 0:
            return 0

        # Columns [im | ker]; pivots in the ker block give new cycle reps.
        ncur = d_cur.ncols() if d_cur is not None else 0
        total_cols = ncur + nullity
        flat = [0] * (dim * total_cols)
        if d_cur is not None:
            dl = d_cur.entries()
            for r in range(dim):
                base = r * total_cols
                row = r * ncur
                for j in range(ncur):
                    flat[base + j] = int(dl[row + j])
        if kernel is None:
            for r in range(dim):
                flat[r * total_cols + ncur + r] = 1
        else:
            kl = kernel.entries()
            kc = kernel.ncols()
            for r in range(dim):
                base = r * total_cols + ncur
                row = r * kc
                for j in range(nullity):
                    flat[base + j] = int(kl[row + j])
        a = flint.nmod_mat(dim, total_cols, flat, prime)
        rref, rank = a.rref()
        entries = rref.entries()
        pivots = []
        col = 0
        for r in range(rank):
            base = r * total_cols
            while int(entries[base + col]) == 0:
                col += 1
            pivots.append(col)
            col += 1
        chosen = [c - ncur for c in pivots if c >= ncur]
        assert len(chosen) == count, (len(chosen), count)
        for j in chosen:
            diff = []
            for r in range(dim):
                if kernel is None:
                    v = 1 if r == j else 0
                else:
                    v = int(kl[r * kc + j])
                if v:
                    u, f = c_prev[r]
                    diff.append((u, f, v))
            gid = len(self.gens)
            self.gens.append(Generator(p, n, key, diff))
            self.gens_by_p.setdefault(p, []).append(gid)
        return count

    # ------------------------------------------------------------------
    def extend_to(self, max_weight: int) -> BettiTable:
        """Compute ``b_j(n)`` for all ``n <= max_weight`` and ``j <= max_degree``."""
        for n in range(self.weight_done + 1, max_weight + 1):
            t0 = time.time()
            row = [0] * (min(self.max_degree, n - 1) + 1)
            for key in self.algebra.keys_of_length(n):
                srow = [0] * len(row)
                for p in range(max(1, n - self.max_degree), n + 1):
                    c = self._new_generators(p, n, key)
                    srow[n - p] += c
                    row[n - p] += c
                if any(srow):
                    self.sector_table[(n, key)] = srow
            self.table.set_row(n, row)
            self.weight_done = n
            if self.verbose:
                print(f"n={n:3d}  b={row}  ({time.time() - t0:.1f}s, {len(self.gens)} generators)", flush=True)
        return self.table


class CppResolution:
    """Same interface as :class:`MinimalResolution`, backed by the C++ extension."""

    def __init__(self, rack: Rack, max_degree: int, prime: int = DEFAULT_PRIME, verbose: bool = False):
        if _core is None:
            raise RuntimeError("C++ backend not available (hurwitz_homology._core not built)")
        if max_degree < 0:
            raise ValueError("max_degree must be >= 0")
        self.rack = rack
        self.max_degree = max_degree
        self.prime = prime
        self.verbose = verbose
        self.engine = _core.Engine(len(rack), rack.conj, rack.elem_to_group, rack.gmul, rack.ginv,
                                   rack.color, rack.num_colors, prime, max_degree)
        self.weight_done = 0
        self.table = BettiTable(rack.name, prime, max_degree)

    def extend_to(self, max_weight: int) -> BettiTable:
        for n in range(self.weight_done + 1, max_weight + 1):
            t0 = time.time()
            row = list(self.engine.extend(n))
            self.table.set_row(n, row)
            self.weight_done = n
            if self.verbose:
                print(f"n={n:3d}  b={row}  ({time.time() - t0:.1f}s, "
                      f"{self.engine.num_generators()} generators)", flush=True)
        return self.table


def make_resolution(rack: Rack, max_degree: int, prime: int = DEFAULT_PRIME,
                    verbose: bool = False, backend: str = "auto"):
    """In-process resolution (``cpp`` or ``python``; ``auto`` = C++ if built)."""
    if backend not in ("auto", "cpp", "python"):
        raise ValueError("make_resolution backend must be 'auto', 'cpp' or 'python'")
    if backend == "cpp" or (backend == "auto" and _core is not None):
        return CppResolution(rack, max_degree, prime, verbose)
    return MinimalResolution(rack, max_degree, prime, verbose)


def select_backend(rack: Rack, prime: int = DEFAULT_PRIME, backend: str = "auto") -> str:
    """Resolve ``auto`` to ``native`` (if it supports the rack), else ``cpp``, else ``python``."""
    if backend not in BACKENDS:
        raise ValueError(f"backend must be one of {BACKENDS}")
    if backend != "auto":
        return backend
    if native.supports(rack, prime):
        return "native"
    return "cpp" if _core is not None else "python"


def hurwitz_betti_numbers(rack: Rack, max_weight: int, max_degree: Optional[int] = None,
                          prime: int = DEFAULT_PRIME, verbose: bool = False,
                          backend: str = "auto", workers: Optional[int] = None,
                          memory_gb: Optional[float] = None,
                          checkpoint_dir: Optional[str] = None) -> BettiTable:
    """Betti numbers ``dim H_j(Hur^c_n; F_prime)`` for ``n <= max_weight``.

    If ``max_degree`` is omitted every degree ``j <= n - 1`` is computed.
    ``backend``: ``"native"`` (optimized multithreaded solver in ``native/``; tuned
    instances for sym, dihedral, gdih, a4 and catalogued affine racks, any other rack
    with grading group of order <= ``native.MAX_GROUP`` via a rack file),
    ``"cpp"``, ``"python"``, or ``"auto"`` (the first of these that applies).
    ``workers``, ``memory_gb`` and ``checkpoint_dir`` only affect ``native``.
    """
    if max_degree is None:
        max_degree = max(max_weight - 1, 0)
    chosen = select_backend(rack, prime, backend)
    if chosen == "native":
        return native.native_betti_numbers(rack, max_weight,
                                           max_degree, prime, verbose, workers, memory_gb,
                                           checkpoint_dir)
    res = make_resolution(rack, max_degree, prime, verbose, chosen)
    return res.extend_to(max_weight)
