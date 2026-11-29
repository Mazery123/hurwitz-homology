"""Finite racks realised as conjugation-closed subsets of permutation groups.

Permutations are tuples ``p`` acting on ``range(m)``; the product ``a * b``
means "apply ``a`` then ``b``", and the rack operation is
``x ^ y = y^{-1} x y``.  With these conventions the Hurwitz move
``(x, y) -> (y, x ^ y)`` preserves the ordered product of a tuple.
"""

from __future__ import annotations

from dataclasses import dataclass, field
from itertools import product as iproduct
from typing import Dict, Iterable, List, Optional, Sequence, Tuple

Perm = Tuple[int, ...]


def perm_mul(a: Perm, b: Perm) -> Perm:
    """Apply ``a`` then ``b``."""
    return tuple(b[a[i]] for i in range(len(a)))


def perm_inv(a: Perm) -> Perm:
    inv = [0] * len(a)
    for i, ai in enumerate(a):
        inv[ai] = i
    return tuple(inv)


def perm_from_cycles(cycles: Sequence[Sequence[int]], degree: int) -> Perm:
    p = list(range(degree))
    for cyc in cycles:
        for k, x in enumerate(cyc):
            p[x] = cyc[(k + 1) % len(cyc)]
    return tuple(p)


def perm_group_order(gens: Iterable[Perm]) -> int:
    """|<gens>| by Schreier-Sims, without enumerating the group."""
    gens = list(gens)
    n = len(gens[0])
    ident = tuple(range(n))
    levels: List[list] = []          # [base point, generators, transversal {point: perm}]

    def orbit(level: list) -> None:
        b, gs = level[0], level[1]
        trans = {b: ident}
        queue = [b]
        for x in queue:
            for s in gs:
                y = s[x]
                if y not in trans:
                    trans[y] = perm_mul(trans[x], s)
                    queue.append(y)
        level[2] = trans

    def strip(h: Perm, start: int) -> Perm:
        for b, _, trans in levels[start:]:
            x = h[b]
            if x not in trans:
                return h
            h = perm_mul(h, perm_inv(trans[x]))
        return h

    def add(g: Perm, i: int) -> None:
        if i == len(levels):
            levels.append([next(p for p in range(n) if g[p] != p), [], None])
        level = levels[i]
        level[1].append(g)
        orbit(level)
        for x, u in list(level[2].items()):
            for s in list(level[1]):
                h = strip(perm_mul(perm_mul(u, s), perm_inv(level[2][s[x]])), i + 1)
                if h != ident:
                    add(h, i + 1)

    for g in gens:
        h = strip(g, 0)
        if h != ident:
            add(h, 0)
    order = 1
    for level in levels:
        order *= len(level[2])
    return order


def generate_group(gens: Iterable[Perm]) -> List[Perm]:
    gens = list(gens)
    if not gens:
        raise ValueError("need at least one generator")
    identity = tuple(range(len(gens[0])))
    seen = {identity: None}
    frontier = [identity]
    while frontier:
        nxt = []
        for g in frontier:
            for s in gens:
                h = perm_mul(g, s)
                if h not in seen:
                    seen[h] = None
                    nxt.append(h)
        frontier = nxt
    return list(seen)


@dataclass
class Rack:
    """A union of conjugacy classes ``c`` of the group ``G = <c>``.

    Attributes
    ----------
    elements:
        The rack elements as permutations, indexed ``0 .. len(c)-1``.
    conj:
        ``conj[x][y]`` is the index of ``x ^ y = y^{-1} x y``.
    group:
        Elements of ``G = <c>`` (index 0 is the identity).
    gmul, ginv:
        Multiplication and inversion tables of ``G``.
    elem_to_group:
        Index in ``group`` of each rack element.
    color:
        Index of the component (orbit under ``G``-conjugation) of each element.
    """

    name: str
    elements: List[Perm]
    conj: List[List[int]] = field(init=False)
    color: List[int] = field(init=False)
    num_colors: int = field(init=False)
    spec: Optional[str] = field(default=None, compare=False)
    # Explicit rack (``table[x][y] = x^y``) for non-faithful racks: ``elements`` is then any
    # rack map to permutations (e.g. the inner action), which may repeat permutations.
    table: Optional[List[List[int]]] = field(default=None, compare=False, repr=False)
    _group: Optional[List[Perm]] = field(default=None, init=False, repr=False, compare=False)
    _elem_to_group: Optional[List[int]] = field(default=None, init=False, repr=False, compare=False)
    _order: Optional[int] = field(default=None, init=False, repr=False, compare=False)
    _gmul: Optional[List[List[int]]] = field(default=None, init=False, repr=False, compare=False)
    _ginv: Optional[List[int]] = field(default=None, init=False, repr=False, compare=False)

    def __post_init__(self) -> None:
        if self.table is not None:
            self.conj = [list(row) for row in self.table]
            for x, px in enumerate(self.elements):
                for y, py in enumerate(self.elements):
                    if self.elements[self.conj[x][y]] != perm_mul(perm_mul(perm_inv(py), px), py):
                        raise ValueError("rack table does not match conjugation of the elements")
        else:
            self._conjugation_table()
        self._components()

    @property
    def faithful(self) -> bool:
        """False for explicit racks (repeated actions or x^x != x); these support Hur only."""
        return self.table is None

    def _conjugation_table(self) -> None:
        if len(set(self.elements)) != len(self.elements):
            raise ValueError("rack elements must be distinct")
        index = {x: i for i, x in enumerate(self.elements)}
        self.conj = []
        for x in self.elements:
            row = []
            for y in self.elements:
                z = perm_mul(perm_mul(perm_inv(y), x), y)
                if z not in index:
                    raise ValueError("subset is not closed under conjugation")
                row.append(index[z])
            self.conj.append(row)

    def _components(self) -> None:
        # Components: orbits of c under conjugation by c (equivalently by G).
        color = [-1] * len(self.elements)
        ncol = 0
        for start in range(len(self.elements)):
            if color[start] >= 0:
                continue
            stack = [start]
            color[start] = ncol
            while stack:
                x = stack.pop()
                for y in range(len(self.elements)):
                    z = self.conj[x][y]
                    if color[z] < 0:
                        color[z] = ncol
                        stack.append(z)
            ncol += 1
        self.color = color
        self.num_colors = ncol

    def __len__(self) -> int:
        return len(self.elements)

    @property
    def gmul(self) -> List[List[int]]:
        """Dense |G| x |G| multiplication table, built on first use (large groups never need it)."""
        if self._gmul is None:
            gidx = {g: i for i, g in enumerate(self.group)}
            self._gmul = [[gidx[perm_mul(a, b)] for b in self.group] for a in self.group]
        return self._gmul

    @property
    def ginv(self) -> List[int]:
        if self._ginv is None:
            gidx = {g: i for i, g in enumerate(self.group)}
            self._ginv = [gidx[perm_inv(a)] for a in self.group]
        return self._ginv

    @property
    def group_order(self) -> int:
        if self._group is not None:
            return len(self._group)
        if self._order is None:
            self._order = perm_group_order(self.elements)
        return self._order

    @property
    def group(self) -> List[Perm]:
        """All elements of G = <c>, identity first (enumerated on first use)."""
        if self._group is None:
            group = generate_group(self.elements)
            identity = tuple(range(len(self.elements[0])))
            group.remove(identity)
            group.insert(0, identity)
            self._group = group
        return self._group

    @property
    def elem_to_group(self) -> List[int]:
        if self._elem_to_group is None:
            gidx = {g: i for i, g in enumerate(self.group)}
            self._elem_to_group = [gidx[x] for x in self.elements]
        return self._elem_to_group

    def braid_action(self, word: Sequence[int], i: int) -> Tuple[int, ...]:
        """Hurwitz move sigma_i on a tuple: (.., x, y, ..) -> (.., y, x^y, ..)."""
        w = list(word)
        x, y = w[i], w[i + 1]
        w[i], w[i + 1] = y, self.conj[x][y]
        return tuple(w)

    def describe(self) -> str:
        return (
            f"{self.name}: |c|={len(self)}, |G|={self.group_order}, "
            f"components={self.num_colors}"
        )


# ---------------------------------------------------------------------------
# Constructors
# ---------------------------------------------------------------------------


def conjugacy_class_rack(gens: Sequence[Perm], reps: Sequence[Perm], name: str = "custom") -> Rack:
    """Union of the conjugacy classes of ``reps`` in the group generated by ``gens``."""
    group = generate_group(gens)
    elems: Dict[Perm, None] = {}
    for r in reps:
        for g in group:
            elems[perm_mul(perm_mul(perm_inv(g), r), g)] = None
    return Rack(name, sorted(elems))


def rack_from_table(table: Sequence[Sequence[int]], name: str = "table rack") -> Rack:
    """Abstract rack on ``0..m-1`` with ``table[x][y] = x^y``.

    The rack is realised through its inner action ``x -> (z -> z^x)`` in Sym(m), which
    satisfies ``phi(x^y) = phi(y)^-1 phi(x) phi(y)``.  This is a faithful conjugation
    model when ``phi`` is injective and the rack is a quandle (``x^x = x``).  Otherwise
    the rack keeps ``table`` explicitly (non-faithful: Hur only, words graded by ``phi``).
    """
    m = len(table)
    t = [list(map(int, row)) for row in table]
    if any(len(row) != m or not all(0 <= v < m for v in row) for row in t):
        raise ValueError("rack table must be m x m with entries in 0..m-1")
    for y in range(m):
        if sorted(t[x][y] for x in range(m)) != list(range(m)):
            raise ValueError(f"x -> x^{y} is not a bijection")
    for a in range(m):
        for b in range(m):
            for c in range(m):
                if t[t[a][b]][c] != t[t[a][c]][t[b][c]]:
                    raise ValueError("table is not self-distributive: (a^b)^c != (a^c)^(b^c)")
    phi = [tuple(t[z][x] for z in range(m)) for x in range(m)]
    if len(set(phi)) == m and all(t[x][x] == x for x in range(m)):
        return Rack(name, phi)
    return Rack(name, phi, table=t)


def symmetric_transpositions(d: int) -> Rack:
    """Transpositions in S_d."""
    if d < 2:
        raise ValueError("d >= 2 required")
    elems = [perm_from_cycles([(i, j)], d) for i in range(d) for j in range(i + 1, d)]
    return Rack(f"S{d} transpositions", elems)


def generalized_dihedral_reflections(orders: Sequence[int]) -> Rack:
    """Reflections ``x -> h - x`` in ``H x| Z/2`` with ``H = prod Z/orders[i]``.

    For ``H = Z/k`` this is the class of reflections in the dihedral group D_k
    (one conjugacy class when ``k`` is odd).
    """
    orders = list(orders)
    points = list(iproduct(*[range(o) for o in orders]))
    pidx = {pt: i for i, pt in enumerate(points)}
    elems = []
    for h in points:
        img = [pidx[tuple((h[t] - x[t]) % orders[t] for t in range(len(orders)))] for x in points]
        elems.append(tuple(img))
    label = "x".join(f"Z/{o}" for o in orders)
    return Rack(f"({label}) x| Z/2 reflections", elems)


def alternating4_three_cycles() -> Rack:
    """Conjugacy class of (123) in A_4."""
    a = perm_from_cycles([(0, 1, 2)], 4)
    b = perm_from_cycles([(1, 2, 3)], 4)
    return conjugacy_class_rack([a, b], [a], name="A4 class of (123)")


def affine_rack(p: int, mult: int) -> Rack:
    """Class of ``x -> mult * x`` in the affine group ``Z/p x| <mult>``."""
    elems_set = {}
    for b in range(p):
        elems_set[tuple((mult * x + b) % p for x in range(p))] = None
    return Rack(f"Z/{p} x| <{mult}> class of x->{mult}x", sorted(elems_set))


def trivial_rack(m: int) -> Rack:
    """Trivial rack with ``m`` elements (pairwise commuting disjoint transpositions)."""
    elems = [perm_from_cycles([(2 * i, 2 * i + 1)], 2 * m) for i in range(m)]
    return Rack(f"trivial rack of size {m}", elems)


def parse_cycles(text: str, degree: int) -> Perm:
    """Parse ``"(0,1)(2,3,4)"`` (0-based points) into a permutation."""
    cycles = []
    for chunk in text.replace(" ", "").split(")"):
        if not chunk:
            continue
        chunk = chunk.lstrip("(")
        if chunk:
            cycles.append([int(t) for t in chunk.split(",")])
    return perm_from_cycles(cycles, degree)


def _rack_from_spec(spec: str) -> Rack:
    """Build a rack from a short specification string.

    * ``sym:d``                   transpositions in S_d
    * ``dihedral:k``              reflections in D_k = Z/k x| Z/2
    * ``gdih:k1,k2,...``          reflections in (Z/k1 x Z/k2 x ...) x| Z/2
    * ``a4``                      class of (123) in A_4
    * ``affine:p:m``              class of x -> m x in Z/p x| <m>
    * ``trivial:m``               trivial rack of size m
    * ``table:ROWS``              abstract faithful quandle, ``;``-separated rows of
                                  ``x^y`` (row x, column y), e.g. ``table:0 2 1;2 1 0;1 0 2``
    * ``perm:DEG:GENS:REPS``      classes of REPS in <GENS>; GENS/REPS are
                                  ``;``-separated cycle strings on 0..DEG-1,
                                  e.g. ``perm:4:(0,1,2);(1,2,3):(0,1,2)``
    """
    kind, _, rest = spec.partition(":")
    kind = kind.lower()
    if kind == "sym":
        return symmetric_transpositions(int(rest))
    if kind == "dihedral":
        return generalized_dihedral_reflections([int(rest)])
    if kind == "gdih":
        return generalized_dihedral_reflections([int(t) for t in rest.split(",")])
    if kind == "a4":
        return alternating4_three_cycles()
    if kind == "affine":
        p, m = rest.split(":")
        return affine_rack(int(p), int(m))
    if kind == "trivial":
        return trivial_rack(int(rest))
    if kind == "table":
        return rack_from_table([row.replace(",", " ").split() for row in rest.split(";")],
                               name=f"table rack {rest}")
    if kind == "perm":
        deg, gens, reps = rest.split(":")
        degree = int(deg)
        g = [parse_cycles(s, degree) for s in gens.split(";")]
        r = [parse_cycles(s, degree) for s in reps.split(";")]
        return conjugacy_class_rack(g, r, name=f"classes of {reps} in <{gens}>")
    raise ValueError(f"unknown rack specification: {spec!r}")


def rack_from_spec(spec: str) -> Rack:
    rack = _rack_from_spec(spec)
    rack.spec = spec.strip()
    return rack


rack_from_spec.__doc__ = _rack_from_spec.__doc__
