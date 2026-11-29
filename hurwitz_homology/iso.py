"""Rack isomorphism: an invariant for bucketing and an exact backtracking test.

Racks are given by tables ``t[x][y] = x^y``.  An isomorphism is a bijection ``f`` with
``f(x^y) = f(x)^f(y)``; once ``f`` is fixed on generators it is determined on the
subrack they generate, so the search only branches on generators.
"""
import hashlib
from typing import Dict, List, Optional, Sequence

Table = Sequence[Sequence[int]]


def _components(t: Table) -> List[int]:
    m, comp = len(t), [-1] * len(t)
    for s in range(m):
        if comp[s] >= 0:
            continue
        comp[s], stack = s, [s]
        while stack:
            x = stack.pop()
            for y in range(m):
                z = t[x][y]
                if comp[z] < 0:
                    comp[z] = s
                    stack.append(z)
    return comp


def _cycle_type(perm: Sequence[int]) -> tuple:
    seen, out = [False] * len(perm), []
    for s in range(len(perm)):
        if not seen[s]:
            n, x = 0, s
            while not seen[x]:
                seen[x], x, n = True, perm[x], n + 1
            out.append(n)
    return tuple(sorted(out))


def _signatures(t: Table) -> List[tuple]:
    m, comp = len(t), _components(t)
    csize = {c: comp.count(c) for c in set(comp)}
    return [(_cycle_type([t[z][x] for z in range(m)]),           # action of x
             sum(t[x][y] == x for y in range(m)),                 # elements fixing x
             t[x][x] == x, csize[comp[x]]) for x in range(m)]


def invariant(t: Table) -> str:
    """Isomorphism invariant (equal for isomorphic racks)."""
    key = repr((len(t), sorted(_signatures(t))))
    return hashlib.sha1(key.encode()).hexdigest()[:16]


def find_isomorphism(a: Table, b: Table) -> Optional[List[int]]:
    """A bijection ``f`` with ``f(a[x][y]) = b[f(x)][f(y)]``, or ``None``."""
    m = len(a)
    if m != len(b):
        return None
    sa, sb = _signatures(a), _signatures(b)
    if sorted(sa) != sorted(sb):
        return None

    def extend(f: Dict[int, int], used: set, x: int, y: int):
        f, used = dict(f), set(used)
        f[x], new = y, [x]
        used.add(y)
        while new:
            u = new.pop()
            for v in list(f):
                for p, q in ((u, v), (v, u)):
                    c, d = a[p][q], b[f[p]][f[q]]
                    if c in f:
                        if f[c] != d:
                            return None
                    elif d in used or sa[c] != sb[d]:
                        return None
                    else:
                        f[c] = d
                        used.add(d)
                        new.append(c)
        return f, used

    def search(f: Dict[int, int], used: set) -> Optional[Dict[int, int]]:
        if len(f) == m:
            return f
        x = next(z for z in range(m) if z not in f)
        for y in range(m):
            if y not in used and sa[x] == sb[y]:
                r = extend(f, used, x, y)
                if r is not None:
                    out = search(*r)
                    if out is not None:
                        return out
        return None

    f = search({}, set())
    return None if f is None else [f[x] for x in range(m)]
