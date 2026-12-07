"""Readable names for permutation racks: the group <X> and ATLAS-style labels of its classes.

``rack_name`` names ``X`` by the group it generates (the group CHur counts tuples
generating) followed by one label per component, e.g. ``S3: 2A (transpositions) +
3A (3-cycles)``.  Class labels are the element order plus a letter, letters running in
order of decreasing centralizer size.  The group name comes from, in turn: a split into a
direct product along orbits, the natural S_d / A_d, the small-groups library (confirmed by
an explicit isomorphism), else "group of order N".
"""

from __future__ import annotations

import json
import re
import time
from functools import lru_cache
from math import factorial, gcd
from pathlib import Path
from typing import Dict, List, Optional, Sequence, Tuple

from .racks import Perm, Rack, generate_group, parse_cycles, perm_group_order, perm_inv, perm_mul

ENUM_LIMIT = 50_000
SMALLGROUPS = Path(__file__).resolve().parent.parent / "site" / "smallgroups.json"


def element_order(p: Perm) -> int:
    seen, o = [False] * len(p), 1
    for i in range(len(p)):
        length, j = 0, i
        while not seen[j]:
            seen[j], j, length = True, p[j], length + 1
        if length:
            o = o * length // gcd(o, length)
    return o


def cycles(p: Perm) -> List[List[int]]:
    seen, out = [False] * len(p), []
    for i in range(len(p)):
        if seen[i] or p[i] == i:
            continue
        c, j = [], i
        while not seen[j]:
            seen[j] = True
            c.append(j)
            j = p[j]
        out.append(c)
    return out


def cycle_string(p: Perm) -> str:
    return "".join("(" + ",".join(map(str, c)) + ")" for c in cycles(p)) or "()"


def conjugacy_classes(group: Sequence[Perm], gens: Sequence[Perm]) -> List[List[Perm]]:
    cls: Dict[Perm, int] = {}
    out: List[List[Perm]] = []
    inv = [perm_inv(s) for s in gens]
    for g in group:
        if g in cls:
            continue
        cls[g] = len(out)
        orbit = [g]
        for x in orbit:
            for s, si in zip(gens, inv):
                y = perm_mul(perm_mul(si, x), s)
                if y not in cls:
                    cls[y] = len(out)
                    orbit.append(y)
        out.append(orbit)
    return out


def atlas_labels(classes: Sequence[Sequence[Perm]]) -> Dict[Perm, str]:
    """Class label of every element: order + letter, letters by increasing class size."""
    by_order: Dict[int, list] = {}
    for c in classes:
        by_order.setdefault(element_order(c[0]), []).append(c)
    label = {}
    for o, cs in by_order.items():
        cs.sort(key=lambda c: (len(c), min(c)))
        for i, c in enumerate(cs):
            name = f"{o}{chr(65 + i) if i < 26 else '_' + str(i + 1)}"
            for x in c:
                label[x] = name
    return label


def _small_generating_set(elems: Sequence[Perm]) -> List[Perm]:
    gens: List[Perm] = []
    group = {tuple(range(len(elems[0])))}
    for x in sorted(elems, key=lambda p: -element_order(p)):
        if x not in group:
            gens.append(x)
            group = set(generate_group(gens))
    return gens


def _signature(classes) -> Tuple:
    return tuple(sorted((element_order(c[0]), len(c)) for c in classes))


def _isomorphic(hgens: Sequence[Perm], horder: int, kgroup: Sequence[Perm], kclass: Dict[Perm, Tuple],
                budget: float = 5.0) -> bool:
    """Whether some map of ``hgens`` into K extends to an isomorphism <hgens> -> K."""
    hgroup = generate_group(hgens)
    hclass = {x: (element_order(c[0]), len(c)) for c in conjugacy_classes(hgroup, hgens) for x in c}
    choices = [[k for k in kgroup if kclass[k] == hclass[h]] for h in hgens]
    words = lambda a, b: (element_order(perm_mul(a, b)), element_order(perm_mul(a, perm_inv(b))),
                          element_order(perm_mul(perm_mul(a, a), b)), element_order(perm_mul(perm_mul(a, b), b)),
                          element_order(perm_mul(perm_mul(perm_inv(a), perm_inv(b)), perm_mul(a, b))))
    pair = {(i, j): words(hgens[j], hgens[i]) for i in range(len(hgens)) for j in range(i)}
    deadline = time.monotonic() + budget
    hid, kid = tuple(range(len(hgens[0]))), tuple(range(len(kgroup[0])))

    def extends(img) -> bool:
        phi = {hid: kid}
        queue = [hid]
        for h in queue:
            for s, t in zip(hgens, img):
                hs, ks = perm_mul(h, s), perm_mul(phi[h], t)
                if hs in phi:
                    if phi[hs] != ks:
                        return False
                else:
                    phi[hs] = ks
                    queue.append(hs)
        return len(set(phi.values())) == horder

    def search(img) -> bool:
        i = len(img)
        if i == len(hgens):
            return extends(img)
        for k in choices[i]:
            if time.monotonic() > deadline:
                raise TimeoutError
            if all(words(img[j], k) == pair[i, j] for j in range(i)) and search(img + [k]):
                return True
        return False

    return search([])


@lru_cache(maxsize=None)
def _library() -> Dict[int, list]:
    try:
        rows = json.loads(SMALLGROUPS.read_text())
    except (OSError, ValueError):
        return {}
    out: Dict[int, list] = {}
    for r in rows:
        out.setdefault(r["o"], []).append(r)
    return out


@lru_cache(maxsize=None)
def _library_group(order: int, index: int):
    r = next(x for x in _library()[order] if x["i"] == index)
    gens = [parse_cycles(s, r["n"]) for s in r["g"].split(";")] if r["g"] else [tuple(range(max(r["n"], 1)))]
    group = generate_group(gens)
    classes = conjugacy_classes(group, gens)
    return r, group, {x: (element_order(c[0]), len(c)) for c in classes for x in c}, _signature(classes)


def _is_prime(n: int) -> bool:
    return n > 1 and all(n % q for q in range(2, int(n ** 0.5) + 1))


def _restrict(gens: Sequence[Perm], points: Sequence[int]) -> List[Perm]:
    where = {p: i for i, p in enumerate(points)}
    return [tuple(where[g[p]] for p in points) for g in gens]


def group_name(gens: Sequence[Perm], order: Optional[int] = None) -> Tuple[str, str]:
    """(name, kind) of <gens>; kind is "S"/"A" for a natural symmetric/alternating group."""
    order = order or perm_group_order(gens)
    if order == 1:
        return "1", ""
    moved = sorted({i for g in gens for i in range(len(g)) if g[i] != i})
    orbits, seen = [], set()
    for p in moved:
        if p in seen:
            continue
        orb = [p]
        seen.add(p)
        for x in orb:
            for g in gens:
                if g[x] not in seen:
                    seen.add(g[x])
                    orb.append(g[x])
        orbits.append(sorted(orb))
    if len(orbits) > 1:
        parts = [_restrict(gens, o) for o in orbits]
        orders = [perm_group_order(p) for p in parts]
        prod = 1
        for o in orders:
            prod *= o
        if prod == order:
            return " x ".join(group_name(p, o)[0] for p, o in zip(parts, orders) if o > 1), ""
    d = len(moved)
    if len(orbits) == 1 and d >= 3 and order == factorial(d):
        return f"S{d}", "S"
    if len(orbits) == 1 and d >= 4 and 2 * order == factorial(d):
        return f"A{d}", "A"
    if len(orbits) == 1 and _is_prime(d) and order % d == 0 and (d - 1) % (order // d) == 0:
        # transitive of prime degree p and order p*m, m | p-1: the Sylow p is normal, so <X> = Cp : Cm
        m = order // d
        return (f"C{d}" if m == 1 else f"D{order}" if m == 2 else f"C{d} : C{m}"), ""
    if order in _library() and order <= ENUM_LIMIT:
        group = generate_group(gens)
        sig = _signature(conjugacy_classes(group, gens))
        hgens = _small_generating_set(group)
        for r in _library()[order]:
            _, kgroup, kclass, ksig = _library_group(order, r["i"])
            try:
                if ksig == sig and _isomorphic(hgens, order, kgroup, kclass):
                    return r["d"], ""
            except TimeoutError:
                continue
    if all(perm_mul(a, b) == perm_mul(b, a) for a in gens for b in gens):
        return f"abelian group of order {order}", ""
    return f"group of order {order}", ""


def plain_class_name(rep: Perm, size: int, gname: str, kind: str) -> str:
    if size == 1:
        return "central"
    if kind in ("S", "A"):
        lens = sorted((len(c) for c in cycles(rep)), reverse=True)
        if all(x == 2 for x in lens):
            return {1: "transpositions", 2: "double transpositions"}.get(len(lens), f"products of {len(lens)} disjoint transpositions")
        if len(lens) == 1:
            return f"{lens[0]}-cycles"
        return "cycle type " + "+".join(map(str, lens))
    if re.fullmatch(r"D\d+", gname) or gname == "S3":
        o = element_order(rep)
        return "reflections" if o == 2 else f"rotations of order {o}"
    return ""


def representative(members: Sequence[Perm]) -> Perm:
    """Smallest element in cycle notation (cycles from their least point, sorted): (0,1), (0,1)(2,3), ..."""
    return min(members, key=lambda p: [tuple(c) for c in cycles(p)])


def component_names(rack: Rack) -> Tuple[str, List[str], List[str]]:
    """Name of <X>, one ``label (plain name)`` per component and one representative per component
    in cycle notation, in component order."""
    elems = rack.elements
    gname, kind = group_name(_small_generating_set(elems) if len(elems) <= 64 else list(elems))
    labels: Dict[Perm, str] = {}
    if rack.group_order <= ENUM_LIMIT:
        gens = list(elems)
        labels = atlas_labels(conjugacy_classes(generate_group(gens), gens))
    parts, reps = [], []
    for c in range(rack.num_colors):
        members = [x for x, col in zip(elems, rack.color) if col == c]
        rep = representative(members)
        lab, plain = labels.get(rep, ""), plain_class_name(rep, len(members), gname, kind)
        head = f"{lab} ({plain})" if lab and plain else lab or plain or "class"
        parts.append(head)
        reps.append(cycle_string(rep))
    return gname, parts, reps


def rack_name(rack: Rack) -> str:
    """``<X>: label (plain name) + ...``, one term per component."""
    gname, parts, _ = component_names(rack)
    return f"{gname}: " + " + ".join(parts)


def describe(spec: str, rack: Rack) -> Dict:
    """``racks.json`` fields naming a rack given by permutations (every spec but ``table:``).

    The rack's own name (e.g. "S4 transpositions") is kept in ``also`` as a searchable alias."""
    if spec.startswith("table:") or not rack.faithful:
        return {}
    gname, parts, reps = component_names(rack)
    name = f"{gname}: " + " + ".join(parts)
    return {"name": name, "component_names": parts, "component_reps": reps, **({"also": [rack.name]} if rack.name != name and not rack.name.startswith("classes of ") else {})}
