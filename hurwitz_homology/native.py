"""Wrapper around the optimized native solver in ``native/`` (``hurwitz-fp31``).

The native solver is Z. Y. Ma's ``hurwitz_cpp`` engine (MIT licence): the same
minimal-resolution strip, with equivariant sector reduction, delayed F_31
arithmetic, sparse elimination, a shared thread pool and checkpoints.  It is
run as a subprocess and its ``betti.csv`` is read back into a
:class:`BettiTable` (whole cover ``Hur^c_n``, no full-monodromy condition).
"""

from __future__ import annotations

import csv
import glob
import hashlib
import os
import shutil
import subprocess
import sys
import tempfile
from pathlib import Path
from functools import lru_cache
from typing import List, Optional, Tuple

import numpy as np

from .betti import BettiTable
from .racks import Rack

_PKG = Path(__file__).resolve().parent
_SEARCH = [_PKG / "bin", _PKG.parent / "native" / "build"]
MAX_PRIME = 2147483647
MAX_GROUP = 10_000_000    # generic racks: group stored as permutations, products computed directly
TABLE_GROUP = 8192        # up to this order the rack file carries a dense |G|^2 product table
COLOR_GROUP_LIMIT = 512   # finer grading for multi-component racks stays below this
COLOR_MODULUS_CAP = 64


def _binary(name: str) -> Optional[Path]:
    dirs = [Path(os.environ["HURWITZ_NATIVE_DIR"])] if "HURWITZ_NATIVE_DIR" in os.environ else []
    for d in dirs + _SEARCH:
        p = d / name
        if p.is_file() and os.access(p, os.X_OK):
            return p
    return None


def have_native() -> bool:
    return _binary("hurwitz-fp31") is not None


@lru_cache(maxsize=None)
def catalog_names() -> frozenset:
    """Instance names built into the native solver (``--list-instances``)."""
    exe = _binary("hurwitz-fp31")
    if exe is None:
        return frozenset()
    out = subprocess.run([str(exe), "--list-instances"], capture_output=True, text=True)
    return frozenset(out.stdout.split())


def catalog_args(spec: Optional[str]) -> Optional[List[str]]:
    """Arguments selecting a hand-tuned native instance for ``spec``, if there is one.

    These instances carry verified normalizer symmetries (and, for ``sym``/``dihedral``,
    extra chain reductions at p = 31); every other rack runs through ``--instance file:``.
    """
    if not spec:
        return None
    kind, _, rest = spec.strip().partition(":")
    kind = kind.lower()
    try:
        if kind == "sym" and int(rest) >= 2:
            return ["--group", "symmetric", "--d", str(int(rest))]
        if kind == "dihedral" and int(rest) >= 2:
            return ["--group", "dihedral", "--m", str(int(rest))]
        name = None
        if kind == "gdih":
            orders = [int(t) for t in rest.split(",")]
            if orders and min(orders) >= 2:
                name = "GDih" + "x".join(map(str, orders))
                return ["--instance", name]
        if kind == "a4" and not rest:
            name = "A4_3A"
        if kind == "affine":
            p, m = (int(t) for t in rest.split(":"))
            name = f"Aff{p}_T{m % p}"
    except ValueError:
        return None
    if name and name in catalog_names():
        return ["--instance", name]
    return None


def speed_class(rack: Rack) -> str:
    """``"tuned"`` (catalog instance), ``"native"`` (generic rack file) or ``"none"``."""
    if not have_native():
        return "none"
    if catalog_args(getattr(rack, "spec", None)) is not None:
        return "tuned"
    return "native" if graded_order(rack) <= MAX_GROUP else "none"


def _exe_name(prime: int) -> str:
    """``prime == 0`` means rational coefficients (certified ``hurwitz-q``)."""
    return "hurwitz-q" if prime == 0 else "hurwitz-fp31" if prime == 31 else "hurwitz-fp"


def supports_space(rack: Rack, space: str) -> bool:
    """``whole`` (Hur) always; ``full`` (CHur: tuples generating the group) for faithful racks."""
    return space == "whole" or (space == "full" and rack.faithful)


def supports(rack: Rack, prime: int, space: str = "whole") -> bool:
    if not (prime == 0 or 2 <= prime <= MAX_PRIME) or _binary(_exe_name(prime)) is None:
        return False
    return speed_class(rack) != "none" and supports_space(rack, space)


def _color_modulus(rack: Rack, exact_weight: Optional[int] = None) -> int:
    """Modulus m of the per-component letter counts added to the grading group.

    With ``exact_weight`` set to the maximum weight, ``m = exact_weight + 1``: counts
    below m are recorded exactly, so every sector has one multidegree (n_1, ..., n_k).
    """
    if exact_weight is not None:
        return exact_weight + 1 if rack.num_colors > 1 else 1
    if rack.num_colors == 1:
        return 1
    m = 1
    while m < COLOR_MODULUS_CAP and rack.group_order * (m + 1) ** rack.num_colors <= COLOR_GROUP_LIMIT:
        m += 1
    return m if m >= 2 else 1


def graded_order(rack: Rack, exact_weight: Optional[int] = None) -> int:
    """Order bound of the grading group (exact for the default modulus)."""
    m = _color_modulus(rack, exact_weight)
    return rack.group_order * m ** rack.num_colors if m > 1 else rack.group_order


def grading_group(rack: Rack, exact_weight: Optional[int] = None) -> Tuple["np.ndarray", List[int]]:
    """Multiplication table (identity 0) and letter ids of the grading group.

    This is the subgroup of ``G x (Z/m)^colors`` generated by ``x -> (x, e_color(x))``:
    a word's sector records its product and, mod m, how many letters it uses from each
    component.  Braiding preserves both, and the letters stay a conjugation-closed set.
    """
    m = _color_modulus(rack, exact_weight)
    k = rack.num_colors
    if m == 1:
        return rack.gmul, list(rack.elem_to_group)
    gens = [(rack.elem_to_group[x], tuple(int(c == rack.color[x]) for c in range(k)))
            for x in range(len(rack))]
    mul = lambda a, b: (rack.gmul[a[0]][b[0]], tuple((u + v) % m for u, v in zip(a[1], b[1])))
    ident = (0, (0,) * k)
    elems, index = [ident], {ident: 0}
    for g in elems:
        for x in gens:
            h = mul(g, x)
            if h not in index:
                index[h] = len(elems)
                elems.append(h)
    # Product table of the subgroup, vectorized over the ambient direct product.
    weights = m ** np.arange(k)
    flat = np.array([g * m ** k + int(np.dot(v, weights)) for g, v in elems])
    lookup = np.full(rack.group_order * m ** k, -1, dtype=np.int64)
    lookup[flat] = np.arange(len(elems))
    gpart = np.array([g for g, _ in elems])
    vpart = np.array([v for _, v in elems])
    prod_g = np.asarray(rack.gmul)[np.ix_(gpart, gpart)]
    prod_v = ((vpart[:, None, :] + vpart[None, :, :]) % m) @ weights
    table = lookup[prod_g * m ** k + prod_v]
    return table, [index[x] for x in gens]


def _counted_perms(rack: Rack, m: int) -> List[Tuple[int, ...]]:
    """Letters as permutations with one extra m-cycle per component (the letter count mod m)."""
    deg = len(rack.elements[0])
    out = []
    for x, p in enumerate(rack.elements):
        q = list(p)
        for c in range(rack.num_colors):
            base = deg + c * m
            q += [base + (i + (c == rack.color[x])) % m for i in range(m)]
        out.append(tuple(q))
    return out


def write_rack_file(rack: Rack, path: str, exact_weight: Optional[int] = None) -> str:
    """Write ``rack`` in the native ``--instance file:`` format; returns its name.

    Letters appear in rack order.  ``exact_weight`` makes the grading record exact
    per-component counts up to that weight (for ``--multigrade``).
    """
    explicit = not rack.faithful
    if explicit and graded_order(rack, exact_weight) > 65536:
        raise ValueError("non-faithful rack: grading group exceeds 65536 elements")
    if not explicit and graded_order(rack, exact_weight) > TABLE_GROUP:
        m = _color_modulus(rack, exact_weight) if exact_weight is not None else 1
        perms = _counted_perms(rack, m) if m > 1 else rack.elements
        if len(perms[0]) > 256:
            raise ValueError("multigraded rack needs more than 256 permutation points; lower n")
        body = f"{len(perms[0])} {len(rack)}\n" + "".join(" ".join(map(str, x)) + "\n" for x in perms)
        name = "P" + hashlib.sha1(body.encode()).hexdigest()[:12]
        with open(path, "w") as fh:
            fh.write(f"{name} PERM {body}")
        return name
    table, letters = grading_group(rack, exact_weight)
    table = np.asarray(table)
    tail = f"\n{len(letters)} " + " ".join(map(str, letters)) + "\n"
    if explicit:  # row b lists a^b for each letter a
        tail += "RACK\n" + "".join(" ".join(str(rack.conj[a][b]) for a in range(len(rack))) + "\n"
                                   for b in range(len(rack)))
    digest = hashlib.sha1(table.astype(np.uint32).tobytes() + tail.encode())
    name = "R" + digest.hexdigest()[:12]
    with open(path, "w") as fh:
        fh.write(f"{name} {len(table)}\n")
        np.savetxt(fh, table, fmt="%d")
        fh.write(tail)
    return name


def _memory_gb() -> float:
    try:
        total = os.sysconf("SC_PAGE_SIZE") * os.sysconf("SC_PHYS_PAGES") / 2 ** 30
    except (ValueError, OSError, AttributeError):
        return 12.0
    return max(1.0, round(0.75 * total, 1))


def native_betti_numbers(rack: Rack, max_weight: int, max_degree: int,
                         prime: int = 31, verbose: bool = False, workers: Optional[int] = None,
                         memory_gb: Optional[float] = None,
                         checkpoint_dir: Optional[str] = None, space: str = "whole",
                         multigrade: bool = False) -> BettiTable:
    """Run the native solver for ``n <= max_weight``, ``j <= max_degree``.

    ``space="whole"`` gives Hur_n, ``space="full"`` the full-monodromy part CHur_n;
    ``prime=0`` gives certified rational Betti numbers.

    ``multigrade=True`` (Hur only) also fills ``table.multigrade[n][(n_1, ..., n_k)]``,
    the Betti numbers of the part with ``n_i`` letters from component ``i``
    (components numbered as ``rack.color``); they sum to the row for ``n``.

    ``checkpoint_dir`` keeps the run's state so that a later call with a larger
    ``max_weight`` (same rack, prime and ``max_degree``) resumes it.
    """
    if speed_class(rack) == "none":
        raise ValueError(f"native backend does not support rack {rack.name!r}")
    if space not in ("whole", "full"):
        raise ValueError("space must be 'whole' (Hur) or 'full' (CHur)")
    if not supports_space(rack, space):
        raise ValueError(f"unsupported space {space!r}")
    exe = _binary(_exe_name(prime))
    if exe is None:
        raise RuntimeError("native solver not built: install GMP and make, then reinstall "
                           "(or run `make -C native` and set HURWITZ_NATIVE_DIR=native/build)")
    tmp = None
    if checkpoint_dir is None:
        tmp = checkpoint_dir = tempfile.mkdtemp(prefix="hurwitz-native-")
    os.makedirs(checkpoint_dir, exist_ok=True)
    if multigrade and space != "whole":
        raise ValueError("multigrading is computed for Hur (space='whole')")
    inst = None if multigrade else catalog_args(getattr(rack, "spec", None))
    if inst is None:
        path = os.path.abspath(os.path.join(checkpoint_dir, "rack.txt"))
        # CHur needs the plain group: tuples must generate G, not G x (component counters).
        write_rack_file(rack, path, max_weight if multigrade else 0 if space == "full" else None)
        inst = ["--instance", "file:" + path]
    if multigrade:
        mg = os.path.abspath(os.path.join(checkpoint_dir, "components.txt"))
        with open(mg, "w") as fh:
            fh.write(" ".join(map(str, rack.color)) + "\n")
        inst += ["--multigrade", mg]
    cmd = [str(exe), *inst, "--k", str(max_degree), "--n", str(max_weight), "--space", space,
           "--workers", str(workers or os.cpu_count() or 1),
           "--memory-gb", str(memory_gb or _memory_gb()),
           "--checkpoint-dir", str(checkpoint_dir), "--no-combined",
           "--progress", "compact" if verbose else "quiet"]
    if prime not in (0, 31):
        cmd += ["--prime", str(prime)]
    try:
        proc = subprocess.run(cmd, stdout=None if verbose else subprocess.PIPE,
                              stderr=subprocess.STDOUT, text=True)
        if proc.returncode != 0:
            raise RuntimeError(f"native solver failed ({proc.returncode}):\n{proc.stdout or ''}")
        files = glob.glob(os.path.join(checkpoint_dir, f"results_*_{space}", "betti.csv"))
        if not files:
            raise RuntimeError(f"native solver wrote no betti.csv in {checkpoint_dir}")
        table = BettiTable(rack.name + (" [CHur]" if space == "full" else ""), prime, max_degree)
        with open(max(files, key=os.path.getmtime)) as fh:
            for rec in csv.DictReader(fh):
                n = int(rec["n"])
                if n > max_weight:
                    continue
                row = [int(rec[f"{space}_b{j}"]) for j in range(min(max_degree, n - 1) + 1)]
                table.set_row(n, row)
        if multigrade:
            table.multigrade = {}
            mfile = os.path.join(os.path.dirname(max(files, key=os.path.getmtime)), "multigrade.csv")
            with open(mfile) as fh:
                for rec in csv.DictReader(fh):
                    n = int(rec["n"])
                    if n <= max_weight:
                        key = tuple(int(v) for v in rec["multidegree"].split("_"))
                        table.multigrade.setdefault(n, {})[key] = \
                            [int(rec[f"whole_b{j}"]) for j in range(min(max_degree, n - 1) + 1)]
        missing = set(range(1, max_weight + 1)) - set(table.rows)
        if missing:
            raise RuntimeError(f"native solver output is missing weights {sorted(missing)}")
        return table
    finally:
        if tmp is not None:
            shutil.rmtree(tmp, ignore_errors=True)
