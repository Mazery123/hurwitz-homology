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
import os
import shutil
import subprocess
import sys
import tempfile
from pathlib import Path
from typing import List, Optional

from .betti import BettiTable

_PKG = Path(__file__).resolve().parent
_SEARCH = [_PKG / "bin", _PKG.parent / "native" / "build"]
MAX_PRIME = 2147483647


def _binary(name: str) -> Optional[Path]:
    dirs = [Path(os.environ["HURWITZ_NATIVE_DIR"])] if "HURWITZ_NATIVE_DIR" in os.environ else []
    for d in dirs + _SEARCH:
        p = d / name
        if p.is_file() and os.access(p, os.X_OK):
            return p
    return None


def have_native() -> bool:
    return _binary("hurwitz-fp31") is not None


def instance_args(spec: Optional[str]) -> Optional[List[str]]:
    """Native command-line arguments for a rack spec, or ``None`` if unsupported."""
    if not spec:
        return None
    kind, _, rest = spec.partition(":")
    kind = kind.lower()
    try:
        if kind == "sym" and int(rest) >= 2:
            return ["--group", "symmetric", "--d", str(int(rest))]
        if kind == "dihedral" and int(rest) >= 2:
            return ["--group", "dihedral", "--m", str(int(rest))]
        if kind == "gdih":
            orders = [int(t) for t in rest.split(",")]
            if orders and min(orders) >= 2:
                return ["--instance", "GDih" + "x".join(map(str, orders))]
        if kind == "a4" and not rest:
            return ["--instance", "A4_3A"]
        if kind == "affine":
            p, m = (int(t) for t in rest.split(":"))
            if p >= 3 and all(p % q for q in range(2, int(p ** 0.5) + 1)) and 1 < m % p:
                return ["--instance", f"Aff{p}_T{m % p}"]
    except ValueError:
        return None
    return None


def supports(spec: Optional[str], prime: int) -> bool:
    if instance_args(spec) is None or not 2 <= prime <= MAX_PRIME:
        return False
    return _binary("hurwitz-fp31" if prime == 31 else "hurwitz-fp") is not None


def _memory_gb() -> float:
    try:
        total = os.sysconf("SC_PAGE_SIZE") * os.sysconf("SC_PHYS_PAGES") / 2 ** 30
    except (ValueError, OSError, AttributeError):
        return 12.0
    return max(1.0, round(0.75 * total, 1))


def native_betti_numbers(spec: str, rack_name: str, max_weight: int, max_degree: int,
                         prime: int = 31, verbose: bool = False, workers: Optional[int] = None,
                         memory_gb: Optional[float] = None,
                         checkpoint_dir: Optional[str] = None) -> BettiTable:
    """Run the native solver for ``n <= max_weight``, ``j <= max_degree``.

    ``checkpoint_dir`` keeps the run's state so that a later call with a larger
    ``max_weight`` (same rack, prime and ``max_degree``) resumes it.
    """
    inst = instance_args(spec)
    if inst is None:
        raise ValueError(f"native backend does not support rack {spec!r}")
    exe = _binary("hurwitz-fp31" if prime == 31 else "hurwitz-fp")
    if exe is None:
        raise RuntimeError("native solver not built (run `make -C native` or reinstall)")
    tmp = None
    if checkpoint_dir is None:
        tmp = checkpoint_dir = tempfile.mkdtemp(prefix="hurwitz-native-")
    cmd = [str(exe), *inst, "--k", str(max_degree), "--n", str(max_weight), "--space", "whole",
           "--workers", str(workers or os.cpu_count() or 1),
           "--memory-gb", str(memory_gb or _memory_gb()),
           "--checkpoint-dir", str(checkpoint_dir), "--no-combined",
           "--progress", "compact" if verbose else "quiet"]
    if prime != 31:
        cmd += ["--prime", str(prime)]
    try:
        proc = subprocess.run(cmd, stdout=None if verbose else subprocess.PIPE,
                              stderr=subprocess.STDOUT, text=True)
        if proc.returncode != 0:
            raise RuntimeError(f"native solver failed ({proc.returncode}):\n{proc.stdout or ''}")
        files = glob.glob(os.path.join(checkpoint_dir, "results_*_whole", "betti.csv"))
        if not files:
            raise RuntimeError(f"native solver wrote no betti.csv in {checkpoint_dir}")
        table = BettiTable(rack_name, prime, max_degree)
        with open(max(files, key=os.path.getmtime)) as fh:
            for rec in csv.DictReader(fh):
                n = int(rec["n"])
                if n > max_weight:
                    continue
                row = [int(rec[f"whole_b{j}"]) for j in range(min(max_degree, n - 1) + 1)]
                table.set_row(n, row)
        missing = set(range(1, max_weight + 1)) - set(table.rows)
        if missing:
            raise RuntimeError(f"native solver output is missing weights {sorted(missing)}")
        return table
    finally:
        if tmp is not None:
            shutil.rmtree(tmp, ignore_errors=True)
