"""Betti tables ``b_j(n) = dim H_j(Hur^c_n)``."""

from __future__ import annotations

import json
from dataclasses import dataclass, field
from typing import Dict, List, Optional


@dataclass
class BettiTable:
    rack_name: str
    prime: int
    max_degree: int
    rows: Dict[int, List[int]] = field(default_factory=dict)
    # n -> {(n_1, ..., n_k): row}: per-component letter counts (native multigrade runs)
    multigrade: Dict[int, Dict[tuple, List[int]]] = field(default_factory=dict)

    def set_row(self, n: int, row: List[int]) -> None:
        self.rows[n] = list(row)

    @property
    def max_weight(self) -> int:
        return max(self.rows, default=0)

    def get(self, n: int, j: int) -> Optional[int]:
        """``b_j(n)``; ``0`` if ``j >= n`` (and ``n >= 1``), ``None`` if unknown."""
        if j < 0:
            return 0
        if n == 0:
            return 1 if j == 0 else 0
        if j >= n:
            return 0
        row = self.rows.get(n)
        if row is None or j >= len(row) or j > self.max_degree:
            return None
        return row[j]

    def euler_characteristic(self, n: int) -> Optional[int]:
        if n - 1 > self.max_degree:
            return None
        return sum((-1) ** j * b for j, b in enumerate(self.rows[n]))

    def to_json(self) -> str:
        return json.dumps({
            "rack": self.rack_name,
            "prime": self.prime,
            "max_degree": self.max_degree,
            "betti": {str(n): r for n, r in sorted(self.rows.items())},
            **({"multigrade": {str(n): {"_".join(map(str, d)): r for d, r in sorted(m.items())}
                               for n, m in sorted(self.multigrade.items())}} if self.multigrade else {}),
        }, indent=2)

    @classmethod
    def from_json(cls, text: str) -> "BettiTable":
        d = json.loads(text)
        t = cls(d["rack"], d["prime"], d["max_degree"])
        for n, r in d["betti"].items():
            t.set_row(int(n), r)
        for n, m in d.get("multigrade", {}).items():
            t.multigrade[int(n)] = {tuple(int(x) for x in k.split("_")): r for k, r in m.items()}
        return t

    def format_multigrade(self) -> str:
        """One line per multidegree: ``n  (n_1, ..., n_k)  b_0 b_1 ...``."""
        lines = []
        for n, m in sorted(self.multigrade.items()):
            for d, r in sorted(m.items()):
                lines.append(f"n={n}  {d}  " + " ".join(map(str, r)))
        return "\n".join(lines)

    def format(self) -> str:
        """Grid with ``n`` horizontally and ``j`` vertically (top = largest ``j``)."""
        ns = sorted(self.rows)
        if not ns:
            return "(empty)"
        top = min(self.max_degree, max(ns) - 1)
        cells = {(n, j): self.get(n, j) for n in ns for j in range(top + 1)}
        width = max(len(str(v)) for v in list(cells.values()) + ns) + 1
        field = "Q" if self.prime == 0 else f"F_{self.prime}"
        lines = [f"H_j(Hur_n; {field}) for {self.rack_name}"]
        for j in range(top, -1, -1):
            cells_j = []
            for n in ns:
                v = cells[(n, j)]
                cells_j.append(str(v).rjust(width))
            lines.append(f"j={j:<3d}|" + "".join(cells_j))
        lines.append("------" + "-" * (width * len(ns)))
        lines.append("   n= " + "".join(str(n).rjust(width) for n in ns))
        return "\n".join(lines)
