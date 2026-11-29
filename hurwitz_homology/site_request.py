"""Issue-triggered runs for the Pages site (``.github/workflows/issue-run.yml``).

An issue titled ``run ...`` whose body has ``key: value`` lines::

    rack: sym:4
    j: 3
    n: 20
    budget_minutes: 330
    auto_resume: false

starts ``compute.yml``.  A later comment ``/run`` (or ``/resume``) starts it again, optionally
overriding keys, e.g. ``/run n=30 j=4``.

    python -m hurwitz_homology.site_request parse      # env BODY, COMMENT -> GITHUB_OUTPUT lines
    python -m hurwitz_homology.site_request report DATA_DIR RACK_ID
"""

from __future__ import annotations

import json
import os
import re
import sys
from pathlib import Path
from typing import Dict

DEFAULTS = {"budget_minutes": "330", "auto_resume": "false"}
LIMITS = {"j": (0, 60), "n": (1, 400), "budget_minutes": (1, 340)}
ALIASES = {"k": "j", "budget": "budget_minutes", "resume": "auto_resume", "auto-resume": "auto_resume"}


def parse_request(body: str, comment: str = "") -> Dict[str, str]:
    req = dict(DEFAULTS)
    for line in (body or "").splitlines():
        m = re.match(r"^\s*([A-Za-z_-]+)\s*:\s*(.+?)\s*$", line)
        if m:
            req[ALIASES.get(m[1].lower(), m[1].lower())] = m[2]
    for key, val in re.findall(r"([A-Za-z_-]+)=(\S+)", comment or ""):
        req[ALIASES.get(key.lower(), key.lower())] = val
    if not req.get("rack"):
        raise ValueError("missing `rack:` line")
    for key, (lo, hi) in LIMITS.items():
        if key not in req:
            raise ValueError(f"missing `{key}:` line")
        try:
            v = float(req[key]) if key == "budget_minutes" else int(req[key])
        except ValueError:
            raise ValueError(f"`{key}` must be a number, got {req[key]!r}")
        if not lo <= v <= hi:
            raise ValueError(f"`{key}` must be between {lo} and {hi}")
    req["auto_resume"] = "true" if req["auto_resume"].lower() in ("true", "yes", "1", "on") else "false"
    return {k: req[k] for k in ("rack", "j", "n", "budget_minutes", "auto_resume")}


def report(data: Path, rid: str, max_cols: int = 40) -> str:
    """Markdown summary of a rack's status and table, for the issue comment."""
    st = json.loads((data / "status" / f"{rid}.json").read_text())
    rows = json.loads((data / "tables" / f"{rid}.json").read_text()).get("rows", {})
    out = [f"**{st.get('state')}**: `{rid}`, j≤{st.get('k')}, completed n={st.get('completed_n')}"
           f"/{st.get('target_n')}, elapsed {st.get('elapsed_s', 0) / 60:.1f} min, "
           f"peak memory {st.get('peak_mib', 0) / 1024:.2f} GiB"]
    if st.get("message"):
        out.append(f"\n> {st['message']}")
    ns = sorted(map(int, rows))[-max_cols:]
    if ns:
        k = max(len(rows[str(n)]) for n in ns) - 1
        out.append("\n| j \\ n | " + " | ".join(map(str, ns)) + " |")
        out.append("|---" * (len(ns) + 1) + "|")
        for j in range(k, -1, -1):
            cells = [str(rows[str(n)][j]) if j < len(rows[str(n)]) else "" for n in ns]
            out.append(f"| **{j}** | " + " | ".join(cells) + " |")
    out.append(f"\n[table on the site](https://mazery123.github.io/hurwitz-homology/#{rid})")
    return "\n".join(out)


def main(argv=None) -> int:
    argv = sys.argv[1:] if argv is None else argv
    if argv[:1] == ["parse"]:
        try:
            req = parse_request(os.environ.get("BODY", ""), os.environ.get("COMMENT", ""))
        except ValueError as e:
            print(f"error={e}")
            return 0
        for k, v in req.items():
            print(f"{k}={v}")
        return 0
    if argv[:1] == ["report"]:
        print(report(Path(argv[1]), argv[2]))
        return 0
    print(__doc__)
    return 2


if __name__ == "__main__":
    sys.exit(main())
