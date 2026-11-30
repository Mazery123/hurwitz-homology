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
    python -m hurwitz_homology.site_request quota DATA_DIR USER ASSOC BUDGET ACTIVE  # -> budget_minutes= or error=
    python -m hurwitz_homology.site_request usage DATA_DIR RUN_ID USER ASSOC MINUTES STATE

Compute used by people other than the owner and collaborators is capped by
``.github/compute-limits.json``; every job records its minutes in ``usage/<run id>.json``
on the ``data`` branch.
"""

from __future__ import annotations

import json
import os
import re
import sys
import time
from pathlib import Path
from typing import Dict, List, Tuple

LIMITS_FILE = Path(__file__).resolve().parent.parent / ".github" / "compute-limits.json"

DEFAULTS = {"budget_minutes": "330", "auto_resume": "false", "space": "whole", "field": "F31", "grading": "total"}
GRADINGS = {"total": "total", "n": "total", "multi": "multi", "multidegree": "multi", "multigrade": "multi", "mg": "multi"}
SPACES = {"whole": "whole", "hur": "whole", "full": "full", "chur": "full"}
FIELDS = {"f31": "F31", "p31": "F31", "31": "F31", "fp31": "F31", "q": "Q", "rational": "Q"}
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
    try:
        req["space"] = SPACES[req["space"].lower()]
        req["field"] = FIELDS[req["field"].lower()]
    except KeyError:
        raise ValueError("`space` must be Hur or CHur and `field` must be F31 or Q")
    if req["grading"].lower() not in GRADINGS:
        raise ValueError("`grading` must be total or multi")
    req["grading"] = GRADINGS[req["grading"].lower()]
    req["auto_resume"] = "true" if req["auto_resume"].lower() in ("true", "yes", "1", "on") else "false"
    return {k: req[k] for k in ("rack", "j", "n", "budget_minutes", "auto_resume", "field", "grading")}


def variant_key(rid: str, space: str = "whole", field: str = "F31") -> str:
    """File stem for a rack's table: ``sym-3`` (Hur, F31), ``sym-3--chur``, ``sym-3--q``, ``sym-3--chur-q``.

    ``space="multi"`` is Hur split by multidegree: ``sym-3--mg``, ``sym-3--mg-q``."""
    tags = (["chur"] if space == "full" else ["mg"] if space == "multi" else []) + (["q"] if field == "Q" else [])
    return rid + "".join("--" + "-".join(tags) for _ in tags[:1])


def canonical_rack(data: Path, rack: str) -> str:
    """``racks.json`` id for an id, spec or instance name; otherwise the string itself."""
    try:
        racks = json.loads((data / "racks.json").read_text())
    except (OSError, ValueError):
        racks = []
    for e in racks:
        if rack in (e["id"], e.get("spec"), e.get("instance")):
            return e["id"]
    return rack


def load_limits() -> Dict:
    return json.loads(LIMITS_FILE.read_text())


def used_minutes(data: Path, user: str = "", window_s: float = 7 * 86400) -> float:
    """Public (non-privileged) job minutes started within ``window_s``, for ``user`` or everyone."""
    now, total = time.time(), 0.0
    for f in (data / "usage").glob("[!_]*.json"):
        try:
            u = json.loads(f.read_text())
        except ValueError:
            continue
        if u.get("privileged") or now - u.get("start", 0) > window_s:
            continue
        if not user or u.get("user", "").lower() == user.lower():
            total += float(u.get("minutes", 0))
    return total


def quota(data: Path, user: str, assoc: str, budget: float, active: int) -> Tuple[float, str]:
    """Budget the job may use (possibly reduced), or an error explaining why it can't start."""
    lim = load_limits()
    if assoc.upper() in lim["privileged"]:
        return budget, ""
    if active >= lim["public_max_active_jobs_per_user"]:
        return 0, f"@{user} already has a job queued or running; wait for it to finish"
    left_user = lim["public_minutes_per_user_7d"] - used_minutes(data, user, 7 * 86400)
    left_all = lim["public_minutes_all_users_24h"] - used_minutes(data, "", 86400)
    allowed = min(budget, lim["public_max_job_minutes"], left_user, left_all)
    if allowed < 5:
        which = (f"your {lim['public_minutes_per_user_7d']} min per 7 days" if left_user <= left_all
                 else f"the {lim['public_minutes_all_users_24h']} min per day shared by all public users")
        return 0, f"compute quota reached ({which}); try again later"
    return float(int(allowed)), ""


def record_usage(data: Path, run_id: str, user: str, assoc: str, minutes: float, state: str) -> None:
    """Create or update ``usage/<run_id>.json``; ``minutes`` is the budget reserved while running."""
    f = data / "usage" / f"{run_id}.json"
    old = json.loads(f.read_text()) if f.exists() else {}
    f.parent.mkdir(parents=True, exist_ok=True)
    f.write_text(json.dumps({
        "run": run_id, "user": user, "start": old.get("start", time.time()),
        "privileged": assoc.upper() in load_limits()["privileged"],
        "minutes": round(float(minutes), 1), "state": state}, indent=1) + "\n")


def report(data: Path, rid: str, max_cols: int = 40) -> str:
    """Markdown summary of a rack's status and table, for the issue comment."""
    st = json.loads((data / "status" / f"{rid}.json").read_text())
    out = [f"**{st.get('state')}**: `{rid}`, j≤{st.get('k')}, completed n={st.get('completed_n')}"
           f"/{st.get('target_n')}, elapsed {st.get('elapsed_s', 0) / 60:.1f} min, "
           f"peak memory {st.get('peak_mib', 0) / 1024:.2f} GiB"]
    if st.get("message"):
        out.append(f"\n> {st['message']}")
    base, _, tags = rid.partition("--")
    field = "Q" if tags.endswith("q") else "F31"
    if "mg" in tags.split("-"):
        f = data / "tables" / f"{variant_key(base, 'multi', field)}.json"
        t = json.loads(f.read_text()) if f.exists() else {}
        out.append(f"\n**Hur, {field}, total over multidegrees**")
        out += _table(t.get("rows", {}), max_cols)
        mg = t.get("multigrade", {})
        if mg:
            n = max(map(int, mg))
            out.append(f"\n**n={n} by multidegree (n_1, ..., n_k)**\n\n| multidegree | b_0, b_1, ... |\n|---|---|")
            out += [f"| ({d.replace('_', ', ')}) | {', '.join(map(str, r))} |" for d, r in sorted(mg[str(n)].items())]
    for sp, name in ((("whole", "Hur"), ("full", "CHur")) if "mg" not in tags.split("-") else ()):
        f = data / "tables" / f"{variant_key(base, sp, field)}.json"
        if f.exists():
            out.append(f"\n**{name}, {field}**")
            out += _table(json.loads(f.read_text()).get("rows", {}), max_cols)
    out.append(f"\n[table on the site](https://mazery123.github.io/hurwitz-homology/#{rid})")
    return "\n".join(out)


def _table(rows: dict, max_cols: int) -> List[str]:
    out: List[str] = []
    ns = sorted(map(int, rows))[-max_cols:]
    if ns:
        k = max(len(rows[str(n)]) for n in ns) - 1
        out.append("\n| j \\ n | " + " | ".join(map(str, ns)) + " |")
        out.append("|---" * (len(ns) + 1) + "|")
        for j in range(k, -1, -1):
            cells = ["0" if j > n - 1 else str(rows[str(n)][j]) if j < len(rows[str(n)]) else "?" for n in ns]
            out.append(f"| **{j}** | " + " | ".join(cells) + " |")
    return out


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
    if argv[:1] == ["quota"]:
        budget, err = quota(Path(argv[1]), argv[2], argv[3], float(argv[4]), int(argv[5]))
        print(f"error={err}" if err else f"budget_minutes={budget:g}")
        return 0
    if argv[:1] == ["canon"]:
        print(canonical_rack(Path(argv[1]), argv[2]))
        return 0
    if argv[:1] == ["key"]:
        print(variant_key(*argv[1:4]))
        return 0
    if argv[:1] == ["usage"]:
        from .site_runner import write_usage_summary
        record_usage(Path(argv[1]), argv[2], argv[3], argv[4], float(argv[5]), argv[6])
        write_usage_summary(Path(argv[1]))
        return 0
    if argv[:1] == ["report"]:
        print(report(Path(argv[1]), argv[2]))
        return 0
    print(__doc__)
    return 2


if __name__ == "__main__":
    sys.exit(main())
