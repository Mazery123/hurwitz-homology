"""Run one native computation for the GitHub Pages site, streaming progress.

Used by ``.github/workflows/compute.yml``.  It runs the native solver on a rack from
``racks.json`` (or any rack spec), parses the solver's progress lines and keeps two
JSON files up to date in a checkout of the ``data`` branch:

* ``tables/<id>.json``  -- Betti numbers over F_31 (``rows[n] = [b_0, ..., b_j]``),
* ``status/<id>.json``  -- state of the current run (weight, sectors, memory, time).

With ``--push`` the files are committed and pushed every ``--interval`` seconds.  When
``--budget-minutes`` elapses the solver is stopped with SIGTERM; completed weights and
sectors stay in ``--checkpoint-dir`` so a later run resumes from them.
"""

from __future__ import annotations

import argparse
import csv
import hashlib
import json
import os
import re
import signal
import subprocess
import sys
import time
from datetime import datetime, timezone
from pathlib import Path
from typing import Dict, List, Optional

from . import iso, naming, native
from .racks import rack_from_spec
from .site_request import variant_key

LINE = re.compile(r"^\[(?P<t>[0-9.]+)s; (?P<mem>[0-9.]+) (?P<unit>[KMG]i?B)\] (?P<kind>[A-Z_]+) ?(?P<rest>.*)$")
UNITS = {"KiB": 1 / 1024, "MiB": 1.0, "GiB": 1024.0, "KB": 1 / 1024, "MB": 1.0, "GB": 1024.0}


def now() -> str:
    return datetime.now(timezone.utc).strftime("%Y-%m-%dT%H:%M:%SZ")


def rack_id(spec: str) -> str:
    return "custom-" + hashlib.sha1(spec.strip().encode()).hexdigest()[:10]


def load_json(path: Path, default):
    try:
        return json.loads(path.read_text())
    except (OSError, ValueError):
        return default


def save_json(path: Path, value) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    tmp = path.with_suffix(f".{os.getpid()}.tmp")
    tmp.write_text(json.dumps(value, indent=1) + "\n")
    tmp.replace(path)


def entry_table(e: Dict) -> Optional[List[List[int]]]:
    """Rack table ``x^y`` of a ``racks.json`` entry."""
    if e.get("rack_table"):
        return [list(map(int, row.split())) for row in e["rack_table"].split(";")]
    try:
        return rack_from_spec(e["spec"]).conj
    except (KeyError, ValueError):
        return None


def resolve(data: Path, rack: str) -> Dict:
    """Entry of ``racks.json`` for an id, spec or native instance name (added if new).

    Racks isomorphic to a listed one resolve to that entry (``same_as`` aliases included)."""
    racks = load_json(data / "racks.json", [])
    by_id = {e["id"]: e for e in racks}
    for e in racks:
        if rack in (e["id"], e.get("spec"), e.get("instance")):
            return by_id.get(e.get("same_as"), e)
    r = rack_from_spec(rack)
    inv = iso.invariant(r.conj)
    for e in racks:
        if e.get("iso") == inv and not e.get("same_as"):
            t = entry_table(e)
            if t is not None and iso.find_isomorphism(r.conj, t) is not None:
                return e
    entry = {"id": rack_id(rack), "spec": rack.strip(), "iso": inv, "name": r.name, "size": len(r),
             "group_order": r.group_order, "components": r.num_colors,
             "speed": native.speed_class(r) if native.have_native() else "none",
             "family": "custom"}
    entry.update(naming.describe(entry["spec"], r))
    if not r.faithful:
        entry["faithful"] = False
    racks.append(entry)
    save_json(data / "racks.json", racks)
    return entry


def multigrade_args(entry: Dict, checkpoint_dir: Path, n: int) -> List[str]:
    """Rack file whose grading counts letters per component exactly, plus ``--multigrade``.

    The counters run modulo ``m > n``; ``m`` is kept in the checkpoint directory so that a
    later run with a larger n resumes when it still fits (else it starts over with m = n + 1)."""
    if not entry.get("spec"):
        raise ValueError("multidegree runs need a rack spec")
    r = rack_from_spec(entry["spec"])
    if r.num_colors < 2:
        raise ValueError("the rack has one component; its multidegree is the total degree")
    mfile = checkpoint_dir / "mg_modulus"
    try:
        m = int(mfile.read_text())
    except (OSError, ValueError):
        m = 0
    if m <= n:
        m = n + 1
        # Some room so later runs with larger n resume (the sectors reached are the same), while
        # the grading group, whose table is built up front, grows by at most 2x.
        cap = min(native.TABLE_GROUP, 2 * native.graded_order(r, n))
        while m < 64 and native.graded_order(r, m) <= cap:
            m += 1
    if native.graded_order(r, m - 1) > native.MAX_GROUP:
        top = next((k for k in range(n, 0, -1) if native.graded_order(r, k) <= native.MAX_GROUP), 0)
        raise ValueError(f"grading group |G|*{m}^{r.num_colors} is too large for {r.num_colors} components; "
                         + (f"multidegrees fit up to n = {top}" if top else "run Hur without multidegrees"))
    mfile.write_text(str(m))
    path, comp = checkpoint_dir / "rack-mg.txt", checkpoint_dir / "components.txt"
    native.write_rack_file(r, str(path), m - 1)
    comp.write_text(" ".join(map(str, r.color)) + "\n")
    return ["--instance", "file:" + str(path.resolve()), "--multigrade", str(comp.resolve())]


def multigrade_with_hur(entry: Dict, data: Path, field: str, n: int) -> bool:
    """Whether the Hur pass of an ordinary run can also record multidegrees at no extra cost.

    Needs several components, a grading group small enough for the dense table (which keeps
    the symmetry reduction), and a multidegree table that has caught up with the Hur table
    (otherwise Hur would restart from n = 1 instead of resuming its checkpoint)."""
    if entry.get("components", 1) < 2 or not entry.get("spec"):
        return False
    try:
        r = rack_from_spec(entry["spec"])
    except ValueError:
        return False
    if native.graded_order(r, n) > native.TABLE_GROUP:
        return False
    top = lambda sp: max(map(int, load_json(data / "tables" / f"{variant_key(entry['id'], sp, field)}.json",
                                            {}).get("rows", {}) or [0]))
    return top("multi") >= top("whole")


def read_multigrade(checkpoint_dir: Path, k: int) -> Dict[str, Dict[str, List[int]]]:
    """``{n: {"n1_n2_...": [b_0, ...]}}`` from the solver's ``multigrade.csv``."""
    files = sorted(checkpoint_dir.glob("results_*_whole/multigrade.csv"), key=lambda f: f.stat().st_mtime)
    out: Dict[str, Dict[str, List[int]]] = {}
    if files:
        with open(files[-1]) as fh:
            for rec in csv.DictReader(fh):
                n = int(rec["n"])
                out.setdefault(str(n), {})[rec["multidegree"]] = [int(rec[f"whole_b{j}"]) for j in range(min(k, n - 1) + 1)]
    return out


def native_args(entry: Dict, checkpoint_dir: Path, plain: bool = False) -> List[str]:
    """Solver arguments; ``plain`` grades by the group alone (needed for CHur of generic racks)."""
    if entry.get("instance"):
        return ["--instance", entry["instance"]]
    r = rack_from_spec(entry["spec"])
    args = native.catalog_args(entry["spec"])
    if args is None:
        path = checkpoint_dir / "rack.txt"
        native.write_rack_file(r, str(path), 0 if plain else None)
        args = ["--instance", "file:" + str(path.resolve())]
    return args


def merge_rows(table: Dict, n: int, row: List[int]) -> None:
    rows = table.setdefault("rows", {})
    old = rows.get(str(n), [])
    if len(row) >= len(old):
        rows[str(n)] = row


def write_summary(data: Path) -> None:
    """``summary.json``: per rack, the computed range and the state of its last run."""
    out = {}
    for f in sorted((data / "tables").glob("*.json")):
        rows = load_json(f, {}).get("rows", {})
        if rows:
            out[f.stem] = {"max_n": max(map(int, rows)), "max_j": max(len(r) for r in rows.values()) - 1}
    for f in sorted((data / "status").glob("*.json")):
        st = load_json(f, {})
        out.setdefault(f.stem, {}).update({k: st.get(k) for k in ("state", "k", "target_n", "completed_n",
                                                                     "current_n", "updated")})
    save_json(data / "summary.json", out)
    write_usage_summary(data)


def write_usage_summary(data: Path) -> None:
    """``usage/_recent.json``: the last 7 days of job minutes plus the quota limits, for the site's usage bar."""
    now = time.time()
    runs = []
    for f in (data / "usage").glob("*.json"):
        u = load_json(f, {}) if not f.name.startswith("_") else {}
        if u and now - u.get("start", 0) <= 7 * 86400:
            runs.append({k: u.get(k) for k in ("user", "start", "minutes", "privileged", "state")})
    limits = load_json(Path(__file__).resolve().parent.parent / ".github" / "compute-limits.json", {})
    save_json(data / "usage" / "_recent.json",
              {"updated": now, "limits": limits, "runs": sorted(runs, key=lambda u: u["start"])})


def _merge_file(path: str, ours: str, theirs: str) -> str:
    """Resolve a data-branch conflict: union table rows / job histories; otherwise keep ours (this job)."""
    try:
        o, t = json.loads(ours), json.loads(theirs)
    except ValueError:
        return ours
    if path.startswith("tables/") and isinstance(o, dict) and isinstance(t, dict):
        for n, row in t.get("rows", {}).items():
            merge_rows(o, int(n), row) if len(row) > len(o.get("rows", {}).get(n, [])) else None
        for n, part in t.get("multigrade", {}).items():
            mine = o.setdefault("multigrade", {}).get(n)
            if not mine or max(map(len, part.values())) > max(map(len, mine.values())):
                o["multigrade"][n] = part
        return json.dumps(o, indent=1) + "\n"
    if path.startswith("history/") and isinstance(o, list) and isinstance(t, list):
        seen = {(x.get("run_url"), x.get("updated")) for x in o}
        o += [x for x in t if (x.get("run_url"), x.get("updated")) not in seen]
        o.sort(key=lambda x: x.get("updated") or "", reverse=True)
        return json.dumps(o[:ALL_HISTORY if path.endswith("/_all.json") else 200], indent=1) + "\n"
    if path.startswith("status/") and isinstance(o, dict) and isinstance(t, dict):
        final = ("done", "saved", "failed", "cancelled")
        if (t.get("updated") or "", t.get("state") in final) > (o.get("updated") or "", o.get("state") in final):
            return theirs
    return ours


def git_push(data: Path, message: str) -> None:
    def git(*a, check=True):
        return subprocess.run(["git", "-C", str(data), *a], check=check,
                              stdout=subprocess.PIPE, stderr=subprocess.STDOUT, text=True)
    git("add", "-A")
    if git("diff", "--cached", "--quiet", check=False).returncode != 0:
        git("commit", "-q", "-m", message)
    branch = git("rev-parse", "--abbrev-ref", "HEAD").stdout.strip()
    for _ in range(8):
        if git("push", "-q", check=False).returncode == 0:
            return
        git("fetch", "-q", "origin", branch, check=False)
        r = git("rebase", "--autostash", f"origin/{branch}", check=False)
        for _ in range(20):
            if r.returncode == 0:
                break
            conflicted = git("diff", "--name-only", "--diff-filter=U", check=False).stdout.split()
            if not conflicted:
                git("rebase", "--abort", check=False)
                break
            for path in conflicted:
                # during a rebase, stage 2 is upstream and stage 3 is the commit being replayed (ours)
                up = git("show", f":2:{path}", check=False).stdout
                mine = git("show", f":3:{path}", check=False).stdout
                (data / path).write_text(_merge_file(path, mine, up) if mine else up)
                git("add", path)
            r = subprocess.run(["git", "-C", str(data), "rebase", "--continue"], env={**os.environ, "GIT_EDITOR": "true"},
                               stdout=subprocess.PIPE, stderr=subprocess.STDOUT, text=True)
    print("warning: could not push progress", file=sys.stderr)


ALL_HISTORY = 1000


def record_job(data: Path, rack_id: str, status: Dict) -> None:
    """Append a finished job to ``history/<rack>.json`` (newest first, capped at 200)."""
    path = data / "history" / f"{rack_id}.json"
    hist = load_json(path, [])
    if status.get("run_url") and any((x.get("run_url"), x.get("attempt"), x.get("state")) ==
                                     (status["run_url"], status.get("attempt"), status.get("state")) for x in hist):
        return
    hist.insert(0, {k: status.get(k) for k in ("field", "spaces", "k", "target_n", "completed_n", "state", "started",
                                               "updated", "elapsed_s", "peak_mib", "run_url", "attempt", "by")
                       if status.get(k) is not None})
    path.parent.mkdir(parents=True, exist_ok=True)
    save_json(path, hist[:200])
    allpath = data / "history" / "_all.json"
    save_json(allpath, ([{"rack": rack_id, **hist[0]}] + load_json(allpath, []))[:ALL_HISTORY])


def main(argv: Optional[List[str]] = None) -> int:
    p = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    p.add_argument("--rack", required=True, help="racks.json id, rack spec or native instance")
    p.add_argument("--k", type=int, required=True, help="maximum homological degree j")
    p.add_argument("--n", type=int, required=True, help="target weight")
    p.add_argument("--data", type=Path, required=True, help="checkout of the data branch")
    p.add_argument("--checkpoint-dir", type=Path, required=True)
    p.add_argument("--budget-minutes", type=float, default=330.0)
    p.add_argument("--interval", type=float, default=60.0, help="seconds between pushes")
    p.add_argument("--workers", type=int, default=None)
    p.add_argument("--memory-gb", type=float, default=None)
    p.add_argument("--push", action="store_true")
    p.add_argument("--run-url", default="")
    p.add_argument("--auto-resume", action="store_true")
    p.add_argument("--attempt", type=int, default=1)
    p.add_argument("--space", choices=("both", "whole", "full"), default="both",
                   help="whole = Hur, full = CHur; both (default) computes the two together")
    p.add_argument("--field", choices=("F31", "Q"), default="F31")
    p.add_argument("--grading", choices=("total", "multi"), default="total",
                   help="multi: Hur split by letters per component (n_1, ..., n_k)")
    a = p.parse_args(argv)

    data, ckpt = a.data, a.checkpoint_dir
    ckpt.mkdir(parents=True, exist_ok=True)
    (ckpt / "run.lock").unlink(missing_ok=True)
    entry = resolve(data, a.rack)
    churable = bool(entry.get("instance")) or entry.get("speed") == "tuned" or entry.get("components", 1) == 1
    multi = a.grading == "multi"
    spaces = ["whole", "full"] if a.space == "both" else [a.space]
    if entry.get("faithful") is False:
        spaces = [sp for sp in spaces if sp != "full"]
        if not spaces:
            print("CHur is not defined for non-faithful racks (Hur only)", file=sys.stderr)
            return 1
    if multi:
        spaces = ["multi"]
    with_mg = not multi and "whole" in spaces and multigrade_with_hur(entry, data, a.field, a.n)
    rid = variant_key(entry["id"], spaces[0] if len(spaces) == 1 else "whole", a.field)
    status_path = data / "status" / f"{rid}.json"
    tables = {}
    for sp in spaces:
        key = variant_key(entry["id"], sp, a.field)
        tables[sp] = (data / "tables" / f"{key}.json",
                      load_json(data / "tables" / f"{key}.json",
                                {"id": key, "rack": entry["id"], "space": sp, "field": a.field, "rows": {}}))
    if with_mg:
        key = variant_key(entry["id"], "multi", a.field)
        tables["multi"] = (data / "tables" / f"{key}.json",
                           load_json(data / "tables" / f"{key}.json",
                                     {"id": key, "rack": entry["id"], "space": "multi", "field": a.field, "rows": {}}))
    status = {"id": rid, "rack": entry["id"], "spaces": spaces, "field": a.field, "state": "running", "k": a.k, "target_n": a.n, "completed_n": 0,
              "current_n": None, "sectors": None, "elapsed_s": 0, "mem_mib": 0, "peak_mib": 0,
              "started": now(), "updated": now(), "run_url": a.run_url, "attempt": a.attempt,
              "auto_resume": a.auto_resume, "budget_minutes": a.budget_minutes,
              "weights": {}, "message": ""}
    prev = load_json(status_path, {})
    status["checkpoints"] = prev.get("checkpoints", {})

    def flush(force: bool = False, state: Optional[str] = None) -> None:
        nonlocal last_push
        if state:
            status["state"] = state
        status["updated"] = now()
        status["elapsed_s"] = round(time.time() - t0, 1)
        for path, table in tables.values():
            table["updated"] = status["updated"]
            save_json(path, table)
        save_json(status_path, status)
        if state in ("done", "saved", "failed"):
            record_job(data, entry["id"], status)
        write_summary(data)
        if a.push and (force or time.time() - last_push >= a.interval):
            git_push(data, f"{rid}: {status['state']} n={status['completed_n']}/{a.n} k={a.k}")
            last_push = time.time()

    t0, last_push = time.time(), 0.0
    if speed := entry.get("speed"):
        if speed == "none":
            status["message"] = "rack is too large for the native solver"
            flush(True, "failed")
            return 1
    exe = native._binary("hurwitz-q" if a.field == "Q" else "hurwitz-fp31")
    if exe is None:
        status["message"] = "native solver not built"
        flush(True, "failed")
        return 1
    # Generic racks with several components grade Hur by G x (component counters) for speed;
    # CHur needs tuples generating G itself, so it runs as a second pass graded by G alone.
    # passes: (solver space, tables filled, checkpoint dir, plain group grading, multigraded,
    # CHur without its whole-rack term). CHur = Hur + a Moebius sum over proper subgroups, so
    # after a Hur pass the CHur pass only computes the (much smaller) subgroup terms.
    if multi:
        passes = [("whole", ["multi"], ckpt, False, True, False)]
    elif with_mg:
        # Hur by multidegree (the per-n totals are the Hur table), then the CHur subgroup terms.
        passes = [("whole", ["whole", "multi"], ckpt / "mg", False, True, False)]
        if "full" in spaces:
            passes.append(("full", ["full"], ckpt, False, False, True) if churable
                          else ("full", ["full"], ckpt / "chur", True, False, True))
    elif not churable and "full" in spaces:
        passes = ([("whole", ["whole"], ckpt, False, False, False)] if "whole" in spaces else []) + \
                 [("full", ["full"], ckpt / "chur", True, False, "whole" in spaces)]
    else:
        passes = [("both" if len(spaces) == 2 else spaces[0], spaces, ckpt, False, False, False)]
    deadline = t0 + 60 * a.budget_minutes
    stopped = False
    code = 0
    tail: List[str] = []
    for index, (solver_space, pass_spaces, pass_dir, plain, mgp, proper) in enumerate(passes):
        if stopped or code != 0:
            break
        pass_dir.mkdir(parents=True, exist_ok=True)
        if len(passes) > 1:
            status["message"] = f"pass {index + 1}/{len(passes)}: " + ("Hur" if solver_space == "whole" else "CHur")
            status["completed_n"] = 0
        try:
            inst = multigrade_args(entry, pass_dir, a.n) if mgp else native_args(entry, pass_dir, plain)
            if proper:
                inst = inst + ["--full-without-main"]
        except ValueError as e:
            status["message"] = str(e)
            flush(True, "failed")
            return 1
        cmd = [str(exe), *inst, "--k", str(a.k), "--n", str(a.n),
               "--space", solver_space, "--workers", str(a.workers or os.cpu_count() or 1),
               "--memory-gb", str(a.memory_gb or native._memory_gb()),
               "--checkpoint-dir", str(pass_dir), "--no-combined", "--progress", "compact"]
        print(" ".join(cmd), flush=True)
        flush(True)
        proc = subprocess.Popen(cmd, stdout=subprocess.PIPE, stderr=subprocess.STDOUT, text=True, bufsize=1)
        for line in proc.stdout:
            line = line.rstrip()
            print(line, flush=True)
            tail = (tail + [line])[-20:]
            if not stopped and time.time() > deadline:
                proc.send_signal(signal.SIGTERM)
                stopped = True
                status["message"] = f"time budget of {a.budget_minutes:g} min reached; checkpoint saved"
            m = LINE.match(line)
            if not m:
                continue
            mem = float(m["mem"]) * UNITS.get(m["unit"], 1.0)
            status["mem_mib"] = round(mem, 1)
            status["peak_mib"] = max(status["peak_mib"], round(mem, 1))
            kind, rest = m["kind"], m["rest"]
            kv = dict(re.findall(r"(\w+)=(\S+)", rest))
            if kind == "RUN" and "completed_through" in kv:
                status["completed_n"] = max(status["completed_n"], min(int(kv["completed_through"]), a.n))
            elif kind == "N_BEGIN":
                status["current_n"] = int(kv["n"].split("/")[0])
                status["completed_n"] = int(kv.get("completed_weights", "0/0").split("/")[0])
                status["sectors"] = None
            elif kind == "CHECKPOINT" and "sectors_saved" in kv:
                status["sectors"] = kv["sectors_saved"]
            elif kind == "RESULT":
                n = int(kv["n"].split("/")[0])
                for sp, (_, table) in tables.items():
                    if sp not in pass_spaces:
                        continue
                    row = [int(x) for x in kv["whole" if mgp else sp].strip("[]").split(",") if x != ""]
                    if proper:
                        hur = tables["whole"][1]["rows"].get(str(n))
                        if hur is None or len(hur) < min(a.k, n - 1) + 1:
                            raise RuntimeError(f"CHur at n={n} needs the Hur row first")
                        row = [x + y for x, y in zip(row, hur)]
                    merge_rows(table, n, row[:min(a.k, n - 1) + 1])
                    if sp == "multi":
                        mg = table.setdefault("multigrade", {})
                        for key, part in read_multigrade(pass_dir, a.k).items():
                            old = mg.get(key)
                            if not old or max(map(len, part.values())) >= max(map(len, old.values())):
                                mg[key] = part
                status["completed_n"] = max(status["completed_n"], n)
                status["weights"][str(n)] = {"seconds": float(kv.get("weight_elapsed", "0s").rstrip("s")),
                                             "peak_mib": status["peak_mib"]}
                flush(force=time.time() - last_push > 15)
                continue
            flush()
        code = proc.wait()
    if code == 0 and not stopped and status["completed_n"] >= a.n:
        status["message"] = ""
        flush(True, "done")
        return 0
    if stopped or code == 130:
        flush(True, "saved")
        return 0
    status["message"] = "\n".join(tail[-5:])
    flush(True, "failed")
    return 1


if __name__ == "__main__":
    sys.exit(main())
