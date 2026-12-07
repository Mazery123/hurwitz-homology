import json
import time

from hurwitz_homology.site_request import record_usage, used_minutes
from hurwitz_homology.site_runner import _merge_file, record_job, write_usage_summary


def test_failed_and_cancelled_jobs_are_recorded_once(tmp_path):
    for state in ("failed", "cancelled"):
        st = {"field": "F31", "k": 2, "target_n": 8, "state": state, "updated": "2026-01-01T00:00:00Z",
              "run_url": f"https://x/runs/{state}", "attempt": 1, "by": "someone"}
        record_job(tmp_path, "rack", st)
        record_job(tmp_path, "rack", st)
    hist = json.loads((tmp_path / "history" / "rack.json").read_text())
    assert [x["state"] for x in hist] == ["cancelled", "failed"]
    assert hist[0]["by"] == "someone"
    allh = json.loads((tmp_path / "history" / "_all.json").read_text())
    assert [(x["rack"], x["state"]) for x in allh] == [("rack", "cancelled"), ("rack", "failed")]


def test_usage_summary_includes_failed_and_privileged_runs(tmp_path):
    record_usage(tmp_path, "1", "alice", "NONE", 30, "failure")
    record_usage(tmp_path, "2", "Mazery123", "OWNER", 20, "cancelled")
    write_usage_summary(tmp_path)
    runs = json.loads((tmp_path / "usage" / "_recent.json").read_text())["runs"]
    assert sorted((r["user"], r["state"], r["privileged"]) for r in runs) == [
        ("Mazery123", "cancelled", True), ("alice", "failure", False)]
    assert used_minutes(tmp_path) == 30
    assert used_minutes(tmp_path, "alice", window_s=86400) == 30


def test_status_merge_prefers_newer_final_state():
    running = json.dumps({"state": "running", "updated": "2026-01-01T00:00:00Z"})
    cancelled = json.dumps({"state": "cancelled", "updated": "2026-01-01T00:05:00Z"})
    assert json.loads(_merge_file("status/r.json", running, cancelled))["state"] == "cancelled"
    assert json.loads(_merge_file("status/r.json", cancelled, running))["state"] == "cancelled"


def test_multigrade_rides_along_with_hur_only_when_caught_up(tmp_path):
    from hurwitz_homology.site_runner import multigrade_with_hur, save_json
    entry = {"id": "dihedral-6", "spec": "dihedral:6", "components": 2}
    assert multigrade_with_hur(entry, tmp_path, "F31", 12)
    assert not multigrade_with_hur({**entry, "components": 1, "spec": "dihedral:5"}, tmp_path, "F31", 12)
    save_json(tmp_path / "tables" / "dihedral-6.json", {"rows": {"10": [1]}})
    save_json(tmp_path / "tables" / "dihedral-6--mg.json", {"rows": {"5": [1]}})
    assert not multigrade_with_hur(entry, tmp_path, "F31", 12)
    save_json(tmp_path / "tables" / "dihedral-6--mg.json", {"rows": {"10": [1]}})
    assert multigrade_with_hur(entry, tmp_path, "F31", 12)


def test_perm_rack_names_use_group_class_labels_and_representatives():
    from hurwitz_homology import naming
    from hurwitz_homology.racks import rack_from_spec
    spec = "perm:3:(0,1);(0,1,2):(0,1);(0,1,2)"
    d = naming.describe(spec, rack_from_spec(spec))
    assert d["name"] == "S3: 2A (transpositions) + 3A (3-cycles)"
    assert d["component_names"] == ["2A (transpositions)", "3A (3-cycles)"] and d["component_reps"] == ["(0,1)", "(0,1,2)"]
    spec = "perm:5:(0,1);(0,1,2,3,4):(0,1)(2,3)"
    assert naming.describe(spec, rack_from_spec(spec))["name"] == "A5: 2A (double transpositions)"
    d = naming.describe("dihedral:5", rack_from_spec("dihedral:5"))
    assert d["name"] == "D10: 2A (reflections)" and d["also"] == ["(Z/5) x| Z/2 reflections"]
    assert naming.describe("affine:17:3", rack_from_spec("affine:17:3"))["name"] == "C17 : C16: 16A"
    assert naming.group_name([naming.parse_cycles("(0,1,2,3)", 4), naming.parse_cycles("(0,2)", 4)])[0] == "D8"
