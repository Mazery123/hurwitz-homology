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
