"""Write racks.json (the site's rack list) into a data-branch checkout.

    python scripts/build_racks.py DATA_DIR
"""
import json
import re
import subprocess
import sys
from pathlib import Path

from hurwitz_homology import native, naming, rack_from_spec
from hurwitz_homology.iso import find_isomorphism, invariant

DUMP = Path(__file__).resolve().parents[1] / "native" / "build" / "dump-rack"

SPECS = (
    [(f"sym:{d}", "symmetric") for d in range(3, 9)]
    + [(f"dihedral:{k}", "dihedral") for k in (3, 4, 5, 6, 7, 8, 9, 11, 13, 25)]
    + [("a4", "alternating")]
    + [(f"gdih:{o}", "generalized dihedral") for o in ("3,3", "3,5", "3,7", "5,5", "5,7", "7,7", "3,3,3")]
    + [(f"affine:{p}:{m}", "affine") for p, m in ((5, 2), (7, 2), (7, 3), (11, 2), (11, 3), (11, 5), (11, 7),
                                                 (13, 2), (13, 3), (13, 4), (13, 5), (13, 6), (17, 2),
                                                 (17, 3), (17, 4), (19, 2), (19, 4), (19, 7), (19, 8),
                                                 (29, 7), (29, 12), (31, 2), (31, 5), (31, 15), (37, 6),
                                                 (37, 10), (43, 6), (5, 3), (7, 5), (23, 5))]
    + [(f"trivial:{m}", "trivial") for m in (2, 3, 4)]
    + [("perm:4:(0,1,2,3);(0,1):(0,1,2,3)", "permutation"),
       ("perm:4:(0,1);(1,2);(2,3):(0,1);(0,1,2,3)", "permutation"),
       ("perm:5:(0,1);(0,1,2,3,4):(0,1,2)", "permutation"),
       ("perm:5:(0,1);(0,1,2,3,4):(0,1)(2,3)", "permutation"),
       ("perm:6:(0,1);(0,1,2,3,4,5):(0,1)(2,3)(4,5)", "permutation"),
       ("table:0 2 1;2 1 0;1 0 2", "abstract quandle")]
)
# Catalog instances with no rack_from_spec equivalent.
INSTANCES = ["A5_2A", "A5_3A", "A5_5A", "A5_5B", "Aff8_Ta", "Aff9_Ti", "Aff9_T1i", "Aff9_T2", "Aff9_T5",
             "Aff9_J6", "SL2_3_U", "SL2_5_U", "SL2_7_U"]


def slug(spec):
    return re.sub(r"[^A-Za-z0-9]+", "-", spec).strip("-")


def instance_info(name):
    exe = native._binary("hurwitz-fp31")
    out = subprocess.run([str(exe), "--instance", name, "--self-test"], capture_output=True, text=True)
    m = re.search(r"order=(\d+) class_size=(\d+)", out.stdout + out.stderr)
    return (int(m[1]), int(m[2])) if m else (None, None)


def instance_table(name):
    out = subprocess.run([str(DUMP), name], capture_output=True, text=True, check=True).stdout.split("\n")
    m = int(out[0])
    return [list(map(int, out[1 + i].split())) for i in range(m)]


def mark_isomorphic(entries):
    """Set ``iso`` on every entry; later isomorphic copies get ``same_as`` (tuned ones lead)."""
    tables = {}
    for e in entries:
        e.pop("same_as", None)
        e.pop("also", None)
        e["families"] = [e["family"]]
        t = instance_table(e["instance"]) if e.get("instance") else rack_from_spec(e["spec"]).conj
        e["rack_table"] = ";".join(" ".join(map(str, row)) for row in t)
        tables[e["id"]], e["iso"] = t, invariant(t)
    leaders = []
    for e in sorted(entries, key=lambda e: e.get("speed") != "tuned"):
        lead = next((x for x in leaders if x["iso"] == e["iso"]
                     and find_isomorphism(tables[e["id"]], tables[x["id"]]) is not None), None)
        if lead is None:
            leaders.append(e)
        else:
            e["same_as"] = lead["id"]
            lead.setdefault("also", []).append(e["name"])
            if e["family"] not in lead["families"]:
                lead["families"].append(e["family"])


def main(data):
    entries, names = [], {}
    for spec, family in SPECS:
        r = rack_from_spec(spec)
        entries.append({"id": slug(spec), "spec": spec, "name": r.name, "size": len(r),
                        "group_order": r.group_order, "components": r.num_colors,
                        "speed": native.speed_class(r), "family": family})
        names[entries[-1]["id"]] = naming.describe(spec, r)
    for name in INSTANCES:
        order, size = instance_info(name)
        entries.append({"id": slug(name), "instance": name, "name": name, "size": size,
                        "group_order": order, "components": None, "speed": "tuned",
                        "family": "catalog"})
    path = Path(data) / "racks.json"
    old = json.loads(path.read_text()) if path.exists() else []
    known = {e["id"] for e in entries}
    entries += [e for e in old if e["id"] not in known]
    mark_isomorphic(entries)
    for e in entries:
        d = dict(names.get(e["id"]) or {})
        if d:
            also = d.pop("also", []) + e.get("also", [])
            e.update(d)
            e["also"] = [x for x in dict.fromkeys(also) if x != e["name"]]
            if not e["also"]:
                del e["also"]
    path.write_text(json.dumps(entries, indent=1) + "\n")
    for e in entries:
        if e.get("same_as"):
            print(f"  {e['id']} = {e['same_as']}")
    print(f"{len(entries)} racks; speed:", {s: sum(e['speed'] == s for e in entries) for s in ("tuned", "native", "none")})


if __name__ == "__main__":
    main(sys.argv[1])
