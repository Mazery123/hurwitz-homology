"""Add recognizable names to site/quandles.json (run after build_quandles.py; needs GAP).

    python scripts/quandle_names.py DATA_DIR      # DATA_DIR: data-branch checkout with racks.json

Each quandle gets "g" = |Inn|, "inn" = StructureDescription(Inn), "r" = order of a right
translation, "aff" = StructureDescription of the displacement group when the quandle is affine
(connected with abelian displacement group), and "a" = names of isomorphic catalogue racks and
of matching standard racks (dihedral:k, affine:p:m), and "c" = number of distinct right
translations when the quandle is not faithful (such quandles are not conjugation racks).
"""
import json
import subprocess
import sys
import tempfile
from pathlib import Path

from hurwitz_homology import rack_from_spec
from hurwitz_homology.iso import find_isomorphism, invariant

SITE = Path(__file__).resolve().parents[1] / "site"


def table(s):
    return [list(map(int, r.split())) for r in s.split(";")]


def gap_info(quandles):
    """|Inn|, StructureDescription(Inn), and StructureDescription(Dis) if Dis is abelian."""
    with tempfile.TemporaryDirectory() as d:
        src, out = Path(d, "in.g"), Path(d, "out.txt")
        lines = [f'OUT := OutputTextFile("{out}", false);; SetPrintFormattingStatus(OUT, false);;']
        for q in quandles:
            t = table(q["t"])
            gens = ",".join("PermList([" + ",".join(str(t[x][y] + 1) for x in range(q["o"])) + "])" for y in range(q["o"]))
            lines.append(f"G := Group({gens});; R := GeneratorsOfGroup(G);; "
                         f"D := Subgroup(G, List(R, r -> r * R[1]^-1));; "
                         f'PrintTo(OUT, Size(G), "\\t", StructureDescription(G), "\\t", '
                         f'Order(R[1]), "\\t", '
                         f'(function() if IsAbelian(D) then return StructureDescription(D); fi; return "-"; end)(), "\\n");;')
        lines.append("CloseStream(OUT);; QUIT;")
        src.write_text("\n".join(lines))
        subprocess.run(["gap", "-q", str(src)], check=True, stdout=subprocess.DEVNULL)
        return [line.split("\t") for line in out.read_text().splitlines()]


def standard_racks(max_order):
    """Named racks to match against: dihedral and affine over Z/p."""
    out = []
    for k in range(3, max_order + 1, 2):
        out.append((f"D{k} reflections (dihedral:{k})", rack_from_spec(f"dihedral:{k}").conj))
    for p in range(5, max_order + 1):
        if all(p % f for f in range(2, p)):
            for m in range(2, p - 1):
                out.append((f"Aff(Z/{p}, {m}) (affine:{p}:{m})", rack_from_spec(f"affine:{p}:{m}").conj))
    return out


def main(data):
    qs = json.loads((SITE / "quandles.json").read_text())
    named = [(e["name"], table(e["rack_table"])) for e in json.loads(Path(data, "racks.json").read_text())
             if e.get("rack_table")]
    named += standard_racks(max(q["o"] for q in qs))
    inv = [(n, t, invariant(t)) for n, t in named]
    for q, (g, inn, r, dis) in zip(qs, gap_info(qs)):
        t = table(q["t"])
        iq = invariant(t)
        q["g"], q["inn"], q["r"] = int(g), inn, int(r)
        if dis != "-":
            q["aff"] = dis
        cols = {tuple(t[x][y] for x in range(q["o"])) for y in range(q["o"])}
        if len(cols) < q["o"]:
            q["c"] = len(cols)  # not faithful: covers a class of len(cols) elements of Inn
        names = []
        for n, u, iu in inv:
            if len(u) == len(t) and iu == iq and n not in names and not n.startswith("table rack") and find_isomorphism(t, u) is not None:
                names.append(n)
        q["a"] = names
    (SITE / "quandles.json").write_text(json.dumps(qs, separators=(",", ":")))
    print(len(qs), "quandles;", sum(bool(q["a"]) for q in qs), "with catalogue/standard names;",
          sum("aff" in q for q in qs), "affine")


if __name__ == "__main__":
    main(sys.argv[1])
