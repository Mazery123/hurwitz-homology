"""Write site/quandles.json: connected quandles of order <= 47 from Vendramin's RIG library.

    python scripts/build_quandles.py PATH_TO_RIG_CHECKOUT

Each entry is {"o": order, "i": index in RIG's SmallQuandle(o, i), "t": "row;row;..."} with
t[x][y] = x^y on 0..o-1, the convention of ``rack_from_table``.
"""
import json
import re
import sys
from pathlib import Path


def right_distributive(t):
    m = len(t)
    return all(t[t[a][b]][c] == t[t[a][c]][t[b][c]] for a in range(m) for b in range(m) for c in range(m))


def main(rig):
    out = []
    files = [Path(rig, "small", "quandles.gi")]
    files += sorted(Path(rig, "small").glob("q*.g"), key=lambda p: int(p.stem[1:]))
    for f in files:
        text = f.read_text()
        for m in re.finditer(r"rack\[(\d+)\] := rec\( size := (\d+), matrix :=\s*(\[.*?\]\s*\])\s*,?\s*\)", text, re.S):
            i, o = int(m[1]), int(m[2])
            mat = [[v - 1 for v in row] for row in json.loads(m[3])]
            # RIG stores matrix[x][y] = x |> y; we need t[x][y] = x^y, a right action.
            for t in (mat, [list(r) for r in zip(*mat)]):
                if right_distributive(t) and all(t[x][x] == x for x in range(o)):
                    break
            else:
                raise SystemExit(f"cannot orient SmallQuandle({o},{i})")
            if o > 1:
                out.append({"o": o, "i": i, "t": ";".join(" ".join(map(str, r)) for r in t)})
    Path(__file__).resolve().parents[1].joinpath("site", "quandles.json").write_text(json.dumps(out, separators=(",", ":")))
    print(len(out), "quandles; orders", sorted({q["o"] for q in out}))


if __name__ == "__main__":
    main(sys.argv[1])
