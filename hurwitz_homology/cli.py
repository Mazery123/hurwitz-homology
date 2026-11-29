"""Command-line interface: ``hurwitz-homology {betti,staircase,theorem,sd}``."""

from __future__ import annotations

import argparse
import sys
from typing import List, Optional

from .betti import BettiTable
from .racks import rack_from_spec
from .resolution import DEFAULT_PRIME, hurwitz_betti_numbers
from .stability import (exponent_bound, find_staircases, sd_exponent, sd_inverse_slope,
                        sd_staircase_constant, slope, stabilization_onset, stable_range)

RACK_HELP = ("rack spec: sym:d | dihedral:k | gdih:k1,k2,... | a4 | affine:p:m | trivial:m | table:ROWS | "
             "perm:DEG:GENS:REPS")


def _ints(text: Optional[str]) -> Optional[List[int]]:
    return None if text is None else [int(x) for x in text.split(",") if x]


def cmd_betti(args) -> None:
    rack = rack_from_spec(args.rack)
    table = hurwitz_betti_numbers(rack, args.max_weight, args.max_degree, 0 if args.rational else args.prime,
                                  verbose=args.verbose,
                                  workers=args.workers, memory_gb=args.memory_gb,
                                  checkpoint_dir=args.checkpoint_dir, space=args.space,
                                  multigrade=args.multigrade)
    print(table.format())
    if args.multigrade:
        print("by multidegree (letters per component; components as listed by the rack):")
        print(table.format_multigrade())
    if args.json:
        with open(args.json, "w") as fh:
            fh.write(table.to_json())


def cmd_staircase(args) -> None:
    if args.from_json:
        with open(args.from_json) as fh:
            table = BettiTable.from_json(fh.read())
    else:
        if not args.rack:
            sys.exit("give --rack or --from-json")
        rack = rack_from_spec(args.rack)
        table = hurwitz_betti_numbers(rack, args.max_weight, args.max_degree, 0 if args.rational else args.prime,
                                      verbose=args.verbose,
                                      workers=args.workers, memory_gb=args.memory_gb,
                                      checkpoint_dir=args.checkpoint_dir, space=args.space)
        print(table.format())
    found = find_staircases(table, _ints(args.stable), args.h0_onset)
    if not found:
        print("no staircase certified")
        return
    print("\ncertified staircases (best slope first):")
    for r in found[: args.top]:
        print(f"  (N, I) = ({r.N}, {r.I})   slope {r.slope}   exponent <= {r.exponent}")


def cmd_theorem(args) -> None:
    s = slope(args.N, args.I)
    print(f"(N, I) = ({args.N}, {args.I}): slope {s}, exponent <= {exponent_bound(s)}")
    print("H_i stable (isomorphism) for all n >= onset:")
    for i in range(args.max_i + 1):
        print(f"  i={i:3d}  onset n={stabilization_onset(args.N, args.I, i)}")
    if args.n is not None:
        iso, surj = stable_range(args.N, args.I, args.n)
        print(f"at n={args.n}: isomorphism for i <= {iso}, surjection for i = {surj}")


def cmd_sd(args) -> None:
    print(" d   a_d   c_d=1-1/(2a_d)   N(d,1..4)")
    for d in range(2, args.max_d + 1):
        Ns = [sd_staircase_constant(d, I) for I in range(1, 5)]
        print(f"{d:2d} {sd_inverse_slope(d):5d}   {str(sd_exponent(d)):>14}   {Ns}")


def main(argv: Optional[List[str]] = None) -> None:
    ap = argparse.ArgumentParser(prog="hurwitz-homology", description=__doc__)
    sub = ap.add_subparsers(dest="cmd", required=True)

    def common(p, rack_required):
        p.add_argument("--rack", required=rack_required, help=RACK_HELP)
        p.add_argument("--max-weight", "-n", type=int, default=8)
        p.add_argument("--max-degree", "-j", type=int, default=None,
                       help="only compute H_j for j <= this (defect strip; much faster)")
        p.add_argument("--prime", "-p", type=int, default=DEFAULT_PRIME)
        p.add_argument("--rational", "-Q", action="store_true",
                       help="certified rational Betti numbers (slower than F_p)")
        p.add_argument("--space", choices=("whole", "full"), default="whole",
                       help="whole = Hur_n, full = CHur_n (full monodromy)")
        p.add_argument("--verbose", "-v", action="store_true")
        p.add_argument("--workers", type=int, default=None,
                       help="solver threads (default: all cores)")
        p.add_argument("--memory-gb", type=float, default=None,
                       help="solver memory budget (default: 75%% of RAM)")
        p.add_argument("--checkpoint-dir", default=None,
                       help="keep solver state here and resume on rerun")

    p = sub.add_parser("betti", help="Betti numbers dim H_j(Hur^c_n; F_p)")
    common(p, True)
    p.add_argument("--multigrade", action="store_true",
                   help="also split each n by letters per component (n_1, ..., n_k); Hur only")
    p.add_argument("--json", help="write the table to this file")
    p.set_defaults(func=cmd_betti)

    p = sub.add_parser("staircase", help="certify (N, I) stability staircases")
    common(p, False)
    p.add_argument("--from-json", help="use a table written by `betti --json`")
    p.add_argument("--stable", help="stable Betti numbers, e.g. 6,6 (default: b0,b0)")
    p.add_argument("--h0-onset", type=int, default=None,
                   help="weight from which H_0 is known to be stable")
    p.add_argument("--top", type=int, default=5)
    p.set_defaults(func=cmd_staircase)

    p = sub.add_parser("theorem", help="stable range from Theorem 1.2")
    p.add_argument("--N", type=int, required=True)
    p.add_argument("--I", type=int, required=True)
    p.add_argument("--max-i", type=int, default=8)
    p.add_argument("--n", type=int, default=None)
    p.set_defaults(func=cmd_theorem)

    p = sub.add_parser("sd", help="S_d staircase constants N(d,I), a_d, c_d (Section 7)")
    p.add_argument("--max-d", type=int, default=12)
    p.set_defaults(func=cmd_sd)

    args = ap.parse_args(argv)
    args.func(args)


if __name__ == "__main__":
    main()
