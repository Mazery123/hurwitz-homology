# Local stability staircases and dependency reports

This extension computes **local fixed-family** rational vanishing certificates
from exact finite-field calculations. It also prepares the Young-stratum
dependency list for a whole S_d statement. It currently does **not** certify the
missing comparisons between a chosen local family and a common ambient family.
The whole-group dependency report remains explicitly incomplete.

The original Betti, rational, zero-search, merge and workbook commands remain
available. No Wiedemann backend is used. Generated runs are not distributed.

## Build and run

On Mac, from this source directory:

```sh
brew install gmp python
make -j2
```

For the proper two-color piece needed in the S4 example:

```sh
./build/hurwitz-staircase --blocks 2,2 --N 17 --I 4 \
  --workers 6 --memory-gb 12 \
  --checkpoint-dir runs/S4_2x2_17_4
```

For the mixed S5 piece, specifying powers and order explicitly:

```sh
./build/hurwitz-staircase --blocks 3,2 --N 13 --I 2 \
  --powers 1,1 --order 1,2 \
  --checkpoint-dir runs/S5_3x2_13_2
```

The powers are e_a in U_a=t_a^(2e_a). Order indices refer to the nontrivial
blocks in the supplied order. A chosen t_a is the first transposition in block
a. Singleton blocks have no letters or branch-point grading. For example,
`--blocks 3,2,1` has two nontrivial gradings. All nontrivial blocks, including
triples and larger products, are accepted subject to the existing permutation,
indexing, word and memory limits.

For the three-color piece:

```sh
./build/hurwitz-staircase --blocks 2,2,2 --N 15 --I 2 \
  --checkpoint-dir runs/S6_2x2x2_15_2
```

Rerun the identical command to resume. `--max-weight M` permits a partial
calculation, which is labelled partial. `--directions 1,3` selects a subfamily
while preserving its position in `--order`. `--all-groups` additionally exports
the full tested box, instead of only the requested staircase. Another field
is selected with `--prime 101`; use a separate checkpoint directory for each
field. Defaults are six workers, 12 GiB, and prime 31.

`--verify-reductions` checks inclusion, projection, contraction and chain-map
identities at every cancellation. It is useful for validation, but expensive
on large models. Differential/coherence square-zero checks run by default.

## Plan every Young type without recomputing one-block MHur

```sh
python3 tools/staircase.py plan --d 4 --N 17 --I 4
python3 tools/staircase.py status runs/staircase_S4_17_4/plan.json
python3 tools/staircase.py compute runs/staircase_S4_17_4/plan.json --type 2x2
python3 tools/staircase.py certificate runs/staircase_S4_17_4/plan.json
```

Use d=5,N=13,I=2 or d=6,N=15,I=2 for the other supplied targets. Omitting
`--type` computes the multicolored types only. It never schedules a separate
one-block MHur calculation. The new resolution necessarily has auxiliary pure
color generators, which are comparison data for the colored calculation.

The plan enumerates every integer partition, its conjugate multiplicity,
nontrivial block gradings, representative transpositions, restrictions of the
ambient transpositions, and quotient order. A conjugate type cannot be used
for a nonsymmetric ambient family until its powers and ordering are transported
and checked.

The supplied rational ordinary MHur bounds are recorded as external inputs:
S4 (17,4), S5 (13,2), S6 (15,2), each for any individual transposition square.
No numerical S3 bound was supplied; a dependency requiring one is listed as an
external input rather than recomputed. An ordinary (N0,I0) input covers (N,I)
only if N<=N0 and I-N<=I0-N0. For example, the supplied S4 (17,4) does not by
itself cover (13,2), whereas it does cover (15,2).

## Actual and normalized gradings

Let j be the number of chosen quotient directions, A the sum of their
algebraic degrees, and W=N+A. At actual multigrading w=(n_1,...,n_l), set
m=sum(w). The required groups are

    H_h(Q_m)=0 for m<=W and 0<=h<=I+j-W+m.

The exported normalized coordinates are n=m-A and i=h-j. They may be
negative; there is no artificial n>=1 or i>=0 cutoff. Actual branch-point
degrees remain nonnegative. Connectivity of the transposition graph in each
nontrivial block defines the maximal stratum.

## Why resolution paths give the required operations

Write the quantum shuffle algebra as B and its minimal left free resolution
as P. Its generator differential has the form

    d(g)=sum_t c_t a_t g_t,

where a_t has positive algebraic degree. There is the usual comparison to the
normalized free bar resolution, defined recursively by applying its contracting
homotopy. After evaluating the outer coefficient at the augmentation, its
generator image is the factorized expression

    f(g)=sum_t c_t [a_t | f(g_t)].

The implementation follows these coefficient paths; it never enumerates bar
bases. The comparison induces a quasi-isomorphism from the cobar model to the
minimal-resolution dual. Deconcatenation at the beginning of a path shows that
left concatenation by a fixed cobar chain acts on this dual by matching that
initial word pattern. The comparison is compatible with this left action.
This is an action of the Hurwitz cobar algebra; it is **not** an assumption
that stabilization is multiplication by a word in B, or is B-linear.

The U_a pattern consists of 2e_a one-letter factors t_a. The second operation
needed for two quotients is the canonical geometric homotopy obtained by
moving the second block of letters across the first with positive adjacent
braid crossings. Its boundary is U_a U_b-U_b U_a. The selected letters in
different Young blocks commute as rack letters. Signs are converted to the
bar-dual convention. An arbitrary null-homotopy, including zero when the
commutator vanishes, is not substituted for this geometric one.

The second action is obtained from the two-sided model, rather than assuming
that a right action is already a left action on the small model. The geometric
centrality homotopy for U_b changes that right action to a left action; its
off-diagonal term on the first cone is -H(U_a,U_b) in the exterior convention
used here. Moving the entire block across one letter at a time or moving its
letters individually differs by the boundaries of commuting braid squares.
Thus both give the same coefficient-path operation on the minimal dual. The
independent two-sided small-complex oracle checks this identification.

Every generator is checked for homogeneity in color counts and exact graph
support. The comparison therefore restricts to maximal chains. This supplies
actual maximal chain models, rather than obtaining dimensions by Mobius
inversion and treating those dimensions as chain models.

## Sequential cancellation and rank certificates

Uninstantiated directions are stored as exterior polynomial coefficients in
operator matrices. They are not separate cube summands. Instantiating one
direction forms one cone, which is immediately reduced by constant pivots.
The Schur updates transfer the remaining operations, including the geometric
pair homotopy. Incoming sparse incidence lists avoid scanning every column
after every cancellation. Ordered cancellation records and the input model
allow the comparison maps to be replayed.

An exact two-direction query only builds the four multigradings that can feed
that query. Homogeneous basis lookup uses an index, and in-memory model caches
are bounded. This replaces an earlier global intermediate table that grew to
over a million cells on the S2^3 example.

At the final direction, the code computes

    dim H_h(Q/U)=dim target_h-rank F_h
                  +dim source_(h-1)-rank F_(h-1).

It does not build that final cone. `ranks.csv` records both map ranks and
dimensions. The required groups and their bounds are in `queries.csv`.
`group_dependencies.csv` records the intermediate groups actually queried;
`les_dependencies.csv` gives the parent bounds for the higher-direction LES
steps. `certificate.json` records the chosen letter indices, powers, shifts,
field, source fingerprint, resources and scope.

One and two quotients are implemented in every requested degree. Any number
of directions is implemented exactly in final degrees 0 and 1: higher
coherences have degree at least 2 and cannot enter those groups or their
incoming boundaries. In higher degrees with three or more directions, exact
lower-order calculations feed long-exact-sequence bounds. If these prove zero,
no higher cone or higher homotopy is needed. Otherwise the result is explicitly
unresolved; general higher surviving-homology transfer is not yet implemented.

## Arithmetic and proof scope

All field arithmetic and pivot rank computations are exact. A zero for the
local quotient over Fp certifies its rational vanishing: the original finite
integer cobar/cone models have free chain groups, so universal coefficients
bound rational homology dimensions by their mod-p dimensions. The integral
geometric operations are fixed before field reduction. Nonzero Fp dimensions
are rational upper bounds, not proofs of rational nonvanishing.

The local powers and quotient order are part of each certificate. A fixed-power
ordinary staircase is not silently extended to larger powers. The available
paper's Theorems 3.5/3.6 apply to algebras A; page 24 explicitly distinguishes
general bimodules such as maximal chains. H0 degree alone is therefore not used
to upgrade a module input. The test suite includes the elementary counterexample
M=k[x]/(x^2), generator weight 1, x weight 2: its ordinary (1,0) staircase holds
for x, fails for x^2, and is not strong.

For an ambient S_d certificate the remaining work includes a common ambient
stabilizer family and compatible powers on every conjugate stratum, justified
uses of Lemmas 3.11/3.12, and the extra degree on proper strata in Corollary 7.5.
The whole-group report does not mark these as proved merely because local
calculations pass. Extrapolation is not applied to a maximal module using an
algebra-only theorem.

## Checkpoints and validation

The staircase driver uses its own source identity, retained-history source
states, checksummed rank/query caches, and input/reduced operation snapshots
with cancellation records. Existing solver and partial-panel formats are
preserved. F31 prefix work uses the same partial initial-boundary snapshots
as the optimized solver; other primes retain completed source/sector work.

Small tests use independent explicit cobar/cone complexes only as oracles.
They cover one quotient, commuting two-color configurations, S3 x S2 with
both stabilizations active, three-direction low-degree transfer, surviving
homology, zeros, unequal powers, reversed order, negative normalized coordinates,
changed-worker resume, operation-cache reuse and corruption. The original
solver regressions are also retained.

The polynomial reduction phase is currently serial. Prefix matrix work uses
the existing shared compute pool. A small model does not guarantee that its
resolution prefix will be small, especially for S4 x S2 and S3 x S3.

## Measured results and limits

All figures below are single runs on the shared Linux host with six workers
and an 8 GiB budget. Mac timings have not been measured.

| Local maximal type | Target | Field | Outcome |
| --- | --- | --- | --- |
| S2 x S2 | (17,4) | F31 | All 560 required grading checks vanish. |
| S2 x S2 | (13,2) | F31 | Local staircase certified. |
| S2 x S2 x S2 | (15,2) | F31 | All 4,578 required grading checks vanish using exact lower-stage ranks and LES bounds. |
| S3 x S2 | (13,2), powers (1,1) | F31, F101 | Nonzero field quotient dimensions: 3 at multidegree (15,2), h=4, and 1 at (16,1), h=4. This does not prove rational nonvanishing. |
| S3 x S2 | (15,2), powers (1,1) | F31 | Local staircase certified. |
| S3 x S3 | (15,2) | F31 | Stopped after 160.6 s, source committed through weight 10, partial work saved at weight 11; peak RSS 4.19 GiB. |
| S4 x S2 | (15,2) | F31 | Stopped after 160.6 s, source committed through weight 7, partial work saved at weight 8; peak RSS 5.14 GiB. |

For S2 x S2 at (17,4), the original global intermediate-table approach took
9.33 s and 71.7 MiB peak RSS. Restricting every operation to its dependency
window took 0.94 s and 53.2 MiB on a fresh run, with the same answers.

For S2^3, the original global approach created 1,079,402 raw intermediate cells
and did not finish its quotient phase within the 180 s run budget. Resuming
the saved source with local windows finished in 23.5 s and 454 MiB. Its largest
raw window had 6,582 cells, its largest reduced window 1,838 cells, and its
largest retained operation table 6,922 coefficients. The original source
construction took about 30 s separately. This is a quotient-phase improvement,
not a fresh-run 180/23.5 speedup claim.

For S3 x S2 at (13,2), a fresh windowed run took 12.0 s and 421 MiB. The
quotient/rank phase itself took 0.22 s; the resolution prefix was dominant.
Tested powers (1,2), (2,1), (2,2), (1,3), and (1,4) also failed to certify
this particular (13,2) target over F31. No persistence conclusion for untested
powers is drawn. The first later target checked successfully was (15,2).


## Explicit final cones

Use `build/hurwitz-staircase-fp31` for compact F31 arithmetic, or the original
`build/hurwitz-staircase` for other supported primes. Existing source and partial
initial-boundary files retain their formats; packed data are identified by the
existing header flag. The ordinary commands and LES backend are preserved.

Add `--explicit-cones --all-groups` to materialize the final cone and compute
its homology using dim C_h-rank d_h-rank d_(h+1). JSON boundary matrices are
saved under `explicit_cones/srcFINGERPRINT`. Each file records actual m,h and
normalized n=m-A,i=h-j, plus the selected direction mask, j and A. The highest
retained chain degree supplies incoming boundaries only; no homology claim is
made in that final retained degree.

One and two quotient directions have complete operation data in every supported
degree. Three directions are handled by explicit cones through H1, and in every
requested degree when the fully shifted triple corner is empty. In the remaining
three-direction cases, the code retains LES bounds and explicitly identifies
missing higher-coherence information. It does not set the triple homotopy to zero.
This distinction follows Section 4: a two-sided model with two directions on one
side still requires its same-side pair homotopy and a correctly transferred
opposite-side operation.

The --explicit-cones query identity is separate from the earlier LES cache,
so an old numerical answer cannot bypass the requested cone computation.
`tests/test_explicit_cones.py` checks actual exported boundaries independently,
compares with LES values, tests both quotient directions active, and validates
against a Section 4 two-sided three-direction cobar model.

`tools/verify_cone_export.py FILE` independently recomputes the two field
ranks, checks every column of D squared, and verifies the actual/normalized
coordinates. It accepts a native JSON file or the `explicit_cones.jsonl`
streams in the accompanying result archive. The JSONL format combines the
original per-query exports without dropping any matrices. Its independent
Python elimination is intended for validation rather than production speed.

The accompanying result tables concern the derived quotient, not ordinary
MHur Betti numbers. Positive exact F31 dimensions are still only upper bounds
for rational dimensions; a zero F31 upper bound proves rational vanishing.
For a three-direction query, `exact_Fp=0` means that the available operation
data prove an interval only. A successful staircase can still have such
entries outside its required region.
