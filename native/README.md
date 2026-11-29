# Hurwitz homology

C++17 solvers for framed Hurwitz covers with a specified finite group and
conjugacy class. Compute whole-cover and full-monodromy Betti numbers over Q or
a prime field, or search for a certified full-monodromy zero over F31.
Full monodromy means that the tuple generates the stated group. There is no
fixed-product condition or quotient by simultaneous conjugation.

This source distribution contains the solvers, their runtime support, tests,
the group catalog, and a small workbook template. The source manifest
is checked using `python3 tools/check_release.py --strict`; see
[RELEASE_CHECKS.md](RELEASE_CHECKS.md) for integrity and publication notes. It contains no run results,
checkpoints, compiled binaries, weight-filtration code, or experimental backends.
Extract into a fresh directory. Existing run folders can stay where they are;
use `--checkpoint-dir` to resume them.

## Build

On a Mac, install the command-line compiler tools if needed, then:

```sh
brew install gmp python
cd hurwitz_unified_cpp
make -j2
```

The Makefile detects Homebrew's GMP prefix. To specify it explicitly:

```sh
make -j2 GMP_PREFIX="$(brew --prefix gmp)"
```

On Debian/Ubuntu, install `build-essential libgmp-dev python3`, then `make -j2`.
GMP is the only numerical dependency; Python 3's standard library handles XLSX
updates. No Python packages, OpenMP, or external matrix package are required.
The release has been tested on Linux; a native Mac test was not available.

## Choose an instance

```sh
./build/hurwitz-fp31 --list-instances
```

All 56 names in the supplied catalog are supported. The definitions, group
orders, and class sizes are listed in [data/instances.csv](data/instances.csv).
Examples include `S7`, `D25`, `A4_3A`, `A5_5B`, `Aff9_T1i`, `GDih3x3x3`, and
`SL2_7_U`. Class labels distinguish the displayed representatives, including
the two A5 classes of 5-cycles. SL2 instances retain the centre of SL2.

The families `--group symmetric --d D` and `--group dihedral --m M` remain
available with their existing checkpoint paths. Here D_m has order 2m. For even
m, the dihedral adapter uses all reflections, the union of the two classes.

Generalized dihedral groups also accept arbitrary cyclic factors directly:

```sh
./build/hurwitz-fp31 --instance GDih5x7 --k 2 --n 8
./build/hurwitz-q --instance GDih7x7 --k 1 --n 5
./build/hurwitz-fp31 --instance GDih3x5x7 --k 0 --n 3
```

`GDihNxM...` means `(C_N × C_M × ...) ⋊ C_2`, with simultaneous inversion
on every cyclic factor. Factors may be composite and must be at least 2.
There is no fixed list of accepted GDih names: `--list-instances` lists the
catalog's examples. The group order is twice the product of the factors and
the selected alphabet consists of all reflections `(v,1)`. For odd factors
this is one conjugacy class. If any factor is even it is the union of the
reflection classes, as for ordinary even dihedral groups. Large products
still require an explicit multiplication table and subgroup enumeration,
subject to the solver's memory budget.

`GDihN` handles a single cyclic factor. Ordinary `D_N` instances, or
`--group dihedral --m N`, remain available through the dedicated adapter.
The original GDih instance element numbering and checkpoint identities are
preserved. After replacing source files, rebuild with `make -j2` before using
new instance names.

## Compute Betti numbers

```sh
# F31: exact field dimensions, hence rational upper bounds.
./build/hurwitz-fp31 --instance S7 --k 2 --n 12
./build/hurwitz-fp31 --instance A4_3A --k 4 --n 10
./build/hurwitz-fp31 --instance Aff9_T1i --k 2 --n 5

# Certified rational dimensions.
./build/hurwitz-q --instance D5 --k 3 --n 10
./build/hurwitz-q --instance SL2_3_U --k 2 --n 5

# Another prime; the field executable defaults to 2147483647.
./build/hurwitz-fp --instance A5_3A --prime 101 --k 2 --n 4
```

`--k K` computes b0 through bK and `--n N` sets the last branch-point number.
Use `--space full`, `--space whole`, or `--space both` (default). `--help` lists
the remaining options. No stability theorem is assumed in producing values.

New finite-field runs use the same optimized equivariant continuation engine
as the zero solver. All requested field dimensions are computed exactly,
including positive values. The Q solver keeps its separate certified rational
backend. Select the field backend with `--backend auto|fast|legacy`:

* `auto` (default) uses fast continuation for supported new runs. It resumes an
  existing regular `state.bin` with the legacy backend to preserve paid work.
* `fast` explicitly selects equivariant continuation. To switch an older run,
  use a fresh checkpoint directory; its continuation basis must be rebuilt.
* `legacy` retains the previous field implementation for comparison or resume.

For symmetric/dihedral action groups too large for the symmetry table, or
whose order is divisible by the coefficient prime, `auto` uses `legacy`.
Catalog instances instead select a verified symmetry subgroup of order prime
to the coefficient. The extra S_n/D_m chain reductions are enabled only at
prime 31; other supported primes still use equivariant sector sharing.

```sh
# Switch an older S5 field run to the fast engine in a fresh directory.
./build/hurwitz-fp31 --instance S5 --k 2 --n 12 --backend fast \
  --checkpoint-dir runs/S5_F31_k2_fast
```

`--final-counts-only` omits continuation maps at the final weight only, while
still computing every requested field dimension exactly. Extending such a
run rebuilds that last weight's maps before continuing. A zero search can be
cheaper still: it can omit degrees, use sufficient rank bounds, and stop as
soon as vanishing is certified. Those shortcuts cannot produce a full table
of exact positive field dimensions.

## Search for a certified zero

```sh
# Existing S3 workload, using the retained fast pivot-based builder.
./build/hurwitz-zero --instance S3 --k 8 --zero-target 27

# Test one weight for another group/class.
./build/hurwitz-zero --instance A4_3A --k 3 --zero-target 12

# Incremental search; stop at the first zero among the tested weights.
./build/hurwitz-zero --instance D5 --k 3 --n 20 --zero-start 7
```

These are run examples, not claims that every displayed target has been
completed. A finite-field zero certifies rational vanishing **at that n**.
It does not certify all subsequent n. The output JSON records this distinction.
Exit status 0 means a zero was certified, 2 means inconclusive/nonzero at the
requested target, and 1 means an error (130 for a caught interruption).

The default `hybrid` terminal test combines sparse/dense pivot-based rank
bounds with an exact adaptive fallback when needed. At prime 31, the packed prefix uses the optimized equivariant builder
with streaming initial boundaries, delayed F31 arithmetic, sparse bitmaps,
and shared internal parallelism. The wide executable uses generic modular
arithmetic for the selected prime. Optional terminal
methods are `adaptive`, `sketch`, `dense`, and `sparse`.

Committed finite-field values obtained while building the prefix are written to
`finite_field_values.csv` and the shared output. Positive terminal rank bounds
are marked `upper_bound` in that CSV. They are not mislabeled as exact field
dimensions. `CERTIFIED_ZERO` identifies the final certificate.

For large alphabets/degrees, the compact F31 encoding can reach its word/index
limit. The regular alternative is `hurwitz-fp --prime 31`. For a zero search at an arbitrary prime, use the generic wide solver:

```sh
make build/hurwitz-zero-wide
./build/hurwitz-zero-wide --instance SL2_7_U --prime 101 --k 6 --zero-target 20
```

The wide zero solver supports any prime between 2 and 2147483647
(default 31), with runtime-selected modular arithmetic and prime-specific
checkpoints and certificates. For primes greater than 31, the dense terminal
rank backend uses exact modular elimination (rather than floating-point BLAS
batching); it can be slower. The packed `hurwitz-zero` executable is retained
as an optimized F31-only path. The ordinary `hurwitz-fp --prime P` and
`hurwitz-staircase --prime P` backends already support generic primes.
If the coefficient prime divides the chosen symmetry-group order,
`hurwitz-zero-wide` automatically falls back to the exact legacy
finite-field continuation (slower, with full continuation storage).
Wider encoding uses more memory; it does not reduce the mathematical
size of the computation.

## Threads, memory and progress

Defaults are **6 compute workers and a 12 GiB memory budget**:

```sh
./build/hurwitz-zero --instance S3 --k 8 --zero-target 27 \
  --workers 6 --memory-gb 12 --progress-seconds 10 \
  --sector-checkpoint-seconds 300 --log-file logs/S3_k8.log
```

`--workers` sets the shared compute budget for sector jobs and work inside
each sector. `--threads` is an alias. Use `--workers 14 --sector-workers 2`
to run at most two sectors at once and let them share the 14-thread pool.
The scheduler can use fewer sectors if the memory budget calls for it.
`HUR_THREAD_BUDGET` can lower the shared budget and `HUR_CERT_WORKERS` can
limit parallel work within a sector.

Progress reports sector jobs, internal computation threads, matrix phase,
rows processed, rank, pivot entries, CPU usage, elapsed time, and memory.
Ordered pivot commits and some bookkeeping remain serial, so the requested
worker count does not guarantee the same number of fully occupied cores.

Memory is a sampled software budget, not an upfront reservation. On Mac, the
guard uses the larger of RSS and physical footprint; progress also reports
compressed memory. Activity Monitor and terminal samples can differ.
`--pivot-limit auto` is the default: memory controls growth. An explicit entry
cap can be set with `--pivot-limit ENTRIES`. Sparse elimination can fill in,
so stored pivot entries can substantially exceed the original matrix size.

## Checkpoints and previous runs

The default directory is `runs/INSTANCE_FIELD_kK`. For example,
`runs/S3_F31_k8` or `runs/A4_3A_Q_k2`. Rerun the same command to resume.
Worker counts and memory limits can change on resume.

The fast field and zero solvers also save completed sectors/orbits and partial **initial
boundary** panels. Panel snapshots default to every 300 seconds of eligible
work and are attempted on a caught interruption. Set the interval with
`--sector-checkpoint-seconds`; 0 disables these snapshots. Small boundaries
may finish before a partial snapshot is needed. Snapshots are atomic and
checksummed. These are partial initial-boundary checkpoints, not arbitrary
snapshots of every subsequent matrix operation.

Existing S_n/D_m regular states, zero-solver states and orbit work retain
their formats and keys. The solver rebuilds older `.panels` snapshots and
snapshots for a different differential from the completed prefix. To resume
an older run:

```sh
./build/hurwitz-zero --group symmetric --d 3 --k 8 --zero-target 27 \
  --checkpoint-dir /absolute/path/to/your/previous/run
```

Keep the same solver kind, group/class, cutoff, and target/cap convention.
Regular `state.bin` and equivariant `state_symmetry.bin` are different formats.
Fast field runs and uncapped zero searches can share an equivariant prefix
with the same group, coefficient and cutoff. Capped target-only zero prefixes
do not supply complete field tables. An older regular checkpoint is resumed
automatically with the legacy field backend; it is not silently converted.
Changing a target-only n changes its capped prefix directory; those capped
prefixes are not automatically interchangeable. Terminal bound caches have a
new explicit format identity and are recomputed; source states and partial
initial-boundary panels are retained. No previous runs need to be discarded.

## Shared CSV and XLSX output

By default every solver updates:

* `combined-results/INSTANCE_records.csv`: the coefficient-aware record ledger;
* `combined-results/INSTANCE_whole.csv` and `INSTANCE_full.csv`;
* `combined-results/Hurwitz_homology.xlsx`, with `INSTANCE_whole` and
  `INSTANCE_full` worksheets.

Cells show a rational value when certified, otherwise the best rational upper
bound as `<=bound (prime)`. Zero is written as `0`; blank means unknown.
Existing proved lower bounds are preserved and combined with upper bounds.
Updating one group preserves unrelated worksheets and other workbook content.

To keep updating your existing workbook, pass its path on every run:

```sh
./build/hurwitz-fp31 --instance A5_3A --k 2 --n 4 \
  --xlsx /absolute/path/to/Hurwitz_homology.xlsx
```

`--combined-dir PATH` chooses the shared ledger/CSV directory. `--no-xlsx`
keeps CSV reporting; `--no-combined` disables shared reporting entirely.

Merge previous reports without recomputing homology:

```sh
./build/hurwitz-merge --scan /path/to/old/runs \
  --xlsx /absolute/path/to/Hurwitz_homology.xlsx
./build/hurwitz-merge --csv /path/to/betti.csv --instance A4_3A
./build/hurwitz-merge --rebuild
```

For older unnamed result directories, identify the group explicitly with
`--csv ... --group symmetric --d D` or `--group dihedral --m M`.

## Local stability staircases

The new `hurwitz-staircase` driver computes local quotients of multicolored
maximal Young strata on reduced models. It reuses the existing one-block MHur
bounds as external inputs. For example:

```sh
./build/hurwitz-staircase --blocks 2,2 --N 17 --I 4
python3 tools/staircase.py plan --d 4 --N 17 --I 4
```

See [STABILITY.md](STABILITY.md) for the exact certificate scope, sequential
reduction method, dependency commands, validated examples and limits. A local
certificate is distinct from a whole-S_d certificate. The comparison between
local stabilizer families and a common ambient family remains explicit in the
dependency report; it is not silently inferred from the MHur inputs.

For compact F31 arithmetic and explicit final-cone boundary ranks:

```sh
make -j2 build/hurwitz-staircase-fp31
./build/hurwitz-staircase-fp31 --blocks 3,3 --N 13 --I 1 \
  --all-groups --explicit-cones --workers 6 --memory-gb 12
```

Here two squares give `A=4`. The certificate checks actual `m<=17`,
`0<=h<=m-14`; the normalized coordinates are `n=m-4`, `i=h-2`.
Repeating the same command resumes its default checkpoint directory.
Cone output has its own query-cache identity; source and partial-boundary
checkpoint formats are preserved. A higher homotopy that is not available
produces a labelled bound rather than an invented cone differential.

## Tests and method

```sh
make check
```

Tests cover exact rational checks, finite-field linear algebra, all catalog
definitions, dense/DP indexing, independent braid orbits, direct small whole
and full-monodromy bar complexes, serial/parallel continuation, interruption
and checkpoint corruption, merging, and workbook preservation.
See [METHODS.md](METHODS.md) for the mathematical correction and validation scope.
