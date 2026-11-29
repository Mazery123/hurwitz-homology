# hurwitz-homology

Compute the homology of Hurwitz spaces $`\mathrm{Hur}^c_n`$ and the explicit stability ranges from

> Zhao Yu Ma, "Optimal homological stability: bounding secondary terms of Cohen–Lenstra moments and $`S_d`$-fields over $`\mathbb F_q[t]`$", [arXiv:2611.23721](https://arxiv.org/abs/2611.23721).

It has three parts:

| Part | Module | What it computes |
|---|---|---|
| Betti numbers | `resolution.py` | $`\dim H_j(\mathrm{Hur}^c_n;\mathbb F_p)`$ for a finite rack $`c`$, using a minimal free resolution over the quantum shuffle algebra |
| Staircases | `stability.py` | which $`(N,I)`$ staircases (Definition 1.1) a computed table certifies, the slope $`(I+1)/(N+1)`$ (Theorem 1.2), and the exponent bound $`1-s/2`$ |
| $`S_d`$ constants | `stability.py` | the recurrence of §7.4 for $`N(d,I)`$, $`a_d`$ and $`c_d = 1-\frac{1}{2a_d}`$ |

## Method

Let $`V = k[c]`$ with the signed braiding $`x\otimes y \mapsto -\,y\otimes x^y`$ (where $`x^y = y^{-1}xy`$), and let $`A = \bigoplus_r V^{\otimes r}`$ be the quantum shuffle algebra. The paper uses
```math
\dim_k H_j(\mathrm{Hur}^c_n;k) = \dim_k \mathrm{Tor}^A_{n-j,\,n}(k,k).
```
The code builds a minimal free resolution $`P_p = \bigoplus_w A(-w)\otimes E_{p,w}`$ of $`k`$, one weight at a time. Minimality gives $`\mathrm{Tor}^A_{p,w}(k,k)\cong E_{p,w}`$, so
```math
b_j(n) = \dim E_{n-j,\,n}.
```
Compared with the bar/cobar (Fox–Neuwirth) complex, this avoids the exponential growth in $`n`$:

* To get $`H_j`$ for $`j\le J`$, only generators of defect $`w-p\le J+1`$ are needed (`--max-degree`). The cost grows exponentially in $`J`$ but only polynomially in $`n`$.
* All linear algebra splits into sectors graded by the product in $`G`$ of the word and the color count in each rack component.
* Each new generator stores a sparse differential.

Three interchangeable backends implement this:

| Backend | Where | Racks | Notes |
|---|---|---|---|
| `native` (default when built) | `native/` (Z. Y. Ma's `hurwitz_cpp`, MIT) | `sym`, `dihedral`, `gdih`, `a4`, `affine:p:m` ($`p`$ prime) | multithreaded; equivariant sector reduction, delayed $`\mathbb F_{31}`$ arithmetic, sparse elimination, checkpoints. Extra $`S_n`$/$`D_m`$ chain reductions at $`p=31`$ |
| `cpp` | `src/core.cpp` (pybind11) | all | single-threaded; words packed into integers, memoized shuffle product, sparse echelon elimination mod $`p`$ |
| `python` | `hurwitz_homology/resolution.py` | all | reference implementation using [python-flint](https://github.com/flintlib/python-flint) |

`--backend auto` picks `native` when it supports the rack, otherwise `cpp`, otherwise `python`. The test suite checks that all backends give identical tables. Native-only options: `--workers` (default: all cores), `--memory-gb` (default: 75% of RAM) and `--checkpoint-dir` (keep state; rerunning with a larger `-n` resumes).

Wall-clock timings on an 8-core Linux VM, $`p = 31`$:

| Computation | python | cpp | native |
|---|---|---|---|
| `sym:3`, $`n\le 12`$, $`j\le 3`$ | 2.1 s | 0.07 s | |
| `sym:4`, $`n\le 6`$, $`j\le 2`$ | 22.2 s | 0.39 s | 0.17 s |
| `sym:4`, $`n\le 10`$, $`j\le 2`$ | | 3.3 s | 0.41 s |
| `sym:3`, $`n\le 22`$, $`j\le 5`$ | | 33.4 s | 1.3 s |
| `sym:3`, $`n\le 30`$, $`j\le 7`$ | | > 5 min (stuck at $`n=9`$) | 38 s, 1.3 GB peak |

`verify.py` contains an independent bar-complex computation and a braid-orbit count. The test suite checks the solver against both.

### Finite fields vs. $`\mathbb Q`$

Results are dimensions over $`\mathbb F_p`$ (default $`p = 31`$). By universal coefficients these are **upper bounds** for the rational Betti numbers. They equal the rational Betti numbers when the integral homology has no $`p`$-torsion in the relevant degrees. A zero mod $`p`$ therefore certifies a rational zero. Agreement across several primes (`--prime`) is evidence, but not a proof, that a positive value is rational.

## Install

```bash
sudo apt-get install build-essential libgmp-dev python3-dev   # or: brew install gmp
pip install -e .            # builds the native solver and the C++ extension
pip install -e .[test] && pytest
```

If either fails to compile, installation still succeeds and falls back to the remaining backends. Check with `python -c "import hurwitz_homology as h; print(h.have_native(), h.have_cpp())"`.

## Usage

```bash
# Full Betti table of the S_3 transposition Hurwitz spaces up to n = 7
hurwitz-homology betti --rack sym:3 -n 7

# Only H_0..H_3, up to n = 12 (defect strip; a few seconds)
hurwitz-homology betti --rack sym:3 -n 12 -j 3 --json s3.json

# Certify staircases -> (10, 2), slope 3/11, exponent <= 19/22
hurwitz-homology staircase --from-json s3.json

# Ranges from Theorem 1.2 for a given staircase
hurwitz-homology theorem --N 10 --I 2 --n 30

# S_d constants: a_d = 3, 5, 10, 14, 26, 34, 56, ...
hurwitz-homology sd --max-d 15
```

Python API:

```python
from hurwitz_homology import rack_from_spec, hurwitz_betti_numbers
from hurwitz_homology.stability import find_staircases

t = hurwitz_betti_numbers(rack_from_spec("sym:3"), max_weight=10, max_degree=3)
print(t.format())
print(find_staircases(t)[0])     # StaircaseReport(N=10, I=2)
```

### Rack specs

| Spec | Rack |
|---|---|
| `sym:d` | transpositions in $`S_d`$ |
| `dihedral:k` | reflections in $`D_k`$ |
| `gdih:k1,k2,...` | reflections in $`(\mathbb Z/k_1\times\cdots)\rtimes\mathbb Z/2`$ |
| `a4` | conjugacy class of $`(123)`$ in $`A_4`$ |
| `affine:p:m` | $`x\mapsto mx+b`$ on $`\mathbb Z/p`$ (Alexander quandle) |
| `trivial:m` | trivial rack with $`m`$ elements |
| `perm:DEG:GENS:REPS` | union of conjugacy classes of `REPS` in the group generated by `GENS` (`;`-separated 0-based cycle strings, e.g. `perm:4:(0,1,2);(1,2,3):(0,1,2)` is the $`A_4`$ class) |

## Sample output ($`S_3`$ transpositions, $`\mathbb F_{31}`$)

```
j=3  |  .  .  .  6 15 17 12  5  3  5  6  5
j=2  |  .  .  3 11 12 10  6  1  .  .  .  .
j=1  |  .  5  9 11 12 11  9  7  6  6  6  6
j=0  |  3  5  6  6  6  6  6  6  6  6  6  6
------------------------------------------
   n=   1  2  3  4  5  6  7  8  9 10 11 12
```

These values match the paper's figure. The certified staircase is $`(10,2)`$, which gives slope $`3/11`$ and exponent $`\le 19/22`$, as in §1.

## Staircase certification

`find_staircases` follows the argument in the paper (after Corollary 1.4) for a non-splitting rack whose stable homology is $`S`$ copies of $`H_*(\mathrm{Conf}_n)`$. Let $`e \gg 0`$. The map $`U^e`$ is treated as:

* an isomorphism on $`H_0`$ once $`H_0`$ has stabilized;
* a surjection on $`H_1`$ once $`H_0`$ has stabilized, and an isomorphism when moreover $`b_1(n) = S`$;
* always a surjection on $`H_{i\ge2}`$, and an isomorphism when $`b_i(n) = 0`$.

Use `--stable` / `--h0-onset` to override the defaults ($`S = b_0(n_{\max})`$, with onset at the first weight from which $`b_0`$ is constant). The certificates are only as strong as these inputs. In particular, a rack whose stable $`H_{\ge 2}`$ is nonzero needs `--stable` and extra theory.

## Not (yet) implemented

The paper's computations also use:
* homotopy-coherent quotients by transposition powers $`s^{2e}`$ (the $`MA_{c_1\mid c_2}`$ / quotient computations in §8);
* extraction of reduced $`S_3`$-isotypic summands for generalized-dihedral racks (3-torsion figures).

Neither is included here. The ordinary Hurwitz homology and the staircase/$`S_d`$ bookkeeping are.

## License

MIT. `native/` is the `hurwitz_cpp` source distribution accompanying the paper (MIT; see `native/LICENSE`).
