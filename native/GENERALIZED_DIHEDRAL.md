# Generalized-dihedral instance support

The instance parser now constructs `GDihNxM...` directly instead of requiring
every name in a fixed catalog. For example, `GDih5x7` selects
`(C_5 × C_7) ⋊ C_2`, with simultaneous inversion. The four requested names
are also included in `--list-instances` and `data/instances.csv`:

| Instance | Group order | Reflection alphabet size |
|---|---:|---:|
| GDih5x7 | 70 | 35 |
| GDih7x7 | 98 | 49 |
| GDih3x5 | 30 | 15 |
| GDih3x7 | 42 | 21 |

Any nonempty list of cyclic factors >= 2 is accepted, including composite
factors, subject to integer, memory, and subgroup-enumeration limits.
`GDih9`, `GDih3x9`, and `GDih3x3x5` are examples outside the fixed catalog.
For odd factors the reflections form one conjugacy class. If a factor is
even, the selected alphabet is the entire reflection coset, a union of
conjugacy classes. Ordinary `D_N` and `--group dihedral --m N` already support
the dedicated cyclic-kernel adapter.

## Updating an existing checkout

The runtime change is entirely in `src/finite_groups.hpp`. Its previous
contents were identical in the clean unified package and the saved S7
iterated-quotient source package. To retain other local changes, copy only
that header into your checkout. The updated catalog is in
`data/instances.csv`; it documents the examples but is not the runtime
registry. Then rebuild the executables you use:

```sh
make -j2
./build/hurwitz-fp31 --list-instances
./build/hurwitz-fp31 --instance GDih5x7 --k 1 --n 3
```

The same `--instance` names work in `hurwitz-q` and `hurwitz-zero`.
Use the existing checkpoint and worker options as before. Existing
`GDih3x3`, `GDih3x3x3`, and `GDih5x5` retain their element numbering,
group/class tables, subgroup and symmetry data, and checkpoint digest.

## Validation completed

- Built `hurwitz-fp31`, `hurwitz-q`, `hurwitz-zero`, and `catalog-checks`.
- Catalog checks passed for all 45 finite catalog entries: dimensions,
  subgroup Mobius inversion, subgroup transporters, usable symmetry groups,
  product-preserving braiding, reachable sectors, and dense/DP word indexing.
- Independent coordinate-based braid-orbit counts agreed with whole/full
  H0 through n=3 for all four requested groups and additional composite,
  even, and cyclic kernels. A three-factor mixed case was checked through n=2.
- Whole/full H0,H1,H2 through n=3 agreed for GDih5x7 versus D35,
  GDih3x5 versus D15, and GDih3x7 versus D21.
- All four requested cases passed rational H0/H1 checks through n=2 and
  a certified-zero-backend query at n=2.
- Invalid names, integer overflow, and multiplication-table memory limits
  produced controlled errors.
- Direct comparison with the preceding source confirmed unchanged group,
  subgroup, symmetry, and digest data for the three existing GDih instances.

Reproduce the new integration checks after building the required executables:

```sh
python3 tests/test_generalized_dihedral.py
./build/catalog-checks
```

The accompanying `GDih_generic.patch` contains the focused source, catalog,
documentation, and test changes relative to the prior clean package. No
homology algorithm was replaced.
