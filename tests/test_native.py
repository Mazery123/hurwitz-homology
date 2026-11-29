import pytest


def test_permutation_rack_file_matches_table(monkeypatch):
    """Large-group rack files (permutations, no product table) give the same Betti numbers."""
    import copy
    from hurwitz_homology import native
    from hurwitz_homology.racks import perm_group_order, rack_from_spec
    if not native.have_native():
        pytest.skip("native solver not built")
    assert perm_group_order(rack_from_spec("sym:10").elements) == 3628800
    for spec in ("a4", "dihedral:5"):
        rack = copy.copy(rack_from_spec(spec))
        rack.spec = None
        for space in ("whole", "full"):
            dense = native.native_betti_numbers(rack, 6, 2, prime=31, space=space).rows
            monkeypatch.setattr(native, "TABLE_GROUP", 0)
            assert native.native_betti_numbers(rack, 6, 2, prime=31, space=space).rows == dense
            monkeypatch.setattr(native, "TABLE_GROUP", 8192)


def test_multigrade_sums_and_subracks():
    """Per-multidegree Betti numbers add up to the total, and (n, 0) is the sub-rack's table."""
    import copy
    from hurwitz_homology import native
    from hurwitz_homology.racks import rack_from_spec

    if not native.have_native():
        pytest.skip("native solver not built")

    for spec, sub, prime in (("dihedral:6", "dihedral:3", 31), ("dihedral:6", "dihedral:3", 0),
                             ("perm:4:(0,1);(0,1,2,3):(0,1);(0,1,2,3)", "sym:4", 31)):
        rack = copy.copy(rack_from_spec(spec))
        rack.spec = None
        mg = native.native_betti_numbers(rack, 5, 3, prime=prime, multigrade=True)
        total = native.native_betti_numbers(rack, 5, 3, prime=prime)
        part = native.native_betti_numbers(rack_from_spec(sub), 5, 3, prime=prime)
        first = rack.color[0]
        for n in range(1, 6):
            rows = mg.multigrade[n]
            assert [sum(r[j] for r in rows.values()) for j in range(len(total.rows[n]))] == total.rows[n]
            pure = tuple(n if c == first else 0 for c in range(rack.num_colors))
            assert rows[pure] == part.rows[n]


def test_chur_multicomponent_generic():
    """S3 with transpositions + 3-cycles: Hur splits by generated subgroup into
    CHur (S3) + 3 x Hur(point) (one transposition) + Hur(two 3-cycles, generating C3)."""
    import copy
    from hurwitz_homology import native
    from hurwitz_homology.racks import rack_from_spec

    if not native.have_native():
        pytest.skip("native solver not built")
    rack = copy.copy(rack_from_spec("perm:3:(0,1);(0,1,2):(0,1);(0,1,2)"))
    rack.spec = None
    full = native.native_betti_numbers(rack, 5, 3, space="full").rows
    mg = native.native_betti_numbers(rack, 5, 3, multigrade=True)
    point = native.native_betti_numbers(rack_from_spec("sym:2"), 5, 3).rows
    cycles = rack.color[2]
    for n in range(1, 6):
        three = mg.multigrade[n][tuple(n if c == cycles else 0 for c in range(rack.num_colors))]
        pt = point[n] + [0] * len(three)
        assert full[n] == [mg.rows[n][j] - 3 * pt[j] - three[j] for j in range(len(three))]


def test_nonfaithful_racks_match_bar_complex():
    """Explicit (non-faithful or non-quandle) racks: native Hur equals the bar complex."""
    from hurwitz_homology import native
    from hurwitz_homology.racks import rack_from_spec
    from hurwitz_homology.verify import bar_complex_betti

    if not native.have_native():
        pytest.skip("native solver not built")
    for spec in ("table:0 0;1 1",                     # trivial rack on 2 points
                 "table:1 1 1;2 2 2;0 0 0",           # x^y = x+1 (not a quandle)
                 "table:0 0 5 5 6 6 2 2;1 1 4 4 7 7 3 3;6 6 2 2 1 1 4 4;7 7 3 3 0 0 5 5;"
                 "3 3 6 6 4 4 0 0;2 2 7 7 5 5 1 1;5 5 1 1 3 3 6 6;4 4 0 0 2 2 7 7"):
        rack = rack_from_spec(spec)
        assert not rack.faithful and not native.supports_space(rack, "full")
        for prime in (31, 0):
            rows = native.native_betti_numbers(rack, 3, 2, prime=prime).rows
            for n in range(1, 4):
                assert rows[n] == bar_complex_betti(rack, n, 31)[:len(rows[n])]
