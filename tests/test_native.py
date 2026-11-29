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
