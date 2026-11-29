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
