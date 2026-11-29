import itertools

import pytest

from hurwitz_homology.racks import perm_inv, perm_mul, rack_from_spec

SPECS = ["sym:3", "sym:4", "dihedral:5", "gdih:3,3", "a4", "affine:5:2", "trivial:2"]


@pytest.mark.parametrize("spec", SPECS)
def test_conjugation_closed_and_self_distributive(spec):
    r = rack_from_spec(spec)
    n = len(r)
    for x, y in itertools.product(range(n), repeat=2):
        assert 0 <= r.conj[x][y] < n
    # (x^y)^z = (x^z)^(y^z)
    for x, y, z in itertools.product(range(n), repeat=3):
        assert r.conj[r.conj[x][y]][z] == r.conj[r.conj[x][z]][r.conj[y][z]]


@pytest.mark.parametrize("spec", SPECS)
def test_braid_relations(spec):
    r = rack_from_spec(spec)
    n = len(r)
    for w in itertools.product(range(n), repeat=3):
        a = r.braid_action(r.braid_action(r.braid_action(w, 0), 1), 0)
        b = r.braid_action(r.braid_action(r.braid_action(w, 1), 0), 1)
        assert a == b


def test_sizes():
    assert len(rack_from_spec("sym:3")) == 3
    assert len(rack_from_spec("sym:4")) == 6
    assert len(rack_from_spec("dihedral:5")) == 5
    assert len(rack_from_spec("a4")) == 4


def test_perm_helpers():
    a = (1, 2, 0)
    assert perm_mul(a, perm_inv(a)) == (0, 1, 2)
