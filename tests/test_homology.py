import pytest

from hurwitz_homology import hurwitz_betti_numbers, rack_from_spec
from hurwitz_homology.shuffle import QuantumShuffleAlgebra
from hurwitz_homology.verify import bar_complex_betti, braid_orbit_count

# Values displayed in the paper (Figures for S_3 transpositions).
S3_PAPER = {
    1: [3],
    2: [5, 5],
    3: [6, 9, 3],
    4: [6, 11, 11, 6],
    5: [6, 12, 12, 15, 9],
    6: [6, 11, 10, 17, 41, 29],
}
S3_LOW = {  # H_0..H_3 for n = 7..12
    7: [6, 9, 6, 12], 8: [6, 7, 1, 5], 9: [6, 6, 0, 3],
    10: [6, 6, 0, 5], 11: [6, 6, 0, 6], 12: [6, 6, 0, 5],
}


def test_s3_full_table():
    t = hurwitz_betti_numbers(rack_from_spec("sym:3"), 6)
    for n, row in S3_PAPER.items():
        assert t.rows[n] == row


def test_s3_defect_strip():
    t = hurwitz_betti_numbers(rack_from_spec("sym:3"), 12, max_degree=3)
    for n, row in S3_LOW.items():
        assert t.rows[n] == row
    for n in range(1, 7):
        assert t.rows[n] == S3_PAPER[n][:4]


def test_euler_characteristic_s3():
    # chi(Hur_n) = 0 for n >= 2 (Hur_n fibres over Conf_n with finite fibres).
    t = hurwitz_betti_numbers(rack_from_spec("sym:3"), 6)
    for n in range(2, 7):
        assert t.euler_characteristic(n) == 0


@pytest.mark.parametrize("spec", ["sym:3", "a4", "dihedral:5", "trivial:2", "gdih:2,2"])
def test_against_bar_complex(spec):
    r = rack_from_spec(spec)
    t = hurwitz_betti_numbers(r, 4)
    for n in range(1, 5):
        assert t.rows[n] == bar_complex_betti(r, n)
        assert t.rows[n][0] == braid_orbit_count(r, n)


def test_trivial_rack_is_conf():
    # one-point rack: Hur_n = Conf_n(C), H_0 = H_1 = 1, rest 0.
    t = hurwitz_betti_numbers(rack_from_spec("trivial:1"), 6)
    for n in range(2, 7):
        assert t.rows[n][:2] == [1, 1] and not any(t.rows[n][2:])


def test_shuffle_associative():
    alg = QuantumShuffleAlgebra(rack_from_spec("sym:3"), 32003)
    words = [(0,), (1, 2), (2, 0)]

    def mul(x, y):
        out = {}
        for u, a in x.items():
            for v, b in y.items():
                for w, c in alg.mul_word(u, v):
                    out[w] = (out.get(w, 0) + a * b * c) % 32003
        return {w: c for w, c in out.items() if c}

    a, b, c = ({w: 1} for w in words)
    assert mul(mul(a, b), c) == mul(a, mul(b, c))


def test_prime_independence_small():
    r = rack_from_spec("sym:3")
    assert (hurwitz_betti_numbers(r, 5, prime=101, workers=2).rows
            == hurwitz_betti_numbers(r, 5, prime=31, workers=2).rows)


@pytest.mark.parametrize("spec,n", [
    ("trivial:3", 4),
    ("affine:5:3", 4),
    ("perm:4:(0,1,2,3);(0,1):(0,1,2,3)", 4),
    ("perm:4:(0,1);(1,2);(2,3):(0,1);(0,1,2,3)", 3),
    ("table:0 2 1;2 1 0;1 0 2", 4),
])
def test_rack_file_against_bar_complex(spec, n):
    r = rack_from_spec(spec)
    t = hurwitz_betti_numbers(r, n, workers=2)
    for m in range(1, n + 1):
        assert t.rows[m] == bar_complex_betti(r, m)


@pytest.mark.parametrize("spec,n,j", [("sym:3", 10, 3), ("sym:4", 5, 2), ("gdih:3,3", 4, None)])
def test_rack_file_matches_tuned_instance(spec, n, j):
    tuned = hurwitz_betti_numbers(rack_from_spec(spec), n, j, workers=2)
    r = rack_from_spec(spec)
    r.spec = None  # force --instance file:
    assert hurwitz_betti_numbers(r, n, j, workers=2).rows == tuned.rows


def test_table_rack():
    from hurwitz_homology.racks import rack_from_table
    assert (hurwitz_betti_numbers(rack_from_spec("table:0 2 1;2 1 0;1 0 2"), 5).rows
            == hurwitz_betti_numbers(rack_from_spec("dihedral:3"), 5).rows)
    assert not rack_from_table([[0, 0], [1, 1]]).faithful    # trivial rack: explicit table
    assert not rack_from_table([[1, 1], [0, 0]]).faithful    # x^x != x: explicit table
    assert rack_from_table([[0, 2, 1], [2, 1, 0], [1, 0, 2]]).faithful
    with pytest.raises(ValueError):
        rack_from_table([[0, 1], [0, 1]])          # columns not bijections


def test_speed_class():
    from hurwitz_homology.native import speed_class
    assert speed_class(rack_from_spec("sym:4")) == "tuned"
    assert speed_class(rack_from_spec("affine:5:2")) == "tuned"
    assert speed_class(rack_from_spec("affine:23:5")) == "native"
    assert speed_class(rack_from_spec("trivial:3")) == "native"


def test_chur_and_rational_sym3():
    from hurwitz_homology.racks import rack_from_spec
    from hurwitz_homology.resolution import hurwitz_betti_numbers
    rack = rack_from_spec("sym:3")
    q = hurwitz_betti_numbers(rack, 8, 3, prime=0, space="full")
    f = hurwitz_betti_numbers(rack, 8, 3, prime=31, space="full")
    assert q.rows == f.rows
    assert q.rows[8] == [3, 4, 1, 5] and q.rows[4] == [3, 8, 11, 6]
    whole = hurwitz_betti_numbers(rack, 8, 3, prime=0)
    assert whole.rows[8] == [6, 7, 1, 5]


def test_rack_isomorphism():
    from hurwitz_homology.iso import find_isomorphism, invariant
    from hurwitz_homology.racks import rack_from_spec
    t = {s: rack_from_spec(s).conj for s in ("sym:3", "dihedral:3", "affine:5:2", "affine:5:3", "dihedral:5", "affine:5:4")}
    assert find_isomorphism(t["sym:3"], t["dihedral:3"]) is not None
    assert find_isomorphism(t["dihedral:5"], t["affine:5:4"]) is not None
    assert invariant(t["affine:5:2"]) == invariant(t["affine:5:3"])
    assert find_isomorphism(t["affine:5:2"], t["affine:5:3"]) is None
