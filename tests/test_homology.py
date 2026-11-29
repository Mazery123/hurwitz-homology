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
    assert (hurwitz_betti_numbers(r, 5, prime=101).rows
            == hurwitz_betti_numbers(r, 5, prime=32003).rows)


@pytest.mark.skipif(not __import__("hurwitz_homology.resolution").resolution.have_cpp(),
                    reason="C++ backend not built")
@pytest.mark.parametrize("spec,n,j", [("sym:3", 10, 3), ("sym:3", 6, None), ("a4", 5, None),
                                      ("dihedral:5", 4, None), ("gdih:3,3", 3, None),
                                      ("sym:4", 4, 2), ("trivial:2", 5, None)])
def test_cpp_matches_python(spec, n, j):
    r = rack_from_spec(spec)
    assert (hurwitz_betti_numbers(r, n, j, backend="cpp").rows
            == hurwitz_betti_numbers(r, n, j, backend="python").rows)


@pytest.mark.skipif(not __import__("hurwitz_homology.native").native.have_native(),
                    reason="native solver not built")
@pytest.mark.parametrize("spec,n,j,prime", [("sym:3", 12, 3, 31), ("sym:3", 7, None, 31),
                                            ("sym:4", 5, 2, 31), ("dihedral:5", 5, None, 31),
                                            ("dihedral:4", 5, None, 31), ("gdih:3,3", 4, None, 31),
                                            ("a4", 6, None, 31), ("affine:5:2", 5, None, 31),
                                            ("affine:7:3", 4, None, 31), ("sym:3", 8, 4, 101),
                                            ("a4", 5, None, 32003)])
def test_native_matches_cpp(spec, n, j, prime):
    r = rack_from_spec(spec)
    native = hurwitz_betti_numbers(r, n, j, prime=prime, backend="native", workers=2)
    ref = hurwitz_betti_numbers(r, n, j, prime=prime, backend="cpp" if
                                __import__("hurwitz_homology").have_cpp() else "python")
    assert native.rows == ref.rows


def test_auto_backend_selection():
    from hurwitz_homology.resolution import select_backend
    from hurwitz_homology.native import have_native
    assert select_backend(rack_from_spec("trivial:2")) in ("cpp", "python")
    if have_native():
        assert select_backend(rack_from_spec("sym:3")) == "native"
