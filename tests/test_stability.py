from fractions import Fraction

from hurwitz_homology import hurwitz_betti_numbers, rack_from_spec
from hurwitz_homology.betti import BettiTable
from hurwitz_homology.stability import (find_staircases, sd_exponent, sd_inverse_slope,
                                        sd_staircase_constant, slope, stable_range)


def test_theorem_range():
    # (4,0) staircase: H_1 stable from n = 9 (paper, S_3 example).
    assert stable_range(4, 0, 9) == (1, 2)
    assert stable_range(4, 0, 8)[0] == 0
    assert slope(10, 2) == Fraction(3, 11)


def test_sd_constants_match_paper():
    assert [sd_inverse_slope(d) for d in range(2, 8)] == [3, 5, 10, 14, 26, 34]
    for k in range(3):
        assert sd_inverse_slope(8 + 3 * k) == 58 * 3 ** k - 2
        assert sd_inverse_slope(9 + 3 * k) == 84 * 3 ** k - 2
        assert sd_inverse_slope(10 + 3 * k) == 120 * 3 ** k - 2
    assert [sd_staircase_constant(2, I) for I in range(4)] == [2, 5, 8, 11]
    assert [sd_staircase_constant(3, I) for I in range(1, 4)] == [9, 14, 19]
    assert sd_staircase_constant(4, 1) == 21
    assert [sd_staircase_constant(4, I) for I in (2, 3)] == [29, 39]
    assert sd_staircase_constant(5, 1) == 29
    assert sd_staircase_constant(5, 4) == 13 + 14 * 4
    assert sd_staircase_constant(6, 3) == 25 + 26 * 3
    assert [sd_staircase_constant(7, I) for I in (1, 2, 3)] == [77, 103, 135]
    assert [sd_staircase_constant(8, I) for I in (1, 2)] == [113, 167]
    assert sd_exponent(3) == Fraction(9, 10)


def test_s3_staircase_from_computation():
    t = hurwitz_betti_numbers(rack_from_spec("sym:3"), 10, max_degree=3)
    best = find_staircases(t)[0]
    assert (best.N, best.I) == (10, 2)
    assert best.exponent == Fraction(19, 22)


def test_json_roundtrip():
    t = hurwitz_betti_numbers(rack_from_spec("sym:3"), 4)
    assert BettiTable.from_json(t.to_json()).rows == t.rows
