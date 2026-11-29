"""Homology of Hurwitz spaces and explicit stability lines, after
Z. Y. Ma, "Optimal homological stability: bounding secondary terms of
Cohen-Lenstra moments and S_d-fields over F_q[t]" (arXiv:2611.23721)."""

from .betti import BettiTable
from .racks import Rack, rack_from_spec
from .native import have_native
from .resolution import MinimalResolution, have_cpp, hurwitz_betti_numbers

__all__ = ["BettiTable", "Rack", "rack_from_spec", "MinimalResolution", "have_cpp", "have_native", "hurwitz_betti_numbers"]
__version__ = "0.1.0"
