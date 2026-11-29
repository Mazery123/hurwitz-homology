"""The signed quantum shuffle algebra of a rack.

As a vector space ``A = (+)_r k[c]^{(x) r}`` with basis the words
``[x_1|...|x_r]``.  Multiplication is the braided shuffle product for the
braiding ``x (x) y -> -(y (x) x^y)``, e.g.

    [x] * [y] = [x|y] - [y|x^y].

Ellenberg-Tran-Westerland identify ``dim H_j(Hur^c_n; k)`` with
``dim Tor^A_{n-j, n}(k, k)``.
"""

from __future__ import annotations

from functools import lru_cache
from itertools import product as iproduct
from typing import Dict, List, Tuple

from .racks import Rack

Word = Tuple[int, ...]
Key = Tuple[int, Tuple[int, ...]]


class QuantumShuffleAlgebra:
    """Signed quantum shuffle algebra of ``rack`` with coefficients mod ``prime``.

    Words are graded by ``Key = (product in G, color counts)``; the product is
    homogeneous for this grading, which splits all linear algebra into sectors.
    """

    def __init__(self, rack: Rack, prime: int):
        self.rack = rack
        self.prime = prime
        self._conj = rack.conj
        self._words_by_len: Dict[int, Dict[Key, List[Word]]] = {}
        self.mul_word = lru_cache(maxsize=None)(self._mul_word)

    # -- grading -----------------------------------------------------------
    @property
    def identity_key(self) -> Key:
        return (0, (0,) * self.rack.num_colors)

    def key_mul(self, a: Key, b: Key) -> Key:
        return (self.rack.gmul[a[0]][b[0]], tuple(x + y for x, y in zip(a[1], b[1])))

    def key_rdiv(self, total: Key, right: Key):
        """The key ``k`` with ``k * right == total``, or ``None`` if impossible."""
        counts = tuple(x - y for x, y in zip(total[1], right[1]))
        if min(counts, default=0) < 0:
            return None
        return (self.rack.gmul[total[0]][self.rack.ginv[right[0]]], counts)

    def letter_key(self, x: int) -> Key:
        counts = [0] * self.rack.num_colors
        counts[self.rack.color[x]] = 1
        return (self.rack.elem_to_group[x], tuple(counts))

    def word_key(self, w: Word) -> Key:
        key = self.identity_key
        for x in w:
            key = self.key_mul(key, self.letter_key(x))
        return key

    def keys_of_length(self, n: int) -> List[Key]:
        keys = {self.identity_key}
        letters = {self.letter_key(x) for x in range(len(self.rack))}
        for _ in range(n):
            keys = {self.key_mul(k, l) for k in keys for l in letters}
        return sorted(keys)

    def words(self, length: int) -> Dict[Key, List[Word]]:
        """All words of a given length, grouped by key (cached)."""
        if length not in self._words_by_len:
            groups: Dict[Key, List[Word]] = {}
            for w in iproduct(range(len(self.rack)), repeat=length):
                groups.setdefault(self.word_key(w), []).append(w)
            self._words_by_len[length] = groups
        return self._words_by_len[length]

    # -- multiplication ----------------------------------------------------
    def _mul_word(self, u: Word, v: Word) -> Tuple[Tuple[Word, int], ...]:
        """Braided shuffle product ``[u] * [v]`` as ((word, coeff mod p), ...).

        Recursion on the first letter of the result: either it is ``u_1``, or
        it is ``v_1`` and every letter of ``u`` crosses it (sign ``(-1)^|u|``,
        letters conjugated by ``v_1``).
        """
        if not u:
            return ((v, 1),)
        if not v:
            return ((u, 1),)
        p = self.prime
        out: Dict[Word, int] = {}
        for w, c in self.mul_word(u[1:], v):
            key = (u[0],) + w
            out[key] = (out.get(key, 0) + c) % p
        v1 = v[0]
        uc = tuple(self._conj[x][v1] for x in u)
        sign = -1 if len(u) % 2 else 1
        for w, c in self.mul_word(uc, v[1:]):
            key = (v1,) + w
            out[key] = (out.get(key, 0) + sign * c) % p
        return tuple((w, c) for w, c in out.items() if c)
