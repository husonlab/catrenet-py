"""Ports of the random number generators that the CatReNet program uses, so that randomized computations give
the same results in both: ``java.util.Random`` and the WELL19937c generator of Apache Commons Math.
"""

from __future__ import annotations

import math
from typing import List, Sequence, TypeVar

T = TypeVar("T")

_MASK48 = (1 << 48) - 1
_MASK32 = 0xFFFFFFFF


def _int32(value: int) -> int:
    value &= _MASK32
    return value - (1 << 32) if value & 0x80000000 else value


class JavaRandom:
    """``java.util.Random``."""

    def __init__(self, seed: int):
        self._seed = (seed ^ 0x5DEECE66D) & _MASK48

    def _next(self, bits: int) -> int:
        self._seed = (self._seed * 0x5DEECE66D + 0xB) & _MASK48
        return _int32(self._seed >> (48 - bits))

    def next_int(self, bound: int) -> int:
        """A number from 0 to bound-1."""
        if bound <= 0:
            raise ValueError("bound must be positive")
        r = self._next(31)
        m = bound - 1
        if bound & m == 0:  # a power of two
            return _int32((bound * r) >> 31)
        u = r
        while True:
            r = u % bound
            if _int32(u - r + m) >= 0:
                return r
            u = self._next(31)


def shuffled(items: Sequence[T], random) -> List[T]:
    """A copy of the items in random order (Durstenfeld 1964), as computed by the CatReNet program. ``random`` has
    a method ``next_int(bound)``."""
    result = list(items)
    for i in range(len(result) - 1, 0, -1):
        j = random.next_int(i + 1)
        if j != i:
            result[i], result[j] = result[j], result[i]
    return result


class PythonRandom:
    """Gives a ``random.Random`` the interface of :class:`JavaRandom`."""

    def __init__(self, random):
        self._random = random

    def next_int(self, bound: int) -> int:
        return self._random.randrange(bound)


class Well19937c:
    """The WELL19937c generator of Apache Commons Math 3, seeded with an int."""

    _R = 624
    _M1, _M2, _M3 = 70, 179, 449

    def __init__(self, seed: int):
        r = self._R
        v = [0] * r
        v[0] = seed & _MASK32
        for i in range(1, r):
            previous = _int32(v[i - 1])  # sign-extended, as the Java code works with a long
            v[i] = (1812433253 * (previous ^ (previous >> 30)) + i) & _MASK32
        self._v = v
        self._index = 0

    def _next(self, bits: int) -> int:
        r = self._R
        v = self._v
        index = self._index
        index_rm1 = (index + r - 1) % r
        index_rm2 = (index + r - 2) % r
        v0 = v[index]
        vm1 = v[(index + self._M1) % r]
        vm2 = v[(index + self._M2) % r]
        vm3 = v[(index + self._M3) % r]

        z0 = (0x80000000 & v[index_rm1]) ^ (0x7FFFFFFF & v[index_rm2])
        z1 = (v0 ^ (v0 << 25)) ^ (vm1 ^ (vm1 >> 27))
        z1 &= _MASK32
        z2 = (vm2 >> 9) ^ (vm3 ^ (vm3 >> 1))
        z3 = z1 ^ z2
        z4 = (z0 ^ (z1 ^ (z1 << 9)) ^ (z2 ^ (z2 << 21)) ^ (z3 ^ (z3 >> 21))) & _MASK32

        v[index] = z3
        v[index_rm1] = z4
        v[index_rm2] &= 0x80000000
        self._index = index_rm1

        z4 ^= (z4 << 7) & 0xE46E1700
        z4 ^= (z4 << 15) & 0x9B868000
        z4 &= _MASK32
        return z4 >> (32 - bits)

    def next_double(self) -> float:
        high = self._next(26) << 26
        low = self._next(26)
        return (high | low) * (1.0 / (1 << 52))


class Binomial:
    """Samples from the binomial distribution by inversion, as ``BinomialDistribution.sample()`` of Apache
    Commons Math 3 does: the sample is the smallest k whose cumulative probability is at least a uniform random
    number.
    """

    def __init__(self, generator: Well19937c, trials: int, probability: float):
        self._generator = generator
        self._n = trials
        self._p = probability
        self._cdf: List[float] = []  # cumulative probabilities, computed as far as they have been needed
        self._pmf = 0.0
        self._log_pmf = 0.0

    def _extend(self) -> None:
        n, p = self._n, self._p
        k = len(self._cdf)
        if p <= 0.0 or p >= 1.0:
            self._cdf.append(1.0 if p <= 0.0 or k >= n else 0.0)
        elif k == 0:
            self._log_pmf = n * math.log1p(-p)
            self._pmf = math.exp(self._log_pmf)
            self._cdf.append(self._pmf)
        else:
            ratio = (n - k + 1) / k * (p / (1.0 - p))
            self._log_pmf += math.log(ratio) if ratio > 0.0 else -math.inf
            if self._pmf > 1e-200:
                self._pmf *= ratio
            else:  # too small to be multiplied without loss of precision, or to be represented at all
                self._pmf = math.exp(self._log_pmf)
            self._cdf.append(self._cdf[-1] + self._pmf)

    def sample(self) -> int:
        u = self._generator.next_double()
        if u == 0.0:
            return 0
        k = 0
        while True:
            if k == len(self._cdf):
                self._extend()
            if self._cdf[k] >= u or k >= self._n:
                return k
            k += 1
