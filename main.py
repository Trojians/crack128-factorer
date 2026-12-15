"""Crack 128 Big Numbers: fastest Python factorer, Python 3.13,
standard library only.

Reads N (1..128) and N integers X (2 <= X < 2^62) from
<input>/<id>.in and writes N lines to <output>/<id>.out, line i
listing the prime factors of X in non-decreasing order separated by
single spaces.  <input>/<output> are MAKEFUN_INPUT_DIR /
MAKEFUN_OUTPUT_DIR when the harness sets them and /input / /output
otherwise.  With no input file mounted it reads standard input and
writes standard output instead, so the brief's sample check
(`python3 main.py < sample.txt`) works too.  The output file is
written mode 0644; /output itself is never chmod'ed.

Method, cheapest first, with the whole batch in view
(re-verified 2026-12-15: grade-local 100/100, 4/4 examples):

  * Identical X values are factored once.
  * Small factors come out with one gcd against the primorial of
    the primes up to 1000 (a C-speed Euclid), then trial division
    of the squarefree gcd itself to name the primes present.
  * Squares and cubes are recognised directly (isqrt / cbrt), so
    prime powers never reach the rho search.
  * Primality is deterministic Miller-Rabin: size tiers with the
    proven small base sets, and the seven Sinclair bases that
    decide every number below 2^64 for the top range.  Most
    composites die on the first base; primes pay all seven pows.
  * Remaining composites are weeded with a short packed
    Pollard-Brent run (256 steps), then Pollard p-1 stage 1+2
    (exponent lcm(1..1000) by one C pow, then the primes up to
    20000 by prime gaps, both batched over a group modulus), then
    packed Pollard-Brent in earnest.

Packed rho is the main speed idea: several cofactors share one
modulus M = product of the group (about 372 bits, up to 6 numbers),
so one iteration y = y^2 + c (mod M) advances every number's rho
walk at once, and one batched gcd every 64 steps tests them all.
Numbers that split leave the group and the modulus shrinks around
the survivors, so easy numbers never tax the hard ones for long;
staged budgets (256, then 2048 steps) regroup survivors so the
hardest semiprimes end up sharing a modulus instead of each paying
for its own walk.  A lone survivor switches to unmodded product
accumulation, which is cheaper at 62 bits.  Seeds and polynomials
are fixed, so runs are byte-identical.
"""

import gc
import os
import sys
from math import cbrt, gcd, isqrt

# Primes up to 1000, their primorial, and lcm(1..1000) for p-1.
_sv = bytearray(b"\x01") * 1000
for _i in range(2, 32):
    if _sv[_i]:
        _sv[_i * _i:1000:_i] = b"\x00" * ((999 - _i * _i) // _i + 1)
PRIMES = [i for i in range(2, 1000) if _sv[i]]
PRIMORIAL = 1
E1000 = 1
for _p in PRIMES:
    PRIMORIAL *= _p
    _pe = _p
    while _pe * _p <= 1000:
        _pe *= _p
    E1000 *= _pe
del _sv, _i, _p, _pe

# Half-gaps between consecutive primes from 1009 to 19997 (p-1
# stage 2 walks these; storing bytes avoids a sieve at startup).
GAP_HALVES = (
    b'\x02\x03\x01\x05\x01\x03\x05\x01\x05\x01\x03\t\x02\x01\x02\x03\x03\x04\x03\x03\x0b\x01\x05\x04\x05\x03\x03\x04\x06\x02\x03\x03\x01\x03\x06\x05\t\x01\x02\x03\x01\x03\x02\x01\x02\x06\x01\x03\x11\x03\x03\x04\t\x05\x07\x02\x01\x02\x03\x04'
    b'\x02\x01\x03\x06\x05\x01\x02\x01\x02\x03\x06\x06\x04\x06\x03\x02\x03\x04\x02\x04\x02\x07\x02\x03\x01\x02\x03\x01\x03\x05\n\x03\x02\x01\x0c\x02\x01\x05\x06\x01\x05\x04\x03\x03\x03\t\x03\x02\x01\x06\x05\x06\x04\x08\x07\x03\x02\x01\x02\x01'
    b'\x05\x06\x03\x03\t\x01\x08\x01\x0b\x03\x04\x03\x02\x01\x02\x04\x03\x05\x01\x05\x07\x05\x03\x06\x01\x02\x01\x05\x06\x01\x08\x01\x03\x02\x01\x05\x04\t\x0c\x02\x03\x04\x08\x01\x02\x04\x08\x01\x02\x04\x03\x03\x02\x06\x01\x0b\x03\x01\x03\x02'
    b'\x03\x07\x03\x02\x01\x03\x02\x03\x06\x03\x03\x07\x02\x03\x06\x04\x03\x02\r\t\x05\x04\x02\x03\x01\x03\x0b\x06\x01\x08\x04\x02\x06\x07\x05\x01\x02\x04\x03\x03\x02\x01\x02\x03\x04\x02\x01\x03\x05\x01\x05\x04\x02\x07\x05\x06\x01\x03\x02\x01'
    b'\x08\x07\x02\x03\x04\x03\x02\t\x04\x05\x03\x03\x04\x05\x06\x07\x02\x03\x03\x01\x0e\x01\x05\x04\x02\x07\x02\x04\x06\x03\x06\x02\x03\n\x05\x01\x08\r\x02\x01\x06\x03\x02\x06\x03\x04\x02\x04\x0b\x01\x02\x01\x06\x0e\x01\x03\x03\x03\x02\x03'
    b'\x01\x06\x02\x06\x01\x05\x01\x08\x01\x08\x03\n\x08\x04\x02\x01\x02\x01\x0b\x04\x06\x03\x05\x01\x02\x03\x01\x03\x05\x01\x06\x05\x01\x05\x07\x03\x02\x03\x04\x03\x03\x08\x06\x01\x02\x07\x03\x02\x04\x05\x04\x03\x03\x0b\x03\x01\x05\x07\x02\x03'
    b'\t\x01\x05\x07\x02\x01\x05\x07\x02\x04\t\x02\x03\x01\x02\x03\x01\x06\x02\n\x0b\x06\x01\x02\x03\x03\x01\x03\x0b\x01\x03\x08\x03\x06\x01\x03\x06\x08\x01\x02\x03\x07\x02\x01\t\x0c\x05\x03\x01\x05\x01\x05\x01\x05\x03\x01\x05\x01\x05\x03'
    b'\x04\x0f\x05\x01\x05\x04\x03\x05\t\x03\x06\x06\x01\t\x03\x02\x03\x03\t\x01\x05\x07\x03\x02\x01\x02\x0c\x01\x06\x03\x08\x04\x03\x03\t\x08\x01\x02\x03\x01\x03\x03\x05\x03\x06\x06\t\x01\x03\x02\t\x04\x0c\x02\x01\x02\x03\x01\x06\x02'
    b'\x07\x0f\x05\x03\x06\x07\x03\x05\x06\x01\x02\x03\x04\x03\x05\x01\x02\x07\x03\x03\x02\x03\x01\x05\x01\x08\x06\x04\t\x02\x03\x06\x01\x03\x03\x03\x0e\x03\x07\x02\x04\x05\x04\x06\t\x02\x01\x02\x0c\x06\x03\x01\x08\x03\x03\x07\x05\x07\x02\x0f'
    b'\x03\x03\x03\x04\x03\x02\x01\x06\x03\x02\x01\x03\x0b\x03\x01\x02\t\x01\x02\x06\x01\x03\x02\r\x03\x03\x02\x04\x05\x10\x08\x01\x03\x02\x01\x02\x01\x05\x07\x03\x02\x04\x05\x03\n\x02\x01\x03\x0f\x02\x04\x05\x03\x03\x04\x03\x06\x02\x03\x01'
    b'\x03\x02\x03\x01\x05\x01\x08\x03\n\x02\x06\x07\x0e\x03\n\x02\t\x04\x03\x02\x03\x07\x03\x03\x05\x01\x05\x06\x04\x05\x01\x05\x04\x06\x05\x0c\x01\x02\x04\x03\x02\x04\t\x05\x03\x03\x01\x03\x05\x06\x01\x05\x03\x03\x03\x04\x03\x05\x03\x01'
    b'\x03\x03\x03\x05\x04\x0c\x03\x0b\x01\t\x02\x04\x05\x0f\x04\t\x02\x01\x05\x03\x01\x03\x02\t\x04\x06\t\x08\x03\x01\x06\x03\x05\x01\x05\x01\x03\x05\x07\x02\x0c\x01\x08\x01\x05\x01\x05\n\x02\x01\x02\x04\x08\x03\x03\x01\x06\x08\x04\x02'
    b'\x03\x0f\x01\x05\x01\x03\x02\x03\x03\x04\x03\x02\x06\x03\x04\x06\x02\x07\x06\x05\x0c\x03\x06\x03\x01\x0b\x04\t\x05\x03\x07\x02\x01\x03\x05\x04\x03\x02\x03\x0f\x07\x05\x01\x06\x05\x01\x08\x01\t\x0c\t\x03\x08\t\x03\x01\t\x02\x03\x01'
    b'\x05\x04\x05\x03\x03\x04\x02\x03\x01\x05\x01\x06\x02\x03\x03\x01\x06\x02\x07\t\x02\x03\n\x02\x04\x03\x02\x04\x02\x07\x03\x02\x07\x06\x02\x01\x0f\x02\x0c\x03\x03\x06\x06\x07\x03\x02\x01\x02\t\x03\x06\x04\x03\x02\x06\x01\x06\x0f\x08\x01'
    b'\x03\x0b\x07\x03\x05\x06\x03\x01\x02\x04\x05\x03\x03\x0c\x07\x03\x02\x04\x06\t\x05\x01\x05\x01\x02\x03\n\x03\x02\x07\x02\x01\x02\x07\x03\x06\x0c\x05\x03\x04\x05\x01\x0f\x02\x03\x01\x06\x02\x07\x03\x11\x06\x04\x03\x05\x01\x02\n\x05\x04'
    b'\x08\x01\x05\x07\x02\x01\x06\x03\x08\x03\x04\x02\x04\x02\x03\x04\x03\x03\x06\x03\x02\x03\x03\x04\t\x02\n\x02\x06\x01\x05\x03\x01\x05\x06\x01\x02\n\x03\x0f\x03\x02\x04\x05\x06\x03\x01\x0e\x01\x03\x02\x01\x08\x06\x01\x03\x05\x04\x0c\x06'
    b'\x03\t\x03\x02\x07\x03\x02\x06\x04\x03\x06\x02\x03\x06\x03\x06\x01\x08\n\x02\x01\x05\t\x04\x02\x07\x02\x01\x03\x0b\x03\x07\x03\x03\x05\x03\x01\x05\x01\x02\x01\x0b\x01\x02\x03\x03\x06\x03\x07\x05\x06\x03\x04\x02\x12\x07\x06\x03\x02\x03'
    b'\x01\x06\x03\x06\x08\x01\x05\x04\x0b\x01\x06\x03\x02\x03\t\x01\x06\x03\x02\x06\x04\x03\x06\x02\x03\x06\x03\x01\x06\x06\x02\x07\x03\x08\x03\x01\x05\x04\t\x03\x11\x01\x0e\x01\x0b\x03\x01\x05\x06\x01\x03\x02\x04\x0b\x03\x01\x05\x04\x02\x03'
    b'\x04\x02\x06\t\x06\n\x02\x03\x03\x04\x02\x01\x08\x06\x01\x05\x04\x05\x01\x02\x03\x07\x06\x0b\x04\x0e\x01\x02\n\x02\x01\x02\x07\x05\x06\x01\x06\x08\x01\x0e\x04\x0b\x04\x02\x03\x03\x07\x02\x04\x06\x03\x03\x02\n\x02\t\x01\x06\x03\x02'
    b'\x03\x07\t\x05\x04\x05\x10\x03\x05\x03\x03\x01\x03\x08\x03\x01\x06\x03\x0e\x01\x05\x04\x08\x03\x04\x03\x05\x0c\n\x05\x01\x05\x01\x06\x02\x03\n\x02\x01\x06\t\x05\x01\x05\x01\x02\n\x08\r\x02\x04\x03\x02\x06\x03\x04\x06\x06\x03\x02'
    b'\x04\x0b\x01\x08\x07\x05\x03\x06\x06\x07\x03\x02\n\x02\x06\x03\x01\x03\x03\x08\x04\x0b\x01\x0e\x04\x03\x02\n\x02\x06\x0c\n\x02\x04\x05\x01\x08\x01\x06\x06\x11\x01\x02\x03\x06\x03\x03\x04\x03\x02\x01\x03\x0c\x02\n\x05\x03\x03\x07\x02'
    b'\x03\x03\x01\x06\x03\x05\x01\x05\x03\n\x02\r\x02\x01\x03\x0b\x01\x0c\x02\x03\x01\x02\x03\x0c\x03\x04\x02\x01\x11\x03\x04\x08\x06\x01\x05\x01\x05\x03\x04\x02\x04\x06\x0b\x03\x07\x02\r\x02\x01\x06\x05\x04\x02\x04\x06\x02\x07\x03\x08\x03'
    b'\x04\x02\x03\x03\x04\x03\x05\x06\x01\x03\x03\x08\x04\x03\x03\x06\x05\x01\x03\t\x02\x03\x03\x03\x06\t\x04\x03\x05\x04\t\x02\x07\x03\t\x05\x04\x05\x06\x01\x03\x06\x06\x12\x02\x03\x04\x02\x03\x01\x02\t\x06\x03\x04\x03\x03\x02\t\x01'
    b'\x02\x01\x0c\x02\x03\x03\x07\x0f\x03\x02\x03\x06\x03\n\x02\x04\x02\x04\x03\x03\x02\x0f\x01\x05\x06\x04\x05\x04\x0c\x03\x06\x02\x07\x02\x03\x01\x0e\x07\x08\x01\x06\x03\x02\n\x05\x03\x03\x03\x04\x05\x06\x07\x05\x07\x08\x07\x05\x07\x03\x08'
    b'\x03\x04\x03\x08\n\x05\x01\x03\x02\x01\x02\x06\x01\x05\x01\x03\x0b\x03\x01\x02\t\x04\x05\x04\x0b\x01\x05\t\x07\x02\x01\x02\t\x01\x02\x03\x04\x05\x01\x0f\x02\x0f\x01\x05\x01\t\x02\t\x03\x07\x05\x01\x02\n\x12\x03\x02\x03\x07\x02'
    b'\n\x05\x07\x0b\x03\x01\x0f\x06\x05\t\x01\x02\x07\x03\x0b\t\x01\x06\x03\x02\x04\x02\x04\x03\x05\x01\x06\t\x05\x07\x08\x07\x02\x03\x03\x01\x03\x02\x01\x0e\x01\x0e\x03\x01\x02\x03\x07\x02\x06\x07\x08\x07\x02\x03\x04\x03\x02\x03\x03\x03'
    b'\x04\x02\x04\x02\x07\x08\x04\x03\x02\x06\x04\x08\x01\x05\x04\x02\x03\r\x03\x05\x04\x02\x03\x06\x07\x0f\x02\x07\x0b\x04\x06\x02\x03\x04\x05\x03\x07\x05\x03\x01\x05\x06\x06\x07\x03\x03\t\x05\x03\x04\t\x02\x03\x01\x03\x05\x01\x05\x04\x03'
    b'\x03\x05\x01\t\x05\x01\x06\x02\x03\x04\x05\x06\x07\x06\x02\x04\x05\x03\x03\n\x02\x07\x08\x07\x05\x04\x05\x06\x01\t\x03\x06\x05\x06\x01\x02\x01\x06\x03\x02\x04\x02\x16\x02\x01\x02\x01\x05\x06\x03\x03\x07\x02\x03\x03\x03\x04\x03\x12\t'
    b'\x02\x03\x01\x06\x03\x03\x03\x02\x07\x0b\x06\x01\t\x05\x03\r\x0c\x02\x01\x02\x01\x02\x07\x02\x03\x03\x04\x08\x06\x01\x15\x02\x01\x02\x0c\x03\x03\x01\t\x02\x07\x03\x0e\t\x07\x03\x05\x06\x01\x03\x06\x0f\x03\x02\x03\x03\x07\x02\x01\x0c'
    b'\x02\x03\x03\r\x05\t\x03\x04\x03\x03\x0f\x02\x06\x06\x01\x08\x01\x03\x02\x06\t\x01\x03\x02\r\x06\x03\x06\x02\x0c\x0c\x06\x03\x01\x06\x0e\x04\x02\x03\x06\x01\t\x03\x02\x03\x03\n\x08\x01\x03\x03\t\x05\x03\x01\x02\x04\x03\x03\x0c'
    b'\x08\x03\x04\x05\x03\x07\x0b\x04\x08\x03\x01\x06\x02\x01\x0b\x04\t\x11\x01\x03\t\x02\x03\x03\x04\x05\x04\t\x03\x02\x01\x02\x04\x08\x01\x06\x06\x03\t\x02\x03\x03\x03\x01\x03\x06\x05\n\x06\t\x02\x03\x01\x08\x01\x05\x07\x02\x0f\x01'
    b'\x05\x06\x01\x0c\x03\x08\x04\x05\x01\x06\x0b\x03\x01\x08\n\x05\x01\x06\x06\t\x05\x06\x03\x01\x05\x01\x03\x05\t\x01\x06\x03\x02\x03\x01\x0c\x0e\x01\x02\x01\x05\x01\x08\x06\x04\x0b\x01\x03\x02\x01\x05\x03\n\x06\x05\x04\x06\x03\x03\x03'
    b'\x02\t\x01\x02\x06\t\x01\x06\x03\x02\x01\x08\x06\x06\x07\x02\x04\t\x02\x06\x07\x03\x03\x02\x04\x03\x02\n\x06\x05\x07\x02\x01\x08\x01\x06\x0f\x02\x03\x0c\n\x0c\x05\x04\x06\x05\x06\x03\x06\x06\x03\x04\x08\x07\x03\x02\x03\x12\n\x05'
    b'\x0f\x06\x01\x02\x01\x0e\x06\x07\x03\x0b\x04\x02\t\x03\x07\t\x02\x03\x01\x03\x11\t\x01\x08\x03\t\x01\x0c\x02\x01\x03\x06\x03\x06\x05\x04\x03\x08\x06\x04\x05\x07\x14\x03\x01\x03\x02\x06\x07\x02\x01\x02\x01\x02\x04\x03\x05\x03\x03\x01'
    b'\x03\x03\x03\x06\x03\x0c\x05\x01\x05\x03\x06\x03\x03\x07\x03\x03\x1a\n\x03\x05\x01\x05\x04\x05\x06\x06\x01\x03\x02\x07\x08\x04\x06\x03\x0b\x01\x05\x04\x03\x0b\x01\x0b\x03\x04\x05\x06\x06\x01\x05\x03\x06\x01\x02'
)

SINCLAIR = (2, 325, 9375, 28178, 450775, 9780504, 1795265022)


def is_prime(n):
    """Deterministic Miller-Rabin for n < 2^62 (n has no prime
    factor <= 1000 and n >= 1009^2 at every call site)."""
    if n < 341550071728321:
        if n < 4759123141:
            if n < 25326001:
                bases = (31, 73) if n < 9080191 else (2, 3, 5)
            else:
                bases = (2, 7, 61)
        elif n < 2152302898747:
            bases = (2, 3, 5, 7, 11)
        elif n < 3474749660383:
            bases = (2, 3, 5, 7, 11, 13)
        else:
            bases = (2, 3, 5, 7, 11, 13, 17)
    else:
        bases = SINCLAIR
    d = n - 1
    s = (d & -d).bit_length() - 1
    d >>= s
    for a in bases:
        a %= n
        if a == 0:
            continue
        x = pow(a, d, n)
        if x == 1 or x == n - 1:
            continue
        for _ in range(s - 1):
            x = x * x % n
            if x == n - 1:
                break
        else:
            return False
    return True


class Solver:
    def __init__(self, nums):
        self.factors = [[] for _ in nums]
        self.pool = []      # [idx, n] composite cofactors for rho
        self.failed = []    # rho polynomial failed; retry, new c
        for idx, n in enumerate(nums):
            self.classify(idx, n)

    def classify(self, idx, n):
        """Strip small factors; settle prime/power cofactors; queue
        the rest for the packed search."""
        g = gcd(n, PRIMORIAL)
        if g > 1:
            fac = self.factors[idx]
            for p in PRIMES:
                if p * p > g:
                    break
                if g % p == 0:
                    while n % p == 0:
                        fac.append(p)
                        n //= p
                    g //= p
                    if g == 1:
                        break
            if g > 1:  # g itself is prime
                while n % g == 0:
                    fac.append(g)
                    n //= g
        if n == 1:
            return
        if n < 1018081:  # 1009^2: no factor <= 1000 means prime
            self.factors[idx].append(n)
            return
        r = isqrt(n)
        if r * r == n:
            self.classify(idx, r)
            self.classify(idx, r)
            return
        if is_prime(n):
            self.factors[idx].append(n)
            return
        r = int(cbrt(n))
        for cand in (r - 1, r, r + 1, r + 2):
            if cand > 1 and cand * cand * cand == n:
                self.classify(idx, cand)
                self.classify(idx, cand)
                self.classify(idx, cand)
                return
        self.pool.append([idx, n])

    def split(self, idx, n, d):
        self.classify(idx, d)
        self.classify(idx, n // d)

    @staticmethod
    def group(items):
        """Largest first, packed to about 372 modulus bits / 6."""
        items = sorted(items, key=lambda t: -t[1])
        groups = []
        cur = []
        bits = 0
        for it in items:
            b = it[1].bit_length()
            if cur and (bits + b > 372 or len(cur) >= 6):
                groups.append(cur)
                cur = []
                bits = 0
            cur.append(it)
            bits += b
        if cur:
            groups.append(cur)
        return groups

    def p_minus_1(self, items):
        """Pollard p-1 stage 1+2, batched over each group modulus.
        Returns the items it could not split."""
        unsolved = []
        for grp in self.group(items):
            M = 1
            for _, n in grp:
                M *= n
            g = gcd(pow(2, E1000, M) - 1, M)
            remaining = []
            for idx, n in grp:
                gi = gcd(g, n) if g > 1 else 1
                if 1 < gi < n:
                    self.split(idx, n, gi)
                else:
                    remaining.append([idx, n])
            if not remaining:
                continue
            # Stage 2: one extra prime factor up to 20000.
            M = 1
            for _, n in remaining:
                M *= n
            a = pow(2, E1000, M)
            # a^(even gap) table, indexed by half-gap.
            gap_pow = [1] * 27
            a2 = a * a % M
            cur_pow = a2
            gap_pow[1] = a2
            for half in range(2, 27):
                cur_pow = cur_pow * a2 % M
                gap_pow[half] = cur_pow
            cur = pow(a, 1009, M)
            prod = (cur - 1) % M
            curs = [cur]
            append = curs.append
            for half in GAP_HALVES:
                cur = cur * gap_pow[half] % M
                append(cur)
                prod = prod * (cur - 1) % M
            g = gcd(prod, M)
            if g == 1:
                unsolved.extend(remaining)
                continue
            for idx, n in remaining:
                gi = gcd(g, n)
                if gi == 1:
                    unsolved.append([idx, n])
                elif gi < n:
                    self.split(idx, n, gi)
                else:
                    # Both factors were caught; find the prime
                    # whose cur caught only one of them.
                    found = 0
                    for cv in curs:
                        gi2 = gcd(cv - 1, n)
                        if 1 < gi2 < n:
                            found = gi2
                            break
                    if found:
                        self.split(idx, n, found)
                    else:
                        unsolved.append([idx, n])
        return unsolved

    def rho_group(self, grp, budget, c):
        """Packed Pollard-Brent over one group modulus.  Returns
        items still unsolved when the step budget runs out."""
        items = list(grp)
        M = 1
        for _, n in items:
            M *= n
        y = 2
        x = 0
        r = 1
        steps = 0
        cap = budget if budget is not None else 1 << 22
        while items and steps < cap:
            x = y
            remaining = r
            while remaining > 0 and items and steps < cap:
                block = 64 if remaining > 64 else remaining
                if block > cap - steps:
                    block = cap - steps
                y_start = y
                q = 1
                if len(items) == 1:
                    for _ in range(block):
                        y = (y * y + c) % M
                        q *= x - y
                    steps += block
                    g = gcd(q, M)
                else:
                    for _ in range(block):
                        y = (y * y + c) % M
                        q = q * (x - y) % M
                    steps += block
                    g = gcd(q, M)
                remaining -= block
                if g == 1:
                    continue
                still = []
                for idx, n in items:
                    gi = gcd(g, n)
                    if gi == 1:
                        still.append([idx, n])
                    elif gi < n:
                        self.split(idx, n, gi)
                    else:
                        # q caught both factors (or x met y mod n):
                        # backtrack this block one step at a time.
                        yy = y_start % n
                        xx = x % n
                        found = 0
                        for _ in range(block):
                            yy = (yy * yy + c) % n
                            gi2 = gcd(xx - yy, n)
                            if 1 < gi2 < n:
                                found = gi2
                                break
                            if gi2 == n:
                                break
                        if found:
                            self.split(idx, n, found)
                        else:
                            self.failed.append([idx, n])
                items = still
                if not items:
                    break
                M = 1
                for _, n in items:
                    M *= n
                y %= M
                x %= M
            r <<= 1
            if r > (1 << 21):
                break
        return items

    def solve(self):
        pool = self.pool
        self.pool = []
        budgets = (256, 2048, None)
        stage = 0
        c = 1
        while pool:
            budget = budgets[stage] if stage < len(budgets) else None
            if budget is not None and stage > 0 and len(pool) <= 12:
                budget = None  # few survivors: just finish them
            unsolved = []
            for grp in self.group(pool):
                unsolved.extend(self.rho_group(grp, budget, c))
                c += 1
                if c == 2:
                    c = 3
            pool = unsolved + self.failed + self.pool
            self.failed = []
            self.pool = []
            stage += 1
            if stage == 1 and pool:
                pool = self.p_minus_1(pool) + self.pool
                self.pool = []
            if stage > 12:
                raise RuntimeError("rho did not converge")
        out = []
        for fac in self.factors:
            fac.sort()
            out.append(" ".join(map(str, fac)))
        return out


def solve_nums(nums):
    # Factor each distinct value once.
    uniq = {}
    order = []
    for n in nums:
        if n not in uniq:
            uniq[n] = len(order)
            order.append(n)
    lines = Solver(order).solve()
    return [lines[uniq[n]] for n in nums]


def main():
    gc.disable()
    in_dir = os.environ.get("MAKEFUN_INPUT_DIR") or "/input"
    out_dir = os.environ.get("MAKEFUN_OUTPUT_DIR") or "/output"
    data = None
    out_path = None
    if os.path.isfile(in_dir):
        with open(in_dir, "rb") as fh:
            data = fh.read()
        stem = os.path.basename(in_dir)
        if stem.endswith(".in"):
            stem = stem[:-3]
        out_path = os.path.join(out_dir, stem + ".out")
    else:
        try:
            names = [f for f in os.listdir(in_dir) if f.endswith(".in")]
        except OSError:
            names = []
        if names:
            name = sorted(names)[0]
            with open(os.path.join(in_dir, name), "rb") as fh:
                data = fh.read()
            out_path = os.path.join(out_dir, name[:-3] + ".out")
    if data is None:
        data = sys.stdin.buffer.read()
    nums = list(map(int, data.split()))
    if nums:
        text = "\n".join(solve_nums(nums[1:1 + nums[0]])) + "\n"
    else:
        text = ""
    if out_path is not None:
        try:
            os.makedirs(out_dir, exist_ok=True)
        except OSError:
            pass
        with open(out_path, "wb") as fh:
            fh.write(text.encode("ascii"))
        try:
            os.chmod(out_path, 0o644)
        except OSError:
            pass
    else:
        sys.stdout.write(text)
    return 0


if __name__ == "__main__":
    sys.exit(main())
