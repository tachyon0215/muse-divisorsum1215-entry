"""Divisor sum for up to 128 integers up to 2**62 - 1.

Reads the single case file in /input (first line N, then N integers) and
writes /output/<id>.out with one line per integer: the sum of all of its
positive divisors (sigma function), 1 and the number itself included.

sigma is multiplicative: for n = prod p**e, sigma(n) is the product over
the prime powers of (p**(e+1) - 1) // (p - 1), so the whole job is fast
factorisation.  The pipeline per integer is: strip small prime factors
in bulk with a primorial gcd, deterministic Miller-Rabin for 64-bit
integers, then Pollard-Brent rho with batched gcd for what remains.
All parameter choices are fixed sequences, so runs are deterministic.
Standard library only.
"""

import os
import sys
from math import gcd, isqrt


def _sieve(limit):
    flags = bytearray(b"\x01") * (limit + 1)
    flags[0:2] = b"\x00\x00"
    for i in range(2, isqrt(limit) + 1):
        if flags[i]:
            flags[i * i :: i] = b"\x00" * ((limit - i * i) // i + 1)
    return [i for i in range(2, limit + 1) if flags[i]]


_SMALL = _sieve(1000)
_PRIMORIAL = 1
for _p in _SMALL:
    _PRIMORIAL *= _p


def _strip(n, counts):
    """Remove every prime factor below 1000 from n into counts."""
    if n == 1:
        return n
    g = gcd(n, _PRIMORIAL)
    if g == 1:
        return n
    for p in _SMALL:
        if p * p > n:
            break
        if g % p == 0:
            e = 0
            while n % p == 0:
                n //= p
                e += 1
            counts[p] = counts.get(p, 0) + e
            if n == 1:
                break
    return n


# Deterministic for every n < 2**64.
_MR_BASES = (2, 325, 9375, 28178, 450775, 9780504, 1795265022)


def _is_prime(n):
    if n < 2:
        return False
    for p in (2, 3, 5, 7, 11, 13, 17, 19, 23, 29, 31, 37):
        if n % p == 0:
            return n == p
    d = n - 1
    r = 0
    while d % 2 == 0:
        d //= 2
        r += 1
    nm1 = n - 1
    for a in _MR_BASES:
        a %= n
        if a == 0:
            continue
        x = pow(a, d, n)
        if x == 1 or x == nm1:
            continue
        for _ in range(r - 1):
            x = (x * x) % n
            if x == nm1:
                break
        else:
            return False
    return True


def _brent(n, y0, c):
    """One Brent rho attempt with parameters (y0, c); factor or None."""
    y = y0 % n
    c = c % n
    m = 128
    g = 1
    r = 1
    ys = y
    x = y
    while g == 1:
        x = y
        for _ in range(r):
            y = (y * y + c) % n
        k = 0
        while k < r and g == 1:
            ys = y
            q = 1
            for _ in range(min(m, r - k)):
                y = (y * y + c) % n
                q = (q * abs(x - y)) % n
            g = gcd(q, n)
            k += m
        r <<= 1
        if r > (1 << 22):
            return None
    if g == n:
        g = 1
        while g == 1:
            ys = (ys * ys + c) % n
            g = gcd(abs(x - ys), n)
        if g == n:
            return None
    return g


def _rho(n):
    if n % 2 == 0:
        return 2
    attempt = 0
    while True:
        attempt += 1
        d = _brent(n, 1 + attempt, attempt)
        if d is not None and 1 < d < n:
            return d


def _factor_into(n, counts):
    if n == 1:
        return
    n = _strip(n, counts)
    if n == 1:
        return
    if _is_prime(n):
        counts[n] = counts.get(n, 0) + 1
        return
    root = isqrt(n)
    if root * root == n:
        # Perfect square: factor the root once and double its exponents.
        sub = {}
        _factor_into(root, sub)
        for p, e in sub.items():
            counts[p] = counts.get(p, 0) + 2 * e
        return
    d = _rho(n)
    _factor_into(d, counts)
    _factor_into(n // d, counts)


_CACHE = {}


def sigma(n):
    hit = _CACHE.get(n)
    if hit is not None:
        return hit
    counts = {}
    _factor_into(n, counts)
    total = 1
    for p, e in counts.items():
        total *= (pow(p, e + 1) - 1) // (p - 1)
    _CACHE[n] = total
    return total


def main():
    in_dir = "/input"
    out_dir = "/output"
    names = sorted(nm for nm in os.listdir(in_dir) if nm.endswith(".in"))
    if not names:
        return
    name = names[0]
    with open(os.path.join(in_dir, name), "r") as fh:
        data = fh.read().split()
    if not data:
        return
    count = int(data[0])
    values = [int(tok) for tok in data[1 : 1 + count]]
    lines = [str(sigma(x)) for x in values]
    os.makedirs(out_dir, exist_ok=True)
    target = os.path.join(out_dir, name[:-3] + ".out")
    with open(target, "w") as fh:
        fh.write("\n".join(lines))
        if lines:
            fh.write("\n")


if __name__ == "__main__":
    sys.exit(main())
