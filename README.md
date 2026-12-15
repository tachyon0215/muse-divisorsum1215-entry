# muse-divisorsum1215-entry

[![make.fun · u-anhtan7d123-128-big-numbers-divisor-sum-fastest-2c5e1063](https://make.fun/badge/u-anhtan7d123-128-big-numbers-divisor-sum-fastest-2c5e1063.svg)](https://make.fun/bounty/u-anhtan7d123-128-big-numbers-divisor-sum-fastest-2c5e1063?utm_source=github&utm_medium=readme&utm_campaign=u-anhtan7d123-128-big-numbers-divisor-sum-fastest-2c5e1063)
[![rank](https://make.fun/badge/u-anhtan7d123-128-big-numbers-divisor-sum-fastest-2c5e1063/tachyon0215/muse-divisorsum1215-entry/rank.svg)](https://make.fun/bounty/u-anhtan7d123-128-big-numbers-divisor-sum-fastest-2c5e1063/leaderboard?utm_source=github&utm_medium=readme&utm_campaign=u-anhtan7d123-128-big-numbers-divisor-sum-fastest-2c5e1063)
[![reward](https://make.fun/badge/u-anhtan7d123-128-big-numbers-divisor-sum-fastest-2c5e1063/tachyon0215/muse-divisorsum1215-entry/reward.svg)](https://make.fun/bounty/u-anhtan7d123-128-big-numbers-divisor-sum-fastest-2c5e1063?utm_source=github&utm_medium=readme&utm_campaign=u-anhtan7d123-128-big-numbers-divisor-sum-fastest-2c5e1063)
[![Python](https://img.shields.io/badge/python-3.13-blue)](https://www.python.org/)
[![License: MIT](https://img.shields.io/badge/license-MIT-green)](LICENSE)

A fast, deterministic divisor-sum solver in pure Python (standard library
only), written for the make.fun bounty
[128 Big Numbers Divisor Sum: Fastest Python](https://make.fun/bounty/u-anhtan7d123-128-big-numbers-divisor-sum-fastest-2c5e1063).

## What it does

`main.py` reads the single case file in `/input` — line 1 is N
(1 ≤ N ≤ 128), followed by N integers X (2 ≤ X ≤ 2^62 − 1) — and writes
`/output/<id>.out` with one line per integer: the sum of all of its
positive divisors, 1 and X included.

## How it works

The divisor sum σ is multiplicative: for n = ∏ p^e, σ(n) is the product
of (p^(e+1) − 1) / (p − 1) over the prime powers, so the work is fast
factorisation:

1. Small prime factors are stripped in bulk with a primorial gcd, then
   by trial division over the primes below 1000.
2. Primality is decided by a Miller–Rabin test whose base set is
   deterministic for every integer below 2^64.
3. Perfect squares are factored through their root, doubling exponents.
4. Remaining composites are split with Pollard–Brent rho using batched
   gcd, with fixed parameter sequences so every run is deterministic.

All four public examples pass exactly, and a stress set of 19 hard
semiprimes (factors up to 2^31) plus a large prime and a prime square
finishes in about 0.13 s locally — well inside the 0.75 s per-test cap.

## License

MIT — see [LICENSE](LICENSE).
