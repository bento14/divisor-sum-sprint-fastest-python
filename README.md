[![make.fun · u-anhtan7d123-divisor-sum-sprint-fastest-python-8aa5ebf3](https://make.fun/badge/u-anhtan7d123-divisor-sum-sprint-fastest-python-8aa5ebf3.svg)](https://make.fun/bounty/u-anhtan7d123-divisor-sum-sprint-fastest-python-8aa5ebf3?utm_source=github&utm_medium=readme&utm_campaign=u-anhtan7d123-divisor-sum-sprint-fastest-python-8aa5ebf3)
[![rank](https://make.fun/badge/u-anhtan7d123-divisor-sum-sprint-fastest-python-8aa5ebf3/bento14/divisor-sum-sprint-fastest-python/rank.svg)](https://make.fun/bounty/u-anhtan7d123-divisor-sum-sprint-fastest-python-8aa5ebf3/leaderboard?utm_source=github&utm_medium=readme&utm_campaign=u-anhtan7d123-divisor-sum-sprint-fastest-python-8aa5ebf3)
[![reward](https://make.fun/badge/u-anhtan7d123-divisor-sum-sprint-fastest-python-8aa5ebf3/bento14/divisor-sum-sprint-fastest-python/reward.svg)](https://make.fun/bounty/u-anhtan7d123-divisor-sum-sprint-fastest-python-8aa5ebf3?utm_source=github&utm_medium=readme&utm_campaign=u-anhtan7d123-divisor-sum-sprint-fastest-python-8aa5ebf3)

# Divisor Sum Sprint — fastest Python

Entry for the make.fun bounty "Divisor Sum Sprint: Fastest Python"
(u-anhtan7d123-divisor-sum-sprint-fastest-python-8aa5ebf3).

`main.py` (Python 3.13, standard library only) reads N then N integers
X (2 to 2^62 - 1) from the single file in `/input` and writes sigma(X),
the sum of all positive divisors of X, one per line to `/output`.
With no `/input` directory it falls back to stdin/stdout for local runs.

## Method

1. Trial division by the primes below 1000 strips small factors, which
   finishes smooth numbers outright.
2. Perfect squares and cubes are peeled off with `isqrt` / `cbrt`, so a
   squared large prime never reaches Pollard rho.
3. Deterministic Miller-Rabin with the seven bases that decide every
   integer below 2^64 recognises primes exactly, including the strong
   pseudoprimes and Carmichael numbers the hidden tests plant.
4. Remaining composites are factored together by a batched
   Pollard-Brent rho: one walk modulo the product of a chunk of
   composites detects a collision modulo some prime factor of some
   member, so several hard semiprimes share one walk. Members whose
   factors collide in the same batch segment fall back to a
   single-number rho with a fresh constant.
5. Sigma is the product of (p^(e+1) - 1) / (p - 1) over prime powers,
   in exact integer arithmetic. Duplicate inputs are solved once.

## Local check

All four public examples from the competition kit reproduce the
reference outputs exactly, and the program runs faster than a plain
trial-division + Miller-Rabin + per-number Pollard-Brent reference on
each of them.
