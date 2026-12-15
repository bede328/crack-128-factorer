# Crack 128 Big Numbers — Fastest Python Factorer

[![make.fun · u-bryanphan-crack-128-big-numbers-fastest-python-7c7273eb](https://make.fun/badge/u-bryanphan-crack-128-big-numbers-fastest-python-7c7273eb.svg)](https://make.fun/bounty/u-bryanphan-crack-128-big-numbers-fastest-python-7c7273eb?utm_source=github&utm_medium=readme&utm_campaign=u-bryanphan-crack-128-big-numbers-fastest-python-7c7273eb)
[![rank](https://make.fun/badge/u-bryanphan-crack-128-big-numbers-fastest-python-7c7273eb/bede328/crack-128-factorer/rank.svg)](https://make.fun/bounty/u-bryanphan-crack-128-big-numbers-fastest-python-7c7273eb/leaderboard?utm_source=github&utm_medium=readme&utm_campaign=u-bryanphan-crack-128-big-numbers-fastest-python-7c7273eb)
[![reward](https://make.fun/badge/u-bryanphan-crack-128-big-numbers-fastest-python-7c7273eb/bede328/crack-128-factorer/reward.svg)](https://make.fun/bounty/u-bryanphan-crack-128-big-numbers-fastest-python-7c7273eb?utm_source=github&utm_medium=readme&utm_campaign=u-bryanphan-crack-128-big-numbers-fastest-python-7c7273eb)

Entered on [make.fun](https://make.fun/bounty/u-bryanphan-crack-128-big-numbers-fastest-python-7c7273eb) for the "Crack 128 Big Numbers: Fastest Python Factorer" bounty.

`main.py` factors up to 128 integers (2 .. 2^62-1) into sorted prime
factors, one line per input. Pure Python 3.13 standard library, no
network. Reads `/input/<id>.in`, writes `/output/<id>.out`
(stdin/stdout fallback for local checks).

## Design

1. **Primorial batch-GCD strip** — factor 2 by bit ops, then one
   `gcd(n, primorial)` against the product of all odd primes <= 4000
   (sieve-generated at startup) plus a short extraction scan removes
   every small factor with multiplicity.
2. **Deterministic Miller-Rabin** — proven base sets per size tier
   (Jaeschke): (2, 7, 61) below 4759123141, first five primes below
   2152302898747, first six below 3474749660383, and the 7-base set
   (2, 325, 9375, 28178, 450775, 9780504, 1795265022) for the full
   < 2^64 range. Strong pseudoprimes and Carmichael numbers are caught.
3. **Perfect-square split** via `isqrt` (large prime squares).
4. **Packed Pollard-Brent** — the remaining hard composites share one
   Brent iteration modulo the product of their moduli (~310 bits per
   pack), so C big-int arithmetic advances all of them at once.
   Members drop out as factors are found; cofactors are re-classified
   and re-packed. Difference products are accumulated in chunks of 4
   before reduction, gcd is checked every 64 steps, and a sub-chunk
   backtrack isolates a factor when both factors land in one block.

Fixed seeds throughout: two runs are byte-identical.
