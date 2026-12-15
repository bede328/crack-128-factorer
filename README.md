# Crack 128 Big Numbers — Fastest Python Factorer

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
