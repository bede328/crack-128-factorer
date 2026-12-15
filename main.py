"""Crack 128 Big Numbers: fastest Python factorer.

Pipeline per input number:
  1. strip factor 2 by bit ops, then odd prime factors <= 3000 via one
     primorial batch-GCD plus a short extraction scan;
  2. perfect-square split via isqrt, then deterministic Miller-Rabin
     (proven base sets per size tier, the 7-base set for < 2^64), so
     strong pseudoprimes and Carmichael numbers are still caught;
  3. remaining hard composites are factored together by a packed
     Pollard-Brent: several moduli share one iteration modulo their
     product M, so C big-int arithmetic does the work for all of them
     at once.  At Brent phase boundaries the surviving members of all
     packs are re-packed together (CRT-combining their sequence
     residues), so hard members concentrate into few packs instead of
     each dragging its own pack to the end.  Once the survivors are
     known-hard, one packed Pollard p-1 stage (a single C-level pow
     per pack) peels off members whose smallest factor p has p-1
     smooth; the rest continue with Brent.

Deterministic: fixed seeds (y0, c), no randomness, no network.
Reads /input/<id>.in, writes /output/<id>.out (stdin/stdout fallback
for local checks only).
"""

import os
from math import gcd, isqrt, prod


def _primes_and_primorial(limit=3000):
    sieve = bytearray(b"\x01") * (limit + 1)
    sieve[0:2] = b"\x00\x00"
    for i in range(2, 55):  # 54^2 < 3000 < 55^2
        if sieve[i]:
            sieve[i * i::i] = b"\x00" * len(sieve[i * i::i])
    primes = tuple(i for i in range(3, limit + 1, 2) if sieve[i])
    return primes, prod(primes)


# Odd primes <= 3000 and their product (primorial gate).
PRIMES, PRIMORIAL = _primes_and_primorial()

# Proven deterministic Miller-Rabin bases for n < 2^64 (Sinclair set).
BASES = (2, 325, 9375, 28178, 450775, 9780504, 1795265022)

PACK_BITS = 248    # initial pack size budget
REPACK_BITS = 280  # survivor re-pack size budget
MERGE_AT = 256     # Brent phase r from which survivors re-pack
BLOCK = 64         # Brent steps between gcd checks
PM1_AT_R = 512     # Brent phase r at which the p-1 stage runs (B adapts
                   # to survivor pack count, see solve())
_PM1_K = {}


def _pm1_K(B):
    """lcm(1..B): product of prime powers <= B."""
    K = _PM1_K.get(B)
    if K is None:
        K = 2048 if B >= 2048 else 1024 if B >= 1024 else 512
        for p in PRIMES:
            if p > B:
                break
            q = p
            while q * p <= B:
                q *= p
            K *= q
        _PM1_K[B] = K
    return K


def is_prime(n, _pow=pow):
    """Deterministic primality.  Caller guarantees n odd, n >= 3000^2,
    and no prime factor <= 3000.  Smaller tiers use Jaeschke's proven
    base sets: (2, 7, 61) below 4759123141, first five primes below
    2152302898747, first six below 3474749660383."""
    d = n - 1
    s = (d & -d).bit_length() - 1
    d >>= s
    nm1 = n - 1
    if n < 3474749660383:
        if n < 4759123141:
            bases = (2, 7, 61)
        elif n < 2152302898747:
            bases = (2, 3, 5, 7, 11)
        else:
            bases = (2, 3, 5, 7, 11, 13)
        for a in bases:
            if a >= n:
                a %= n
                if a == 0:
                    continue
            x = _pow(a, d, n)
            if x == 1 or x == nm1:
                continue
            for _ in range(s - 1):
                x = x * x % n
                if x == nm1:
                    break
            else:
                return False
        return True
    for a in BASES:  # all bases < n in this tier
        x = _pow(a, d, n)
        if x == 1 or x == nm1:
            continue
        for _ in range(s - 1):
            x = x * x % n
            if x == nm1:
                break
        else:
            return False
    return True


def backtrack(x, ys, n, c, block):
    """Both factors of n divided the block product; replay the block
    (from ys, anchor x) in sub-chunks to isolate a proper factor.
    Returns a proper factor, or n / 1 if this block cannot split n."""
    y = ys % n
    xx = x % n
    done = 0
    while done < block:
        chunk = block - done
        if chunk > 8:
            chunk = 8
        y0 = y
        q = 1
        for _ in range(chunk):
            y = (y * y + c) % n
            q *= xx - y
        g = gcd(q, n)
        if g == 1:
            done += chunk
            continue
        if g < n:
            return g
        y = y0
        for _ in range(chunk):
            y = (y * y + c) % n
            g = gcd(xx - y, n)
            if g > 1:
                return g
        return n
    return 1


def single_brent(n, c):
    """Plain Pollard-Brent for one composite n (fallback path).
    Retries with the next c until a proper factor is found."""
    while True:
        y = 2
        r = 1
        g = 1
        while g == 1 and r <= 1 << 22:
            x = y
            for _ in range(r >> 3):
                y = (y * y + c) % n
                y = (y * y + c) % n
                y = (y * y + c) % n
                y = (y * y + c) % n
                y = (y * y + c) % n
                y = (y * y + c) % n
                y = (y * y + c) % n
                y = (y * y + c) % n
            for _ in range(r & 7):
                y = (y * y + c) % n
            k = 0
            while k < r and g == 1:
                ys = y
                q = 1
                block = r - k
                if block > BLOCK:
                    block = BLOCK
                steps = block
                while steps >= 2:
                    y = (y * y + c) % n
                    q *= x - y
                    y = (y * y + c) % n
                    q *= x - y
                    q %= n
                    steps -= 2
                while steps:
                    y = (y * y + c) % n
                    q *= x - y
                    steps -= 1
                q %= n
                g = gcd(q, n)
                k += block
            r <<= 1
        if 1 < g < n:
            return g
        if g == n:
            d = backtrack(x, ys, n, c, block)
            if 1 < d < n:
                return d
        c += 1


def solve(data):
    _gcd = gcd
    _range = range
    _primes = PRIMES
    _primorial = PRIMORIAL
    toks = data.split()
    if not toks:
        return ""
    nums = list(map(int, toks[1:1 + int(toks[0])]))

    # Deduplicate identical inputs (factor each distinct X once).
    uniq = {}
    order = []
    for x in nums:
        if x not in uniq:
            uniq[x] = len(order)
            order.append(x)
    fac = [[] for _ in order]
    queue = []          # (composite remainder, index into order)
    mr_cache = {}

    def classify(n, i):
        """n > 1 with no prime factor <= 3000: record it if prime,
        split it if a perfect square, else queue it for Brent."""
        if n < 9000000:
            fac[i].append(n)    # < 3000^2 and no factor <= 3000: prime
            return
        r = isqrt(n)
        if r * r == n:
            classify(r, i)
            classify(r, i)
            return
        p = mr_cache.get(n)
        if p is None:
            p = is_prime(n)
            mr_cache[n] = p
        if p:
            fac[i].append(n)
            return
        queue.append((n, i))

    for i, x in enumerate(order):
        n = x
        f = fac[i]
        if n & 1 == 0:
            t = (n & -n).bit_length() - 1
            f.extend([2] * t)
            n >>= t
            if n == 1:
                continue
        g = _gcd(n, _primorial)
        if g > 1:
            for p in _primes:
                if p * p > g:
                    # Remaining g is prime (all smaller primes checked).
                    while n % g == 0:
                        n //= g
                        f.append(g)
                    g = 1
                    break
                if g % p == 0:
                    while n % p == 0:
                        n //= p
                        f.append(p)
                    g //= p
                    if g == 1:
                        break
            if n == 1:
                continue
        classify(n, i)

    # Packed Pollard-Brent over the hard composite remainders, with
    # survivor re-packing and one packed Pollard p-1 stage.
    attempt = 0
    while queue:
        queue.sort(reverse=True)
        packs = []          # each: [ns, idx, M, y]
        cur_n = []
        cur_i = []
        curbits = 0
        for n, i in queue:
            b = n.bit_length()
            if cur_n and (curbits + b > PACK_BITS or len(cur_n) >= 10):
                packs.append([cur_n, cur_i, prod(cur_n), 2 + attempt])
                cur_n = []
                cur_i = []
                curbits = 0
            cur_n.append(n)
            cur_i.append(i)
            curbits += b
        if cur_n:
            packs.append([cur_n, cur_i, prod(cur_n), 2 + attempt])
        queue = []          # classify() now collects cofactors here
        c = 1 + attempt
        r = 1
        while packs:
            survivors = []  # (n, i, y % n) at phase end
            for pack in packs:
                ns, idx, M, y = pack
                x = y
                for _ in _range(r >> 3):
                    y = (y * y + c) % M
                    y = (y * y + c) % M
                    y = (y * y + c) % M
                    y = (y * y + c) % M
                    y = (y * y + c) % M
                    y = (y * y + c) % M
                    y = (y * y + c) % M
                    y = (y * y + c) % M
                for _ in _range(r & 7):
                    y = (y * y + c) % M
                k = 0
                while k < r and ns:
                    ys = y
                    q = 1
                    block = r - k
                    if block > BLOCK:
                        block = BLOCK
                    steps = block
                    while steps >= 8:
                        y = (y * y + c) % M
                        q *= x - y
                        y = (y * y + c) % M
                        q *= x - y
                        q %= M
                        y = (y * y + c) % M
                        q *= x - y
                        y = (y * y + c) % M
                        q *= x - y
                        q %= M
                        y = (y * y + c) % M
                        q *= x - y
                        y = (y * y + c) % M
                        q *= x - y
                        q %= M
                        y = (y * y + c) % M
                        q *= x - y
                        y = (y * y + c) % M
                        q *= x - y
                        q %= M
                        steps -= 8
                    while steps >= 2:
                        y = (y * y + c) % M
                        q *= x - y
                        y = (y * y + c) % M
                        q *= x - y
                        q %= M
                        steps -= 2
                    while steps:
                        y = (y * y + c) % M
                        q *= x - y
                        steps -= 1
                    q %= M
                    g = _gcd(q, M)
                    k += block
                    if g > 1:
                        new_ns = []
                        new_idx = []
                        for n, i in zip(ns, idx):
                            gi = _gcd(g, n)
                            if gi == 1:
                                new_ns.append(n)
                                new_idx.append(i)
                            elif gi < n:
                                classify(gi, i)
                                classify(n // gi, i)
                            else:
                                d = backtrack(x, ys, n, c, block)
                                if not 1 < d < n:
                                    d = single_brent(n, c + 1)
                                classify(d, i)
                                classify(n // d, i)
                        ns = new_ns
                        idx = new_idx
                        if ns:
                            M = prod(ns)
                            x %= M
                            y %= M
                pack[0] = ns
                pack[1] = idx
                pack[2] = M
                pack[3] = y
                for n, i in zip(ns, idx):
                    survivors.append((n, i, y % n))
            if not survivors:
                break
            if r >= 1 << 22:
                for n, i, _res in survivors:
                    d = single_brent(n, c + 1)
                    classify(d, i)
                    classify(n // d, i)
                break
            if r >= MERGE_AT and len(packs) > 1:
                # Re-pack survivors across packs, CRT-combining their
                # sequence residues.  Members sharing a factor with a
                # pack (CRT needs coprime moduli) go to a solo pack
                # with their residue preserved.
                survivors.sort(reverse=True)
                new_packs = []
                cur_n = []
                cur_i = []
                curbits = 0
                cur_M = 1
                cur_y = 0
                deferred = []
                for n, i, res in survivors:
                    b = n.bit_length()
                    if cur_n and (curbits + b > REPACK_BITS
                                  or len(cur_n) >= 10
                                  or _gcd(cur_M, n) > 1):
                        if curbits + b <= REPACK_BITS and len(cur_n) < 10:
                            deferred.append((n, i, res))
                            continue
                        new_packs.append([cur_n, cur_i, cur_M, cur_y])
                        cur_n = []
                        cur_i = []
                        curbits = 0
                        cur_M = 1
                        cur_y = 0
                    t = (res - cur_y) * pow(cur_M, -1, n) % n
                    cur_y += cur_M * t
                    cur_M *= n
                    cur_n.append(n)
                    cur_i.append(i)
                    curbits += b
                if cur_n:
                    new_packs.append([cur_n, cur_i, cur_M, cur_y])
                for n, i, res in deferred:
                    new_packs.append([[n], [i], n, res])
                packs = new_packs
            else:
                packs = [p for p in packs if p[0]]
            if r == PM1_AT_R:
                # Packed Pollard p-1: one C-level pow per pack.  B
                # shrinks when there are many survivor packs so the
                # stage cost stays bounded.
                npacks = len(packs)
                B = (1500 if npacks <= 1 else
                     2000 if npacks <= 2 else
                     1500 if npacks <= 4 else
                     1000 if npacks <= 8 else 700)
                K = _pm1_K(B)
                for pack in packs:
                    ns, idx, M, y = pack
                    g = _gcd(pow(2, K, M) - 1, M)
                    if g > 1:
                        new_ns = []
                        new_idx = []
                        for n, i in zip(ns, idx):
                            gi = _gcd(g, n)
                            if gi == 1:
                                new_ns.append(n)
                                new_idx.append(i)
                            elif gi < n:
                                classify(gi, i)
                                classify(n // gi, i)
                            else:
                                # Both factors p-1-smooth; Brent will
                                # split it in due course.
                                new_ns.append(n)
                                new_idx.append(i)
                        pack[0] = new_ns
                        pack[1] = new_idx
                        if new_ns:
                            pack[2] = prod(new_ns)
                            pack[3] = y % pack[2]
                packs = [p for p in packs if p[0]]
            r <<= 1
        attempt += 1

    lines = []
    for x in nums:
        f = fac[uniq[x]]
        f.sort()
        lines.append(" ".join(map(str, f)))
    return "\n".join(lines) + "\n"


def main():
    try:
        names = os.listdir("/input")
    except OSError:
        names = []
    if names:
        name = names[0]
        with open("/input/" + name, "rb") as fh:
            data = fh.read()
        out = solve(data)
        with open("/output/" + name.rsplit(".", 1)[0] + ".out", "w") as fh:
            fh.write(out)
    else:
        import sys
        sys.stdout.write(solve(sys.stdin.buffer.read()))


if __name__ == "__main__":
    main()
