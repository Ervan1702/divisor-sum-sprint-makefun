"""Divisor Sum Sprint: sigma(X) for X < 2^62, fastest exact Python.

Strategy, per number:
  1. Strip the factor 2 by trailing zeros.
  2. One C-level gcd against the primorial of the odd primes below 1000
     finds every small prime factor at once; numbers with none (primes and
     hard semiprimes, the expensive kinds) skip 167 Python-level mods.
  3. Deterministic Miller-Rabin for < 2^64 with the seven known bases,
     largest first so strong pseudoprimes to small bases fail on the
     first pow.
  4. Perfect-square check with isqrt before Pollard rho, so squares and
     even prime powers factor through their root.
  5. Pollard rho in Brent's form, gcd batched every 128 steps, with the
     polynomial constant changing deterministically whenever a cycle
     closes without a factor.
Sigma is then the exact multiplicative product over prime powers, in
unbounded integers. Results are cached, so a repeated X is free.
"""

import os
from math import gcd, isqrt


def _small_primes():
    n = 1000
    sieve = bytearray(b"\x01") * n
    for i in range(3, 32, 2):
        if sieve[i]:
            start = i * i
            sieve[start:n:2 * i] = b"\x00" * ((n - 1 - start) // (2 * i) + 1)
    return [i for i in range(3, n, 2) if sieve[i]]


PRIMES = _small_primes()
PRIMORIAL = 1
for _p in PRIMES:
    PRIMORIAL *= _p

# Deterministic for n < 2^64, ordered so pseudoprimes to small bases
# meet a base that exposes them first.
BASES = (1795265022, 9780504, 450775, 28178, 9375, 325, 2)


def is_prime(n):
    # Size-adaptive deterministic sets: {2, 7, 61} decides n < 2^32 and
    # {2, 3, 5, 7, 11} decides n < 2,152,302,898,747; larger n needs the
    # seven-base set for < 2^64.
    if n < 4294967296:
        bases = (61, 7, 2)
    elif n < 2152302898747:
        bases = (11, 7, 5, 3, 2)
    else:
        bases = BASES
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


def rho(n):
    """One nontrivial factor of composite odd n, Brent cycle search."""
    for c in (1, 2, 3, 5, 7, 11, 13, 17, 19, 23, 29, 31):
        y = c + 2
        r = 1
        q = 1
        g = 1
        x = ys = 0
        while g == 1 and r <= 1 << 21:
            x = y
            for _ in range(r):
                y = (y * y + c) % n
            k = 0
            while k < r and g == 1:
                ys = y
                for _ in range(128 if r - k > 128 else r - k):
                    y = (y * y + c) % n
                    q = q * (x - y) % n
                g = gcd(q, n)
                k += 128
            r <<= 1
        if g == n:
            g = 1
            steps = 0
            while g == 1 and steps <= 1 << 21:
                ys = (ys * ys + c) % n
                g = gcd(x - ys, n)
                steps += 1
        if 1 < g < n:
            return g
    raise ArithmeticError("rho failed")  # unreachable for n < 2^62 in practice


def factorize(n, out):
    """Add the prime factorization of n into dict out."""
    if n == 1:
        return
    e = (n & -n).bit_length() - 1
    if e:
        out[2] = out.get(2, 0) + e
        n >>= e
        if n == 1:
            return
    g = gcd(n, PRIMORIAL)
    if g > 1:
        gg = g
        for p in PRIMES:
            if p * p > gg:
                break
            if gg % p == 0:
                e = 0
                while n % p == 0:
                    n //= p
                    e += 1
                out[p] = out.get(p, 0) + e
                while gg % p == 0:
                    gg //= p
                if gg == 1:
                    break
        if gg > 1:  # one distinct small prime left in the gcd
            e = 0
            while n % gg == 0:
                n //= gg
                e += 1
            out[gg] = out.get(gg, 0) + e
        if n == 1:
            return
    # No prime factor below 1000 remains, so a remainder under 1009^2
    # cannot be composite.
    if n < 1018081 or is_prime(n):
        out[n] = out.get(n, 0) + 1
        return
    r = isqrt(n)
    if r * r == n:
        sub = {}
        factorize(r, sub)
        for p, e in sub.items():
            out[p] = out.get(p, 0) + 2 * e
        return
    d = rho(n)
    factorize(d, out)
    factorize(n // d, out)


_cache = {}


def sigma(x):
    v = _cache.get(x)
    if v is None:
        fac = {}
        factorize(x, fac)
        v = 1
        for p, e in fac.items():
            v *= (p ** (e + 1) - 1) // (p - 1)
        _cache[x] = v
    return v


def main():
    in_dir = os.environ.get("MAKEFUN_INPUT_DIR", "/input")
    out_dir = os.environ.get("MAKEFUN_OUTPUT_DIR", "/output")
    name = next(f for f in os.listdir(in_dir) if f.endswith(".in"))
    with open(os.path.join(in_dir, name), "rb") as fh:
        nums = list(map(int, fh.read().split()))
    xs = nums[1:1 + nums[0]]
    text = "\n".join(map(str, map(sigma, xs))) + "\n"
    out_name = name[:-3] + ".out"
    with open(os.path.join(out_dir, out_name), "w") as fh:
        fh.write(text)


if __name__ == "__main__":
    main()
