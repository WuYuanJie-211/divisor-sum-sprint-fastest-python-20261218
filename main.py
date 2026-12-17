"""Divisor Sum Sprint: sum of all positive divisors for up to 128 integers < 2^62.

Reads /input/<id>.in (N, then N lines each holding one X) and writes
/output/<id>.out (one divisor sum per line).  MAKEFUN_INPUT_DIR /
MAKEFUN_OUTPUT_DIR stand in for the mounts outside the grader container;
with no .in file present the program falls back to stdin/stdout.

Method: trial division by the primes up to 1000, deterministic
Miller-Rabin for 64-bit integers, perfect square/cube shortcuts,
Brent's Pollard rho with batched gcd, then the multiplicative
divisor-sum formula.  Results are cached per distinct X.
"""

import os
import sys
from math import gcd, isqrt

# Deterministic Miller-Rabin bases for n < 2^64.
_BASES = (2, 325, 9375, 28178, 450775, 9780504, 1795265022)


def _small_primes(limit=1000):
    sieve = bytearray(b"\x01") * (limit + 1)
    sieve[0:2] = b"\x00\x00"
    for i in range(2, int(limit ** 0.5) + 1):
        if sieve[i]:
            step = i
            start = i * i
            sieve[start:limit + 1:step] = b"\x00" * ((limit - start) // step + 1)
    return [i for i in range(limit + 1) if sieve[i]]


_SMALL = _small_primes()


def _mr(n):
    """Deterministic Miller-Rabin for n < 2^64.

    Callers trial-divide first, so n here is odd and has no prime factor
    up to 1000; the small guards keep the test correct for any n anyway.
    """
    if n < 2:
        return False
    if n % 2 == 0:
        return n == 2
    d = n - 1
    s = (d & -d).bit_length() - 1
    d >>= s
    for a in _BASES:
        a %= n
        if a == 0:
            continue
        x = pow(a, d, n)
        if x == 1 or x == n - 1:
            continue
        for _ in range(s - 1):
            x = (x * x) % n
            if x == n - 1:
                break
        else:
            return False
    return True


def _rho(n):
    """Return a nontrivial factor of composite n (Brent, batched gcd)."""
    if n % 2 == 0:
        return 2
    c = 1
    while True:
        y = 2
        r = 1
        q = 1
        g = 1
        m = 128
        ys = y
        x = y
        while g == 1:
            x = y
            for _ in range(r):
                y = (y * y + c) % n
            k = 0
            while k < r and g == 1:
                ys = y
                lim = m if m < r - k else r - k
                for _ in range(lim):
                    y = (y * y + c) % n
                    q = (q * (x - y)) % n
                g = gcd(q, n)
                k += m
            r <<= 1
            if r > 1 << 22:
                # Pathological polynomial for this n; abandon it and
                # restart the search with the next one.
                g = 0
                break
        if g == 0:
            c += 1
            continue
        if g == n:
            g = 1
            while g == 1:
                ys = (ys * ys + c) % n
                g = gcd(x - ys, n)
            if g == n:
                c += 1
                continue
        return g


def _cube_root(n):
    """Return r with r**3 == n, or 0 when n is not a perfect cube."""
    r = round(n ** (1.0 / 3.0))
    for cand in (r - 1, r, r + 1):
        if cand > 1 and cand * cand * cand == n:
            return cand
    return 0


def _factor_into(n, out):
    """Add the prime factorisation of n to dict out (prime -> exponent).

    n has no prime factor up to 1000 (the caller trial-divided), and
    neither does anything split off it, so Miller-Rabin runs directly.
    Perfect squares and cubes are peeled off with root checks before
    Pollard rho: a squared 31-bit prime would otherwise cost a full
    rho search, and root checks cost almost nothing.
    """
    stack = [n]
    while stack:
        v = stack.pop()
        if v == 1:
            continue
        if _mr(v):
            out[v] = out.get(v, 0) + 1
            continue
        r = isqrt(v)
        if r * r == v:
            stack.append(r)
            stack.append(r)
            continue
        r = _cube_root(v)
        if r:
            stack.append(r)
            stack.append(r)
            stack.append(r)
            continue
        d = _rho(v)
        stack.append(d)
        stack.append(v // d)


_CACHE = {}


def sigma(x):
    """Sum of all positive divisors of x."""
    if x <= 1:
        return 1
    cached = _CACHE.get(x)
    if cached is not None:
        return cached
    fac = {}
    n = x
    for p in _SMALL:
        if p * p > n:
            break
        if n % p == 0:
            e = 0
            while n % p == 0:
                n //= p
                e += 1
            fac[p] = e
            if n == 1:
                break
    if n > 1:
        _factor_into(n, fac)
    total = 1
    for p, e in fac.items():
        total *= (pow(p, e + 1) - 1) // (p - 1)
    _CACHE[x] = total
    return total


def solve_bytes(data):
    tokens = data.split()
    if not tokens:
        return b""
    count = int(tokens[0])
    xs = [int(t) for t in tokens[1:1 + count]]
    lines = [str(sigma(x)) for x in xs]
    return ("\n".join(lines) + "\n").encode()


def main():
    in_dir = os.environ.get("MAKEFUN_INPUT_DIR", "/input")
    out_dir = os.environ.get("MAKEFUN_OUTPUT_DIR", "/output")
    try:
        names = os.listdir(in_dir)
    except OSError:
        names = []
    inputs = [name for name in names if name.endswith(".in")]
    if inputs:
        try:
            os.makedirs(out_dir, exist_ok=True)
        except OSError:
            pass
        for name in inputs:
            with open(os.path.join(in_dir, name), "rb") as fh:
                data = fh.read()
            out_path = os.path.join(out_dir, name[:-3] + ".out")
            with open(out_path, "wb") as fh:
                fh.write(solve_bytes(data))
    else:
        sys.stdout.buffer.write(solve_bytes(sys.stdin.buffer.read()))


if __name__ == "__main__":
    main()
