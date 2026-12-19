"""Divisor Sum Sprint: sum of all positive divisors for up to 128 integers < 2^62.

Reads /input/<id>.in (N, then N lines each holding one X) and writes
/output/<id>.out (one divisor sum per line).  MAKEFUN_INPUT_DIR /
MAKEFUN_OUTPUT_DIR stand in for the mounts outside the grader container;
with no .in file present the program falls back to stdin/stdout.

Method: one gcd against the product of the primes up to 10000 strips
every small factor at once (the primes dividing the gcd are then read
off directly), a remainder of at most 10000**2 is prime outright, and
larger remainders go through deterministic Miller-Rabin for 64-bit
integers, perfect square/cube shortcuts, and Brent's Pollard rho whose
batched gcd folds eight steps per modular reduction.  The divisor sum
is built multiplicatively from the factorisation and cached per
distinct X and per distinct remainder.
"""

import os
import sys
from math import gcd, isqrt


def _primes(limit=10000):
    n = (limit + 1) // 2
    bs = bytearray(b"\x01") * n
    bs[0] = 0
    i = 3
    while i * i <= limit:
        if bs[i // 2]:
            start = i * i // 2
            bs[start::i] = b"\x00" * ((n - 1 - start) // i + 1)
        i += 2
    return [2] + [2 * i + 1 for i in range(1, n) if bs[i]]


_P = _primes()
_PALL = 1
for _p in _P:
    _PALL *= _p

# Deterministic Miller-Rabin bases for n < 2^64.
_BASES = (2, 325, 9375, 28178, 450775, 9780504, 1795265022)


def _mr(n):
    """Deterministic Miller-Rabin for n < 2^64 (n odd, no factor <= 10000)."""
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
    _gcd = gcd
    c = 1
    while True:
        y = 2
        r = 1
        g = 1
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
                lim = 256 if r - k > 256 else r - k
                full = lim // 8
                for _ in range(full):
                    y = (y * y + c) % n
                    q *= x - y
                    y = (y * y + c) % n
                    q *= x - y
                    y = (y * y + c) % n
                    q *= x - y
                    y = (y * y + c) % n
                    q *= x - y
                    y = (y * y + c) % n
                    q *= x - y
                    y = (y * y + c) % n
                    q *= x - y
                    y = (y * y + c) % n
                    q *= x - y
                    y = (y * y + c) % n
                    q *= x - y
                    q %= n
                for _ in range(lim - full * 8):
                    y = (y * y + c) % n
                    q *= x - y
                g = _gcd(q, n)
                k += 256
            r <<= 1
        if g == n:
            g = 1
            while g == 1:
                ys = (ys * ys + c) % n
                g = _gcd(x - ys, n)
            if g == n:
                c += 1
                continue
        return g


def _cbrt(n):
    """Integer cube root of n (exact; caller checks r**3 == n)."""
    r = round(n ** (1.0 / 3.0))
    while r * r * r > n:
        r -= 1
    while (r + 1) * (r + 1) * (r + 1) <= n:
        r += 1
    return r


def _factor(n, fac):
    """Add the factorisation of n to fac.  n has no prime factor <= 10000."""
    stack = [n]
    while stack:
        v = stack.pop()
        if v == 1:
            continue
        if v <= 100000000:
            fac[v] = fac.get(v, 0) + 1
            continue
        r = isqrt(v)
        if r * r == v:
            stack.append(r)
            stack.append(r)
            continue
        if _mr(v):
            fac[v] = fac.get(v, 0) + 1
            continue
        r = _cbrt(v)
        if r * r * r == v:
            stack.append(r)
            stack.append(r)
            stack.append(r)
            continue
        d = _rho(v)
        stack.append(d)
        stack.append(v // d)


_CACHE = {}
_FCACHE = {}


def sigma(x):
    """Sum of all positive divisors of x."""
    if x <= 1:
        return 1
    cached = _CACHE.get(x)
    if cached is not None:
        return cached
    fac = {}
    n = x
    g = gcd(n, _PALL)
    if g > 1:
        gg = g
        for p in _P:
            if p * p > gg:
                break
            if gg % p == 0:
                e = 0
                while n % p == 0:
                    n //= p
                    e += 1
                fac[p] = e
                while gg % p == 0:
                    gg //= p
                if gg == 1:
                    break
        if gg > 1:
            e = 0
            while n % gg == 0:
                n //= gg
                e += 1
            fac[gg] = e
    if n > 1:
        rest = _FCACHE.get(n)
        if rest is None:
            rest = {}
            _factor(n, rest)
            _FCACHE[n] = rest
        fac.update(rest)
    total = 1
    for p, e in fac.items():
        if e == 1:
            total *= p + 1
        elif e == 2:
            total *= p * p + p + 1
        else:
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
            try:
                os.chmod(out_path, 0o644)
            except OSError:
                pass
    else:
        sys.stdout.buffer.write(solve_bytes(sys.stdin.buffer.read()))


if __name__ == "__main__":
    main()
