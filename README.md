# Divisor Sum Sprint: Fastest Python

[![make.fun competition](https://make.fun/badge/u-anhtan7d123-divisor-sum-sprint-fastest-python-8aa5ebf3.svg)](https://make.fun/bounty/u-anhtan7d123-divisor-sum-sprint-fastest-python-8aa5ebf3)
[![rank](https://make.fun/badge/u-anhtan7d123-divisor-sum-sprint-fastest-python-8aa5ebf3/WuYuanJie-211/divisor-sum-sprint-fastest-python-20261218/rank.svg)](https://make.fun/bounty/u-anhtan7d123-divisor-sum-sprint-fastest-python-8aa5ebf3)
[![reward](https://make.fun/badge/u-anhtan7d123-divisor-sum-sprint-fastest-python-8aa5ebf3/WuYuanJie-211/divisor-sum-sprint-fastest-python-20261218/reward.svg)](https://make.fun/bounty/u-anhtan7d123-divisor-sum-sprint-fastest-python-8aa5ebf3)

A Python 3.13 program that prints the sum of all positive divisors for up to
128 integers below 2^62.

## How it works

`main.py` reads the case file `/input/<id>.in` (first line `N`, then `N`
lines each holding one `X`) and writes one divisor sum per line to
`/output/<id>.out`. Outside the grader container, `MAKEFUN_INPUT_DIR` and
`MAKEFUN_OUTPUT_DIR` stand in for those mounts, and with no `.in` file
present it falls back to standard input and output.

Each `X` is factored and the divisor sum is built from the factorisation
with the multiplicative formula. Factoring combines:

- trial division by every prime up to 1000, which strips smooth parts;
- deterministic Miller–Rabin primality testing for 64-bit integers, so
  primes finish immediately;
- perfect-square and perfect-cube shortcuts, so prime powers skip the
  search entirely;
- Brent's variant of Pollard's rho with batched gcd for the hard
  semiprimes that remain.

Divisor sums are cached per distinct `X`, so a repeated value costs one
dictionary lookup.

## Running it

```sh
mkdir -p /tmp/in /tmp/out
cp case.in /tmp/in/case.in
MAKEFUN_INPUT_DIR=/tmp/in MAKEFUN_OUTPUT_DIR=/tmp/out python3 main.py
cat /tmp/out/case.out
```

Standard library only; no installation step.
