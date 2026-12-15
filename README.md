# Crack 128 — Fastest Python Factorer

[![make.fun](https://make.fun/badge/u-bryanphan-crack-128-big-numbers-fastest-python-7c7273eb.svg)](https://make.fun/bounty/u-bryanphan-crack-128-big-numbers-fastest-python-7c7273eb)
[![rank](https://make.fun/badge/u-bryanphan-crack-128-big-numbers-fastest-python-7c7273eb/muherilobak-web/crack-128-fastest-factorer/rank.svg)](https://make.fun/bounty/u-bryanphan-crack-128-big-numbers-fastest-python-7c7273eb)
[![reward](https://make.fun/badge/u-bryanphan-crack-128-big-numbers-fastest-python-7c7273eb/muherilobak-web/crack-128-fastest-factorer/reward.svg)](https://make.fun/bounty/u-bryanphan-crack-128-big-numbers-fastest-python-7c7273eb)

Factors up to 128 integers below 2^62 into sorted prime factors, as
fast as pure Python allows. Small factors come out through a single
primorial gcd; primality is exact via deterministic Miller-Rabin
bases valid below 2^64, so pseudoprimes and Carmichael numbers are
never mistaken for primes. Large composites get a short resumable
Brent Pollard-rho screen, then a batched Pollard p-1 stage that
advances the hardest survivors together with one C-coded modular
exponentiation modulo their product, and finally Brent rho with
batch gcd to completion. Square and cube checks dispose of prime
powers instantly, duplicate inputs are factored once, and all I/O is
a single read and a single write.

Run with `python3 -P -s main.py`; it reads the `.in` file from
`MAKEFUN_INPUT_DIR` (or `/input`) and writes the matching `.out`
file to `MAKEFUN_OUTPUT_DIR` (or `/output`).
