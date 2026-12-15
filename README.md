# Crack 128 Big Numbers: Fastest Python Factorer

![make.fun](https://make.fun/badge/u-bryanphan-crack-128-big-numbers-fastest-python-7c7273eb.svg)
![rank](https://make.fun/badge/u-bryanphan-crack-128-big-numbers-fastest-python-7c7273eb/muherilobak-web/crack-128-fastest-factorer/rank.svg)
![reward](https://make.fun/badge/u-bryanphan-crack-128-big-numbers-fastest-python-7c7273eb/muherilobak-web/crack-128-fastest-factorer/reward.svg)

Entry for the [make.fun](https://make.fun/c/u-bryanphan-crack-128-big-numbers-fastest-python-7c7273eb)
competition "Crack 128 Big Numbers: Fastest Python Factorer".

`main.py` reads the single `<id>.in` file from the input directory
(`MAKEFUN_INPUT_DIR`, default `/input`): a count N (1 to 128) followed
by N integers, each between 2 and 2^62 - 1. It writes `<id>.out` to
the output directory (`MAKEFUN_OUTPUT_DIR`, default `/output`) with
one line per integer holding its prime factors in non-decreasing
order, each repeated as often as it divides the number, separated by
single spaces.

## How it works

The program is tuned for CPython, where big-integer primitives run in
C and Python-level loops are the scarce resource:

- One gcd against the primorial of the primes up to 1000 strips every
  small factor; the factors are extracted from the gcd itself, which
  shrinks to 1 as soon as the small part is accounted for.
- Primality is decided by a deterministic Miller-Rabin test: small
  prime bases with published thresholds for smaller inputs, and the
  seven-base set known to decide every integer below 2^64 for the
  rest, so strong pseudoprimes and Carmichael numbers are caught.
- Perfect squares and cubes are split with exact integer roots
  instead of being sent to rho.
- Remaining composites are split with Pollard's rho using Brent's
  cycle search, accumulating the product of differences and taking a
  gcd only once per batch of 128 steps. If rho's early blocks find
  nothing, a segmented Pollard p-1 stage (exponent lcm(1..2000),
  later lcm(1..8000), both single C-level `pow` calls) gets its
  chance before rho settles in for the long walk.
- Repeated inputs are answered from a cache. Everything is
  deterministic: fixed polynomial constants and start values, no
  randomness anywhere, so two runs write identical bytes.

## License

MIT. See [LICENSE](LICENSE).
