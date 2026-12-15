"""Fast prime factorisation for up to 128 integers below 2^62.

Strategy, tuned for CPython where big-int primitives run in C and
Python-level loops are the scarce resource:

* one gcd against the primorial of the primes up to 1000 strips every
  small factor (extracting them from the gcd, which shrinks to 1 as
  soon as the small part is accounted for);
* a deterministic Miller-Rabin test decides primality -- small prime
  bases with published thresholds for smaller inputs, and the known
  seven-base set that decides every integer below 2^64 for the rest,
  so strong pseudoprimes and Carmichael numbers are still caught;
* perfect squares and cubes are split with integer roots instead of
  sending them to rho;
* what remains is split with Pollard's rho using Brent's cycle
  search, accumulating the product of differences and taking a gcd
  only once per batch of 128 steps; if rho's first blocks find
  nothing (so the smallest factor is probably large), a segmented
  Pollard p-1 stage runs in between -- exponentiating by lcm(1..B)
  for B = 2000, then 8000, is a few C-level pow calls and splits
  the number whenever some prime factor p has p - 1 smooth, which
  is common enough at these sizes to beat continuing rho blindly.

Everything is deterministic: fixed polynomial constants, fixed start
values, no randomness anywhere.
"""

import os
from itertools import compress
from math import gcd, isqrt, prod


def _primes_upto(limit):
    sieve = bytearray(b"\x01") * (limit + 1)
    sieve[0:2] = b"\x00\x00"
    root = isqrt(limit)
    for i in range(2, root + 1):
        if sieve[i]:
            step = i
            start = i * i
            sieve[start::step] = b"\x00" * ((limit - start) // step + 1)
    return list(compress(range(limit + 1), sieve))


_ALL_PRIMES = _primes_upto(8000)
_SMALL_PRIMES = _ALL_PRIMES[:168]  # the primes up to 1000
_PRIMORIAL = prod(_SMALL_PRIMES)


def _lcm_ratio(lo, hi):
    """lcm(1..hi) // lcm(1..lo), as a product of prime powers."""
    parts = []
    for p in _ALL_PRIMES:
        if p > hi:
            break
        power_hi = p
        while power_hi * p <= hi:
            power_hi *= p
        power_lo = 1
        while power_lo * p <= lo:
            power_lo *= p
        if power_hi > power_lo:
            parts.append(power_hi // power_lo)
    return prod(parts)


# Segmented Pollard p-1 exponents: first raise to lcm(1..2000), and
# only if that fails multiply the exponent up to lcm(1..8000).  The
# cumulative exponents are kept so another base can be tried when
# the first base collapses modulo every factor at once.
_PM1_CHUNKS = (_lcm_ratio(1, 2000), _lcm_ratio(2000, 8000))
_PM1_CUMULATIVE = (_PM1_CHUNKS[0], _PM1_CHUNKS[0] * _PM1_CHUNKS[1])


def _is_prime(n):
    """Deterministic Miller-Rabin for n < 2^64 (n odd, not divisible
    by any prime up to 1000 unless n itself is such a prime)."""
    if n < 2:
        return False
    # Write n - 1 = d * 2**s with d odd.
    d = n - 1
    s = (d & -d).bit_length() - 1
    d >>= s
    if n < 2152302898747:
        if n < 2047:
            bases = (2,)
        elif n < 1373653:
            bases = (2, 3)
        elif n < 9080191:
            bases = (31, 73)
        elif n < 25326001:
            bases = (2, 3, 5)
        elif n < 3215031751:
            bases = (2, 3, 5, 7)
        elif n < 4759123141:
            bases = (2, 7, 61)
        else:
            bases = (2, 3, 5, 7, 11)
    elif n < 3474749660383:
        bases = (2, 3, 5, 7, 11, 13)
    elif n < 341550071728321:
        bases = (2, 3, 5, 7, 11, 13, 17)
    else:
        # Seven bases known to decide every n below 2**64.
        bases = (2, 325, 9375, 28178, 450775, 9780504, 1795265022)
    nm1 = n - 1
    for a in bases:
        a %= n
        if a == 0:
            continue
        x = pow(a, d, n)
        if x == 1 or x == nm1:
            continue
        for _ in range(s - 1):
            x = x * x % n
            if x == nm1:
                break
        else:
            return False
    return True


def _p_minus_one_step(n, a, stage):
    """One segmented Pollard p-1 stage: raise a to the stage's chunk
    exponent and test gcd(a - 1, n).  Returns (factor or None, the
    new a, whether base 2 collapsed modulo every factor).  The
    cheap first stage runs early in rho's walk; the pricier second
    stage is held back until rho has run long enough that the
    smallest factor is probably large, because for a mid-sized
    factor finishing rho is cheaper than the second exponent."""
    a = pow(a, _PM1_CHUNKS[stage], n)
    g = gcd(a - 1, n)
    if 1 < g < n:
        return g, a, False
    if g == n:
        # Base 2 collapsed modulo every factor; another base with
        # the same cumulative exponent may collapse modulo only some.
        for base in (3, 5):
            g = gcd(pow(base, _PM1_CUMULATIVE[stage], n) - 1, n)
            if 1 < g < n:
                return g, a, True
        return None, a, True
    return None, a, False


def _pollard_brent(n):
    """Return a nontrivial factor of the odd composite n."""
    if n % 2 == 0:
        return 2
    pm1_stage = 0
    pm1_a = 2
    for c in (1, 2, 3, 5, 7, 11, 13, 17, 19, 23):
        y = 2
        r = 1
        q = 1
        g = 1
        ys = y
        x = y
        while g == 1:
            if pm1_stage < 2 and n.bit_length() > 48 and (
                (pm1_stage == 0 and r > 1024)
                or (pm1_stage == 1 and r > 8192)
            ):
                # Rho's blocks so far found nothing, so the smallest
                # factor is probably large; p-1 gets its chance
                # before rho settles in for the long walk.  The
                # Brent state (y, r, q) resumes untouched after.
                d, pm1_a, collapsed = _p_minus_one_step(n, pm1_a, pm1_stage)
                pm1_stage = 2 if collapsed else pm1_stage + 1
                if d is not None:
                    return d
            x = y
            for _ in range(r // 4):
                y = (y * y + c) % n
                y = (y * y + c) % n
                y = (y * y + c) % n
                y = (y * y + c) % n
            for _ in range(r % 4):
                y = (y * y + c) % n
            k = 0
            while k < r and g == 1:
                ys = y
                batch = r - k
                if batch > 128:
                    batch = 128
                # Accumulate the difference product four steps at a
                # time, reducing modulo n only on the fourth: the
                # unreduced product stays under ~310 bits, and the
                # saved reductions are worth more than the wider
                # multiplications cost.
                for _ in range(batch // 4):
                    y = (y * y + c) % n
                    q *= x - y
                    y = (y * y + c) % n
                    q *= x - y
                    y = (y * y + c) % n
                    q *= x - y
                    y = (y * y + c) % n
                    q = q * (x - y) % n
                for _ in range(batch % 4):
                    y = (y * y + c) % n
                    q = q * (x - y) % n
                g = gcd(q, n)
                k += batch
            r <<= 1
        if g == n:
            # The batch caught both factors at once; walk it again
            # one step at a time to separate them.
            g = 1
            while g == 1:
                ys = (ys * ys + c) % n
                g = gcd(x - ys, n)
            if g == n:
                continue
        return g
    return n


def _factor_rest(n, out):
    """Append the prime factors of n (coprime to every prime up to
    1000, or 1) to out, in no particular order."""
    stack = [n]
    while stack:
        m = stack.pop()
        if m == 1:
            continue
        if _is_prime(m):
            out.append(m)
            continue
        root = isqrt(m)
        if root * root == m:
            stack.append(root)
            stack.append(root)
            continue
        # Cube check: float cube root is within a couple of units
        # for m < 2**62, and every candidate is verified exactly.
        approx = round(m ** (1.0 / 3.0))
        for cand in (approx - 2, approx - 1, approx, approx + 1, approx + 2):
            if cand > 1 and cand * cand * cand == m:
                stack.append(cand)
                stack.append(cand)
                stack.append(cand)
                break
        else:
            d = _pollard_brent(m)
            stack.append(d)
            stack.append(m // d)


def factorize(n):
    """Prime factors of n in non-decreasing order, with multiplicity."""
    if n < 2:
        return []
    out = []
    g = gcd(n, _PRIMORIAL)
    if g > 1:
        for p in _SMALL_PRIMES:
            if g == 1:
                break
            if g % p == 0:
                while n % p == 0:
                    out.append(p)
                    n //= p
                while g % p == 0:
                    g //= p
        if n == 1:
            return out
    _factor_rest(n, out)
    out.sort()
    return out


def main():
    in_dir = os.environ.get("MAKEFUN_INPUT_DIR") or "/input"
    out_dir = os.environ.get("MAKEFUN_OUTPUT_DIR") or "/output"
    name = None
    for entry in sorted(os.listdir(in_dir)):
        if entry.endswith(".in"):
            name = entry
            break
    with open(os.path.join(in_dir, name), "rb") as fh:
        data = fh.read()
    numbers = list(map(int, data.split()))
    count = numbers[0] if numbers else 0
    values = numbers[1:1 + count]
    cache = {}
    lines = []
    for value in values:
        line = cache.get(value)
        if line is None:
            line = " ".join(map(str, factorize(value)))
            cache[value] = line
        lines.append(line)
    os.makedirs(out_dir, exist_ok=True)
    out_path = os.path.join(out_dir, name[:-3] + ".out")
    with open(out_path, "w", encoding="ascii", newline="\n") as fh:
        fh.write("\n".join(lines))
        if lines:
            fh.write("\n")
    os.chmod(out_path, 0o644)


if __name__ == "__main__":
    main()
