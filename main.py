"""Divisor Sum Sprint: sigma(X) for up to 128 integers below 2**62.

Strategy, tuned for CPU time in pure Python 3.13:
  * strip every prime factor <= 97 with one gcd against their primorial
    (a single C-level gcd replaces twenty-five trial divisions);
  * deterministic Miller-Rabin for < 2**64 (the known seven bases), with
    smaller proven base sets for smaller inputs, so primes exit fast;
  * perfect squares and cubes are recognised exactly and factored through
    their root with scaled exponents (prime powers never reach rho);
  * everything else is split with Pollard's rho in Brent's form, batching
    256 steps per gcd, unrolling the inner loop and deferring the product
    reduction to every eighth step, retrying with a fresh polynomial
    constant whenever a cycle closes without a factor;
  * if rho is still searching at r = 2048 on a large composite, the small
    factor is probably large, so Pollard's p-1 method gets a staged
    try (smoothness bounds 500, 2000, 5000): its exponentiation is the
    built-in pow, running in C, and it splits a good share of such
    semiprimes for a fraction of rho's remaining cost.  Rho then resumes
    exactly where it left off if p-1 finds nothing.
Sigma is then the exact product over prime powers of (p**(e+1)-1)//(p-1).
"""

from math import gcd, isqrt
from os import listdir
import sys

SMALL = (2, 3, 5, 7, 11, 13, 17, 19, 23, 29, 31, 37, 41, 43, 47, 53, 59,
         61, 67, 71, 73, 79, 83, 89, 97)
PRIMORIAL = (2 * 3 * 5 * 7 * 11 * 13 * 17 * 19 * 23 * 29 * 31 * 37 * 41 * 43
             * 47 * 53 * 59 * 61 * 67 * 71 * 73 * 79 * 83 * 89 * 97)
_PM1 = None  # staged p-1 exponents, built lazily on first hard composite


def is_prime(n):
    """Deterministic for n < 2**64; n is coprime to every prime <= 97."""
    if n < 4759123141:
        bases = (2, 7, 61)
    elif n < 2152302898747:
        bases = (2, 3, 5, 7, 11)
    elif n < 341550071728321:
        bases = (2, 3, 5, 7, 11, 13, 17)
    else:
        bases = (2, 325, 9375, 28178, 450775, 9780504, 1795265022)
    d = n - 1
    s = (d & -d).bit_length() - 1
    d >>= s
    nm1 = n - 1
    for a in bases:
        if a >= n:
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


def p_minus_1(n):
    """Staged Pollard p-1: a factor of n, or None.  Built-in pow does the
    exponentiations in C; each stage raises the smoothness bound, reusing
    the previous stage's value, and stops as soon as a factor splits off."""
    global _PM1
    if _PM1 is None:
        bound = 5000
        sieve = bytearray(b"\x01") * (bound + 1)
        sieve[0:2] = b"\x00\x00"
        for i in range(2, isqrt(bound) + 1):
            if sieve[i]:
                sieve[i * i::i] = b"\x00" * len(sieve[i * i::i])
        primes = [i for i in range(bound + 1) if sieve[i]]
        totals = []
        for limit in (500, 2000, 5000):
            total = 1
            for p in primes:
                if p > limit:
                    break
                power = p
                while power * p <= limit:
                    power *= p
                total *= power
            totals.append(total)
        _PM1 = (totals[0], totals[1] // totals[0],
                totals[2] // totals[1], totals[2])
    a = 2
    for exponent in _PM1[:3]:
        a = pow(a, exponent, n)
        g = gcd(a - 1, n)
        if 1 < g < n:
            return g
        if g == n:
            break
    else:
        return None
    # Both factors split off together: another base may separate them.
    for base in (3, 5):
        g = gcd(pow(base, _PM1[3], n) - 1, n)
        if 1 < g < n:
            return g
    return None


def pollard(n):
    """One nontrivial factor of composite n, via Brent's cycle search."""
    c = 1
    tried_pm1 = False
    while True:
        y = 2
        r = 1
        q = 1
        g = 1
        x = ys = 0
        while g == 1:
            if r == 2048 and not tried_pm1 and n.bit_length() >= 53:
                tried_pm1 = True
                factor = p_minus_1(n)
                if factor is not None:
                    return factor
            x = y
            # Advance y by r steps (unrolled; r is a power of two).
            i = r
            while i >= 8:
                y = (y * y + c) % n
                y = (y * y + c) % n
                y = (y * y + c) % n
                y = (y * y + c) % n
                y = (y * y + c) % n
                y = (y * y + c) % n
                y = (y * y + c) % n
                y = (y * y + c) % n
                i -= 8
            while i:
                y = (y * y + c) % n
                i -= 1
            k = 0
            while k < r and g == 1:
                ys = y
                lim = r - k
                if lim > 256:
                    lim = 256
                i = lim
                while i >= 8:
                    # q is reduced only every eighth step: the deferred
                    # product stays below n**9, and seven modular
                    # reductions per block are saved.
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
                    q = q * (x - y) % n
                    i -= 8
                while i:
                    y = (y * y + c) % n
                    q = q * (x - y) % n
                    i -= 1
                g = gcd(q, n)
                k += 256
            r <<= 1
        if g == n:
            # The batch caught both factors (or a zero difference): replay
            # the last batch one step at a time to isolate a single factor.
            g = 1
            while g == 1:
                ys = (ys * ys + c) % n
                g = gcd(x - ys, n)
        if g != n:
            return g
        c += 1  # cycle closed with no factor: try the next polynomial


def factor_into(n, mult, factors):
    """Add the prime factorisation of n, exponents scaled by mult."""
    if n == 1:
        return
    if is_prime(n):
        factors[n] = factors.get(n, 0) + mult
        return
    r = isqrt(n)
    if r * r == n:
        factor_into(r, mult * 2, factors)
        return
    # A float cube root is only a hint; the cube itself is checked exactly
    # for the root and its neighbours, so a near miss can never slip in.
    r = round(n ** (1.0 / 3.0))
    for cand in (r - 1, r, r + 1):
        if cand > 1 and cand * cand * cand == n:
            factor_into(cand, mult * 3, factors)
            return
    d = pollard(n)
    factor_into(d, mult, factors)
    factor_into(n // d, mult, factors)


def sigma(x):
    factors = {}
    rem = x
    g = gcd(rem, PRIMORIAL)
    if g > 1:
        for p in SMALL:
            if g % p == 0:
                e = 0
                while rem % p == 0:
                    rem //= p
                    e += 1
                factors[p] = e
                g //= p
                if g == 1 or rem == 1:
                    break
    if rem > 1:
        factor_into(rem, 1, factors)
    total = 1
    for p, e in factors.items():
        if e == 1:
            total *= p + 1
        else:
            total *= (p ** (e + 1) - 1) // (p - 1)
    return total


def main():
    try:
        name = listdir("/input")[0]
    except OSError:
        data = sys.stdin.buffer.read().split()
        out = sys.stdout.buffer
    else:
        with open("/input/" + name, "rb") as fh:
            data = fh.read().split()
        out = open("/output/" + (name[:-3] + ".out" if name.endswith(".in")
                                  else name + ".out"), "wb")
    nums = list(map(int, data))
    cache = {}
    answers = []
    for x in nums[1:1 + nums[0]] if nums else []:
        ans = cache.get(x)
        if ans is None:
            ans = cache[x] = sigma(x)
        answers.append(str(ans))
    out.write(("\n".join(answers) + "\n").encode())


if __name__ == "__main__":
    main()
