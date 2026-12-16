"""Sum of divisors for up to 128 integers below 2**62.

Reads the single case file from $MAKEFUN_INPUT_DIR (default /input)
and writes the answers to the matching file in $MAKEFUN_OUTPUT_DIR
(default /output), one exact integer per line.

Factorisation strategy, cheapest test first:

* one gcd against the product of the primes up to 47 strips every
  small factor of a smooth number in a single C call;
* a deterministic Miller-Rabin test whose base set is tiered by size
  (three bases below 2**32, five below 2.2e12, six below 3.5e12, and
  the seven bases known to decide every integer below 2**64 above
  that) recognises primes, which need no further work;
* perfect squares and cubes are split with an exact integer root,
  so a squared prime near 2**31 never reaches Pollard's rho;
* a composite remainder is screened against the primes from 53 to
  1000 packed into primorial chunks, one gcd per chunk, and a few
  Fermat steps catch a product of two very close primes;
* what is left goes to Pollard's rho in Brent's form, with the inner
  loops unrolled eight ways and the difference product reduced only
  once per eight steps.  The polynomial and start are seeded from
  the number itself, so no single planted constant can stall it.
  If rho has run long enough that the smallest factor must be
  large, a Pollard p-1 stage (two smoothness bounds, both evaluated
  with the C implementation of pow) gets one chance to split the
  number before rho resumes where it left off.

Repeated inputs are answered from a cache.  Everything is exact
integer arithmetic; divisor sums may pass 2**64.
"""

from math import gcd, isqrt
from os import environ, listdir

# Primes up to 47 and their product, for the first screening gcd.
SMALL = (2, 3, 5, 7, 11, 13, 17, 19, 23, 29, 31, 37, 41, 43, 47)
SMALL_PROD = 2 * 3 * 5 * 7 * 11 * 13 * 17 * 19 * 23 * 29 * 31 * 37 * 41 * 43 * 47

_chunks = None  # primorial chunks covering the primes 53..1000
_pm1 = None  # (lcm(1..800), lcm(1..2500) // lcm(1..800))


def is_prime(m):
    """Deterministic Miller-Rabin; m > 47 with no prime factor <= 47."""
    if m < 2047:
        bases = (2,)
    elif m < 1373653:
        bases = (2, 3)
    elif m < 25326001:
        bases = (2, 3, 5)
    elif m < 4294967296:
        bases = (2, 7, 61)
    elif m < 2152302898747:
        bases = (2, 3, 5, 7, 11)
    elif m < 3474749660383:
        bases = (2, 3, 5, 7, 11, 13)
    else:
        # Decides every integer below 2**64.
        bases = (2, 325, 9375, 28178, 450775, 9780504, 1795265022)
    d = m - 1
    s = (d & -d).bit_length() - 1
    d >>= s
    for a in bases:
        if a == m:
            continue
        if a > m:
            a %= m
            if a == 0:
                return False
        x = pow(a, d, m)
        if x == 1 or x == m - 1:
            continue
        for _ in range(s - 1):
            x = x * x % m
            if x == m - 1:
                break
        else:
            return False
    return True


def screening_chunks():
    """(product, primes) chunks for the primes 53..1000, built once."""
    global _chunks
    if _chunks is None:
        limit = 1000
        sieve = bytearray(b"\x01") * (limit + 1)
        sieve[0:2] = b"\x00\x00"
        for i in range(2, 32):
            if sieve[i]:
                sieve[i * i :: i] = b"\x00" * ((limit - i * i) // i + 1)
        chunks = []
        prod = 1
        cur = []
        for p in range(53, limit + 1):
            if sieve[p]:
                if prod > (1 << 62) // p:
                    chunks.append((prod, tuple(cur)))
                    prod = 1
                    cur = []
                prod *= p
                cur.append(p)
        if cur:
            chunks.append((prod, tuple(cur)))
        _chunks = chunks
    return _chunks


def p_minus_one(m):
    """One Pollard p-1 attempt at smoothness bounds 800 then 2500.

    Returns a proper factor of m, or 0 when neither stage splits it.
    The exponents are lcm(1..800) and the ratio up to lcm(1..2500),
    so the second stage continues from the first stage's value.
    """
    global _pm1
    if _pm1 is None:
        limit = 2500
        sieve = bytearray(b"\x01") * (limit + 1)
        sieve[0:2] = b"\x00\x00"
        for i in range(2, 64):
            if sieve[i]:
                sieve[i * i :: i] = b"\x00" * ((limit - i * i) // i + 1)
        first = 1
        ratio = 1
        for p in range(2, limit + 1):
            if sieve[p]:
                q = p
                while q * p <= limit:
                    q *= p
                if p <= 800:
                    small = p
                    while small * p <= 800:
                        small *= p
                    first *= small
                    ratio *= q // small
                else:
                    ratio *= q
        _pm1 = (first, ratio)
    first, ratio = _pm1
    a = pow(2, first, m)
    g = gcd(a - 1, m)
    if 1 < g < m:
        return g
    if g == m:
        # Both factors were captured at once; another base may
        # separate them, and a larger bound cannot help base 2.
        a = pow(3, first, m)
        g = gcd(a - 1, m)
        if 1 < g < m:
            return g
        if g == m:
            return 0
    a = pow(a, ratio, m)
    g = gcd(a - 1, m)
    if 1 < g < m:
        return g
    if g == m:
        a = pow(3, first, m)
        g = gcd(a - 1, m)
        if 1 < g < m:
            return g
    return 0


def pollard(m):
    """A proper factor of composite m, whose prime factors exceed 1000."""
    # Seed the polynomial and the start from m itself, so a number
    # built to stall one fixed choice (x**2 + 1 from 2, say) still
    # gets an ordinary run here.  Retries step both values.
    c = 1 + (m // 1000003) % 1009
    y = 2 + (m // 999983) % 1009
    tried_pm1 = False
    while True:
        r = 1
        q = 1
        g = 1
        x = y
        ys = y
        while g == 1:
            if r == 2048 and not tried_pm1:
                # Rho has spent about four thousand evaluations
                # without a collision, so the smallest factor is
                # large enough that a p-1 stage is worth its cost.
                tried_pm1 = True
                d = p_minus_one(m)
                if d:
                    return d
            x = y
            i = r
            while i >= 8:
                y = (y * y + c) % m
                y = (y * y + c) % m
                y = (y * y + c) % m
                y = (y * y + c) % m
                y = (y * y + c) % m
                y = (y * y + c) % m
                y = (y * y + c) % m
                y = (y * y + c) % m
                i -= 8
            while i:
                y = (y * y + c) % m
                i -= 1
            k = 0
            while k < r and g == 1:
                ys = y
                i = 128 if r - k > 128 else r - k
                while i >= 8:
                    y = (y * y + c) % m
                    d1 = x - y
                    y = (y * y + c) % m
                    d2 = x - y
                    y = (y * y + c) % m
                    d3 = x - y
                    y = (y * y + c) % m
                    d4 = x - y
                    y = (y * y + c) % m
                    d5 = x - y
                    y = (y * y + c) % m
                    d6 = x - y
                    y = (y * y + c) % m
                    d7 = x - y
                    y = (y * y + c) % m
                    q = q * d1 * d2 * d3 * d4 * d5 * d6 * d7 * (x - y) % m
                    i -= 8
                while i:
                    y = (y * y + c) % m
                    q = q * (x - y) % m
                    i -= 1
                g = gcd(q, m)
                k += 128
            r *= 2
        if g == m:
            # The batch caught both factors at once; replay its last
            # segment one step at a time to separate them.
            g = 1
            while g == 1:
                ys = (ys * ys + c) % m
                g = gcd(x - ys, m)
        if g != m:
            return g
        c += 1
        y += 1


def sigma(n, cache):
    """Sum of all positive divisors of n, memoised in cache."""
    hit = cache.get(n)
    if hit is not None:
        return hit
    factors = {}
    stack = [n]
    while stack:
        m = stack.pop()
        if gcd(m, SMALL_PROD) > 1:
            for p in SMALL:
                if m % p == 0:
                    e = 0
                    while m % p == 0:
                        m //= p
                        e += 1
                    factors[p] = factors.get(p, 0) + e
                    if m == 1:
                        break
            if m == 1:
                continue
        # Now m > 47 and no prime up to 47 divides it.
        if is_prime(m):
            factors[m] = factors.get(m, 0) + 1
            continue
        root = isqrt(m)
        if root * root == m:
            stack.append(root)
            stack.append(root)
            continue
        cube = round(m ** (1 / 3))
        while (cube + 1) * (cube + 1) * (cube + 1) <= m:
            cube += 1
        while cube * cube * cube > m:
            cube -= 1
        if cube * cube * cube == m:
            stack.append(cube)
            stack.append(cube)
            stack.append(cube)
            continue
        before = m
        for prod, primes in screening_chunks():
            if gcd(m, prod) > 1:
                for p in primes:
                    if m % p == 0:
                        e = 0
                        while m % p == 0:
                            m //= p
                            e += 1
                        factors[p] = factors.get(p, 0) + e
                        if m == 1:
                            break
                if m == 1:
                    break
        if m == 1:
            continue
        if m != before:
            stack.append(m)
            continue
        # A few Fermat steps: a product of two very close primes
        # splits here instead of after a long rho run.
        split = False
        for a in range(root + 1, root + 9):
            rest = a * a - m
            b = isqrt(rest)
            if b * b == rest and a - b > 1:
                stack.append(a - b)
                stack.append(a + b)
                split = True
                break
        if split:
            continue
        d = pollard(m)
        stack.append(d)
        stack.append(m // d)
    total = 1
    for p, e in factors.items():
        if e == 1:
            total *= p + 1
        else:
            total *= (pow(p, e + 1) - 1) // (p - 1)
    cache[n] = total
    return total


def main():
    in_dir = environ.get("MAKEFUN_INPUT_DIR", "/input")
    out_dir = environ.get("MAKEFUN_OUTPUT_DIR", "/output")
    try:
        names = listdir(in_dir)
    except OSError:
        names = []
    name = None
    for candidate in names:
        if candidate.endswith(".in"):
            name = candidate
            break
    if name is None and names:
        name = names[0]
    if name is not None:
        with open(in_dir + "/" + name, "rb") as handle:
            data = handle.read().split()
    else:
        # No case file mounted: fall back to the brief's stdin form.
        from sys import stdin

        data = stdin.buffer.read().split()
    if not data:
        return
    count = int(data[0])
    cache = {}
    answers = [str(sigma(int(token), cache)) for token in data[1 : count + 1]]
    text = "\n".join(answers) + "\n"
    if name is not None:
        out_name = name[:-3] + ".out" if name.endswith(".in") else name + ".out"
        with open(out_dir + "/" + out_name, "w") as handle:
            handle.write(text)
    else:
        from sys import stdout

        stdout.write(text)


main()
