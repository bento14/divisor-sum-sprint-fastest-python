"""Divisor Sum Sprint: sigma(X) for up to 128 integers below 2^62.

Method, chosen for least CPU time on the hidden mix (primes, semiprimes,
smooth numbers, prime powers, squares, pseudoprimes):
  1. Trial division by the primes below 1000 strips every small factor,
     which finishes smooth numbers and shrinks the rest.
  2. Perfect squares and cubes are peeled off with isqrt / cbrt, so a
     squared large prime never reaches Pollard rho.
  3. A deterministic Miller-Rabin test (the seven bases that decide every
     integer below 2^64) recognises primes exactly, pseudoprimes included.
  4. The remaining composites are factored together by a batched
     Pollard-Brent rho: one rho walk modulo the product of a chunk of
     composites detects a collision modulo some prime factor of some
     member, so several hard semiprimes share one walk instead of each
     paying for its own.  A member whose factors collide in the same
     batch segment falls back to a single-number rho with a new constant.
Sigma is then the product of (p^(e+1) - 1) / (p - 1) over prime powers.
"""

import os
import sys
from math import cbrt, gcd, isqrt


def small_primes(limit=1000):
    sieve = bytearray(b"\x01") * limit
    sieve[0:2] = b"\x00\x00"
    for i in range(2, isqrt(limit) + 1):
        if sieve[i]:
            sieve[i * i :: i] = b"\x00" * ((limit - 1 - i * i) // i + 1)
    return [i for i in range(limit) if sieve[i]]


PRIMES = small_primes()
MR_BASES = (2, 325, 9375, 28178, 450775, 9780504, 1795265022)
_prime_cache = {}


def is_prime(n):
    """Deterministic for n < 2^64; callers pass odd n with no factor < 1000."""
    cached = _prime_cache.get(n)
    if cached is not None:
        return cached
    d = n - 1
    s = (d & -d).bit_length() - 1
    d >>= s
    result = True
    for a in MR_BASES:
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
            result = False
            break
    _prime_cache[n] = result
    return result


def rho_single(n, c):
    """One proper factor of composite n by Pollard-Brent, gcd every 128 steps."""
    y = 2
    r = 1
    g = 1
    while g == 1:
        x = y
        for _ in range(r):
            y = (y * y + c) % n
        k = 0
        while k < r and g == 1:
            ys = y
            q = 1
            lim = 128 if r - k > 128 else r - k
            for _ in range(lim):
                y = (y * y + c) % n
                q = q * (x - y) % n
            g = gcd(q, n)
            k += 128
        r <<= 1
        if r > 1 << 23:
            return rho_single(n, c + 1)
    if g == n:
        while True:
            ys = (ys * ys + c) % n
            g = gcd(x - ys, n)
            if g > 1:
                break
        if g == n:
            return rho_single(n, c + 1)
    return g


def rho_batch(values):
    """Map each composite in values to one proper factor, sharing rho walks.

    The walk runs modulo the product of the chunk.  Modulo any prime
    factor p of any member it is the ordinary x^2 + 1 walk, so Brent's
    snapshot argument still guarantees a difference divisible by p once
    the block length passes p's cycle; gcd against the product reveals
    whichever member collided first, that member leaves the chunk, and
    the walk continues modulo the smaller product.
    """
    found = {}
    chunk = list(values)
    modulus = 1
    for v in chunk:
        modulus *= v
    y = 2
    r = 1
    while chunk:
        x = y
        for _ in range(r):
            y = (y * y + 1) % modulus
        k = 0
        while k < r and chunk:
            ys = y
            q = 1
            lim = 256 if r - k > 256 else r - k
            for _ in range(lim):
                y = (y * y + 1) % modulus
                q = q * (x - y) % modulus
            g = gcd(q, modulus)
            k += 256
            if g == 1:
                continue
            if g == modulus:
                # Isolate the first colliding step of this segment.
                yy = ys
                for _ in range(lim):
                    yy = (yy * yy + 1) % modulus
                    g = gcd(x - yy, modulus)
                    if g > 1:
                        break
            rest = []
            for v in chunk:
                d = gcd(g, v)
                if d == 1:
                    rest.append(v)
                elif d == v:
                    # Both factors collided together; retry alone, new constant.
                    found[v] = rho_single(v, 2)
                else:
                    found[v] = d
            chunk = rest
            if chunk:
                modulus = 1
                for v in chunk:
                    modulus *= v
                y %= modulus
                x %= modulus
        r <<= 1
        if r > 1 << 23:
            for v in chunk:
                found[v] = rho_single(v, 2)
            break
    return found


def factor_remainders(remainders, factor_maps):
    """Factor each (value, owner) remainder into factor_maps[owner]."""
    work = [(value, owner, 1) for value, owner in remainders]
    while work:
        pool = []
        for value, owner, mult in work:
            stack = [(value, mult)]
            while stack:
                v, e = stack.pop()
                if v == 1:
                    continue
                root = isqrt(v)
                if root * root == v:
                    stack.append((root, e * 2))
                    continue
                if v > 1000000000:
                    approx = int(cbrt(v))
                    cube_root = 0
                    for cand in range(approx - 2, approx + 3):
                        if cand > 1 and cand * cand * cand == v:
                            cube_root = cand
                            break
                    if cube_root:
                        stack.append((cube_root, e * 3))
                        continue
                if v < 1018081 or is_prime(v):
                    fmap = factor_maps[owner]
                    fmap[v] = fmap.get(v, 0) + e
                else:
                    pool.append((v, owner, e))
        if not pool:
            return
        unique = list(dict.fromkeys(v for v, _, _ in pool))
        splits = {}
        for i in range(0, len(unique), 12):
            splits.update(rho_batch(unique[i : i + 12]))
        work = []
        for v, owner, e in pool:
            d = splits[v]
            work.append((d, owner, e))
            work.append((v // d, owner, e))


def sigma_all(numbers):
    factor_maps = []
    remainders = []
    for owner, n in enumerate(numbers):
        fmap = {}
        m = n
        e = (m & -m).bit_length() - 1
        if e:
            fmap[2] = e
            m >>= e
        for p in PRIMES[1:]:
            if m == 1 or p * p > m:
                break
            if m % p == 0:
                e = 0
                while m % p == 0:
                    m //= p
                    e += 1
                fmap[p] = e
        factor_maps.append(fmap)
        if m > 1:
            # No prime below 1000 divides m, so m below 1009^2 is prime;
            # anything larger still needs the square/Miller-Rabin/rho pool.
            if m < 1018081:
                fmap[m] = fmap.get(m, 0) + 1
            else:
                remainders.append((m, owner))
    factor_remainders(remainders, factor_maps)
    answers = []
    for fmap in factor_maps:
        total = 1
        for p, e in fmap.items():
            total *= (pow(p, e + 1) - 1) // (p - 1)
        answers.append(total)
    return answers


def main():
    names = []
    try:
        names = os.listdir("/input")
    except OSError:
        names = []
    if names:
        name = names[0]
        with open("/input/" + name, "rb") as fh:
            data = fh.read()
    else:
        name = ""
        data = sys.stdin.buffer.read()
    ints = list(map(int, data.split()))
    count = ints[0]
    numbers = ints[1 : 1 + count]
    # Deduplicate: the same X may appear more than once.
    unique = list(dict.fromkeys(numbers))
    solved = dict(zip(unique, sigma_all(unique)))
    out = "\n".join(str(solved[n]) for n in numbers) + "\n"
    if names:
        out_name = name[:-3] + ".out" if name.endswith(".in") else name + ".out"
        with open("/output/" + out_name, "w") as fh:
            fh.write(out)
    else:
        sys.stdout.write(out)


if __name__ == "__main__":
    main()
