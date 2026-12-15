import os
import sys
from math import gcd, isqrt

# Primes below 1000, grouped so each group's product fits in 62 bits.
# Trial division then costs one gcd per group instead of one modulo per
# prime; only a group whose gcd exceeds 1 is scanned prime by prime.
def _groups():
    sieve = bytearray(b"\x01") * 1000
    sieve[0:2] = b"\x00\x00"
    for i in range(2, 32):
        if sieve[i]:
            sieve[i * i::i] = b"\x00" * len(sieve[i * i::i])
    groups = []
    prod = 1
    grp = []
    for p in range(2, 1000):
        if sieve[p]:
            if prod * p >= 1 << 62:
                groups.append((prod, grp))
                prod = p
                grp = [p]
            else:
                prod *= p
                grp.append(p)
    groups.append((prod, grp))
    return groups

GROUPS = _groups()


def is_prime(n):
    """Deterministic Miller-Rabin for n < 2**64 (tiered proven base sets)."""
    if n < 4759123141:
        bases = (2, 7, 61)          # proven below 4,759,123,141
    elif n < 2152302898747:
        bases = (2, 3, 5, 7, 11)    # proven below 2,152,302,898,747
    else:
        # Proven for all n < 2**64.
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


# Pollard's p-1 method with exponent lcm(1..6000) finds a prime factor p
# whenever p-1 is 6000-smooth; the exponentiation runs in C via pow.
# The bound is a measured trade-off: a larger bound catches a few more
# factors, but the pow itself costs milliseconds on every miss, and
# 6000 beat 3000/10000/30000 on hard semiprime batches.  The exponent
# (product of the prime powers <= 6000) is built lazily, only if some
# rho run actually gets long enough to need the shot.
_E = None


def _pm1(n):
    global _E
    if _E is None:
        sieve = bytearray(b"\x01") * 6001
        sieve[0:2] = b"\x00\x00"
        for i in range(2, 78):
            if sieve[i]:
                sieve[i * i::i] = b"\x00" * len(sieve[i * i::i])
        e = 1
        for p in range(2, 6001):
            if sieve[p]:
                q = p
                while q * p <= 6000:
                    q *= p
                e *= q
        _E = e
    g = gcd(pow(2, _E, n) - 1, n)
    return g if 1 < g < n else 0


def pollard(n):
    """Return a nontrivial factor of composite n.

    Cheap Fermat probe first (close factors), then Brent's Pollard rho
    with the difference product accumulated 16 steps at a time before
    reducing mod n and taking a gcd.  If rho has run past r = 2048
    without success the smaller factor is probably large, so one
    Pollard p-1 shot (C-speed pow) is tried before rho resumes.
    The seed sequence is fixed, so runs are deterministic.
    """
    if n > 1 << 40:
        a = isqrt(n)
        if a * a < n:
            a += 1
        b2 = a * a - n
        for _ in range(24):
            r = isqrt(b2)
            if r * r == b2 and r:
                return a - r
            b2 += a + a + 1
            a += 1
    attempt = 0
    pm1_done = False
    while True:
        attempt += 1
        y = attempt + 1
        c = attempt
        g = 1
        r = 1
        q = 1
        ys = y
        x = y
        while g == 1:
            if r > 2048 and not pm1_done:
                pm1_done = True
                d = _pm1(n)
                if d:
                    return d
            x = y
            i = r
            while i >= 4:
                y = (y * y + c) % n
                y = (y * y + c) % n
                y = (y * y + c) % n
                y = (y * y + c) % n
                i -= 4
            while i:
                y = (y * y + c) % n
                i -= 1
            k = 0
            while k < r and g == 1:
                ys = y
                lim = r - k
                if lim > 16:
                    lim = 16
                if lim == 16:
                    y = (y * y + c) % n; q *= x - y
                    y = (y * y + c) % n; q *= x - y
                    y = (y * y + c) % n; q *= x - y
                    y = (y * y + c) % n; q *= x - y
                    y = (y * y + c) % n; q *= x - y
                    y = (y * y + c) % n; q *= x - y
                    y = (y * y + c) % n; q *= x - y
                    y = (y * y + c) % n; q *= x - y
                    y = (y * y + c) % n; q *= x - y
                    y = (y * y + c) % n; q *= x - y
                    y = (y * y + c) % n; q *= x - y
                    y = (y * y + c) % n; q *= x - y
                    y = (y * y + c) % n; q *= x - y
                    y = (y * y + c) % n; q *= x - y
                    y = (y * y + c) % n; q *= x - y
                    y = (y * y + c) % n; q *= x - y
                else:
                    for _ in range(lim):
                        y = (y * y + c) % n
                        q *= x - y
                q %= n
                g = gcd(q, n)
                k += 16
            r <<= 1
        if g == n:
            g = 1
            while g == 1:
                ys = (ys * ys + c) % n
                g = gcd(x - ys, n)
        if g != n:
            return g
        # Polynomial failed for this n; retry with the next c (deterministic).


_SPLIT = {}


def sigma(n, cache):
    """Sum of all positive divisors of n, via its prime factorization.

    sigma is multiplicative: for n = prod p**e the answer is
    prod (p**(e+1) - 1) // (p - 1).  Small prime factors are stripped
    by grouped gcd, the remainder is split with a stack carrying an
    exponent multiplier (so perfect squares cost one factorization of
    the root), and duplicate inputs are served from the cache.
    """
    hit = cache.get(n)
    if hit is not None:
        return hit
    exps = {}
    m = n
    for prod, grp in GROUPS:
        if grp[0] * grp[0] > m:
            break
        if gcd(m, prod) > 1:
            for p in grp:
                if p * p > m:
                    break
                if m % p == 0:
                    e = 0
                    while m % p == 0:
                        m //= p
                        e += 1
                    exps[p] = e
            if m == 1:
                break
    if m > 1:
        stack = [(m, 1)]
        while stack:
            v, mult = stack.pop()
            if v == 1:
                continue
            r = isqrt(v)
            if r * r == v:
                stack.append((r, mult * 2))
                continue
            # Cofactors repeat across inputs (shared large prime factors,
            # common smooth remainders), so remember each verdict: 0 for
            # prime, otherwise a nontrivial divisor found earlier.
            d = _SPLIT.get(v, -1)
            if d == 0:
                exps[v] = exps.get(v, 0) + mult
            elif d > 0:
                stack.append((d, mult))
                stack.append((v // d, mult))
            elif is_prime(v):
                _SPLIT[v] = 0
                exps[v] = exps.get(v, 0) + mult
            else:
                d = pollard(v)
                _SPLIT[v] = d
                stack.append((d, mult))
                stack.append((v // d, mult))
    result = 1
    for p, e in exps.items():
        if e == 1:
            result *= p + 1
        else:
            result *= (p ** (e + 1) - 1) // (p - 1)
    cache[n] = result
    return result


def solve(data):
    nums = list(map(int, data.split()))
    if not nums:
        return ""
    count = nums[0]
    cache = {}
    lines = [str(sigma(x, cache)) for x in nums[1:1 + count]]
    return "\n".join(lines) + "\n"


def main():
    try:
        names = [f for f in os.listdir("/input") if f.endswith(".in")]
    except OSError:
        names = []
    if names:
        os.makedirs("/output", exist_ok=True)
        for name in names:
            with open("/input/" + name, "rb") as fh:
                data = fh.read()
            with open("/output/" + name[:-3] + ".out", "w") as fh:
                fh.write(solve(data))
    else:
        sys.stdout.write(solve(sys.stdin.buffer.read()))


if __name__ == "__main__":
    main()
