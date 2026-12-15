import os
from math import gcd, isqrt, cbrt

# Odd primes <= 97 in two primorial chunks: one C gcd per chunk tells us
# whether any prime in the chunk divides n, skipping a Python trial loop
# for primes / hard semiprimes (the common expensive cases).
_CHUNKS = (
    (6541380665835015,
     (3, 5, 7, 11, 13, 17, 19, 23, 29, 31, 37, 41, 43)),
    (176229459935520350869,
     (47, 53, 59, 61, 67, 71, 73, 79, 83, 89, 97)),
)
# Product of the primes 101..1000 (1259 bits): one C gcd (~1.3us) detects
# any factor in that range, far cheaper than trial division or a rho run
# for the many test numbers whose smallest factor lies there. Measured on
# the kit examples this beats stopping the primorial strip at 97, and
# extending it to 5000/10000 gave no further gain.
_PRIM1000 = 0x6d931243d1f1eddad141d5ea95372e2024b39d47b1f033537098e40ae50a6a4cbe3e923fb64071c246d8afa57ca7122b3eb2e1be9ad97195ac0bc81993980b3e797948d91f01716030f697cafe52f82567a833cb2b526d3bb412cd716f74cfccb11c391c2fa23a284f236ead6e8a19468a869de6b58a6f726320fdf00e897743054406eb9c56dfb00c7e0a2018b90b5654670bb23bcc7aa10ec4e451ee9
_P101_1000 = (101, 103, 107, 109, 113, 127, 131, 137, 139, 149, 151, 157,
              163, 167, 173, 179, 181, 191, 193, 197, 199, 211, 223, 227,
              229, 233, 239, 241, 251, 257, 263, 269, 271, 277, 281, 283,
              293, 307, 311, 313, 317, 331, 337, 347, 349, 353, 359, 367,
              373, 379, 383, 389, 397, 401, 409, 419, 421, 431, 433, 439,
              443, 449, 457, 461, 463, 467, 479, 487, 491, 499, 503, 509,
              521, 523, 541, 547, 557, 563, 569, 571, 577, 587, 593, 599,
              601, 607, 613, 617, 619, 631, 641, 643, 647, 653, 659, 661,
              673, 677, 683, 691, 701, 709, 719, 727, 733, 739, 743, 751,
              757, 761, 769, 773, 787, 797, 809, 811, 821, 823, 827, 829,
              839, 853, 857, 859, 863, 877, 881, 883, 887, 907, 911, 919,
              929, 937, 941, 947, 953, 967, 971, 977, 983, 991, 997)
# Deterministic Miller-Rabin bases, valid for all n < 2^64.
_BASES = (2, 325, 9375, 28178, 450775, 9780504, 1795265022)


def _is_prime(n):
    """Deterministic for n < 2^64. Caller: n odd, no factor <= 97, n > 97."""
    d = n - 1
    s = (d & -d).bit_length() - 1
    d >>= s
    nm1 = n - 1
    # Smaller proven base sets for smaller n (medium prime remainders are
    # common, and each saved base is a saved modular exponentiation).
    if n < 4759123141:
        bases = (2, 7, 61)
    elif n < 2152302898747:
        bases = (2, 3, 5, 7, 11)
    else:
        bases = _BASES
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


def _rho(n):
    """Pollard-Brent, batched gcd. Deterministic polynomial sequence."""
    c = 1
    while True:
        y = c + 1
        r = 1
        g = 1
        while g == 1:
            x = y
            for _ in range(r):
                y = (y * y + c) % n
            k = 0
            while k < r and g == 1:
                ys = y
                lim = r - k
                if lim > 128:
                    lim = 128
                q = 1
                for _ in range(lim):
                    y = (y * y + c) % n
                    q = q * (x - y) % n
                g = gcd(q, n)
                k += 128
            r <<= 1
        if g == n:
            # Both factors collided inside one batch: replay it stepwise.
            g = 1
            while g == 1:
                ys = (ys * ys + c) % n
                g = gcd(x - ys, n)
        if g != n:
            return g
        c += 1


def _factor(n):
    out = []
    # Strip factor 2 by trailing zeros.
    t = (n & -n).bit_length() - 1
    if t:
        out.extend([2] * t)
        n >>= t
    # Strip odd primes <= 97 via primorial gcd chunks.
    for primorial, primes in _CHUNKS:
        if n == 1:
            break
        g = gcd(n, primorial)
        if g == 1:
            continue
        for p in primes:
            if g % p == 0:
                while n % p == 0:
                    n //= p
                    out.append(p)
                if n == 1:
                    break
    # Strip prime factors 101..1000 with a single primorial gcd. When it
    # hits, g's own prime factors are in that range: trial-dividing g
    # (stopping at sqrt(g), so a prime g costs no iterations) recovers
    # them without scanning all 143 primes against n.
    if n > 1:
        g = gcd(n, _PRIM1000)
        if g > 1:
            for p in _P101_1000:
                if p * p > g:
                    break
                if g % p == 0:
                    while n % p == 0:
                        n //= p
                        out.append(p)
                    while g % p == 0:
                        g //= p
                    if g == 1:
                        break
            if g > 1:  # remaining g is prime
                while n % g == 0:
                    n //= g
                    out.append(g)
    # Remaining stack items have no prime factor <= 1000.
    stack = [n] if n > 1 else []
    while stack:
        m = stack.pop()
        if m <= 1000000:  # 1000^2: no factor <= 1000 left, so m is prime
            out.append(m)
            continue
        if _is_prime(m):
            out.append(m)
            continue
        r = isqrt(m)
        if r * r == m:
            stack.append(r)
            stack.append(r)
            continue
        r = int(cbrt(m))
        while (r + 1) * (r + 1) * (r + 1) <= m:
            r += 1
        while r * r * r > m:
            r -= 1
        if r * r * r == m:
            stack.extend((r, r, r))
            continue
        d = _rho(m)
        stack.append(d)
        stack.append(m // d)
    out.sort()
    return out


def main():
    in_dir = os.environ.get("MAKEFUN_INPUT_DIR") or "/input"
    out_dir = os.environ.get("MAKEFUN_OUTPUT_DIR") or "/output"
    name = os.listdir(in_dir)[0]
    with open(os.path.join(in_dir, name), "rb") as f:
        data = f.read().split()
    nums = list(map(int, data[1:]))
    cache = {}
    lines = []
    for x in nums:
        line = cache.get(x)
        if line is None:
            line = " ".join(map(str, _factor(x)))
            cache[x] = line
        lines.append(line)
    os.makedirs(out_dir, exist_ok=True)
    out_name = name[:-3] + ".out" if name.endswith(".in") else name + ".out"
    with open(os.path.join(out_dir, out_name), "w") as f:
        f.write("\n".join(lines))
        f.write("\n")


if __name__ == "__main__":
    main()
