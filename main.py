import os
from collections import Counter
from math import gcd, isqrt

# Primes below 1000, for trial division.
P = list(range(2, 1000))
for p in range(2, 32):
    P = [n for n in P if n % p or n == p]


def prime(n):
    # Miller-Rabin to the first 12 prime bases decides every n below
    # 318665857834031151167461, which covers the whole input range.
    d = n - 1
    s = (d & -d).bit_length() - 1
    d >>= s
    for a in P[:12]:
        x = pow(a, d, n)
        if x in (1, n - 1):
            continue
        for _ in range(s - 1):
            x = x * x % n
            if x == n - 1:
                break
        else:
            return False
    return True


def rho(n):
    # Pollard's rho, Floyd cycle search, one gcd per 64 steps.
    # If a batch collides modulo every factor at once (g == n),
    # replay that batch step by step to isolate one factor; only
    # a step that collides modulo n itself needs a new constant.
    c = 1
    while True:
        x = y = 2
        g = 1
        while g == 1:
            u, v = x, y
            q = 1
            for _ in range(64):
                x = (x * x + c) % n
                y = (y * y + c) % n
                y = (y * y + c) % n
                q = q * abs(x - y) % n
            g = gcd(q, n)
        if g < n:
            return g
        g = 1
        while g == 1:
            u = (u * u + c) % n
            v = (v * v + c) % n
            v = (v * v + c) % n
            g = gcd(abs(u - v), n)
        if g < n:
            return g
        c += 1


def fac(n):
    if n == 1:
        return []
    for p in P:
        if p * p > n:
            return [n]
        if n % p == 0:
            return [p] + fac(n // p)
    if prime(n):
        return [n]
    r = isqrt(n)
    if r * r == n:
        return fac(r) * 2
    d = rho(n)
    return fac(d) + fac(n // d)


def sigma(n):
    s = 1
    for p, e in Counter(fac(n)).items():
        s *= (p ** (e + 1) - 1) // (p - 1)
    return s


def main():
    in_dir = os.environ.get('MAKEFUN_INPUT_DIR', '/input')
    out_dir = os.environ.get('MAKEFUN_OUTPUT_DIR', '/output')
    name = os.listdir(in_dir)[0]
    with open(os.path.join(in_dir, name)) as f:
        a = list(map(int, f.read().split()))
    cache = {}
    out = []
    for x in a[1:]:
        if x not in cache:
            cache[x] = sigma(x)
        out.append(str(cache[x]))
    os.makedirs(out_dir, exist_ok=True)
    with open(os.path.join(out_dir, name[:-3] + '.out'), 'w') as f:
        f.write('\n'.join(out) + '\n')


main()
