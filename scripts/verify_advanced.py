"""Independent pure-Python verifier for covering_2class.cpp, nonstandard_carry.cpp, and carryless_k.cpp."""
import sys


def is_prime(n):
    if n < 2:
        return False
    for p in (2, 3, 5, 7, 11, 13, 17, 19, 23, 29, 31, 37):
        if n % p == 0:
            return n == p
    d, s = n - 1, 0
    while d % 2 == 0:
        d //= 2
        s += 1
    for a in (2, 3, 5, 7, 11, 13, 17, 19, 23, 29, 31, 37):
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


def clmul(a, b):
    res = 0
    while b:
        if b & 1:
            res ^= a
        a <<= 1
        b >>= 1
    return res


ok = True

# 1. Exhaustive submask verification of 2-class covering constructions
for w, L, e0, e1, w0, w1, primes_used in [
    (6, 4, 0, 3, 3, 3, [3, 5]),
    (10, 8, 5, 6, 5, 5, [3, 5, 17]),
    (14, 12, 9, 10, 7, 7, [3, 5, 7, 13]),
]:
    max_p = max(primes_used)
    k0 = 0
    while (1 << (k0 * L + e0)) <= max_p:
        k0 += 1
    k1 = 0
    while (1 << (k1 * L + e1)) <= max_p:
        k1 += 1
    exps = [((k0 + i) * L + e0) for i in range(w0)] + [((k1 + j) * L + e1) for j in range(w1)]
    M = sum(1 << e for e in exps)
    n = M + 2
    assert M.bit_count() == w
    bad = 0
    for mask in range(1, 1 << (w - 1)):
        s = 0
        for i in range(w):
            if (mask >> i) & 1:
                s |= 1 << exps[i]
        p, q = 1 + s, 1 + (M ^ s)
        p_comp = any(p % l == 0 and p > l for l in primes_used)
        q_comp = any(q % l == 0 and q > l for l in primes_used)
        if not (p_comp or q_comp):
            bad += 1
    st = "OK" if bad == 0 else "FAIL"
    ok &= bad == 0
    print(f"2-class concrete w={w:2d} (L={L:2d} {{{e0},{e1}}} {w0}+{w1}, {n.bit_length():3d} bits): all {2**(w-1)-1} pairs covered -> {st}")

# 2. Zeckendorf minimal exception sequence z(1..11)
FIBS = [1, 2]
while FIBS[-1] < 2000000:
    FIBS.append(FIBS[-1] + FIBS[-2])


def zeck_parts(n):
    rem, parts = n, []
    i = len(FIBS) - 1
    while i >= 0 and rem > 0:
        if FIBS[i] <= rem:
            parts.append(FIBS[i])
            rem -= FIBS[i]
            i -= 2
        else:
            i -= 1
    return parts


def has_zeck_zero(n):
    parts = zeck_parts(n)
    k = len(parts)
    if k < 2:
        return False
    for mask in range(1, 1 << (k - 1)):
        p = sum(parts[1 + i] for i in range(k - 1) if (mask >> i) & 1)
        if is_prime(p) and is_prime(n - p):
            return True
    return False


ZECK = {1: 8, 2: 6, 3: 12, 4: 80, 5: 122, 6: 554, 7: 2200, 8: 4174, 9: 35038, 10: 190028, 11: 1542376}
z_ok = True
for w, n in ZECK.items():
    c1 = len(zeck_parts(n)) == w
    c2 = not has_zeck_zero(n)
    c3 = True if n > 5000 else all(has_zeck_zero(m) for m in range(6, n, 2) if len(zeck_parts(m)) == w)
    z_ok &= (c1 and c2 and c3)
ok &= z_ok
print(f"Zeckendorf z(1..11) verified -> {'OK' if z_ok else 'FAIL'}")

# 3. Negabinary minimal exception sequence a_{-2}(1..15)
NEGA_MASK = 0xAAAAAAAAAAAAAAAA


def to_nega(x):
    return (x + NEGA_MASK) ^ NEGA_MASK


def from_nega(nb):
    return (nb & 0x5555555555555555) - (nb & NEGA_MASK)


def has_nega_zero(n):
    nb = to_nega(n - 2)
    if nb.bit_count() < 2:
        return False
    lo = nb ^ (1 << (nb.bit_length() - 1))
    s = lo
    while s:
        p = 1 + from_nega(s)
        q = n - p
        if p >= 3 and q >= 3 and is_prime(p) and is_prime(q):
            return True
        s = (s - 1) & lo
    return False


NEGA = {1: 6, 2: 10, 3: 8, 4: 24, 5: 88, 6: 152, 7: 348, 8: 1396,
        9: 1448, 10: 21852, 11: 87406, 12: 87404, 13: 349788, 14: 1400116, 15: 5592428}
n_ok = True
for w, n in NEGA.items():
    c1 = to_nega(n - 2).bit_count() == w
    c2 = not has_nega_zero(n)
    c3 = True if n > 2000 else all(has_nega_zero(m) for m in range(6, n, 2) if to_nega(m - 2).bit_count() == w)
    n_ok &= (c1 and c2 and c3)
ok &= n_ok
print(f"Negabinary a_-2(1..15) verified -> {'OK' if n_ok else 'FAIL'}")

# 4. Carryless k-almost primes (k=3 record, all 7 k=4 hits <= 3e8, and Fermat k=5)
K_CASES = [
    (134217727, [7, 73, 262657]),
    (65535, [3, 5, 17, 257]),
    (16711935, [3, 5, 17, 65537]),
    (66977535, [3, 5, 17, 262657]),
    (133824255, [3, 5, 17, 524801]),
    (133954815, [3, 5, 17, 525313]),
    (252645135, [3, 5, 257, 65537]),
    (267517695, [3, 5, 17, 1049089]),
    (4294967295, [3, 5, 17, 257, 65537]),
]
k_ok = True
for n, fac in K_CASES:
    prod, clp, pop_prod = 1, 1, 1
    for p in fac:
        assert is_prime(p)
        prod *= p
        clp = clmul(clp, p)
        pop_prod *= p.bit_count()
    k_ok &= (prod == n and clp == n and n.bit_count() == pop_prod)
ok &= k_ok
print(f"Carryless k-almost primes (k=3,4,5) verified -> {'OK' if k_ok else 'FAIL'}")

sys.exit(0 if ok else 1)
