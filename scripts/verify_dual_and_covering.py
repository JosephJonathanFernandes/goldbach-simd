"""Independent pure-Python verifier for covering_improve.cpp and carry_dual.cpp."""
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
    """Carryless product over F_2[x]."""
    res = 0
    while b:
        if b & 1:
            res ^= a
        a <<= 1
        b >>= 1
    return res


def factor_odd_semiprime(n):
    d = 3
    while d * d <= n:
        if n % d == 0:
            q = n // d
            if is_prime(d) and is_prime(q):
                return d, q
            return None
        d += 2
    return None


ok = True

# 1. Exhaustive submask verification of concrete dual-residue exceptions (w=9 and w=15)
for w, L, e0, k_start, primes_used in [
    (9, 4, 2, 1, [3, 5]),
    (15, 8, 5, 0, [3, 5, 17]),
]:
    exps = [k * L + e0 for k in range(k_start, k_start + w)]
    M = sum(1 << e for e in exps)
    n = M + 2
    assert M.bit_count() == w
    # Check every non-empty proper submask (half by symmetry)
    bad = 0
    for mask in range(1, 1 << (w - 1)):
        s = 0
        for i in range(w):
            if (mask >> i) & 1:
                s |= 1 << exps[i]
        p = 1 + s
        q = 1 + (M ^ s)
        p_comp = any(p % l == 0 and p > l for l in primes_used)
        q_comp = any(q % l == 0 and q > l for l in primes_used)
        if not (p_comp or q_comp):
            bad += 1
    st = "OK" if bad == 0 else "FAIL"
    ok &= bad == 0
    print(f"Dual-residue concrete w={w:2d} (L={L:2d}, e0={e0}, {n.bit_length():3d} bits): all {2**(w-1)-1} pairs covered -> {st}")

# 2. Algebraic verification of larger dual-residue coverings
for w, L, e0 in [
    (27, 12, 0),
    (63, 24, 22),
    (99, 120, 46),
    (135, 180, 34),
]:
    primes_used = [l for l in range(3, 50000, 2) if is_prime(l) and pow(2, L, l) == 1]
    uncovered = []
    for r in range(1, w // 2 + 1):
        wr = w - r
        if not any((1 + pow(2, e0, l) * r) % l == 0 or (1 + pow(2, e0, l) * wr) % l == 0 for l in primes_used):
            uncovered.append(r)
    st = "OK" if not uncovered else "FAIL"
    ok &= not uncovered
    print(f"Dual-residue algebraic w={w:3d} (L={L:3d}, e0={e0:2d}, {len(primes_used):2d} primes): uncovered={len(uncovered)} -> {st}")

# 3. Verify zero-borrow prime gaps q_min(2k) for k = 1..20 and record
Q_MIN_20 = [5, 3, 17, 3, 37, 17, 17, 3, 5, 3, 457, 5, 5, 3, 97, 5, 13, 11, 89, 3]
gap_ok = True
for idx, q in enumerate(Q_MIN_20, 1):
    g = 2 * idx
    c1 = is_prime(q) and is_prime(q + g) and (q & g) == 0
    c2 = all(not (is_prime(x) and is_prime(x + g) and (x & g) == 0) for x in range(3, q, 2))
    gap_ok &= (c1 and c2)
rec_ok = is_prime(10487809) and is_prime(10487809 + 129022) and (10487809 & 129022) == 0
ok &= (gap_ok and rec_ok)
print(f"Zero-borrow gaps q_min(2..40) exact={gap_ok}, record (10487809, +129022)={rec_ok} -> {'OK' if gap_ok and rec_ok else 'FAIL'}")

# 4. Verify first 25 carryless semiprimes & record pop=25
SEMI_25 = [15, 51, 85, 95, 111, 119, 123, 187, 219, 221, 335, 365, 411, 447, 485,
           511, 629, 655, 685, 697, 771, 831, 879, 959, 965]
found = []
for n in range(9, 1000, 2):
    fac = factor_odd_semiprime(n)
    if fac:
        p, q = fac
        if clmul(p, q) == n:
            assert n.bit_count() == p.bit_count() * q.bit_count()
            found.append(n)
semi_ok = (found[:25] == SEMI_25)
rec_semi = is_prime(31) and is_prime(2164801) and clmul(31, 2164801) == 67108831 and (67108831).bit_count() == 25
ok &= (semi_ok and rec_semi)
print(f"Carryless semiprimes first 25 exact={semi_ok}, record 67108831=31*2164801 (pop=25)={rec_semi} -> {'OK' if semi_ok and rec_semi else 'FAIL'}")

sys.exit(0 if ok else 1)
