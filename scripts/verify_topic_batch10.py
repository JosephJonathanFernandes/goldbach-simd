"""Independent pure-Python verification for Topic Batch 10:
  1. Delta_c = 2 3-Type Classification & Power-of-Two Rigidity (research/carry/carry_delta2_classification.cpp)
  2. Zero-Carry Lemoine Dual-Residue Coverings (research/covering/covering_lemoine_improve.cpp)
  3. Pure Semiprime Carry-Optimal Goldbach (research/variants/carry_semiprime_goldbach.cpp)
"""


def is_prime(n: int) -> bool:
    if n < 2:
        return False
    for p in (2, 3, 5, 7, 11, 13, 17, 19, 23, 29, 31, 37):
        if n == p:
            return True
        if n % p == 0:
            return False
    d, s = n - 1, 0
    while d % 2 == 0:
        d //= 2
        s += 1
    for a in (2, 325, 9375, 28178, 450775, 9780504, 1795265022):
        if a % n == 0:
            continue
        x = pow(a, d, n)
        if x == 1 or x == n - 1:
            continue
        for _ in range(s - 1):
            x = (x * x) % n
            if x == n - 1:
                break
        else:
            return False
    return True


def is_strict_semiprime(n: int) -> bool:
    if n < 9 or (n & 1) == 0:
        return False
    d = 3
    while d * d <= n:
        if n % d == 0:
            return is_prime(n // d)
        d += 2
    return False


def check_sym(b: int, r: int) -> bool:
    base = 1 | b
    if r == 0:
        return is_prime(base)
    msb_r = 1 << (r.bit_length() - 1)
    rlo = r ^ msb_r
    s = rlo
    while True:
        if is_prime(base | s) and is_prime(base | (r ^ s)):
            return True
        if s == 0:
            break
        s = (s - 1) & rlo
    return False


def check_asym(base_a: int, base_b: int, r: int) -> bool:
    s = r
    while True:
        if is_prime(base_a | s) and is_prime(base_b | (r ^ s)):
            return True
        if s == 0:
            break
        s = (s - 1) & r
    return False


def has_delta0(m: int) -> bool:
    if (m & (m - 1)) == 0:
        return False
    msb = 1 << (m.bit_length() - 1)
    mlo = m ^ msb
    s = mlo
    while s:
        if is_prime(1 | s) and is_prime(1 | (m ^ s)):
            return True
        s = (s - 1) & mlo
    return False


def has_delta1(m: int) -> bool:
    t = (m >> 1) & ~m & ~1
    while t:
        lsb = t & -t
        j = lsb.bit_length() - 1
        t ^= lsb
        if check_sym(1 << j, m ^ (1 << (j + 1))):
            return True
    return False


def has_delta2(m: int) -> bool:
    t = (m >> 1) & ~m & ~1
    t1 = t
    while t1:
        lsb1 = t1 & -t1
        j1 = lsb1.bit_length() - 1
        t1 ^= lsb1
        t2 = t1
        while t2:
            lsb2 = t2 & -t2
            j2 = lsb2.bit_length() - 1
            t2 ^= lsb2
            if j2 < j1 + 2:
                continue
            if check_sym((1 << j1) | (1 << j2), m ^ (1 << (j1 + 1)) ^ (1 << (j2 + 1))):
                return True
    t2a = (m >> 2) & ~(m >> 1) & ~m & ~1
    while t2a:
        lsb = t2a & -t2a
        j = lsb.bit_length() - 1
        t2a ^= lsb
        if check_asym(1 | (1 << j) | (1 << (j + 1)), 1 | (1 << j), m ^ (1 << (j + 2))):
            return True
    t2b = (m >> 2) & (m >> 1) & ~m & ~1
    while t2b:
        lsb = t2b & -t2b
        j = lsb.bit_length() - 1
        t2b ^= lsb
        if check_sym((1 << j) | (1 << (j + 1)), m ^ (1 << (j + 2)) ^ (1 << (j + 1))):
            return True
    return False


def verify_delta2_and_rigidity():
    # 1. Brute-force verify 3-type Delta_c = 2 classification on [6, 2000]
    for n in range(6, 2001, 2):
        m = n - 2
        w = m.bit_count()
        min_d = 999
        for p in range(3, n // 2 + 1, 2):
            if is_prime(p) and is_prime(n - p):
                d = (p - 1).bit_count() + (n - p - 1).bit_count() - w
                if d < min_d:
                    min_d = d
        brute_c = min(min_d, 3)
        fast_c = 0 if has_delta0(m) else (1 if has_delta1(m) else (2 if has_delta2(m) else 3))
        assert fast_c == brute_c, f"Delta<=2 mismatch at n={n}: fast={fast_c}, brute={brute_c}"

    # 2. Power-of-Two Carry-Rigidity Theorem
    for k in range(3, 12):
        n = 1 << k
        for p in range(3, n // 2 + 1, 2):
            if is_prime(p) and is_prime(n - p):
                assert (p - 1).bit_count() + (n - p - 1).bit_count() - (k - 1) == 0
    for k in range(3, 11):
        n = (1 << k) + 2
        for p in range(3, n // 2 + 1, 2):
            if is_prime(p) and is_prime(n - p):
                d = (p - 1).bit_count() + (n - p - 1).bit_count() - 1
                v2 = ((p - 1) & -(p - 1)).bit_length() - 1
                assert d == k - v2

    # 3. Verify a^(3)(1..8)
    a3 = [66, 68, 278, 1544, 2978, 53264, 1966124, 33030152]
    for w, n in enumerate(a3, start=1):
        m = n - 2
        assert m.bit_count() == w
        assert not has_delta0(m) and not has_delta1(m) and not has_delta2(m), f"a^(3)({w})={n} has Delta_c <= 2"
    print("  Delta_c=2 3-Type Classification ([6,2000]), 2^k Rigidity & a^(3)(1..8) -> OK")


def verify_lemoine_coverings():
    primes = [p for p in range(3, 20000, 2) if is_prime(p)]
    cases = [
        (4, 8, 3),
        (6, 9, 0),
        (8, 12, 2),
        (12, 27, 0),
        (24, 60, 22),
        (60, 68, 59),
        (120, 71, 60),
        (180, 72, 176),
    ]
    for L, w, e0 in cases:
        ps = [p for p in primes if pow(2, L, p) == 1]
        m = w - 1
        for r in range(1, m):
            ok = False
            for l in ps:
                be = pow(2, e0, l)
                if (2 + r * be) % l == 0 or (1 + (m - r) * be) % l == 0:
                    ok = True
                    break
            assert ok, f"Lemoine covering (L={L}, w={w}, e0={e0}) misses r={r}"

    # Verify concrete 32-bit and 49-bit exceptions have ZERO carry-optimal Lemoine pairs.
    for n, expected_w in ((2290649219, 8), (285942833483843, 9)):
        m = n - 1
        assert n % 4 == 3 and m.bit_count() == expected_w and (m & 4) == 0
        mhi = m ^ 2
        s = mhi
        while s:
            if s != mhi:
                q = 1 | (s >> 1)
                p = 1 | (mhi ^ s)
                assert not (is_prime(q) and is_prime(p)), f"Hit at n={n}: p={p}, q={q}"
            s = (s - 1) & mhi
    print("  Lemoine Dual-Residue Coverings (L=4..180) & Concrete 32/49-bit Exceptions -> OK")


def verify_semiprime_goldbach():
    a12 = [6, 8, 58, 280, 2142, 23054, 278998, 4546636]
    a22 = [6, 8, 16, 32, 232, 15682, 304144, 22364294]
    for w, n in enumerate(a12, start=1):
        m = n - 2
        assert m.bit_count() == w
        if w >= 2:
            msb = 1 << (m.bit_length() - 1)
            mlo = m ^ msb
            s = mlo
            while s:
                a, b = 1 | s, 1 | (m ^ s)
                assert not ((is_prime(a) and is_strict_semiprime(b)) or (is_prime(b) and is_strict_semiprime(a))), f"a_12({w})={n} hit ({a},{b})"
                s = (s - 1) & mlo
    for w, n in enumerate(a22, start=1):
        m = n - 2
        assert m.bit_count() == w
        if w >= 2:
            msb = 1 << (m.bit_length() - 1)
            mlo = m ^ msb
            s = mlo
            while s:
                a, b = 1 | s, 1 | (m ^ s)
                assert not (is_strict_semiprime(a) and is_strict_semiprime(b)), f"a_22({w})={n} hit ({a},{b})"
                s = (s - 1) & mlo
    print("  Pure Semiprime Carry-Optimal Goldbach (a_12(1..8), a_22(1..8)) -> OK")


if __name__ == "__main__":
    verify_delta2_and_rigidity()
    verify_lemoine_coverings()
    verify_semiprime_goldbach()
    print("ALL TOPIC BATCH 10 CHECKS PASSED.")
