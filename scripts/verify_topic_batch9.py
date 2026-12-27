"""Independent pure-Python verification for Topic Batch 9:
  1. Composite-Base Zero-Carry Goldbach & Divisibility-Chain Dominance (research/base_b/composite_base_carry.cpp)
  2. Mobius-Signed Carry-Optimal Estermann & Cancellation (research/variants/carry_mobius_goldbach.cpp)
  3. Bitwise-AND Law & Carry-Position Spectrum j_min(n) (research/carry/carry_position_spectrum.cpp)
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
    for a in (2, 3, 5, 7, 11, 13, 17, 19, 23, 29, 31, 37):
        if a >= n:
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


def is_base_zc(a: int, b: int, base: int) -> bool:
    while a or b:
        if (a % base) + (b % base) >= base:
            return False
        a //= base
        b //= base
    return True


def mobius(n: int) -> int:
    if n == 1:
        return 1
    k = 0
    d = 2
    while d * d <= n:
        if n % d == 0:
            n //= d
            if n % d == 0:
                return 0
            k += 1
        d += 1 if d == 2 else 2
    if n > 1:
        k += 1
    return -1 if (k & 1) else 1


def verify_composite_bases():
    b12_mod10_non3 = 0
    for n in range(6, 4001, 2):
        check6 = (n % 6 == 4)
        check12_4 = (n % 12 == 4)
        check12_10 = (n % 12 == 10)
        if not (check6 or check12_4 or check12_10):
            continue
        for p in range(3, n // 2 + 1, 2):
            q = n - p
            if not (is_prime(p) and is_prime(q)):
                continue
            if check6 and p > 3 and is_base_zc(p - 1, q - 1, 6):
                raise AssertionError(f"Base-6 4 mod 6 non-3 hit at n={n} ({p}+{q})")
            if check12_4 and p > 3 and is_base_zc(p - 1, q - 1, 12):
                raise AssertionError(f"Base-12 4 mod 12 non-3 hit at n={n} ({p}+{q})")
            if check12_10 and p > 3 and is_base_zc(p - 1, q - 1, 12):
                b12_mod10_non3 += 1
    assert b12_mod10_non3 > 0 and is_base_zc(4, 4, 12) and is_base_zc(4, 16, 12)

    # Divisibility-Chain Dominance on [20, 2000] for p, q > 16.
    for n in range(20, 2001, 2):
        g2 = g4 = g8 = g16 = 0
        for p in range(17, n // 2 + 1, 2):
            q = n - p
            if q <= 16 or not (is_prime(p) and is_prime(q)):
                continue
            a, b = p - 1, q - 1
            if (a & b) == 0:
                g2 += 1
            if is_base_zc(a, b, 4):
                g4 += 1
            if is_base_zc(a, b, 8):
                g8 += 1
            if is_base_zc(a, b, 16):
                g16 += 1
        assert g16 >= g4 >= g2 and g8 >= g2, f"Dominance violation at n={n}"

    # Verify Base-4 vs Base-8 non-dominance counterexample 60 = 23 + 37.
    assert is_prime(23) and is_prime(37)
    assert is_base_zc(22, 36, 4) and not is_base_zc(22, 36, 8)
    print("  Composite Bases 6/8/12 (mod obstructions, 16>=4>=2 & 8>=2 dominance, 60=23+37) -> OK")


def has_mobius_sign(n: int, sign: int) -> bool:
    m = n - 2
    s = (m - 1) & m
    while s:
        if is_prime(1 | s) and mobius(1 | (m ^ s)) == sign:
            return True
        s = (s - 1) & m
    return False


def verify_mobius_estermann():
    e_pos = [6, 8, 16, 92, 2142, 39562, 1475906]
    e_neg = [6, 12, 52, 62, 188, 6924, 267172, 13434932]
    for w, n in enumerate(e_pos, start=1):
        assert (n - 2).bit_count() == w
        assert not has_mobius_sign(n, 1), f"e_+({w})={n} unexpectedly has mu=+1 pair"
    for w, n in enumerate(e_neg, start=1):
        assert (n - 2).bit_count() == w
        assert not has_mobius_sign(n, -1), f"e_-({w})={n} unexpectedly has mu=-1 pair"

    # Spot-check S_mu(100) and C_sf(100) (M = 98 = 0b1100010).
    m = 98
    smu = csf = 0
    s = (m - 1) & m
    while s:
        if is_prime(1 | s):
            mu = mobius(1 | (m ^ s))
            if mu != 0:
                smu += mu
                csf += 1
        s = (s - 1) & m
    assert csf > 0 and abs(smu) <= csf
    print(f"  Mobius-Signed Estermann (e_+(1..7), e_-(1..8); S_mu(100)={smu}, C_sf(100)={csf}) -> OK")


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


def smallest_delta1_j(m: int) -> int:
    t = (m >> 1) & ~m & ~1
    while t:
        lsb = t & -t
        j = lsb.bit_length() - 1
        t ^= lsb
        b = 1 << j
        r = m ^ (1 << (j + 1))
        if r == 0:
            if is_prime(1 | b):
                return j
            continue
        msb_r = 1 << (r.bit_length() - 1)
        rlo = r ^ msb_r
        s = rlo
        while True:
            if is_prime(1 | b | s) and is_prime(1 | b | (r ^ s)):
                return j
            if s == 0:
                break
            s = (s - 1) & rlo
    return 0


def verify_carry_position():
    # 1. Bitwise-AND Law brute-force on [6, 3000]
    checked = 0
    for n in range(6, 3001, 2):
        m = n - 2
        w = m.bit_count()
        for p in range(3, n // 2 + 1, 2):
            q = n - p
            if not (is_prime(p) and is_prime(q)):
                continue
            delta = (p - 1).bit_count() + (q - 1).bit_count() - w
            by_delta = (delta == 1)
            high_shared = (p & q) & ~1
            by_and = False
            if high_shared != 0 and (high_shared & (high_shared - 1)) == 0:
                j = high_shared.bit_length() - 1
                bj = 1 << j
                bj1 = 1 << (j + 1)
                if ((m & bj1) != 0 and (m & bj) == 0 and
                        ((p - 1) & bj1) == 0 and ((q - 1) & bj1) == 0 and
                        ((p - 1 - bj) & (q - 1 - bj)) == 0):
                    by_and = True
            assert by_delta == by_and, f"Bitwise-AND mismatch at n={n} ({p}+{q})"
            if by_delta:
                checked += 1
    assert checked > 1000

    # 2. First 10 (n, j_min(n)) for Delta_c*(n) = 1
    first10 = []
    for n in range(6, 100, 2):
        m = n - 2
        if has_delta0(m):
            continue
        j = smallest_delta1_j(m)
        if j > 0:
            first10.append((n, j))
            if len(first10) == 10:
                break
    expected = [(6, 1), (10, 2), (12, 2), (14, 1), (34, 4), (36, 4), (42, 2), (52, 3), (62, 1), (70, 1)]
    assert first10 == expected, f"First 10 (n, j_min) mismatch: {first10}"
    print(f"  Bitwise-AND Law ({checked} pairs [6,3000], 0 viol) & first 10 (n, j_min) -> OK")


if __name__ == "__main__":
    verify_composite_bases()
    verify_mobius_estermann()
    verify_carry_position()
    print("ALL TOPIC BATCH 9 CHECKS PASSED.")
