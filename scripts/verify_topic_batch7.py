"""Independent pure-Python verification for Topic Batch 7:
  1. Primorial Carry-Optimal Goldbach & Cascade Obstruction Theorem (research/base_b/primorial_carry.cpp)
  2. Zero-Carry Lemoine Comet L_0(n) (research/lemoine/lemoine_comet.cpp)
  3. Zero-Carry Lemoine Variants & SG Mod-3 Duality Theorem (research/lemoine/lemoine_variants.cpp)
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


def is_twin(p: int) -> bool:
    return p >= 3 and is_prime(p) and (is_prime(p - 2) or is_prime(p + 2))


def is_sg(p: int) -> bool:
    return is_prime(p) and is_prime(2 * p + 1)


def is_p2(n: int) -> bool:
    if n < 2:
        return False
    if is_prime(n):
        return True
    d = 2
    while d * d <= n:
        if n % d == 0:
            return is_prime(n // d)
        d += 1 if d == 2 else 2
    return False


PRIMORIAL_RADIX = (2, 3, 5, 7, 11, 13, 17, 19, 23, 29)


def is_primorial_zero_carry(p: int, q: int) -> bool:
    a, b, m = (p - 1) // 2, (q - 1) // 2, (p + q - 2) // 2
    k = 1
    while m:
        r = PRIMORIAL_RADIX[k]
        if (a % r) + (b % r) != (m % r):
            return False
        a //= r
        b //= r
        m //= r
        k += 1
    return True


def verify_primorial():
    for n in range(6, 5001, 2):
        check_4 = (n % 6 == 4)
        check_6 = (n > 6 and n % 30 == 6)
        check_8 = (n > 8 and n % 210 == 8)
        check_28 = (n % 30 == 28)
        if not (check_4 or check_6 or check_8 or check_28):
            continue
        for p in range(3, n // 2 + 1, 2):
            if not (is_prime(p) and is_prime(n - p)):
                continue
            if is_primorial_zero_carry(p, n - p):
                assert not check_28, f"Unexpected 28 mod 30 hit at n={n} ({p}+{n-p})"
                if check_4:
                    assert p == 3, f"4 mod 6 non-3 hit at n={n} ({p}+{n-p})"
                if check_6:
                    assert p == 5, f"6 mod 30 non-5 hit at n={n} ({p}+{n-p})"
                if check_8:
                    assert p == 7, f"8 mod 210 non-7 hit at n={n} ({p}+{n-p})"
    print("  Primorial Cascade Obstruction (4 mod 6, 6 mod 30, 8 mod 210, 28 mod 30 in [6,5000]) -> OK")


def count_l0(n: int) -> int:
    m = n - 1
    cnt = 0
    if (m & 4) and m != 4 and is_prime(1 | (m ^ 4)):
        cnt += 1
    mhi = m ^ 2
    sub = mhi
    while True:
        t = 2 | sub
        p = 1 | (m ^ t)
        if p >= 3 and is_prime(t >> 1) and is_prime(p):
            cnt += 1
        if sub == 0:
            break
        sub = (sub - 1) & mhi
    return cnt


def verify_lemoine_comet():
    expected_first25 = [
        1, 0, 2, 0, 2, 1, 2, 0, 1, 0,
        4, 1, 1, 0, 7, 0, 1, 0, 2, 0,
        2, 1, 3, 0, 1,
    ]
    got = [count_l0(7 + 4 * i) for i in range(25)]
    assert got == expected_first25, f"L_0(7..103) mismatch: {got}"
    peak = count_l0(262143)
    assert peak == 3640, f"L_0(262143) expected 3640, got {peak}"
    print("  Lemoine Comet L_0(7..103) exact & peak L_0(262143)=3640 -> OK")


def has_lemoine_variant(n: int, mode: str) -> bool:
    m = n - 1
    if (m & 4) and m != 4:
        p = 1 | (m ^ 4)
        if is_prime(p):
            if mode == "chen":
                return True
            if mode == "sg" and is_sg(p):
                return True
    mhi = m ^ 2
    sub = mhi
    while True:
        t = 2 | sub
        p = 1 | (m ^ t)
        if p >= 3 and is_prime(p):
            q = t >> 1
            if mode == "chen" and is_p2(q):
                return True
            if mode == "twin" and is_twin(p) and is_twin(q):
                return True
            if mode == "sg" and is_sg(p) and is_sg(q):
                return True
        if sub == 0:
            break
        sub = (sub - 1) & mhi
    return False


def verify_lemoine_variants():
    # 1. Verify SG-Lemoine Mod-3 Duality Theorem on [7, 5000]
    for n in range(7, 5001, 4):
        m3 = n % 3
        if m3 == 0:
            continue
        if m3 == 1 and n > 7:
            assert not has_lemoine_variant(n, "sg"), f"Unexpected SG 1 mod 3 hit at n={n}"
        for p in range(5, n, 2):
            if not is_sg(p):
                continue
            rem = n - p
            if (rem & 1) or (p & rem) != 0:
                continue
            q = rem >> 1
            if q > 3 and is_sg(q):
                raise AssertionError(f"SG Mod-3 Duality violation at n={n}: p={p}, q={q}")

    # 2. Verify minimal exception sequences
    b_chen = [11, 43, 179, 5267, 4763, 116003, 2459267]
    for w, n in enumerate(b_chen, start=2):
        assert n % 4 == 3 and (n - 1).bit_count() == w
        assert not has_lemoine_variant(n, "chen"), f"b_Chen({w})={n} unexpectedly succeeded"

    b_twin = [7, 43, 59, 119, 687, 479, 1007, 4047, 4079, 28591, 32687, 220919, 912359, 1767151, 8234491]
    for w, n in enumerate(b_twin, start=2):
        assert n % 4 == 3 and (n - 1).bit_count() == w
        assert not has_lemoine_variant(n, "twin"), f"b_Twin({w})={n} unexpectedly succeeded"

    b_sg0 = [27, 171, 159, 939, 927, 3927, 3063, 20319, 20463, 56823, 245103, 912363, 2087163, 6094323]
    for w, n in enumerate(b_sg0, start=3):
        assert n % 12 == 3 and (n - 1).bit_count() == w
        assert not has_lemoine_variant(n, "sg"), f"b_SG0({w})={n} unexpectedly succeeded"

    print("  Lemoine Variants (SG Mod-3 Duality [7,5000]; b_Chen(2..8), b_Twin(2..16), b_SG0(3..16)) -> OK")


if __name__ == "__main__":
    verify_primorial()
    verify_lemoine_comet()
    verify_lemoine_variants()
    print("ALL TOPIC BATCH 7 CHECKS PASSED.")
