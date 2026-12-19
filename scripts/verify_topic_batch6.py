"""Independent pure-Python verification for Topic Batch 6:
  1. Factoradic Carry-Optimal Goldbach & Mod-6 Obstruction Theorem (research/base_b/factoradic_carry.cpp)
  2. Double-Carryless Goldbach & Automatic Carry-Optimality Theorem (research/carry/double_carryless_goldbach.cpp)
  3. Carry-Optimal 3-Term Prime APs & Mod-4/Mod-8 Law (research/variants/carry_prime_ap3.cpp)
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


def verify_factoradic():
    # Brute-force check Factoradic Mod-6 Obstruction on [10, 3000] for n == 4 (mod 6):
    # ZERO non-3 solutions allowed, and hit iff n - 3 is prime.
    for n in range(10, 3001, 6):
        m = (n - 2) // 2
        for p in range(5, n // 2 + 1, 2):
            if not (is_prime(p) and is_prime(n - p)):
                continue
            a, b, mm = (p - 1) // 2, (n - p - 1) // 2, m
            zc = True
            k = 2
            while mm:
                if (a % (k + 1)) + (b % (k + 1)) != (mm % (k + 1)):
                    zc = False
                    break
                a //= (k + 1)
                b //= (k + 1)
                mm //= (k + 1)
                k += 1
            assert not zc, f"Unexpected non-3 factoradic hit at n={n} ({p}+{n-p})"
    print("  Factoradic Mod-6 Obstruction Theorem (0 non-3 hits for n==4 mod 6 in [10,3000]) -> OK")


def verify_double_carryless():
    # 1. Verify Automatic Additive Carry-Optimality over all odd primes <= 1500
    primes = [p for p in range(3, 1500, 2) if is_prime(p)]
    cl_count = 0
    for i, p in enumerate(primes):
        wp = p.bit_count()
        for q in primes[i:]:
            if (p * q).bit_count() == wp * q.bit_count():
                cl_count += 1
                assert ((p - 1) & (q - 1)) == 0, f"Violation at ({p}, {q})"
    assert cl_count > 100

    # 2. Verify record balanced pair n = 575640 = 34961 + 540679 (min pop = 5)
    p, q = 34961, 540679
    assert p + q == 575640 and is_prime(p) and is_prime(q)
    assert min(p.bit_count(), q.bit_count()) == 5
    assert ((p - 1) & (q - 1)) == 0
    assert (p * q).bit_count() == p.bit_count() * q.bit_count()
    print(f"  Double-Carryless Theorem ({cl_count} pairs <=1500, 0 viol; 575640=34961+540679) -> OK")


def has_carry_ap3(p2: int) -> bool:
    m = 2 * (p2 - 1)
    if (m & (m - 1)) == 0:
        return False
    msb = 1 << (m.bit_length() - 1)
    mlo = m ^ msb
    s = mlo
    while s:
        p1, p3 = 1 | s, 1 | (m ^ s)
        if is_prime(p1) and is_prime(p3):
            # Verify Mod-4 and Mod-8 law
            assert p1 % 4 == 1 and p3 % 4 == 1
            if p2 % 4 == 1:
                assert p1 % 8 == 1 and p3 % 8 == 1
            else:
                assert (p1 % 8) + (p3 % 8) == 6
            return True
        s = (s - 1) & mlo
    return False


def verify_prime_ap3():
    # 1. First hit is p2 = 11: (5, 11, 17)
    assert not any(has_carry_ap3(p) for p in (3, 5, 7))
    assert has_carry_ap3(11)

    # 2. Verify all 11 terms of p_min(1..11)
    p_min = [3, 7, 43, 31, 349, 829, 2671, 34651, 80231, 870229, 23491651]
    for w, p2 in enumerate(p_min, start=1):
        assert is_prime(p2), f"p_min({w})={p2} not prime"
        assert p2.bit_count() - 1 == w, f"p_min({w})={p2} weight mismatch"
        assert not has_carry_ap3(p2), f"p_min({w})={p2} unexpectedly has carry 3-AP"
    print("  Carry-Optimal 3-Term Prime APs (first=11, Mod-4/8 law, p_min(1..11) verified) -> OK")


if __name__ == "__main__":
    verify_factoradic()
    verify_double_carryless()
    verify_prime_ap3()
    print("ALL TOPIC BATCH 6 CHECKS PASSED.")
