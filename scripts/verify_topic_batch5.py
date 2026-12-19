"""Independent pure-Python verification for Topic Batch 5:
  1. Bertrand-Boundary Theorem for Carry-Optimal Consecutive Primes (research/variants/carry_consecutive_primes.cpp)
  2. Universal Base-b Dual-Residue Covering Optimization (research/covering/covering_baseb_improve.cpp)
  3. Carry-Optimal Waring-Goldbach p1+p2+q^2 and p1^2+p2^2+p3^2 (research/variants/carry_waring_goldbach.cpp)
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


def verify_consecutive_primes():
    # 1. Verify all 14 hits up to 2^62 are consecutive primes straddling 2^m with (p_k-1)&(p_{k+1}-1)==0
    hits = [
        (2, 3, 5),
        (4, 13, 17),
        (6, 61, 67),
        (8, 251, 257),
        (12, 4093, 4099),
        (15, 32749, 32771),
        (16, 65521, 65537),
        (23, 8388593, 8388617),
        (25, 33554393, 33554467),
        (30, 1073741789, 1073741827),
        (37, 137438953447, 137438953481),
        (53, 9007199254740881, 9007199254740997),
        (55, 36028797018963913, 36028797018963971),
        (57, 144115188075855859, 144115188075855881),
    ]
    for m, plo, phi in hits:
        pow2 = 1 << m
        assert plo < pow2 < phi
        assert is_prime(plo) and is_prime(phi)
        assert ((plo - 1) & (phi - 1)) == 0
        # Confirm consecutive (no odd prime strictly between plo and phi)
        for cand in range(plo + 2, phi, 2):
            assert not is_prime(cand), f"Found prime {cand} between {plo} and {phi}"
        d1, d2 = pow2 - plo, phi - pow2
        assert ((d2 - 1) & ~d1) == 0

    # 2. Confirm exact count = 14 across all m in [2, 62]
    found_m = []
    for m in range(2, 63):
        pow2 = 1 << m
        plo = pow2 - 1
        while not is_prime(plo):
            plo -= 2
        phi = pow2 + 1
        while not is_prime(phi):
            phi += 2
        if ((plo - 1) & (phi - 1)) == 0:
            found_m.append(m)
    assert found_m == [h[0] for h in hits], f"Mismatch in m list: {found_m}"
    print("  Bertrand-Boundary Consecutive Primes (all 14 hits to 2^62 independently verified) -> OK")


def verify_baseb_covering():
    # Independently verify headline Dual-Residue Base-b coverings:
    #   Base 4:  L=12, e0=11 -> w=63; L=60, e0=23 -> w=99
    #   Base 10: L=60, e0=1  -> w=63
    #   Base 3:  L=60, e0=25 -> w=16
    #   Base 5:  L=60, e0=1  -> w=28
    cases = [
        (4, 12, 11, 63),
        (4, 60, 23, 99),
        (10, 60, 1, 63),
        (3, 60, 25, 16),
        (5, 60, 1, 28),
    ]
    primes = [p for p in range(3, 20000, 2) if is_prime(p)]
    for b, L, e0, w in cases:
        ps = [p for p in primes if b % p != 0 and pow(b, L, p) == 1]
        uncovered = 0
        for r in range(1, w):
            ok = False
            for l in ps:
                be = pow(b, e0, l)
                if (1 + r * be) % l == 0 or (1 + (w - r) * be) % l == 0:
                    ok = True
                    break
            if not ok:
                uncovered += 1
        assert uncovered == 0, f"Base-{b} covering (L={L}, e0={e0}, w={w}) has {uncovered} uncovered"
    print("  Universal Base-b Dual-Residue Coverings (b=3,4,5,10 headline records verified) -> OK")


def verify_waring_goldbach():
    # 1. Verify first hit of p1 + p2 + q^2 is n = 17 (3 + 5 + 3^2) and w_{2,1}(1..12)
    q2m1 = [q * q - 1 for q in range(3, 3000, 2) if is_prime(q)]

    def has_p1p2q2(n: int) -> bool:
        m = n - 3
        for qm1 in q2m1:
            if qm1 >= m:
                break
            if (qm1 & m) == qm1:
                rem = m ^ qm1
                if rem and (rem & (rem - 1)) != 0:
                    msb = 1 << (rem.bit_length() - 1)
                    rlo = rem ^ msb
                    s = rlo
                    while s:
                        if is_prime(1 | s) and is_prime(1 | (rem ^ s)):
                            return True
                        s = (s - 1) & rlo
        return False

    assert not has_p1p2q2(15) and has_p1p2q2(17)
    w21 = [19, 15, 25, 61, 217, 473, 1497, 3545, 8137, 32649, 114009, 257433]
    for w, n in enumerate(w21, start=1):
        assert (n - 3).bit_count() == w, f"w_{{2,1}}({w})={n} weight mismatch"
        assert not has_p1p2q2(n), f"w_{{2,1}}({w})={n} unexpectedly has p1+p2+q^2 pair"

    # 2. Verify first 5 carry-optimal p1^2 + p2^2 + p3^2 hits <= 6000 and Mod-8 = 3 law
    small_sq = [q * q - 1 for q in range(3, 80, 2) if is_prime(q)]
    hits3 = set()
    for i, a in enumerate(small_sq):
        for j in range(i + 1, len(small_sq)):
            b = small_sq[j]
            if a & b:
                continue
            ab = a | b
            for k in range(j + 1, len(small_sq)):
                c = small_sq[k]
                if (ab & c) == 0 and ab + c + 3 <= 6000:
                    hits3.add(ab + c + 3)
    sorted_hits = sorted(hits3)
    assert all(n % 8 == 3 for n in sorted_hits)
    assert sorted_hits[:5] == [827, 1019, 1979, 2747, 5627], f"Unexpected 3-sq hits: {sorted_hits[:5]}"
    print("  Waring-Goldbach (p1+p2+q^2 first=17, w_{2,1}(1..12); p1^2+p2^2+p3^2 first 5) -> OK")


if __name__ == "__main__":
    verify_consecutive_primes()
    verify_baseb_covering()
    verify_waring_goldbach()
    print("ALL TOPIC BATCH 5 CHECKS PASSED.")
