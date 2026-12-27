"""Independent pure-Python verification for Topic Batch 8:
  1. Zero-Carry Prime-Power Lemoine (research/lemoine/lemoine_prime_powers.cpp)
  2. MSB-Tight Carry-Optimal Goldbach & Dyadic Separation (research/carry/carry_msb_spectrum.cpp)
  3. Zero-Carry Lemoine Directed Graph L_0->(2^B) (research/graphs/lemoine_carry_graph.cpp)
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


def verify_lemoine_prime_powers():
    lim = 5001
    t2 = [8] + [2 * q * q for q in range(3, 60, 2) if is_prime(q) and 2 * q * q <= lim]
    t3 = [16] + [2 * q * q * q for q in range(3, 20, 2) if is_prime(q) and 2 * q * q * q <= lim]

    first2, first3 = None, None
    for n in range(11, lim + 1, 2):
        m16 = n & 15
        m32 = n & 31
        for v in t2:
            if v >= n:
                break
            p = n - v
            if (p & v) == 0 and is_prime(p):
                if first2 is None:
                    first2 = n
                assert m16 not in (1, 5), f"p+2q^2 forbidden mod-16 hit at n={n} ({p}+{v})"
                if m16 in (9, 13):
                    assert v == 8, f"p+2q^2 odd-q hit at n={n} ({p}+{v})"
        for v in t3:
            if v >= n:
                break
            p = n - v
            if (p & v) == 0 and is_prime(p):
                if first3 is None:
                    first3 = n
                assert m32 not in (1, 5, 9, 13), f"p+2q^3 forbidden mod-32 hit at n={n} ({p}+{v})"
                if (n & 3) == 1:
                    assert v == 16, f"p+2q^3 odd-q hit at n={n} ({p}+{v})"
    assert first2 == 11, f"Expected first p+2q^2 = 11, got {first2}"
    assert first3 == 19, f"Expected first p+2q^3 = 19, got {first3}"
    print("  Zero-Carry Prime-Power Lemoine ([11,5001] mod-16/32 obstructions; first 11, 19) -> OK")


def has_msb_tight(n: int) -> bool:
    m = n - 2
    if m.bit_count() < 2:
        return False
    b = m.bit_length() - 1
    m1 = m ^ (1 << b)
    b2 = m1.bit_length() - 1
    mrem = m1 ^ (1 << b2)
    base_p = 1 | (1 << b2)
    base_q = 1 | (1 << b)
    s = mrem
    while True:
        if is_prime(base_p | s) and is_prime(base_q | (mrem ^ s)):
            return True
        if s == 0:
            break
        s = (s - 1) & mrem
    return False


def verify_msb_spectrum():
    # 1. Dyadic Separation Theorem brute-force on [6, 3000]
    checked = 0
    for n in range(6, 3001, 2):
        m = n - 2
        if (m & (m - 1)) == 0:
            continue
        b = m.bit_length() - 1
        m1 = m ^ (1 << b)
        b2 = m1.bit_length() - 1
        for p in range(3, n // 2, 2):
            q = n - p
            if ((p - 1) & (q - 1)) == 0 and is_prime(p) and is_prime(q):
                checked += 1
                assert p.bit_length() - 1 <= b2, f"msb(p) > b2 at n={n} ({p}+{q})"
                assert q.bit_length() - 1 == b, f"msb(q) != b at n={n} ({p}+{q})"
                if b - b2 >= 2:
                    assert 2 * p < q, f"2p >= q at n={n} ({p}+{q})"
    assert checked > 1000

    # 2. Verify a_tight(1..12)
    a_tight = [6, 12, 40, 62, 188, 446, 892, 3998, 15472, 89044, 759568, 7884644]
    for w, n in enumerate(a_tight, start=1):
        assert (n - 2).bit_count() == w, f"a_tight({w})={n} weight mismatch"
        assert not has_msb_tight(n), f"a_tight({w})={n} unexpectedly has MSB-tight pair"
    print(f"  Dyadic Separation ({checked} pairs [6,3000], 0 viol) & a_tight(1..12) -> OK")


def verify_lemoine_graph():
    expected = {
        8: (53, 31, 151, 25, 16, 17, 7),
        10: (171, 97, 976, 83, 53, 257, 68),
    }
    for B, (eVp, eVq, eE, eIn2, eMaxOut, eMaxOutP, eMutual) in expected.items():
        odd_p = [p for p in range(3, 1 << B, 2) if is_prime(p)]
        all_q = [2] + [q for q in range(3, 1 << (B - 1), 2) if is_prime(q)]
        assert len(odd_p) == eVp and len(all_q) == eVq
        edges = 0
        in2 = 0
        best_out = (-1, 0)
        for p in odd_p:
            out_d = 0
            for q in all_q:
                if (p & (2 * q)) == 0:
                    out_d += 1
                    if q == 2:
                        in2 += 1
            edges += out_d
            if (p & 7) == 7:
                assert out_d == 0, f"p={p} == 7 mod 8 has outDeg={out_d}"
            if (p & 7) == 3:
                assert out_d == 1, f"p={p} == 3 mod 8 has outDeg={out_d}"
            if out_d > best_out[0]:
                best_out = (out_d, p)
        assert edges == eE, f"B={B}: E={edges} != {eE}"
        assert in2 == eIn2, f"B={B}: inDeg(2)={in2} != {eIn2}"
        assert best_out == (eMaxOut, eMaxOutP), f"B={B}: maxOut={best_out} != {(eMaxOut, eMaxOutP)}"

        odd_q = [q for q in all_q if q >= 3]
        mutual = 0
        for i, p in enumerate(odd_q):
            for q in odd_q[i + 1:]:
                if (p & (2 * q)) == 0 and (q & (2 * p)) == 0:
                    mutual += 1
        assert mutual == eMutual, f"B={B}: mutual={mutual} != {eMutual}"
    print("  Lemoine Directed Graph L_0->(2^B) (B=8,10 O(V^2) exact match; Mod-8 dichotomy) -> OK")


if __name__ == "__main__":
    verify_lemoine_prime_powers()
    verify_msb_spectrum()
    verify_lemoine_graph()
    print("ALL TOPIC BATCH 8 CHECKS PASSED.")
