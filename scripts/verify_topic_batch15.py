"""Independent pure-Python verifier for Topic Batch 15:
  1. research/variants/carry_polignac_k_gaps.cpp
     - Direct binary borrow-count check of D_ord(2k; 50000) and D_0(2k; 50000) for
       2k = 2..30, plus Mod-4 / Mod-8 Locking Laws (0 violations).
  2. research/covering/covering_baseb_2class.cpp
     - Independently verifies the 2-class universal base-b covering algebra AND
       exhaustive deterministic 64-bit Miller-Rabin zero-hit property for all 13
       concrete sub-64-bit exceptions across bases {3, 4, 6, 10}.
  3. research/lemoine/lemoine_minimal_witness.cpp
     - Direct brute-force q_{0,min}(n) on n == 3 mod 4 in [7, 5003], verifying
       n == 3 mod 8 => q == 1 mod 4, max run = 2 (q=5 ending n=207), and the
       first 10 records of the q_{0,min} ladder.
"""


def is_prime(n: int) -> bool:
    if n < 2:
        return False
    for p in (2, 3, 5, 7, 11, 13, 17, 19, 23, 29, 31, 37):
        if n == p:
            return True
        if n % p == 0:
            return False
    d = n - 1
    s = 0
    while (d & 1) == 0:
        d >>= 1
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


def ripple_borrows(p: int, q: int) -> int:
    borrows = 0
    b = 0
    while p or q:
        d = (p & 1) - (q & 1) - b
        if d < 0:
            borrows += 1
            b = 1
        else:
            b = 0
        p >>= 1
        q >>= 1
    return borrows


def verify_topic1_polignac() -> None:
    lim = 50000
    odd_primes = [p for p in range(3, lim + 1, 2) if is_prime(p)]
    prime_set = set(odd_primes)
    for g in range(2, 32, 2):
        need_m4 = (g & 2) != 0
        need_m8 = (g & 4) != 0
        d_ord = 0
        d0 = 0
        for q in odd_primes:
            p = q + g
            if p > lim:
                break
            if p in prime_set:
                d_ord += 1
                b0 = ripple_borrows(p, q) == 0
                a0 = (q & g) == 0
                assert b0 == a0, f"Borrow mismatch at gap={g}, q={q}"
                if b0:
                    d0 += 1
                    if need_m4:
                        assert (q & 3) == 1, f"Mod-4 lock violated at gap={g}, q={q}"
                    if need_m8:
                        assert (q & 4) == 0, f"Mod-8 lock violated at gap={g}, q={q}"
        assert d_ord > 0 and d0 > 0
    print("Topic 1 OK: carry_polignac_k_gaps (borrows & Mod-4/8 locks [2,30] <=50000)")


def digit_sum(x: int, b: int) -> int:
    s = 0
    while x:
        s += x % b
        x //= b
    return s


def is_baseb_2class_covered(b: int, L: int, e0: int, e1: int, m0: int, m1: int) -> bool:
    ps = [p for p in range(3, 20001, 2) if b % p != 0 and is_prime(p) and pow(b, L, p) == 1]
    pb = [(pow(b, e0, l), pow(b, e1, l)) for l in ps]
    for r0 in range(m0 + 1):
        for r1 in range(m1 + 1):
            if (r0 == 0 and r1 == 0) or (r0 == m0 and r1 == m1):
                continue
            ok = False
            for l, (b0, b1) in zip(ps, pb):
                p_mod = (1 + r0 * b0 + r1 * b1) % l
                q_mod = (1 + (m0 - r0) * b0 + (m1 - r1) * b1) % l
                if p_mod == 0 or q_mod == 0:
                    ok = True
                    break
            if not ok:
                return False
    return True


def verify_topic2_covering_baseb_2class() -> None:
    cases = [
        # (b, w, n, L, e0, e1, m0, m1, f0, f1)
        (3, 4, 125524474634, 12, 10, 11, 2, 2, 10, 11),
        (4, 4, 20562, 4, 2, 3, 2, 2, 2, 3),
        (4, 5, 1118482, 4, 0, 2, 2, 3, 4, 2),
        (4, 6, 1342505042, 6, 2, 3, 3, 3, 2, 3),
        (4, 7, 282578800148802, 4, 0, 3, 6, 1, 4, 3),
        (4, 8, 73300775170, 4, 0, 2, 4, 4, 4, 6),
        (4, 9, 293203100738, 4, 1, 3, 4, 5, 5, 3),
        (6, 4, 16927022529506, 6, 1, 5, 1, 3, 7, 5),
        (6, 5, 789747150075853682, 6, 4, 5, 1, 4, 4, 5),
        (6, 6, 609830288118938, 4, 2, 3, 1, 5, 6, 3),
        (10, 4, 11001102, 4, 2, 3, 2, 2, 2, 3),
        (10, 5, 101010101002, 4, 1, 3, 2, 3, 5, 3),
        (10, 6, 1100001100001102, 6, 2, 3, 3, 3, 2, 3),
    ]
    for b, w, n, L, e0, e1, m0, m1, f0, f1 in cases:
        assert is_baseb_2class_covered(b, L, e0, e1, m0, m1), (
            f"Covering failed for b={b}, w={w}"
        )
        weights = [b ** (f0 + i * L) for i in range(m0)] + [b ** (f1 + i * L) for i in range(m1)]
        M = sum(weights)
        assert n == M + 2 and (n & 1) == 0 and digit_sum(M, b) == w
        total_sub = (1 << (w - 1)) - 1
        for mask in range(1, total_sub + 1):
            s = sum(weights[i] for i in range(w - 1) if (mask >> i) & 1)
            p = 1 + s
            q = 1 + (M - s)
            assert not (p > b and q > b and is_prime(p) and is_prime(q)), (
                f"Hit found for b={b}, n={n}: ({p}, {q})"
            )
    print(f"Topic 2 OK: covering_baseb_2class ({len(cases)} coverings & MR-verified exceptions)")


def verify_topic3_lemoine_min_witness() -> None:
    lim = 5003
    odd_primes = {p for p in range(3, lim + 1, 2) if is_prime(p)}
    cur_q = 0
    cur_len = 0
    max_run = 0
    max_run_q = 0
    max_run_n = 0
    max_q = 0
    records = []

    for n in range(7, lim + 1, 4):
        q0 = 0
        if (n - 4) in odd_primes and ((n - 4) & 4) == 0:
            q0 = 2
        else:
            for q in range(3, (n - 3) // 2 + 1, 2):
                p = n - 2 * q
                if q in odd_primes and p in odd_primes and (p & (2 * q)) == 0:
                    q0 = q
                    break
        if (n & 7) == 3 and q0 > 0:
            assert q0 != 2 and (q0 & 3) == 1, f"Mod-8 law violated at n={n}, q0={q0}"
        if q0 > max_q:
            max_q = q0
            records.append((n, q0))
        if q0 > 0 and q0 == cur_q:
            cur_len += 1
        else:
            cur_q = q0
            cur_len = 1 if q0 > 0 else 0
        if cur_q > 0 and cur_len > max_run:
            max_run = cur_len
            max_run_q = cur_q
            max_run_n = n

    assert (max_run, max_run_q, max_run_n) == (2, 5, 207), (
        f"max_run={(max_run, max_run_q, max_run_n)} != (2, 5, 207)"
    )
    exp_rec = [
        (7, 2), (27, 5), (31, 7), (39, 17), (55, 19),
        (91, 37), (151, 67), (187, 73), (211, 97), (427, 193),
    ]
    assert records[:10] == exp_rec, f"records mismatch: {records[:10]}"
    print("Topic 3 OK: lemoine_minimal_witness (Mod-8 law, run=2 & first 10 records verified)")


if __name__ == "__main__":
    verify_topic1_polignac()
    verify_topic2_covering_baseb_2class()
    verify_topic3_lemoine_min_witness()
    print("TOPIC BATCH 15 VERIFICATION PASSED")
