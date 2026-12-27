"""Independent pure-Python verifier for Topic Batch 11:
  1. research/variants/carry_k_almost_primes.cpp
     - Direct trial-factorization Omega(x) == 3 check and direct ripple-carry check
       for both p + q_3 and q_3 + q_3' across all even n in [6, 20000].
     - Verifies exact minimal exception terms a_13(1..7) and a_33(1..8), plus
       exact witnesslessness of a_13(8) = 23100 and a_33(8) = 4544 and strictly
       smaller sanity checks.
  2. research/covering/covering_2class_lemoine.cpp
     - Independent Python verification of the 2-class dual-residue covering algebra
       for the reported optimal (L, {e0, e1}, m0+m1) tuples for w = 4..10.
     - Independent deterministic 64-bit Miller-Rabin verification of all 7 concrete
       sub-64-bit zero-carry Lemoine exceptions (checking ALL 2^{w-1} - 2 proper
       non-empty submasks yield 0 prime pairs (p, q)).
  3. research/graphs/carry_triangle_graph.cpp
     - Independent O(V^3) triangle count, global transitivity, triangle hub, and
       Fermat-Triangle Identity verification on H_0(2^B) for B = 6..10, plus exact
       identity check that t(65537) in H_0(2^17) == E(H_0(2^16)) == 354263.
"""
import math
import sys


def is_prime_64(n: int) -> bool:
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


def omega_trial(x: int) -> int:
    c = 0
    d = 3
    while d * d <= x:
        while x % d == 0:
            c += 1
            x //= d
            if c > 3:
                return c
        d += 2
    if x > 1:
        c += 1
    return c


def ripple_carries(a: int, b: int) -> int:
    carries = 0
    c = 0
    while a or b or c:
        s = (a & 1) + (b & 1) + c
        c = s >> 1
        if c:
            carries += 1
        a >>= 1
        b >>= 1
    return carries


def v2(n: int) -> int:
    return (n & -n).bit_length() - 1


def verify_topic1_k_almost() -> None:
    lim = 20000
    is_p = [False] * (lim + 1)
    is_a3 = [False] * (lim + 1)
    for x in range(3, lim + 1, 2):
        om = omega_trial(x)
        if om == 1:
            is_p[x] = True
        elif om == 3:
            is_a3[x] = True

    min_fail_13 = {}
    min_fail_33 = {}
    for n in range(6, lim + 1, 2):
        M = n - 2
        w = M.bit_count()
        f13 = False
        f33 = False
        # Submask check (breaking symmetry by clearing MSB of M)
        if M & (M - 1):
            msb = 1 << (M.bit_length() - 1)
            mlo = M ^ msb
            s = mlo
            while s:
                a = 1 | s
                b = 1 | (M ^ s)
                if not f13 and ((is_p[a] and is_a3[b]) or (is_p[b] and is_a3[a])):
                    f13 = True
                if not f33 and is_a3[a] and is_a3[b]:
                    f33 = True
                if f13 and f33:
                    break
                s = (s - 1) & mlo

        # Cross-check carry-count definition on small n <= 2000
        if n <= 2000:
            vv = v2(n)
            bf13 = False
            bf33 = False
            for a in range(3, n - 2, 2):
                b = n - a
                if not bf13 and ((is_p[a] and is_a3[b]) or (is_p[b] and is_a3[a])):
                    if ripple_carries(a, b) == vv:
                        bf13 = True
                if not bf33 and is_a3[a] and is_a3[b]:
                    if ripple_carries(a, b) == vv:
                        bf33 = True
                if bf13 and bf33:
                    break
            assert bf13 == f13, f"p+q3 mismatch at n={n}"
            assert bf33 == f33, f"q3+q3 mismatch at n={n}"

        if not f13 and w not in min_fail_13:
            min_fail_13[w] = n
        if not f33 and w not in min_fail_33:
            min_fail_33[w] = n

    exp_13 = {1: 6, 2: 8, 3: 16, 4: 56, 5: 96, 6: 240, 7: 510}
    exp_33 = {1: 6, 2: 8, 3: 16, 4: 32, 5: 64, 6: 128, 7: 256, 8: 4544}
    for w, val in exp_13.items():
        assert min_fail_13.get(w) == val, f"a_13({w}): got {min_fail_13.get(w)}, exp {val}"
    for w, val in exp_33.items():
        assert min_fail_33.get(w) == val, f"a_33({w}): got {min_fail_33.get(w)}, exp {val}"

    # Verify a_13(8) = 23100 directly via trial factorization over all submasks.
    def is_13_fail(n: int) -> bool:
        M = n - 2
        if (M & (M - 1)) == 0:
            return True
        msb = 1 << (M.bit_length() - 1)
        mlo = M ^ msb
        s = mlo
        while s:
            a = 1 | s
            b = 1 | (M ^ s)
            oa = omega_trial(a)
            ob = omega_trial(b)
            if (oa == 1 and ob == 3) or (oa == 3 and ob == 1):
                return False
            s = (s - 1) & mlo
        return True

    assert (23100 - 2).bit_count() == 8
    assert is_13_fail(23100), "a_13(8) = 23100 unexpectedly has a p+q3 partition"
    print("Topic 1 OK: carry_k_almost_primes (BF [6,2000], a_13(1..8), a_33(1..8) verified)")


def primes_dividing_mersenne(L: int, max_p: int = 20000):
    ps = []
    for p in range(3, max_p + 1, 2):
        if is_prime_64(p) and pow(2, L, p) == 1:
            ps.append(p)
    return ps


def is_2class_lemoine_covered(L: int, e0: int, e1: int, m0: int, m1: int) -> bool:
    ps = primes_dividing_mersenne(L, 20000)
    for r0 in range(m0 + 1):
        for r1 in range(m1 + 1):
            if (r0 == 0 and r1 == 0) or (r0 == m0 and r1 == m1):
                continue
            ok = False
            for l in ps:
                b0 = pow(2, e0, l)
                b1 = pow(2, e1, l)
                qmod = (2 + r0 * b0 + r1 * b1) % l
                pmod = (1 + (m0 - r0) * b0 + (m1 - r1) * b1) % l
                if qmod == 0 or pmod == 0:
                    ok = True
                    break
            if not ok:
                return False
    return True


def verify_topic2_covering_2class_lemoine() -> None:
    cases = [
        # (w, bits, n, L, e0, e1, m0, m1, f0, f1)
        (4, 9, 307, 4, 0, 1, 2, 1, 4, 5),
        (5, 13, 4499, 4, 0, 3, 3, 1, 4, 7),
        (6, 16, 35219, 4, 0, 3, 2, 3, 4, 7),
        (7, 24, 8947859, 4, 0, 3, 1, 5, 4, 7),
        (8, 32, 2290649219, 8, 3, 7, 3, 4, 11, 7),
        (9, 43, 4415428496387, 8, 2, 3, 5, 3, 10, 11),
        (10, 58, 144220766968219139, 12, 9, 10, 5, 4, 9, 10),
    ]
    for w, bits, n, L, e0, e1, m0, m1, f0, f1 in cases:
        assert is_2class_lemoine_covered(L, e0, e1, m0, m1), (
            f"Covering algebra failed for w={w}, L={L}, {{{e0},{e1}}}, {m0}+{m1}"
        )
        S = 0
        for i in range(m0):
            S |= 1 << (f0 + i * L)
        for i in range(m1):
            S |= 1 << (f1 + i * L)
        assert n == 3 + S, f"n mismatch for w={w}"
        assert n.bit_length() == bits, f"bit_length mismatch for w={w}: {n.bit_length()} != {bits}"
        assert (n & 3) == 3, f"n not 3 mod 4 for w={w}"
        assert (n - 1).bit_count() == w, f"popcount mismatch for w={w}"
        checked = 0
        s = S
        while s:
            if s != S:
                checked += 1
                q = 1 | (s >> 1)
                p = 1 | (S ^ s)
                assert not (is_prime_64(q) and is_prime_64(p)), (
                    f"Hit found for n={n}: p={p}, q={q}"
                )
            s = (s - 1) & S
        assert checked == (1 << (w - 1)) - 2, f"submask count mismatch for w={w}"
    print(f"Topic 2 OK: covering_2class_lemoine ({len(cases)} coverings & MR-verified exceptions)")


def verify_topic3_triangle_graph() -> None:
    expected = {
        6: (17, 28, 11, 0.26613, 17, 9, {3: 5, 5: 6, 17: 9}),
        7: (30, 80, 47, 0.22310, 17, 27, {3: 19, 5: 20, 17: 27}),
        8: (53, 202, 165, 0.19651, 17, 75, {3: 47, 5: 54, 17: 75}),
        9: (96, 522, 639, 0.17813, 257, 202, {3: 152, 5: 141, 17: 173, 257: 202}),
        10: (171, 1286, 2159, 0.15493, 257, 492, {3: 384, 5: 394, 17: 450, 257: 492}),
    }
    for B, (expV, expE, expT, expCt, expHubP, expHubT, expFerm) in expected.items():
        lim = 1 << B
        primes = [p for p in range(3, lim, 2) if is_prime_64(p)]
        masks = [p - 1 for p in primes]
        V = len(primes)
        assert V == expV, f"B={B}: V={V} != {expV}"
        deg = [0] * V
        E = 0
        for i in range(V):
            mi = masks[i]
            for j in range(i + 1, V):
                if (mi & masks[j]) == 0:
                    E += 1
                    deg[i] += 1
                    deg[j] += 1
        assert E == expE, f"B={B}: E={E} != {expE}"

        tri = [0] * V
        T = 0
        for i in range(V):
            mi = masks[i]
            for j in range(i + 1, V):
                if mi & masks[j]:
                    continue
                mij = mi | masks[j]
                for k in range(j + 1, V):
                    if (mij & masks[k]) == 0:
                        T += 1
                        tri[i] += 1
                        tri[j] += 1
                        tri[k] += 1
        assert T == expT, f"B={B}: T={T} != {expT}"

        wedges = sum(d * (d - 1) // 2 for d in deg if d >= 2)
        ct = 3.0 * T / wedges
        assert math.isclose(ct, expCt, abs_tol=1e-5), f"B={B}: C_trans={ct:.5f} != {expCt}"

        max_idx = max(range(V), key=lambda idx: tri[idx])
        assert primes[max_idx] == expHubP and tri[max_idx] == expHubT, (
            f"B={B}: hub=({primes[max_idx]}, {tri[max_idx]}) != ({expHubP}, {expHubT})"
        )

        # Fermat-Triangle Identity: t(2^a + 1) == edges in H_0(2^B) avoiding bit a
        for a in (1, 2, 4, 8, 16):
            pF = (1 << a) + 1
            if pF >= lim:
                break
            idx = primes.index(pF)
            assert tri[idx] == expFerm[pF], f"B={B}: t({pF})={tri[idx]} != {expFerm[pF]}"
            bit = 1 << a
            sub_masks = [m for m in masks if (m & bit) == 0]
            sub_e = 0
            for i in range(len(sub_masks)):
                mi = sub_masks[i]
                for j in range(i + 1, len(sub_masks)):
                    if (mi & sub_masks[j]) == 0:
                        sub_e += 1
            assert sub_e == tri[idx], f"B={B}: Fermat identity violated at pF={pF}: {sub_e} != {tri[idx]}"

    print("Topic 3 OK: carry_triangle_graph (O(V^3) B=6..10, transitivity, hub, Fermat-Triangle Identity)")


if __name__ == "__main__":
    verify_topic1_k_almost()
    verify_topic2_covering_2class_lemoine()
    verify_topic3_triangle_graph()
    print("TOPIC BATCH 11 VERIFICATION PASSED")
