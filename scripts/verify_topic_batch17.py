#!/usr/bin/env python3
"""
Independent pure-Python verification of Topic Batch 17:
  1. Carry-Optimal Goldbach with Fourth Powers (n = p + q^4 and n = p + k^4)
     - Direct ripple-carry check on [6, 20000]
     - Mod-32 Bit-4 Locking Theorem verification (0 violations)
     - Exact first 10 hits of Part A and Part B
  2. Carry-Optimal Lemoine with k-Almost Primes (n = p + 2*s_2 and p + 2*q_3)
     - Direct trial-factorization Omega(x) in {2, 3}
     - Direct ripple-carry check on n == 3 (mod 4) in [7, 4003]
     - Mod-8 Locking Theorem verification (0 violations)
     - Exact minimal failure sequences b_12(2..6) and b_13(2..7)
  3. Base-b Carry-Optimal Twin-Prime Goldbach (b in {3, 4, 6, 10})
     - Direct base-b ripple-carry check over twin primes on even n in [6, 3000]
     - Units-digit obstructions for all 4 bases + Base-10 Mod-30 Twin-Units Obstruction
"""

import sys


def sieve_primes(limit):
    is_p = bytearray([1]) * (limit + 1)
    is_p[0] = is_p[1] = 0
    for i in range(2, int(limit ** 0.5) + 1):
        if is_p[i]:
            is_p[i * i : limit + 1 : i] = bytearray(len(range(i * i, limit + 1, i)))
    return is_p


def omega_count(n):
    """Exact total prime-factor multiplicity Omega(n) via trial division."""
    cnt = 0
    d = 2
    while d * d <= n:
        while n % d == 0:
            cnt += 1
            n //= d
        d += 1 if d == 2 else 2
    if n > 1:
        cnt += 1
    return cnt


def binary_carries(a, b):
    """Direct ripple-carry count of a + b in base 2."""
    carries = 0
    c = 0
    while a > 0 or b > 0 or c > 0:
        s = (a & 1) + (b & 1) + c
        c = 1 if s >= 2 else 0
        carries += c
        a >>= 1
        b >>= 1
    return carries


def base_b_carries(a, b, base):
    """Direct ripple-carry count of a + b in arbitrary base b."""
    carries = 0
    c = 0
    while a > 0 or b > 0 or c > 0:
        s = (a % base) + (b % base) + c
        c = 1 if s >= base else 0
        carries += c
        a //= base
        b //= base
    return carries


def verify_fourth_powers():
    print("[1/3] Verifying Carry-Optimal Goldbach with Fourth Powers (N=20000)...")
    N = 20000
    is_p = sieve_primes(N)

    # Part A: n = p + q^4, q odd prime, even n in [6, N], carries(p, q^4) == 1
    odd_prime_q4 = []
    q = 3
    while q ** 4 <= N:
        if is_p[q]:
            odd_prime_q4.append((q, q ** 4))
        q += 2

    hits_a = []
    lock_viol_a = 0
    for n in range(6, N + 1, 2):
        c_min = bin(n - 2).count("1") + 2 - bin(n).count("1")
        found = False
        for q, q4 in odd_prime_q4:
            if q4 >= n:
                break
            p = n - q4
            if p >= 3 and is_p[p] and binary_carries(p, q4) == c_min:
                found = True
                # Mod-32 Bit-4 Locking: if (n-2) & 16 == 0, q must be 1 or 7 (mod 8)
                if ((n - 2) & 16) == 0 and (q & 7) not in (1, 7):
                    lock_viol_a += 1
        if found:
            hits_a.append(n)

    assert lock_viol_a == 0, f"Part A Mod-32 Bit-4 locking violations: {lock_viol_a}"
    expected_a = [84, 86, 88, 92, 94, 118, 122, 124, 128, 212]
    assert hits_a[:10] == expected_a, f"Part A first 10 mismatch: {hits_a[:10]} != {expected_a}"

    # Part B: n = p + k^4, k even >= 2, odd n in [19, N], carries(p, k^4) == 0
    even_k4 = []
    k = 2
    while k ** 4 <= N:
        even_k4.append((k, k ** 4))
        k += 2

    hits_b = []
    lock_viol_b = 0
    for n in range(19, N + 1, 2):
        found = False
        for k, k4 in even_k4:
            if k4 >= n:
                break
            p = n - k4
            if p >= 3 and is_p[p] and binary_carries(p, k4) == 0:
                found = True
                # Mod-32 Bit-4 Locking: if (n & 16) == 0, k must be 0 (mod 4)
                if (n & 16) == 0 and (k & 3) != 0:
                    lock_viol_b += 1
        if found:
            hits_b.append(n)

    assert lock_viol_b == 0, f"Part B Mod-32 Bit-4 locking violations: {lock_viol_b}"
    expected_b = [19, 21, 23, 27, 29, 53, 57, 59, 63, 83]
    assert hits_b[:10] == expected_b, f"Part B first 10 mismatch: {hits_b[:10]} != {expected_b}"
    print(f"      OK: Part A hits={len(hits_a)}, Part B hits={len(hits_b)}, 0 locking violations.")


def verify_lemoine_k_almost():
    print("[2/3] Verifying Carry-Optimal Lemoine with k-Almost Primes (N=4003)...")
    N = 4003
    is_p = sieve_primes(N)
    is_a2 = [False] * (N + 1)
    is_a3 = [False] * (N + 1)
    for x in range(4, N + 1):
        om = omega_count(x)
        if om == 2:
            is_a2[x] = True
        elif om == 3:
            is_a3[x] = True

    first_fail_12 = {}
    first_fail_13 = {}
    lock_viol = 0

    for n in range(7, N + 1, 4):  # n == 3 (mod 4)
        w = bin(n - 1).count("1")
        ok12 = False
        ok13 = False
        for q in range(9, n // 2, 2):  # odd k-almost primes (s_2 >= 9, q_3 >= 27)
            if not (is_a2[q] or is_a3[q]):
                continue
            p = n - 2 * q
            if p >= 3 and is_p[p] and binary_carries(p, 2 * q) == 0:
                # Mod-8 Locking: if n == 3 (mod 8), bit 2 of n-1 is 0 => q == 1 (mod 4) and p == 1 (mod 8)
                if (n & 7) == 3 and ((q & 3) != 1 or (p & 7) != 1):
                    lock_viol += 1
                if is_a2[q]:
                    ok12 = True
                if is_a3[q]:
                    ok13 = True
        if not ok12 and w not in first_fail_12:
            first_fail_12[w] = n
        if not ok13 and w not in first_fail_13:
            first_fail_13[w] = n

    assert lock_viol == 0, f"Lemoine k-almost Mod-8 locking violations: {lock_viol}"
    got_12 = [first_fail_12[w] for w in range(2, 7)]
    exp_12 = [7, 15, 151, 315, 2831]
    assert got_12 == exp_12, f"b_12(2..6) mismatch: {got_12} != {exp_12}"

    got_13 = [first_fail_13[w] for w in range(2, 8)]
    exp_13 = [7, 15, 31, 63, 351, 447]
    assert got_13 == exp_13, f"b_13(2..7) mismatch: {got_13} != {exp_13}"
    print(f"      OK: b_12(2..6)={got_12}, b_13(2..7)={got_13}, 0 locking violations.")


def verify_base_b_twin_carry():
    print("[3/3] Verifying Base-b Carry-Optimal Twin-Prime Goldbach (N=3000)...")
    N = 3000
    is_p = sieve_primes(N + 2)
    twins = [p for p in range(3, N + 1) if is_p[p] and (is_p[p - 2] or is_p[p + 2])]
    twin_set = set(twins)

    for b in (3, 4, 6, 10):
        obst_viol = 0
        hits = 0
        for n in range(6, N + 1, 2):
            found = False
            for p in twins:
                if p > n // 2:
                    break
                q = n - p
                if q in twin_set and base_b_carries(p, q, b) == 0:
                    found = True
                    # Verify proved obstructions
                    if b == 3:
                        if n % 3 == 0 and n != 6:
                            obst_viol += 1
                        if n % 3 == 1 and p != 3:
                            obst_viol += 1
                    elif b == 4:
                        if n % 4 == 0:
                            obst_viol += 1
                    elif b == 6:
                        if n % 6 == 0:
                            obst_viol += 1
                        if n % 6 == 4 and p != 3:
                            obst_viol += 1
                    elif b == 10:
                        if n % 10 == 0:
                            obst_viol += 1
                        if (n % 30) in (4, 6, 8, 16) and p > 7:
                            obst_viol += 1
                    break
            if found:
                hits += 1
        assert obst_viol == 0, f"Base {b} obstruction violations: {obst_viol}"
        print(f"      Base {b:2d}: {hits} / 1498 carry-free twin-prime hits on [6, 3000], 0 obstruction violations.")


def main():
    verify_fourth_powers()
    verify_lemoine_k_almost()
    verify_base_b_twin_carry()
    print("ALL TOPIC BATCH 17 VERIFICATIONS PASSED.")


if __name__ == "__main__":
    main()
