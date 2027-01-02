#!/usr/bin/env python3
"""
Independent pure-Python verification of Topic Batch 23:
  1. Strong-Prime vs Weak-Prime Zero-Carry Lemoine (lemoine_strong_weak_primes)
     - Direct strong/weak prime classification & ripple-carry check on [7, 5003]
     - Verifies exact b_strong(2..9) and b_weak(2..8)
  2. Equal-Popcount Carry-Optimal Goldbach (carry_equal_popcount)
     - Direct ripple-carry check on [6, 7000]
     - Verifies Popcount-Parity Theorem (0 hits on odd w) and a_eq(2, 4, 6, 8, 10)
  3. Directed Lemoine Graph L_0->(2^B) Spectral Radius (lemoine_graph_spectral)
     - Independent power iteration on B = 4..10 verifying lambda_1(L_0->(2^B))
"""

import math


def sieve_primes(limit):
    is_p = bytearray([1]) * (limit + 1)
    is_p[0] = is_p[1] = 0
    for i in range(2, int(limit ** 0.5) + 1):
        if is_p[i]:
            is_p[i * i : limit + 1 : i] = bytearray(len(range(i * i, limit + 1, i)))
    return is_p


def binary_carries(a, b):
    carries = 0
    c = 0
    while a > 0 or b > 0 or c > 0:
        s = (a & 1) + (b & 1) + c
        c = 1 if s >= 2 else 0
        carries += c
        a >>= 1
        b >>= 1
    return carries


def verify_lemoine_strong_weak():
    print("[1/3] Verifying Strong-Prime vs Weak-Prime Zero-Carry Lemoine on [7, 5003]...")
    N = 5003
    is_p = sieve_primes(N + 200)
    odd_p = [p for p in range(3, N + 200, 2) if is_p[p]]
    cls = {}
    for i in range(1, len(odd_p) - 1):
        p = odd_p[i]
        if p > N:
            break
        dl = p - odd_p[i - 1]
        dr = odd_p[i + 1] - p
        if dl > dr:
            cls[p] = 1
        elif dl < dr:
            cls[p] = 2

    fail_s = {}
    fail_w = {}
    for n in range(7, N + 1, 4):
        w = bin(n - 1).count("1")
        ok_s = ok_w = False
        for q in range(5, n // 2, 2):
            cq = cls.get(q, 0)
            if not cq:
                continue
            p = n - 2 * q
            if cls.get(p, 0) == cq and binary_carries(p, 2 * q) == 0:
                if cq == 1:
                    ok_s = True
                else:
                    ok_w = True
        if not ok_s and w not in fail_s:
            fail_s[w] = n
        if not ok_w and w not in fail_w:
            fail_w[w] = n

    got_s = [fail_s[w] for w in range(2, 10)]
    exp_s = [7, 15, 31, 95, 127, 383, 511, 3007]
    assert got_s == exp_s, f"b_strong(2..9) mismatch: {got_s} != {exp_s}"
    got_w = [fail_w[w] for w in range(2, 9)]
    exp_w = [7, 15, 31, 63, 223, 507, 3003]
    assert got_w == exp_w, f"b_weak(2..8) mismatch: {got_w} != {exp_w}"
    print(f"      OK: b_strong(2..9)={got_s}, b_weak(2..8)={got_w}.")


def verify_equal_popcount():
    print("[2/3] Verifying Equal-Popcount Carry-Optimal Goldbach on [6, 7000]...")
    N = 7000
    is_p = sieve_primes(N)
    fail_eq = {}
    odd_viol = 0
    for n in range(6, N + 1, 2):
        cmin = bin(n - 2).count("1") + 2 - bin(n).count("1")
        w = bin(n - 2).count("1")
        found = False
        for p in range(3, n // 2 + 1, 2):
            if not is_p[p]:
                continue
            q = n - p
            if is_p[q] and bin(p).count("1") == bin(q).count("1") and binary_carries(p, q) == cmin:
                found = True
                break
        if (w & 1) and found:
            odd_viol += 1
        if not (w & 1) and not found and w not in fail_eq:
            fail_eq[w] = n

    assert odd_viol == 0, f"Odd-w violations: {odd_viol}"
    got = [fail_eq[w] for w in (2, 4, 6, 8, 10)]
    exp = [12, 62, 128, 1504, 6656]
    assert got == exp, f"a_eq(2..10) mismatch: {got} != {exp}"
    print(f"      OK: a_eq(2,4,6,8,10)={got}, 0 odd-w violations.")


def verify_lemoine_spectral():
    print("[3/3] Verifying L_0->(2^B) spectral radius lambda_1 (B=4..10)...")
    expected = {
        4: 1.0000,
        5: 2.3593,
        6: 3.3477,
        7: 4.9262,
        8: 7.3842,
        9: 12.9798,
        10: 18.6086,
    }
    is_p = sieve_primes(1 << 10)
    for B, exp_lam in expected.items():
        lim = 1 << B
        p1m4 = [p for p in range(3, lim, 2) if is_p[p] and (p & 3) == 1]
        V1 = len(p1m4)
        adj = [[v for v in range(V1) if (p1m4[u] & (p1m4[v] << 1)) == 0] for u in range(V1)]
        x = [1.0 / math.sqrt(V1)] * V1
        lam = 0.0
        for _ in range(60):
            y = [sum(x[v] for v in adj[u]) for u in range(V1)]
            lam = sum(x[u] * y[u] for u in range(V1))
            norm = math.sqrt(sum(yv * yv for yv in y))
            x = [yv / norm for yv in y]
        assert abs(lam - exp_lam) < 1e-3, f"B={B} lambda_1 mismatch: {lam} vs {exp_lam}"
    print("      OK: B=4..10 exact directed spectral radius lambda_1 verified.")


def main():
    verify_lemoine_strong_weak()
    verify_equal_popcount()
    verify_lemoine_spectral()
    print("ALL TOPIC BATCH 23 VERIFICATIONS PASSED.")


if __name__ == "__main__":
    main()
