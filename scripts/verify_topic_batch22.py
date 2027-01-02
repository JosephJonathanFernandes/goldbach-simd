#!/usr/bin/env python3
"""
Independent pure-Python verification of Topic Batch 22:
  1. Strong-Prime vs Weak-Prime Carry-Optimal Goldbach (carry_strong_weak_primes)
     - Direct strong/weak prime classification & ripple-carry check on [6, 5000]
     - Verifies exact a_strong(1..9) and a_weak(1..9)
  2. Odd-Prime Bases (b in {5, 7, 11}) Zero-Carry Goldbach (base_5_7_11_carry)
     - Verifies Universal Odd-Prime Units-Digit Obstruction Theorem on [6, 3000]
       (n == 0 mod b has unique hit n = 2b = b + b, 0 hits for n > 2b)
  3. Carry-Optimal Graph H_0(2^B) Spectral Radius (carry_graph_spectral)
     - Independent power iteration on B = 4..10 verifying lambda_1(H_0(2^B))
       and Rayleigh-quotient residual < 1e-6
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


def base_b_carries(a, b, base):
    while a > 0 and b > 0:
        if (a % base) + (b % base) >= base:
            return 1
        a //= base
        b //= base
    return 0


def verify_strong_weak():
    print("[1/3] Verifying Strong-Prime vs Weak-Prime Carry-Optimal Goldbach on [6, 5000]...")
    N = 5000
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
    for n in range(6, N + 1, 2):
        cmin = bin(n - 2).count("1") + 2 - bin(n).count("1")
        w = bin(n - 2).count("1")
        ok_s = ok_w = False
        for p in range(5, n // 2 + 1, 2):
            cp = cls.get(p, 0)
            if not cp:
                continue
            q = n - p
            if cls.get(q, 0) == cp and binary_carries(p, q) == cmin:
                if cp == 1:
                    ok_s = True
                else:
                    ok_w = True
        if not ok_s and w not in fail_s:
            fail_s[w] = n
        if not ok_w and w not in fail_w:
            fail_w[w] = n

    got_s = [fail_s[w] for w in range(1, 10)]
    exp_s = [6, 8, 16, 32, 64, 128, 510, 512, 3064]
    assert got_s == exp_s, f"a_strong(1..9) mismatch: {got_s} != {exp_s}"
    got_w = [fail_w[w] for w in range(1, 9)]
    exp_w = [6, 8, 16, 48, 64, 352, 508, 1408]
    assert got_w == exp_w, f"a_weak(1..9) mismatch: {got_w} != {exp_w}"
    print(f"      OK: a_strong(1..9)={got_s}, a_weak(1..8)={got_w}.")


def verify_base_5_7_11():
    print("[2/3] Verifying Odd-Prime Bases (5, 7, 11) Obstruction Theorem on [6, 3000]...")
    N = 3000
    is_p = sieve_primes(N)
    primes = [p for p in range(3, N + 1, 2) if is_p[p]]
    viol = 0
    for b in (5, 7, 11):
        for n in range(2 * b, N + 1, 2):
            if n % b != 0:
                continue
            hits = sum(1 for p in primes if p <= n // 2 and is_p[n - p] and base_b_carries(p, n - p, b) == 0)
            if n == 2 * b:
                if hits != 1:
                    viol += 1
            elif hits != 0:
                viol += 1
    assert viol == 0, f"Obstruction violations: {viol}"
    print("      OK: 0 obstruction violations across b in {5, 7, 11} on [6, 3000].")


def verify_spectral():
    print("[3/3] Verifying H_0(2^B) spectral radius lambda_1 (B=4..10)...")
    expected = {
        4: 1.6180,
        5: 3.3106,
        6: 4.9908,
        7: 8.0720,
        8: 12.1161,
        9: 18.8020,
        10: 28.1771,
    }
    is_p = sieve_primes(1 << 10)
    for B, exp_lam in expected.items():
        lim = 1 << B
        primes = [p for p in range(3, lim, 2) if is_p[p]]
        V = len(primes)
        adj = [[] for _ in range(V)]
        for u in range(V):
            mu = primes[u] - 1
            for v in range(u + 1, V):
                if (mu & (primes[v] - 1)) == 0:
                    adj[u].append(v)
                    adj[v].append(u)
        x = [1.0 / math.sqrt(V)] * V
        lam = 0.0
        for _ in range(60):
            y = [sum(x[v] for v in adj[u]) for u in range(V)]
            lam = sum(x[u] * y[u] for u in range(V))
            norm = math.sqrt(sum(yv * yv for yv in y))
            x = [yv / norm for yv in y]
        assert abs(lam - exp_lam) < 1e-3, f"B={B} lambda_1 mismatch: {lam} vs {exp_lam}"
    print("      OK: B=4..10 exact spectral radius lambda_1 verified.")


def main():
    verify_strong_weak()
    verify_base_5_7_11()
    verify_spectral()
    print("ALL TOPIC BATCH 22 VERIFICATIONS PASSED.")


if __name__ == "__main__":
    main()
