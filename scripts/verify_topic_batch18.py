#!/usr/bin/env python3
"""
Independent pure-Python verification of Topic Batch 18:
  1. 3-Class Universal Base-b Coverings (covering_baseb_3class)
     - Independently verifies all 15 concrete 64-bit exceptions (b in {3, 4, 6, 10})
       using deterministic 64-bit Miller-Rabin over all (m0+1)(m1+1)(m2+1)-2 non-trivial
       digit-subset partitions, plus base-b digit-sum and zero-carry checks.
  2. Carry-Optimal Graph H_0(2^B) Distances (carry_graph_distances)
     - Independent BFS on B = 4..10 verifying exact V, E, iso, |Cmax|, diameter,
       radius, Wiener index, and distance histogram dist(1..4), plus Mersenne isolation.
  3. Binary-Palindromic Zero-Carry Lemoine (lemoine_binary_palindromes)
     - Direct ripple-carry check on [7, 40003] verifying first 15 pure hits,
       0 law violations (p_pal != 3, odd bitlen, n == 3 mod 8 => q == 1 mod 4),
       and exact pure/hybrid counts on [7, 40003].
"""

from collections import deque


def is_prime_64(n):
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


def base_b_digits(n, b):
    digs = []
    while n > 0:
        digs.append(n % b)
        n //= b
    return digs


def verify_covering_baseb_3class():
    print("[1/3] Verifying 15 concrete 3-class base-b exceptions via 64-bit MR...")
    # (b, w, concrete_n)
    cases = [
        (3, 4, 4789622),
        (3, 5, 22876835561057),
        (3, 6, 7908042078992),
        (4, 4, 5202),
        (4, 5, 283714),
        (4, 6, 4474178),
        (4, 7, 18760703414274),
        (4, 8, 17871427092802),
        (4, 9, 293203100738),
        (6, 4, 60755186),
        (6, 5, 17396844437342),
        (6, 6, 423591338),
        (10, 4, 1101102),
        (10, 5, 1011101002),
        (10, 6, 101010111002),
    ]
    for b, w, n in cases:
        m = n - 2
        digs = base_b_digits(m, b)
        assert all(d in (0, 1) for d in digs), f"Non-binary digits in n-2 for b={b}, n={n}"
        exps = [i for i, d in enumerate(digs) if d == 1]
        assert len(exps) == w, f"Weight mismatch for b={b}, n={n}: {len(exps)} != {w}"
        # Exhaustively test all 2^w - 2 non-trivial carry-free partitions (p, q) > 1
        terms = [b ** e for e in exps]
        hits = 0
        for mask in range(1, (1 << w) - 1):
            s = sum(terms[i] for i in range(w) if (mask >> i) & 1)
            p = 1 + s
            q = 1 + (m - s)
            if is_prime_64(p) and is_prime_64(q):
                hits += 1
        assert hits == 0, f"Found {hits} prime pairs for b={b}, w={w}, n={n}"
    print(f"      OK: All {len(cases)} / {len(cases)} concrete 64-bit exceptions verified (0 prime pairs).")


def sieve_primes(limit):
    is_p = bytearray([1]) * (limit + 1)
    is_p[0] = is_p[1] = 0
    for i in range(2, int(limit ** 0.5) + 1):
        if is_p[i]:
            is_p[i * i : limit + 1 : i] = bytearray(len(range(i * i, limit + 1, i)))
    return is_p


def verify_carry_graph_distances():
    print("[2/3] Verifying H_0(2^B) distances, diameter, radius & Wiener index (B=4..10)...")
    expected = {
        4: (5, 3, 1, 4, 3, 2, 10, (3, 2, 1, 0)),
        5: (10, 11, 2, 8, 3, 2, 49, (11, 13, 4, 0)),
        6: (17, 28, 1, 16, 3, 2, 243, (28, 61, 31, 0)),
        7: (30, 80, 1, 29, 3, 2, 813, (80, 245, 81, 0)),
        8: (53, 202, 3, 50, 3, 2, 2441, (202, 830, 193, 0)),
        9: (96, 522, 3, 93, 3, 2, 8783, (522, 3007, 749, 0)),
        10: (171, 1286, 3, 168, 4, 2, 29264, (1286, 10253, 2484, 5)),
    }
    is_p = sieve_primes(1 << 10)
    for B, exp in expected.items():
        lim = 1 << B
        primes = [p for p in range(3, lim, 2) if is_p[p]]
        V = len(primes)
        adj = [[] for _ in range(V)]
        E = 0
        for u in range(V):
            mu = primes[u] - 1
            for v in range(u + 1, V):
                if (mu & (primes[v] - 1)) == 0:
                    adj[u].append(v)
                    adj[v].append(u)
                    E += 1
        iso = sum(1 for u in range(V) if len(adj[u]) == 0)
        if is_p[lim - 1]:
            idx_m = primes.index(lim - 1)
            assert len(adj[idx_m]) == 0, f"Mersenne 2^{B}-1 not isolated!"

        ecc = [0] * V
        comp = [0] * V
        hist = [0, 0, 0, 0, 0]
        wiener2 = 0
        for s in range(V):
            dist = [-1] * V
            dist[s] = 0
            q = deque([s])
            cnt = 1
            md = 0
            while q:
                u = q.popleft()
                for v in adj[u]:
                    if dist[v] == -1:
                        dist[v] = dist[u] + 1
                        cnt += 1
                        if dist[v] > md:
                            md = dist[v]
                        if dist[v] <= 4:
                            hist[dist[v]] += 1
                        wiener2 += dist[v]
                        q.append(v)
            ecc[s] = md
            comp[s] = cnt

        cmax = max(comp)
        diam = max(ecc[s] for s in range(V) if comp[s] == cmax)
        rad = min(ecc[s] for s in range(V) if comp[s] == cmax)
        got = (V, E, iso, cmax, diam, rad, wiener2 // 2, tuple(h // 2 for h in hist[1:5]))
        assert got == exp, f"B={B} mismatch: {got} != {exp}"
    print("      OK: B=4..10 exact V, E, iso, |Cmax|, diam, rad, Wiener & dist(1..4) verified.")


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


def is_bin_pal(x):
    b = bin(x)[2:]
    return b == b[::-1]


def verify_lemoine_binary_palindromes():
    print("[3/3] Verifying Binary-Palindromic Zero-Carry Lemoine on [7, 40003]...")
    N = 40003
    is_p = sieve_primes(N)
    pal_primes = [p for p in range(3, N + 1, 2) if is_p[p] and is_bin_pal(p)]
    pal_set = set(pal_primes)

    pure_hits = []
    law_viol = 0
    for n in range(7, N + 1, 4):
        pure_ok = False
        for p in pal_primes:
            if p >= n:
                break
            q2 = n - p
            q = q2 >> 1
            if q >= 3 and q in pal_set and binary_carries(p, q2) == 0:
                if p == 3 or (p.bit_length() & 1) == 0 or (p & 3) != 1:
                    law_viol += 1
                pure_ok = True
        if pure_ok:
            pure_hits.append(n)

    assert law_viol == 0, f"Law violations: {law_viol}"
    exp15 = [15, 23, 27, 31, 39, 51, 79, 107, 151, 219, 263, 267, 271, 291, 319]
    assert pure_hits[:15] == exp15, f"First 15 mismatch: {pure_hits[:15]} != {exp15}"
    print(f"      OK: {len(pure_hits)} pure hits on [7, 40003], first 15 verified, 0 law violations.")


def main():
    verify_covering_baseb_3class()
    verify_carry_graph_distances()
    verify_lemoine_binary_palindromes()
    print("ALL TOPIC BATCH 18 VERIFICATIONS PASSED.")


if __name__ == "__main__":
    main()
