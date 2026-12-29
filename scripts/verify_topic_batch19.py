#!/usr/bin/env python3
"""
Independent pure-Python verification of Topic Batch 19:
  1. Squarefree-Shifted Carry-Optimal Goldbach (carry_squarefree_shifted)
     - Direct squarefree check (trial division) & direct ripple-carry check on [6, 15000]
     - Verifies No-Both-Squarefree-Shifted Theorem (0 violations) and 0 hits on 2 mod 4
     - Verifies exact minimal exception sequence a_sf(2..8) = [12, 52, 180, 188, 632, 2996, 10100]
  2. Hexadecimal (b=16) & Primorial (b=30) Zero-Carry Goldbach (base_16_30_carry)
     - Verifies Divisibility-Chain Dominance G_0^(16)(n) >= G_0^(4)(n) >= G_0^(2)(n) on [6, 2000]
     - Verifies Base-16 (0 mod 16) & Base-30 Primorial Units-Digit Obstructions (0, 4, 6, 16 mod 30) on [6, 3000]
  3. Directed Zero-Carry Lemoine Graph L_0->(2^B) SCCs (lemoine_graph_components)
     - Independent Tarjan SCC + Sink Theorem verification for B = 4..10
     - Verifies exact V, V_1m4, E, sinks, srcs, iso, |SCCmax|, iso_1m4, maxOut, maxIn
"""


def sieve_primes(limit):
    is_p = bytearray([1]) * (limit + 1)
    is_p[0] = is_p[1] = 0
    for i in range(2, int(limit ** 0.5) + 1):
        if is_p[i]:
            is_p[i * i : limit + 1 : i] = bytearray(len(range(i * i, limit + 1, i)))
    return is_p


def is_squarefree(x):
    if x <= 0:
        return False
    d = 2
    while d * d <= x:
        if x % (d * d) == 0:
            return False
        d += 1 if d == 2 else 2
    return True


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


def verify_squarefree_shifted():
    print("[1/3] Verifying Squarefree-Shifted Carry-Optimal Goldbach on [6, 15000]...")
    N = 15000
    is_p = sieve_primes(N)
    sf_primes = [p for p in range(3, N + 1, 2) if is_p[p] and is_squarefree(p - 1)]
    sf_set = set(sf_primes)

    thm_viol = 0
    mod4_viol = 0
    first_fail = {}

    for n in range(6, N + 1, 2):
        cmin = bin(n - 2).count("1") + 2 - bin(n).count("1")
        found = False
        for p in sf_primes:
            if p >= n:
                break
            q = n - p
            if q >= 3 and is_p[q] and binary_carries(p, q) == cmin:
                found = True
                if q in sf_set:
                    thm_viol += 1
                if (n & 3) != 0:
                    mod4_viol += 1
        if (n & 3) == 0 and not found:
            w = bin(n - 2).count("1")
            if w not in first_fail:
                first_fail[w] = n

    assert thm_viol == 0, f"No-Both-Squarefree violations: {thm_viol}"
    assert mod4_viol == 0, f"2 mod 4 hits: {mod4_viol}"
    got = [first_fail[w] for w in range(2, 9)]
    exp = [12, 52, 180, 188, 632, 2996, 10100]
    assert got == exp, f"a_sf(2..8) mismatch: {got} != {exp}"
    print(f"      OK: a_sf(2..8) = {got}, 0 theorem/mod-4 violations.")


def verify_base_16_30():
    print("[2/3] Verifying Base-16 & Base-30 Dominance and Obstructions on [6, 3000]...")
    N = 3000
    is_p = sieve_primes(N)
    primes = [p for p in range(3, N + 1, 2) if is_p[p]]

    dom_viol = 0
    obst_viol = 0
    for n in range(6, N + 1, 2):
        c2 = c4 = c16 = c30 = 0
        for p in primes:
            if p > n // 2:
                break
            q = n - p
            if not is_p[q]:
                continue
            if base_b_carries(p, q, 2) == 0:
                c2 += 1
            if base_b_carries(p, q, 4) == 0:
                c4 += 1
            if base_b_carries(p, q, 16) == 0:
                c16 += 1
            if base_b_carries(p, q, 30) == 0:
                c30 += 1
                r30 = n % 30
                if r30 == 0:
                    obst_viol += 1
                elif r30 == 4 and p != 3:
                    obst_viol += 1
                elif r30 in (6, 16) and p not in (3, 5):
                    obst_viol += 1
        if n <= 2000 and not (c16 >= c4 >= c2):
            dom_viol += 1
        if (n % 16) == 0 and c16 > 0:
            obst_viol += 1

    assert dom_viol == 0, f"Dominance violations: {dom_viol}"
    assert obst_viol == 0, f"Obstruction violations: {obst_viol}"
    print("      OK: 0 dominance violations (G_0^(16) >= G_0^(4) >= G_0^(2)) & 0 obstruction violations.")


def verify_lemoine_graph_components():
    print("[3/3] Verifying Directed Lemoine Graph L_0->(2^B) Tarjan SCCs & Sinks (B=4..10)...")
    expected = {
        4: (5, 2, 2, 4, 3, 3, 1, 0, 2, 1),
        5: (10, 4, 12, 6, 2, 2, 4, 0, 6, 4),
        6: (17, 8, 29, 10, 3, 3, 6, 0, 8, 4),
        7: (30, 14, 90, 16, 4, 4, 14, 0, 15, 8),
        8: (53, 24, 218, 29, 6, 6, 24, 0, 29, 14),
        9: (96, 45, 615, 51, 6, 6, 45, 0, 52, 45),
        10: (171, 83, 1533, 89, 6, 6, 81, 0, 89, 45),
    }
    is_p = sieve_primes(1 << 10)
    for B, exp in expected.items():
        lim = 1 << B
        primes = [p for p in range(3, lim, 2) if is_p[p]]
        V = len(primes)
        v1m4 = sum(1 for p in primes if (p & 3) == 1)
        adj = [[] for _ in range(V)]
        outdeg = [0] * V
        indeg = [0] * V
        E = 0
        for u in range(V):
            for v in range(V):
                if (primes[u] & (primes[v] << 1)) == 0:
                    adj[u].append(v)
                    outdeg[u] += 1
                    indeg[v] += 1
                    E += 1
                    assert (primes[u] & 3) == 1, f"3 mod 4 non-sink edge at p={primes[u]}"

        # Iterative/recursive Tarjan SCC
        dfn = [-1] * V
        low = [0] * V
        on_st = [False] * V
        st = []
        comp_sizes = []
        timer = [0]

        def dfs(u):
            dfn[u] = low[u] = timer[0]
            timer[0] += 1
            st.append(u)
            on_st[u] = True
            for v in adj[u]:
                if dfn[v] == -1:
                    dfs(v)
                    if low[v] < low[u]:
                        low[u] = low[v]
                elif on_st[v]:
                    if dfn[v] < low[u]:
                        low[u] = dfn[v]
            if low[u] == dfn[u]:
                sz = 0
                while True:
                    x = st.pop()
                    on_st[x] = False
                    sz += 1
                    if x == u:
                        break
                comp_sizes.append(sz)

        for u in range(V):
            if dfn[u] == -1:
                dfs(u)

        sinks = sum(1 for u in range(V) if outdeg[u] == 0)
        srcs = sum(1 for u in range(V) if indeg[u] == 0)
        iso = sum(1 for u in range(V) if outdeg[u] == 0 and indeg[u] == 0)
        iso1m4 = sum(1 for u in range(V) if outdeg[u] == 0 and indeg[u] == 0 and (primes[u] & 3) == 1)
        got = (V, v1m4, E, sinks, srcs, iso, max(comp_sizes), iso1m4, max(outdeg), max(indeg))
        assert got == exp, f"B={B} mismatch: {got} != {exp}"
    print("      OK: B=4..10 exact Tarjan SCCs, sinks, sources & Sink Theorem verified.")


def main():
    verify_squarefree_shifted()
    verify_base_16_30()
    verify_lemoine_graph_components()
    print("ALL TOPIC BATCH 19 VERIFICATIONS PASSED.")


if __name__ == "__main__":
    main()
