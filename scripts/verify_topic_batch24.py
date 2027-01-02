#!/usr/bin/env python3
"""
Independent pure-Python verification of Topic Batch 24:
  1. Equal-Popcount Zero-Carry Lemoine (lemoine_equal_popcount)
     - Direct ripple-carry check on [7, 8003]
     - Verifies Lemoine Popcount-Parity Theorem (0 hits on even w) and b_eq(3, 5, 7, 9)
  2. Isolated-Prime (Non-Twin, A007510) Carry-Optimal Goldbach (carry_isolated_primes)
     - Direct isolated-prime & ripple-carry check on [6, 2000]
     - Verifies a_iso(1..8)
  3. Carry-Optimal Graph H_0(2^B) Maximum Matching (carry_graph_matching)
     - Independent greedy+augmenting/Edmonds check on B = 4..8
     - Verifies exact nu(H_0(2^B)) = [2, 4, 6, 12, 22]
"""

from collections import deque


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


def verify_lemoine_equal_popcount():
    print("[1/3] Verifying Equal-Popcount Zero-Carry Lemoine on [7, 8003]...")
    N = 8003
    is_p = sieve_primes(N)
    fail_eq = {}
    even_viol = 0
    for n in range(7, N + 1, 4):
        w = bin(n - 1).count("1")
        found = False
        for q in range(3, n // 2, 2):
            if not is_p[q]:
                continue
            p = n - 2 * q
            if p >= 3 and is_p[p] and bin(p).count("1") == bin(q).count("1") and binary_carries(p, 2 * q) == 0:
                found = True
                break
        if (w & 1) == 0 and found:
            even_viol += 1
        if (w & 1) == 1 and not found and w not in fail_eq:
            fail_eq[w] = n

    assert even_viol == 0, f"Even-w violations: {even_viol}"
    got = [fail_eq[w] for w in (3, 5, 7, 9)]
    exp = [43, 343, 887, 7099]
    assert got == exp, f"b_eq(3,5,7,9) mismatch: {got} != {exp}"
    print(f"      OK: b_eq(3,5,7,9)={got}, 0 even-w violations.")


def verify_isolated_primes():
    print("[2/3] Verifying Isolated-Prime Carry-Optimal Goldbach on [6, 2000]...")
    N = 2000
    is_p = sieve_primes(N + 10)
    iso = {p for p in range(23, N + 1, 2) if is_p[p] and not is_p[p - 2] and not is_p[p + 2]}
    fail_iso = {}
    for n in range(6, N + 1, 2):
        cmin = bin(n - 2).count("1") + 2 - bin(n).count("1")
        w = bin(n - 2).count("1")
        found = any((n - p) in iso and binary_carries(p, n - p) == cmin for p in iso if p <= n // 2)
        if not found and w not in fail_iso:
            fail_iso[w] = n

    got = [fail_iso[w] for w in range(1, 9)]
    exp = [6, 8, 16, 32, 64, 128, 764, 512]
    assert got == exp, f"a_iso(1..8) mismatch: {got} != {exp}"
    print(f"      OK: a_iso(1..8)={got}.")


def verify_matching():
    print("[3/3] Verifying H_0(2^B) maximum matching nu(H_0(2^B)) (B=4..8)...")
    expected = {4: 2, 5: 4, 6: 6, 7: 12, 8: 22}
    is_p = sieve_primes(1 << 8)
    for B, exp_nu in expected.items():
        lim = 1 << B
        primes = [p for p in range(3, lim, 2) if is_p[p]]
        V = len(primes)
        adj = [[v for v in range(V) if u != v and ((primes[u] - 1) & (primes[v] - 1)) == 0] for u in range(V)]
        match = [-1] * V

        def lca(a, b, base, p):
            in_path = [False] * V
            while True:
                a = base[a]
                in_path[a] = True
                if match[a] == -1:
                    break
                a = p[match[a]]
            while True:
                b = base[b]
                if in_path[b]:
                    return b
                b = p[match[b]]

        def find_path(root):
            used = [False] * V
            p = [-1] * V
            base = list(range(V))
            used[root] = True
            q = deque([root])
            while q:
                v = q.popleft()
                for to in adj[v]:
                    if base[v] == base[to] or match[v] == to:
                        continue
                    if to == root or (match[to] != -1 and p[match[to]] != -1):
                        cur = lca(v, to, base, p)
                        blossom = [False] * V
                        for x, y in ((v, to), (to, v)):
                            ch = y
                            while base[x] != cur:
                                blossom[base[x]] = blossom[base[match[x]]] = True
                                p[x] = ch
                                ch = match[x]
                                x = p[match[x]]
                        for i in range(V):
                            if blossom[base[i]]:
                                base[i] = cur
                                if not used[i]:
                                    used[i] = True
                                    q.append(i)
                    elif p[to] == -1:
                        p[to] = v
                        if match[to] == -1:
                            return to, p
                        to = match[to]
                        used[to] = True
                        q.append(to)
            return -1, p

        nu = 0
        for i in range(V):
            if match[i] == -1:
                v, p = find_path(i)
                if v != -1:
                    nu += 1
                    while v != -1:
                        pv = p[v]
                        ppv = match[pv]
                        match[v] = pv
                        match[pv] = v
                        v = ppv
        assert nu == exp_nu, f"B={B} nu mismatch: {nu} != {exp_nu}"
    print("      OK: B=4..8 exact maximum matching nu verified.")


def main():
    verify_lemoine_equal_popcount()
    verify_isolated_primes()
    verify_matching()
    print("ALL TOPIC BATCH 24 VERIFICATIONS PASSED.")


if __name__ == "__main__":
    main()
