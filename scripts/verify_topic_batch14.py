"""Independent pure-Python verifier for Topic Batch 14:
  1. research/carry/carry_minimal_witness_spectrum.cpp
     - Direct ripple-carry p_{0,min}(n) on [6, 3000], verifying Mod-4 (p=3), Mod-8 (p=5),
       maxRun3 == 1, maxRun == 2 (p=5 ending n=24), and the first 15 records of the ladder.
  2. research/base_b/base_b_ternary_carry.cpp
     - Direct base-b triple ripple-carry check on odd n in [9, 601] for b in {3, 4, 6, 10},
       verifying Universal Units-Digit Obstruction Theorem (including n=9 carrying in Base 3)
       and exact first hits (Base 3: 17, Base 4: 15, Base 6: 11, Base 10: 9).
  3. research/graphs/lemoine_graph_triangles.cpp
     - Independent O(V^3) check of V, E_dir, M, C_3, TT, and Fermat-Mutual Identity on
       B = 6..9 matching C++ output verbatim.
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


def ripple_carries_base2(a: int, b: int) -> int:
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


def zero_carry3(a: int, b: int, c: int, base: int) -> bool:
    while a or b or c:
        if (a % base) + (b % base) + (c % base) >= base:
            return False
        a //= base
        b //= base
        c //= base
    return True


def verify_topic1_minimal_witness() -> None:
    lim = 3000
    odd_primes = {p for p in range(3, lim, 2) if is_prime(p)}
    cur_p = 0
    cur_len = 0
    max_run = 0
    max_run_p = 0
    max_run_n = 0
    max_run3 = 0
    max_p = 0
    records = []

    for n in range(6, lim + 1, 2):
        vv = v2(n)
        p0 = 0
        for p in range(3, n // 2 + 1, 2):
            q = n - p
            if p in odd_primes and q in odd_primes and ripple_carries_base2(p, q) == vv:
                p0 = p
                break
        if p0 == 3:
            assert (n & 3) != 2, f"p0==3 at n={n} == 2 mod 4"
        if p0 == 5:
            assert (n & 7) not in (2, 4), f"p0==5 at n={n} mod 8={n & 7}"
        if p0 > max_p:
            max_p = p0
            records.append((n, p0))
        if p0 > 0 and p0 == cur_p:
            cur_len += 1
        else:
            cur_p = p0
            cur_len = 1 if p0 > 0 else 0
        if cur_p > 0 and cur_len > max_run:
            max_run = cur_len
            max_run_p = cur_p
            max_run_n = n
        if cur_p == 3 and cur_len > max_run3:
            max_run3 = cur_len

    assert max_run3 == 1, f"max_run3={max_run3} != 1"
    assert (max_run, max_run_p, max_run_n) == (2, 5, 24), (
        f"max_run={(max_run, max_run_p, max_run_n)} != (2, 5, 24)"
    )
    exp_records = [
        (8, 3), (22, 5), (28, 11), (30, 13), (54, 17),
        (128, 19), (172, 41), (220, 83), (228, 97), (388, 131),
        (394, 137), (396, 139), (420, 163), (450, 193), (718, 197),
    ]
    assert records[:15] == exp_records, f"records mismatch: {records[:15]}"
    print("Topic 1 OK: carry_minimal_witness_spectrum (laws, runs & first 15 records verified)")


def verify_topic2_base_b_ternary() -> None:
    lim = 601
    primes = [p for p in range(2, lim + 1) if is_prime(p)]
    prime_set = set(primes)
    exp_first = {3: 17, 4: 15, 6: 11, 10: 9}

    for base in (3, 4, 6, 10):
        first_hit = None
        for n in range(9, lim + 1, 2):
            hit = False
            for i, p1 in enumerate(primes):
                if 3 * p1 > n:
                    break
                for j in range(i, len(primes)):
                    p2 = primes[j]
                    if p1 + 2 * p2 > n:
                        break
                    p3 = n - p1 - p2
                    if p3 in prime_set and zero_carry3(p1, p2, p3, base):
                        hit = True
                        if base == 3:
                            assert n % 9 not in (0, 1, 2, 3, 4, 6), (
                                f"Base 3 forbidden mod 9 hit at n={n}: ({p1},{p2},{p3})"
                            )
                            assert p1 == 3, f"Base 3 p1>3 at n={n}: ({p1},{p2},{p3})"
                        elif base == 4:
                            assert n % 4 != 1, f"Base 4 1 mod 4 hit at n={n}"
                        elif base == 6:
                            assert n % 6 != 1, f"Base 6 1 mod 6 hit at n={n}"
                        elif base == 10:
                            assert n % 10 != 1, f"Base 10 1 mod 10 hit at n={n}"
            if hit and first_hit is None:
                first_hit = n
        assert first_hit == exp_first[base], (
            f"Base {base}: first_hit={first_hit} != {exp_first[base]}"
        )
    print("Topic 2 OK: base_b_ternary_carry (obstructions & first hits verified [9,601])")


def verify_topic3_lemoine_triangles() -> None:
    expected = {
        6: (17, 25, 3, 6, 18, 5, 3, {3: 0, 5: 3, 17: 1}),
        7: (30, 85, 7, 27, 122, 5, 6, {3: 0, 5: 6, 17: 1}),
        8: (53, 211, 19, 109, 471, 5, 12, {3: 0, 5: 12, 17: 4}),
        9: (96, 604, 68, 644, 2420, 257, 24, {3: 0, 5: 23, 17: 10, 257: 24}),
    }
    for B, (expV, expE, expM, expC3, expTT, expMP, expMD, expFerm) in expected.items():
        lim = 1 << B
        primes = [p for p in range(3, lim, 2) if is_prime(p)]
        V = len(primes)
        assert V == expV
        adj = [[(primes[u] & (primes[v] << 1)) == 0 if u != v else False for v in range(V)] for u in range(V)]
        Edir = sum(1 for u in range(V) for v in range(V) if adj[u][v])
        M = sum(1 for u in range(V) for v in range(u + 1, V) if adj[u][v] and adj[v][u])
        C3 = 0
        TT = 0
        for u in range(V):
            for v in range(V):
                if not adj[u][v]:
                    continue
                for w in range(V):
                    if w == u or w == v:
                        continue
                    if adj[v][w] and adj[w][u] and u < v and u < w:
                        C3 += 1
                    if adj[v][w] and adj[u][w]:
                        TT += 1
        assert (Edir, M, C3, TT) == (expE, expM, expC3, expTT), (
            f"B={B}: {(Edir, M, C3, TT)} != {(expE, expM, expC3, expTT)}"
        )
        mut_deg = [sum(1 for v in range(V) if adj[u][v] and adj[v][u]) for u in range(V)]
        best_u = max(range(V), key=lambda u: mut_deg[u])
        assert primes[best_u] == expMP and mut_deg[best_u] == expMD
        # Fermat-Mutual Identity check
        for pF, exp_d in expFerm.items():
            idx = primes.index(pF)
            assert mut_deg[idx] == exp_d
            if pF > 3:
                a = (pF - 1).bit_length() - 1
                forbid = (1 << 1) | (1 << (a - 1)) | (1 << (a + 1))
                cnt = sum(1 for q in primes if q != pF and (q & forbid) == 0)
                assert cnt == exp_d
    print("Topic 3 OK: lemoine_graph_triangles (O(V^3) B=6..9 & Fermat-Mutual Identity verified)")


if __name__ == "__main__":
    verify_topic1_minimal_witness()
    verify_topic2_base_b_ternary()
    verify_topic3_lemoine_triangles()
    print("TOPIC BATCH 14 VERIFICATION PASSED")
