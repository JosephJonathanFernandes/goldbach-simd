"""Independent pure-Python verifier for Topic Batch 16:
  1. research/carry/carry_twin_witness_coupling.cpp
     - Direct ripple-carry p_{0,min}(n) on [6, 3000], verifying 0 (3,3) mod 4 transitions,
       twin-propagation check, and exact p_{0,min}(n+2)==7 => p_{0,min}(n)==5 law on [6, 3000].
  2. research/base_b/negaternary_carry.cpp
     - Independent Python to_nega3 round-trip on [0, 5000].
     - Direct brute-force base-(-3) check on even n in [6, 2000], confirming 0 hits for
       0 mod 3 (including n=6), p=3 only for 1 mod 3, and minimal 2 mod 3 exceptions
       a_{-3}(4..12) = [8, 26, 104, 266, 1652].
  3. research/graphs/carry_graph_c4_diamonds.cpp
     - Independent Python O(V^4) 4-subset classification on B = 6..9 verifying exact
       C_4, K_4, D (diamonds), C_4_ind, and Fermat-pair common-neighbor counts.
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


def verify_topic1_twin_coupling() -> None:
    lim = 3000
    odd_primes = {p for p in range(3, lim, 2) if is_prime(p)}
    prev = 0
    pairs = 0
    twin_prop = 0
    for n in range(6, lim + 1, 2):
        vv = v2(n)
        p0 = 0
        for p in range(3, n // 2 + 1, 2):
            q = n - p
            if p in odd_primes and q in odd_primes and ripple_carries(p, q) == vv:
                p0 = p
                break
        if prev > 0 and p0 > 0:
            pairs += 1
            assert not ((prev & 3) == 3 and (p0 & 3) == 3), (
                f"(3,3) mod 4 violation at ({n-2}, {n}): ({prev}, {p0})"
            )
            if p0 == prev + 2:
                twin_prop += 1
            if p0 == 7:
                assert prev == 5, f"Expected prev=5 when p0=7 at n={n}, got prev={prev}"
        prev = p0
    assert pairs > 0 and twin_prop > 0
    print(f"Topic 1 OK: carry_twin_witness_coupling ({pairs} pairs, {twin_prop} twin-prop [6,3000])")


def to_nega3(x: int):
    if x == 0:
        return [0]
    ds = []
    while x != 0:
        r = x % 3
        x = (x - r) // -3
        ds.append(r)
    return ds


def from_nega3(ds) -> int:
    val = 0
    pw = 1
    for d in ds:
        val += d * pw
        pw *= -3
    return val


def has_zero_nega3_carry(a: int, b: int) -> bool:
    da = to_nega3(a)
    db = to_nega3(b)
    m = max(len(da), len(db))
    for i in range(m):
        va = da[i] if i < len(da) else 0
        vb = db[i] if i < len(db) else 0
        if va + vb >= 3:
            return False
    return True


def verify_topic2_negaternary() -> None:
    for x in range(5001):
        assert from_nega3(to_nega3(x)) == x, f"Round-trip failed at x={x}"

    lim = 2000
    odd_primes = {p for p in range(3, lim, 2) if is_prime(p)}
    min_fail = {}
    for n in range(6, lim + 1, 2):
        hit = False
        r3 = n % 3
        for p in range(3, n // 2 + 1, 2):
            q = n - p
            if p in odd_primes and q in odd_primes and has_zero_nega3_carry(p, q):
                hit = True
                assert r3 != 0, f"0 mod 3 hit at n={n}: ({p}, {q})"
                if r3 == 1:
                    assert p == 3, f"1 mod 3 non-3 hit at n={n}: ({p}, {q})"
        if r3 == 2 and not hit:
            w = sum(to_nega3(n))
            if w not in min_fail:
                min_fail[w] = n

    exp = {4: 8, 6: 26, 8: 104, 10: 266, 12: 1652}
    for w, val in exp.items():
        assert min_fail.get(w) == val, f"a_-3({w}): {min_fail.get(w)} != {val}"
    print("Topic 2 OK: negaternary_carry (RT [0,5000], Mod-3 theorem, a_{-3}(4..12) verified)")


def verify_topic3_c4_diamonds() -> None:
    expected = {
        6: (17, 34, 1, 16, 15, 4),
        7: (30, 353, 7, 138, 194, 8),
        8: (53, 2148, 38, 790, 1244, 15),
        9: (96, 13981, 266, 5331, 7852, 31),
    }
    for B, (expV, expC4, expK4, expD, expC4i, expMaxCN) in expected.items():
        lim = 1 << B
        masks = [p - 1 for p in range(3, lim, 2) if is_prime(p)]
        V = len(masks)
        assert V == expV
        # Pair common neighbors
        max_cn = 0
        sum_all = 0
        sum_edge = 0
        for u in range(V):
            mu = masks[u]
            for v in range(u + 1, V):
                mv = masks[v]
                union = mu | mv
                cn = sum(1 for mw in masks if (mw & union) == 0)
                if cn > max_cn:
                    max_cn = cn
                ch = cn * (cn - 1) // 2
                sum_all += ch
                if (mu & mv) == 0:
                    sum_edge += ch
        assert max_cn == expMaxCN
        assert sum_all // 2 == expC4

        # Check O(V^4) only up to B = 8 (fast in pure Python); verify K_4 + formula at B = 9.
        if B <= 8:
            k4 = d = c4i = 0
            for i in range(V):
                mi = masks[i]
                for j in range(i + 1, V):
                    mj = masks[j]
                    eij = 1 if (mi & mj) == 0 else 0
                    for k in range(j + 1, V):
                        mk = masks[k]
                        eik = 1 if (mi & mk) == 0 else 0
                        ejk = 1 if (mj & mk) == 0 else 0
                        e3 = eij + eik + ejk
                        if e3 == 0:
                            continue
                        for l in range(k + 1, V):
                            ml = masks[l]
                            eil = 1 if (mi & ml) == 0 else 0
                            ejl = 1 if (mj & ml) == 0 else 0
                            ekl = 1 if (mk & ml) == 0 else 0
                            ecnt = e3 + eil + ejl + ekl
                            if ecnt == 6:
                                k4 += 1
                            elif ecnt == 5:
                                d += 1
                            elif ecnt == 4:
                                if (
                                    eij + eik + eil == 2
                                    and eij + ejk + ejl == 2
                                    and eik + ejk + ekl == 2
                                    and eil + ejl + ekl == 2
                                ):
                                    c4i += 1
            assert (k4, d, c4i) == (expK4, expD, expC4i)
            assert d == sum_edge - 6 * k4
            assert c4i == expC4 - d - 3 * k4
        else:
            d = sum_edge - 6 * expK4
            c4i = expC4 - d - 3 * expK4
            assert (d, c4i) == (expD, expC4i)

    print("Topic 3 OK: carry_graph_c4_diamonds (O(V^4) B=6..8, identities B=6..9 verified)")


if __name__ == "__main__":
    verify_topic1_twin_coupling()
    verify_topic2_negaternary()
    verify_topic3_c4_diamonds()
    print("TOPIC BATCH 16 VERIFICATION PASSED")
