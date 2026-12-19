"""Independent pure-Python verification for Topic Batch 4:
  1. Exact 2-Adic Lemoine Carry Lower Bound Theorem (research/lemoine/lemoine_2adic_carry.cpp)
  2. Simultaneous Multi-Base Carry-Optimal Goldbach (research/base_b/bibase_carry.cpp)
  3. Carry-Optimal Goldbach Compatibility Graph H_0(2^B) (research/graphs/carry_goldbach_graph.cpp)
"""
from collections import deque


def is_prime(n: int) -> bool:
    if n < 2:
        return False
    for p in (2, 3, 5, 7, 11, 13, 17, 19, 23, 29, 31, 37):
        if n == p:
            return True
        if n % p == 0:
            return False
    d, s = n - 1, 0
    while d % 2 == 0:
        d //= 2
        s += 1
    for a in (2, 3, 5, 7, 11, 13, 17, 19, 23, 29, 31, 37):
        if a >= n:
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


def digit_sum(x: int, base: int) -> int:
    s = 0
    while x:
        s += x % base
        x //= base
    return s


def verify_lemoine_2adic():
    first_mod3_c2 = None
    for n in range(7, 3002, 2):
        m = n - 1
        r = (m & -m).bit_length() - 1
        min_c = 999
        for q in [2] + list(range(3, n // 2, 2)):
            p = n - 2 * q
            if p >= 3 and is_prime(q) and is_prime(p):
                c = p.bit_count() + q.bit_count() - n.bit_count()
                if c < min_c:
                    min_c = c
        if r >= 2:
            if is_prime(n - 4):
                assert min_c == r - 2, f"2-adic equality failed at n={n}: min_c={min_c}, r={r}"
            else:
                assert min_c >= r - 1, f"2-adic lower bound failed at n={n}: min_c={min_c}, r={r}"
        if n % 16 == 1:
            assert min_c >= 2, f"n={n} == 1 mod 16 had min_c={min_c}"
        if n % 4 == 3 and min_c >= 2 and first_mod3_c2 is None:
            first_mod3_c2 = n
    assert first_mod3_c2 == 19, f"Expected first n==3 mod 4 with c_L*>=2 to be 19, got {first_mod3_c2}"
    print("  2-Adic Lemoine Carry Lower Bound ([7,3001] brute, mod-16=1 >=2, first mod4=3 is 19) -> OK")


def verify_bibase():
    first = {"23": None, "25": None, "210": None, "235": None}
    for n in range(10, 60, 2):
        m = n - 2
        s = (m - 1) & m
        while s:
            c = m ^ s
            if s < c:
                p, q = 1 | s, 1 | c
                if is_prime(p) and is_prime(q):
                    b3 = p > 3 and q > 3 and digit_sum(s, 3) + digit_sum(c, 3) == digit_sum(m, 3)
                    b5 = p > 5 and q > 5 and digit_sum(s, 5) + digit_sum(c, 5) == digit_sum(m, 5)
                    b10 = p > 10 and q > 10 and digit_sum(s, 10) + digit_sum(c, 10) == digit_sum(m, 10)
                    if b3 and first["23"] is None:
                        first["23"] = n
                    if b5 and first["25"] is None:
                        first["25"] = n
                    if b10 and first["210"] is None:
                        first["210"] = n
                    if b3 and b5 and first["235"] is None:
                        first["235"] = n
            s = (s - 1) & m
    assert first == {"23": 16, "25": 24, "210": 28, "235": 48}, f"Unexpected first hits: {first}"
    print("  Simultaneous Multi-Base Carry-Optimal first hits (2&3: 16, 2&5: 24, 2&10: 28, 2&3&5: 48) -> OK")


def verify_carry_graph():
    expected = {
        8: (53, 202, 3, 50, 2, 31, 17),
        10: (171, 1286, 3, 168, 2, 91, 257),
    }
    for B, (eV, eE, eIso, eGiant, eDist, eMaxDeg, eMaxP) in expected.items():
        primes = [p for p in range(3, 1 << B, 2) if is_prime(p)]
        assert len(primes) == eV
        adj = {p: [] for p in primes}
        edges = 0
        for i, p in enumerate(primes):
            mp = p - 1
            for q in primes[i + 1:]:
                if (mp & (q - 1)) == 0:
                    adj[p].append(q)
                    adj[q].append(p)
                    edges += 1
        assert edges == eE
        isolated = sum(1 for p in primes if not adj[p])
        assert isolated == eIso
        max_p = max(primes, key=lambda p: (len(adj[p]), -p))
        assert len(adj[max_p]) == eMaxDeg and max_p == eMaxP
        dist = {3: 0}
        dq = deque([3])
        while dq:
            u = dq.popleft()
            for v in adj[u]:
                if v not in dist:
                    dist[v] = dist[u] + 1
                    dq.append(v)
        assert len(dist) == eGiant and max(dist.values()) == eDist

    # Verify 12-clique in H_0(2^20) covers all 19 bits above bit 0 pairwise-disjointly.
    clique = [3, 5, 17, 257, 65537, 41, 193, 12289, 18433, 163841, 262657, 525313]
    used = 0
    for p in clique:
        assert p < (1 << 20) and is_prime(p)
        m = p - 1
        assert (used & m) == 0, f"Clique overlap at p={p}"
        used |= m
    assert used == (1 << 20) - 2
    assert is_prime(524287) and (((1 << 20) - 1) ^ 524287) == (1 << 19)  # bit 19 only -> 2^19+1 composite
    assert not is_prime((1 << 19) + 1)
    print("  Carry-Optimal Graph H_0(2^B) (B=8,10 O(V^2) exact match; 12-clique; M_19 isolated) -> OK")


if __name__ == "__main__":
    verify_lemoine_2adic()
    verify_bibase()
    verify_carry_graph()
    print("ALL TOPIC BATCH 4 CHECKS PASSED.")
