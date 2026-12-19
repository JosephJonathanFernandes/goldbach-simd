"""Independent pure-Python verification for Topic Batch 3:
  1. Fibbinary Carry-Optimal Goldbach & Run-Count Theorem (research/base_b/fibbinary_carry.cpp)
  2. Exact Higher-Excess Spectrum & 10-Transition Theorem (research/carry/carry_excess_spectrum.cpp)
  3. Balanced-Weight Carry-Optimal Goldbach & k_min(n) (research/carry/carry_weight_balance.cpp)
"""
import itertools
import math


def is_prime(n: int) -> bool:
    if n < 2:
        return False
    small = (2, 3, 5, 7, 11, 13, 17, 19, 23, 29, 31, 37)
    for p in small:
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


def is_fibbinary(x: int) -> bool:
    return (x & (x << 1)) == 0


def run_count(m: int) -> int:
    return (m & ~(m << 1)).bit_count()


def has_fib_carry_pair(n: int) -> bool:
    if n % 4 != 2:
        return False
    m = n - 2
    runs = []
    rem = m
    while rem:
        lsb = rem & -rem
        lo = lsb.bit_length() - 1
        length = 0
        while (rem >> (lo + length)) & 1:
            length += 1
        ev, od = 0, 0
        for k in range(length):
            if k % 2 == 0:
                ev |= 1 << (lo + k)
            else:
                od |= 1 << (lo + k)
        runs.append((ev, od))
        rem ^= ((1 << length) - 1) << lo
    c = len(runs)
    if c == 0:
        return False
    base = runs[-1][0]
    for bits in range(1 << (c - 1)):
        s = base
        for i in range(c - 1):
            s |= runs[i][1] if ((bits >> i) & 1) else runs[i][0]
        if 0 < s < m and is_prime(1 | s) and is_prime(1 | (m ^ s)):
            return True
    return False


def verify_fibbinary():
    # 1. Brute-force check on [6, 5000]
    for n in range(6, 5001, 2):
        m = n - 2
        brute = False
        s = (m - 1) & m
        while s:
            p, q = 1 | s, 1 | (m ^ s)
            if is_fibbinary(p) and is_fibbinary(q) and is_prime(p) and is_prime(q):
                brute = True
                break
            s = (s - 1) & m
        if n % 4 == 0:
            assert not brute, f"Unexpected mod-4=0 fibbinary hit at n={n}"
        else:
            assert brute == has_fib_carry_pair(n), f"Run-bijection mismatch at n={n}"

    # 2. Verify f_fib(1..10)
    f_fib = [6, 38, 86, 662, 4694, 5462, 76502, 174934, 1398086, 19477846]
    for c, n in enumerate(f_fib, start=1):
        assert n % 4 == 2, f"f_fib({c})={n} not 2 mod 4"
        assert run_count(n - 2) == c, f"f_fib({c})={n} run_count={run_count(n-2)}"
        assert not has_fib_carry_pair(n), f"f_fib({c})={n} unexpectedly has fibbinary pair"
    print("  Fibbinary Run-Count Theorem (0 mod-0 hits [6,5000]; f_fib(1..10) verified) -> OK")


def has_delta0(m: int) -> bool:
    if m & (m - 1) == 0:
        return False
    msb = 1 << (m.bit_length() - 1)
    mlo = m ^ msb
    s = mlo
    while s:
        if is_prime(1 | s) and is_prime(1 | (m ^ s)):
            return True
        s = (s - 1) & mlo
    return False


def has_delta1(m: int) -> bool:
    t = (m >> 1) & ~m & ~1
    while t:
        lsb = t & -t
        j = lsb.bit_length() - 1
        t ^= lsb
        b = 1 << j
        r = m ^ (1 << (j + 1))
        if r == 0:
            if is_prime(1 | b):
                return True
            continue
        msb_r = 1 << (r.bit_length() - 1)
        rlo = r ^ msb_r
        s = rlo
        while True:
            if is_prime(1 | b | s) and is_prime(1 | b | (r ^ s)):
                return True
            if s == 0:
                break
            s = (s - 1) & rlo
    return False


def exact_min_delta(n: int) -> int:
    w = (n - 2).bit_count()
    best = 999
    for p in range(3, n // 2 + 1, 2):
        if is_prime(p) and is_prime(n - p):
            d = (p - 1).bit_count() + (n - p - 1).bit_count() - w
            if d < best:
                best = d
    return best


def verify_excess_spectrum():
    # 1. Brute-force verify 10-Transition Theorem on [6, 3000]
    d2_seen = []
    for n in range(6, 3001, 2):
        m = n - 2
        brute = exact_min_delta(n)
        fast = 0 if has_delta0(m) else (1 if has_delta1(m) else 2)
        assert fast == min(brute, 2), f"Delta_c mismatch at n={n}: fast={fast}, brute={brute}"
        if fast == 2:
            d2_seen.append(n)
    expected_first10 = [18, 26, 38, 50, 66, 68, 74, 82, 98, 122]
    assert d2_seen[:10] == expected_first10, f"First 10 Delta>=2 mismatch: {d2_seen[:10]}"

    # 2. Verify n = 2^k has ZERO Delta_c = 1 pairs (no 10-transition in M = 2^k - 2)
    for k in range(3, 12):
        n = 1 << k
        m = n - 2
        assert ((m >> 1) & ~m & ~1) == 0
        for p in range(3, n // 2 + 1, 2):
            if is_prime(p) and is_prime(n - p):
                d = (p - 1).bit_count() + (n - p - 1).bit_count() - m.bit_count()
                assert d != 1, f"n=2^{k} unexpectedly had Delta_c=1 pair ({p}, {n-p})"

    # 3. Verify Fermat-double Delta_c*=1 for w=1 and a^(2)(1..9)
    for fermat in (3, 5, 17, 257, 65537):
        n = 2 * fermat
        assert (n - 2).bit_count() == 1
        assert not has_delta0(n - 2) and has_delta1(n - 2)

    a2 = [18, 26, 226, 122, 938, 1850, 101258, 491978, 9203728]
    for w, n in enumerate(a2, start=1):
        m = n - 2
        assert m.bit_count() == w, f"a^(2)({w})={n} weight mismatch"
        assert not has_delta0(m) and not has_delta1(m), f"a^(2)({w})={n} has Delta_c <= 1"

    # 4. Spot-check record Delta_c* values in [6, 2000000]
    for n, expected_d in ((18, 2), (130, 3), (66, 4), (2054, 5), (1028, 6), (16386, 7)):
        assert exact_min_delta(n) == expected_d, f"Delta_c*({n}) != {expected_d}"
    print("  10-Transition Theorem & Excess Spectrum ([6,3000] brute, 2^k, a^(2)(1..9)) -> OK")


def has_weight_k(m: int, k: int) -> bool:
    bits = [1 << i for i in range(m.bit_length()) if (m >> i) & 1]
    w = len(bits)
    if k <= 0 or k >= w:
        return False
    pool = bits[:-1] if 2 * k == w else bits
    for comb in itertools.combinations(pool, k):
        s = sum(comb)
        if is_prime(1 | s) and is_prime(1 | (m ^ s)):
            return True
    return False


def verify_weight_balance():
    # 1. Verify exact even/odd balanced-pair symmetry identity
    for m in range(1, 16):
        assert math.comb(2 * m + 2, m + 1) // 2 == math.comb(2 * m + 1, m)

    # 2. Verify a_bal(1..14)
    a_bal = [6, 12, 52, 62, 188, 128, 3422, 1504, 12026, 6656, 162416, 409432, 13421776, 15133744]
    for w, n in enumerate(a_bal, start=1):
        m = n - 2
        assert m.bit_count() == w, f"a_bal({w})={n} weight mismatch"
        if w >= 2:
            assert not has_weight_k(m, w // 2), f"a_bal({w})={n} unexpectedly has balanced pair"

    # 3. Verify record k_min(89096996) == 6
    n_rec = 89096996
    m_rec = n_rec - 2
    for k in range(1, 6):
        assert not has_weight_k(m_rec, k), f"n={n_rec} unexpectedly has k={k} pair"
    assert has_weight_k(m_rec, 6), f"n={n_rec} does not have k=6 pair"
    print("  Balanced-Weight Goldbach (a_bal(1..14), sawtooth identity, k_min(89096996)=6) -> OK")


if __name__ == "__main__":
    verify_fibbinary()
    verify_excess_spectrum()
    verify_weight_balance()
    print("ALL TOPIC BATCH 3 CHECKS PASSED.")
