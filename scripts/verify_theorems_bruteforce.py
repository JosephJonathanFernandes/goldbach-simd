"""Independent brute-force verification of Theorem 1 and Theorem 2.

Theorem 1 test:
  Directly from the definition (without using submasks), compute
    Delta_c*(n) = min_{p+q=n, p,q odd prime} (pop(p) + pop(q) - pop(n)) - v_2(n)
  for every even integer n in [6, N], and verify exact agreement on carry-optimality
  (Delta_c*(n) == 0) with Theorem 1's submask characterization:
    exists proper submask s of (n - 2) such that (1 | s) and (1 | ((n - 2) ^ s)) are both prime.

Theorem 2 test:
  For w = 1..5, compute L_w* = lcm{ord_l(2) : l odd prime <= 2*floor(w/2) + 1},
  build the explicit construction n_w = 2 + sum_{i=1}^w 2^{i*L_w* + 1}, verify popcount(n_w - 2) == w,
  exhaustively check all 2^w - 2 proper submasks, and confirm every submask produces a composite
  summand divisible by a prime l <= 2*floor(w/2) + 1.
"""
import math
import sys
import time

try:
    import numpy as np
    from numba import njit
    HAS_NUMBA = True
except ImportError:
    HAS_NUMBA = False


def py_sieve(limit):
    flags = bytearray(b"\x01") * (limit + 1)
    flags[0:2] = b"\x00\x00"
    for i in range(4, limit + 1, 2):
        flags[i] = 0
    for p in range(3, int(limit ** 0.5) + 1, 2):
        if flags[p]:
            step = 2 * p
            start = p * p
            flags[start : limit + 1 : step] = b"\x00" * (((limit - start) // step) + 1)
    primes = [i for i in range(3, limit + 1, 2) if flags[i]]
    return flags, primes


def popcount_py(x):
    return x.bit_count()


def ctz_py(x):
    return (x & -x).bit_length() - 1


if HAS_NUMBA:
    @njit
    def _pop64(x):
        x = x - ((x >> 1) & np.uint64(0x5555555555555555))
        x = (x & np.uint64(0x3333333333333333)) + ((x >> 2) & np.uint64(0x3333333333333333))
        x = (x + (x >> 4)) & np.uint64(0x0F0F0F0F0F0F0F0F)
        return int((x * np.uint64(0x0101010101010101)) >> np.uint64(56))

    @njit
    def _ctz64(x):
        c = 0
        while (x & np.uint64(1)) == 0:
            x >>= np.uint64(1)
            c += 1
        return c

    @njit
    def _verify_thm1_numba(limit, is_p, primes):
        mismatches = 0
        carry_opt_count = 0
        max_excess = 0
        max_excess_n = 0
        n_primes = len(primes)
        for n in range(6, limit + 1, 2):
            nu = np.uint64(n)
            v2 = _ctz64(nu)
            pop_n = _pop64(nu)
            # 1. Direct definition: brute-force odd primes p <= n // 2
            best_ex = 999
            half = n >> 1
            for i in range(n_primes):
                p = int(primes[i])
                if p > half:
                    break
                q = n - p
                if is_p[q]:
                    ex = _pop64(np.uint64(p)) + _pop64(np.uint64(q)) - pop_n - v2
                    if ex < best_ex:
                        best_ex = ex
                        if best_ex == 0:
                            break
            def_opt = (best_ex == 0)

            # 2. Submask characterization
            M = n - 2
            hi = 1
            while (hi << 1) <= M:
                hi <<= 1
            lo = M ^ hi
            s = lo
            sub_opt = False
            while s > 0:
                if is_p[1 | s] and is_p[1 | (M ^ s)]:
                    sub_opt = True
                    break
                s = (s - 1) & lo

            if def_opt != sub_opt:
                mismatches += 1
            if def_opt:
                carry_opt_count += 1
            elif best_ex > max_excess:
                max_excess = best_ex
                max_excess_n = n
        return mismatches, carry_opt_count, max_excess, max_excess_n


def verify_theorem1():
    t0 = time.time()
    limit = 1_000_000 if HAS_NUMBA else 100_000
    flags, primes = py_sieve(limit)
    if HAS_NUMBA:
        is_p_arr = np.frombuffer(flags, dtype=np.uint8)
        primes_arr = np.array(primes, dtype=np.int32)
        mismatches, opt_cnt, max_ex, max_ex_n = _verify_thm1_numba(limit, is_p_arr, primes_arr)
    else:
        mismatches = 0
        opt_cnt = 0
        max_ex = 0
        max_ex_n = 0
        for n in range(6, limit + 1, 2):
            v2 = ctz_py(n)
            pop_n = popcount_py(n)
            best_ex = 999
            half = n // 2
            for p in primes:
                if p > half:
                    break
                if flags[n - p]:
                    ex = popcount_py(p) + popcount_py(n - p) - pop_n - v2
                    if ex < best_ex:
                        best_ex = ex
                        if best_ex == 0:
                            break
            M = n - 2
            lo = M ^ (1 << (M.bit_length() - 1))
            s = lo
            sub_opt = False
            while s > 0:
                if flags[1 | s] and flags[1 | (M ^ s)]:
                    sub_opt = True
                    break
                s = (s - 1) & lo
            if (best_ex == 0) != sub_opt:
                mismatches += 1
            if best_ex == 0:
                opt_cnt += 1
            elif best_ex > max_ex:
                max_ex = best_ex
                max_ex_n = n

    elapsed = time.time() - t0
    checked = (limit - 6) // 2 + 1
    assert mismatches == 0, f"Theorem 1 mismatch count = {mismatches} in [6, {limit}]"
    print(
        f"Theorem 1 brute-force [6, {limit}] ({checked:,} evens): "
        f"mismatches=0, carry_opt={opt_cnt:,}, max_excess={max_ex} (at n={max_ex_n}), "
        f"mode={'Numba' if HAS_NUMBA else 'Python'} ({elapsed:.2f}s) -> OK"
    )


def ord_mod(base, mod):
    x = base % mod
    k = 1
    while x != 1:
        x = (x * base) % mod
        k += 1
    return k


def is_prime_det(n):
    if n < 2:
        return False
    for p in (2, 3, 5, 7, 11, 13, 17, 19, 23, 29, 31, 37):
        if n % p == 0:
            return n == p
    d, s = n - 1, 0
    while (d & 1) == 0:
        d >>= 1
        s += 1
    for a in (2, 3, 5, 7, 11, 13, 17, 19, 23, 29, 31, 37):
        x = pow(a, d, n)
        if x in (1, n - 1):
            continue
        for _ in range(s - 1):
            x = (x * x) % n
            if x == n - 1:
                break
        else:
            return False
    return True


def verify_theorem2():
    for w in range(1, 6):
        max_odd = 2 * (w // 2) + 1
        Lw = 1
        cover_primes = []
        for l in range(3, max_odd + 1, 2):
            if is_prime_det(l):
                cover_primes.append(l)
                Lw = math.lcm(Lw, ord_mod(2, l))
        n = 2 + sum(1 << (i * Lw + 1) for i in range(1, w + 1))
        M = n - 2
        assert M.bit_count() == w
        # Check every proper non-empty submask s of M: neither pair is prime-prime,
        # and verify the smaller summand has a prime factor l in cover_primes.
        submasks_checked = 0
        s = (M - 1) & M
        while s > 0:
            p = 1 | s
            q = 1 | (M ^ s)
            assert not (is_prime_det(p) and is_prime_det(q)), f"Theorem 2 counterexample at w={w}, n={n}, p={p}, q={q}"
            u = p if s.bit_count() <= (M ^ s).bit_count() else q
            assert any(u > l and u % l == 0 for l in cover_primes), (
                f"Expected forced divisor <= {max_odd} on {u}"
            )
            submasks_checked += 1
            s = (s - 1) & M
        assert submasks_checked == (1 << w) - 2
        print(
            f"Theorem 2 w={w}: L_w*={Lw:2d}, n_w={n} ({n.bit_length()} bits), "
            f"all {submasks_checked} submasks obstructed -> OK"
        )


def main():
    verify_theorem1()
    verify_theorem2()


if __name__ == "__main__":
    main()
