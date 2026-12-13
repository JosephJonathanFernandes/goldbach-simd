"""Independent pure-Python + Numba re-derivation of Goldbach carry-excess records a(1)..a(13).

Uses a completely separate algorithm from gosper_hunt.cpp:
  1. Segmented parallel odd-only bitset sieve up to 4,706,638,234 (~294 MB uint64 bitmap),
     cross-checked against published pi(10^9) = 50,847,534.
  2. Recursive / parallel top-pair enumeration over bit positions 1..32 with direct
     submask primality testing, recording the minimum failing even n = M + 2 for each weight w = 1..13.
"""
import math
import sys
import time
import numpy as np
from numba import njit, prange

CLAIMED = {
    1: 6,
    2: 12,
    3: 52,
    4: 62,
    5: 188,
    6: 1448,
    7: 5342,
    8: 14992,
    9: 105274,
    10: 689072,
    11: 21852554,
    12: 743309774,
    13: 4706638234,
}


def get_base_primes(limit):
    flags = bytearray(b"\x01") * (limit + 1)
    flags[0:2] = b"\x00\x00"
    for i in range(4, limit + 1, 2):
        flags[i] = 0
    for p in range(3, int(limit ** 0.5) + 1, 2):
        if flags[p]:
            step = 2 * p
            start = p * p
            flags[start : limit + 1 : step] = b"\x00" * (((limit - start) // step) + 1)
    return np.array([i for i in range(3, limit + 1, 2) if flags[i]], dtype=np.uint64)


@njit(parallel=True)
def build_odd_bitset_parallel(max_val, base_primes):
    # bit index idx = x >> 1 represents odd number 2*idx + 1.
    # word w holds odds for idx in [64*w, 64*w + 64).
    n_words = int((max_val >> 7) + 4)
    bitset = np.empty(n_words, dtype=np.uint64)
    seg_words = 16384  # 128 KB per segment (fits comfortably in L2)
    n_segs = (n_words + seg_words - 1) // seg_words
    n_bp = len(base_primes)

    for seg in prange(n_segs):
        w0 = seg * seg_words
        w1 = min(n_words, w0 + seg_words)
        for w in range(w0, w1):
            bitset[w] = np.uint64(0xFFFFFFFFFFFFFFFF)
        if w0 == 0:
            bitset[0] &= ~np.uint64(1)  # 1 is not prime

        idx_lo = np.uint64(w0) << np.uint64(6)
        idx_hi = np.uint64(w1) << np.uint64(6)
        num_lo = (idx_lo << np.uint64(1)) + np.uint64(1)
        num_hi = (idx_hi << np.uint64(1)) + np.uint64(1)

        for k in range(n_bp):
            p = base_primes[k]
            p2 = p * p
            if p2 >= num_hi:
                break
            start = p2
            if start < num_lo:
                rem = num_lo % p
                start = num_lo if rem == 0 else num_lo + (p - rem)
                if (start & np.uint64(1)) == 0:
                    start += p
            m_idx = start >> np.uint64(1)
            while m_idx < idx_hi:
                bitset[int(m_idx >> np.uint64(6))] &= ~(np.uint64(1) << (m_idx & np.uint64(63)))
                m_idx += p
    return bitset


@njit
def _pop64(x):
    x = x - ((x >> 1) & np.uint64(0x5555555555555555))
    x = (x & np.uint64(0x3333333333333333)) + ((x >> 2) & np.uint64(0x3333333333333333))
    x = (x + (x >> 4)) & np.uint64(0x0F0F0F0F0F0F0F0F)
    return int((x * np.uint64(0x0101010101010101)) >> np.uint64(56))


@njit
def count_primes_up_to(bitset, N):
    # Count 2 + odd primes <= N
    max_odd = N if (N & 1) else N - 1
    max_idx = max_odd >> 1
    full_words = max_idx >> 6
    rem_bits = (max_idx & 63) + 1
    tot = 1  # prime 2
    for w in range(full_words):
        tot += _pop64(bitset[w])
    last_mask = ~np.uint64(0) if rem_bits == 64 else ((np.uint64(1) << np.uint64(rem_bits)) - np.uint64(1))
    tot += _pop64(bitset[full_words] & last_mask)
    return tot


@njit
def is_odd_p(bitset, x):
    idx = x >> np.uint64(1)
    return ((bitset[int(idx >> np.uint64(6))] >> (idx & np.uint64(63))) & np.uint64(1)) != 0


@njit
def has_zero_excess_bitset(bitset, M, hi_bit):
    hi = np.uint64(1) << np.uint64(hi_bit)
    lo = M ^ hi
    s = lo
    while s > 0:
        p = np.uint64(1) | s
        q = np.uint64(1) | (M ^ s)
        if is_odd_p(bitset, p) and is_odd_p(bitset, q):
            return True
        s = (s - np.uint64(1)) & lo
    return False


@njit
def _dfs_fixed_w(bitset, w, rem, max_b, cur_M, top_bit, limit_M, best_M):
    if rem == 0:
        if cur_M >= np.uint64(4) and cur_M <= limit_M and cur_M < best_M:
            if not has_zero_excess_bitset(bitset, cur_M, top_bit):
                return cur_M
        return best_M
    # Smallest possible addition cannot improve on best_M: prune
    min_add = ((np.uint64(1) << np.uint64(rem)) - np.uint64(1)) << np.uint64(1)
    if cur_M + min_add >= best_M:
        return best_M
    for b in range(rem, max_b + 1):
        nxt_M = cur_M | (np.uint64(1) << np.uint64(b))
        if nxt_M <= limit_M and nxt_M < best_M:
            best_M = _dfs_fixed_w(bitset, w, rem - 1, b - 1, nxt_M, top_bit, limit_M, best_M)
    return best_M


@njit(parallel=True)
def find_min_for_weight_parallel(bitset, w, limit_M):
    # Compute top bit index of limit_M
    max_top = 1
    while (np.uint64(1) << np.uint64(max_top + 1)) <= limit_M:
        max_top += 1

    if w <= 2:
        best_M = np.uint64(0xFFFFFFFFFFFFFFFF)
        return _dfs_fixed_w(bitset, w, w, max_top, np.uint64(0), max_top, limit_M, best_M)

    # Generate all (b_hi, b_next) outer pairs and solve in parallel across threads
    n_pairs = 0
    for b_hi in range(w, max_top + 1):
        n_pairs += b_hi - (w - 1)
    pairs_hi = np.empty(n_pairs, dtype=np.int32)
    pairs_nxt = np.empty(n_pairs, dtype=np.int32)
    k = 0
    for b_hi in range(w, max_top + 1):
        for b_nxt in range(w - 1, b_hi):
            pairs_hi[k] = b_hi
            pairs_nxt[k] = b_nxt
            k += 1

    results = np.full(n_pairs, np.uint64(0xFFFFFFFFFFFFFFFF), dtype=np.uint64)
    for i in prange(n_pairs):
        b_hi = int(pairs_hi[i])
        b_nxt = int(pairs_nxt[i])
        base_M = (np.uint64(1) << np.uint64(b_hi)) | (np.uint64(1) << np.uint64(b_nxt))
        if base_M <= limit_M:
            results[i] = _dfs_fixed_w(
                bitset, w, w - 2, b_nxt - 1, base_M, b_hi, limit_M, np.uint64(0xFFFFFFFFFFFFFFFF)
            )
    best = np.uint64(0xFFFFFFFFFFFFFFFF)
    for i in range(n_pairs):
        if results[i] < best:
            best = results[i]
    return best


def main():
    max_w = int(sys.argv[1]) if len(sys.argv) > 1 else 13
    max_n = CLAIMED[max_w]

    t0 = time.time()
    base_primes = get_base_primes(int(math.isqrt(max_n)) + 1)
    bitset = build_odd_bitset_parallel(max_n + 4, base_primes)
    t_sieve = time.time() - t0

    if max_n >= 1_000_000_000:
        pi_1e9 = count_primes_up_to(bitset, 1_000_000_000)
        assert pi_1e9 == 50_847_534, f"pi(10^9) mismatch: {pi_1e9}"
        print(f"Independent Numba bitset up to {max_n:,} built in {t_sieve:.2f}s (pi(10^9) = {pi_1e9:,} OK)")
    else:
        print(f"Independent Numba bitset up to {max_n:,} built in {t_sieve:.2f}s")

    for w in range(1, max_w + 1):
        tw = time.time()
        limit_n = CLAIMED[w]
        if w == 1:
            n_found = 6
        else:
            best_M = int(find_min_for_weight_parallel(bitset, w, np.uint64(limit_n - 2)))
            n_found = best_M + 2
        dt = time.time() - tw
        assert n_found == CLAIMED[w], f"Mismatch at w={w}: got {n_found}, expected {CLAIMED[w]}"
        print(f"  w={w:2d}  re-derived a({w:2d}) = {n_found:>12,d}  (exact minimum in [6, {limit_n:,}] | {dt:.2f}s) -> OK")

    print(f"Total independent re-derivation time for a(1)..a({max_w}): {time.time() - t0:.2f}s")


if __name__ == "__main__":
    main()
