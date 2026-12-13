"""Independent information-theoretic audit of minimal Goldbach witness stream p_min(n).

Verifies exact definitions, alphabet bounds, Miller-Madow bias correction,
and contiguous block-bootstrap 95% confidence intervals (preserving serial mod-6 correlation):
  - Marginal entropy H(p_min) over HIST_BINS = 256 (primes 3..1619 + overflow bin >= 1621).
  - Lag-1 Mutual Information I(X_t; X_{t+1}) over TRANS_K = 32 (primes 3..131 + overflow >= 137).
  - Clarifies that I <= H(X_t^{(32)}) <= log2(32) = 5.0 bits (not log2(3) = 1.585 bits,
    which is the entropy of n mod 6 alone).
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

HIST_BINS = 256
TRANS_K = 32
LO = 1048576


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


if HAS_NUMBA:
    @njit
    def _scan_blocks_numba(lo, hi, n_blocks, is_p, small_primes):
        hist_blk = np.zeros((n_blocks, HIST_BINS), dtype=np.int64)
        trans_blk = np.zeros((n_blocks, TRANS_K, TRANS_K), dtype=np.int64)
        n_sp = len(small_primes)
        total_evens = (hi - lo) // 2 + 1
        prev_t = -1
        for idx in range(total_evens):
            n = lo + 2 * idx
            blk = (idx * n_blocks) // total_evens
            hit_j = n_sp - 1
            for j in range(n_sp):
                if is_p[n - small_primes[j]]:
                    hit_j = j
                    break
            h_bin = hit_j if hit_j < HIST_BINS - 1 else HIST_BINS - 1
            t_bin = hit_j if hit_j < TRANS_K - 1 else TRANS_K - 1
            hist_blk[blk, h_bin] += 1
            if prev_t >= 0:
                trans_blk[blk, prev_t, t_bin] += 1
            prev_t = t_bin
        return hist_blk, trans_blk


def _scan_blocks_py(lo, hi, n_blocks, flags, small_primes):
    hist_blk = [[0] * HIST_BINS for _ in range(n_blocks)]
    trans_blk = [[[0] * TRANS_K for _ in range(TRANS_K)] for _ in range(n_blocks)]
    total_evens = (hi - lo) // 2 + 1
    n_sp = len(small_primes)
    prev_t = -1
    for idx in range(total_evens):
        n = lo + 2 * idx
        blk = (idx * n_blocks) // total_evens
        hit_j = n_sp - 1
        for j in range(n_sp):
            if flags[n - small_primes[j]]:
                hit_j = j
                break
        h_bin = min(hit_j, HIST_BINS - 1)
        t_bin = min(hit_j, TRANS_K - 1)
        hist_blk[blk][h_bin] += 1
        if prev_t >= 0:
            trans_blk[blk][prev_t][t_bin] += 1
        prev_t = t_bin
    return hist_blk, trans_blk


def entropy_mm_from_counts(counts):
    tot = sum(counts)
    k_nz = sum(1 for c in counts if c > 0)
    h_plug = -sum((c / tot) * math.log2(c / tot) for c in counts if c > 0)
    h_mm = h_plug + (k_nz - 1) / (2.0 * tot * math.log(2.0))
    return h_plug, h_mm, k_nz, tot


def mi_mm_from_matrix(mat):
    k = len(mat)
    row = [sum(mat[i]) for i in range(k)]
    col = [sum(mat[i][j] for i in range(k)) for j in range(k)]
    tot = sum(row)
    k_x = sum(1 for c in row if c > 0)
    k_y = sum(1 for c in col if c > 0)
    k_xy = sum(1 for i in range(k) for j in range(k) if mat[i][j] > 0)
    h_x = -sum((c / tot) * math.log2(c / tot) for c in row if c > 0)
    mi_plug = 0.0
    for i in range(k):
        if row[i] == 0:
            continue
        px = row[i] / tot
        for j in range(k):
            c = mat[i][j]
            if c > 0:
                pxy = c / tot
                py = col[j] / tot
                mi_plug += pxy * math.log2(pxy / (px * py))
    mi_mm = mi_plug - (k_xy - k_x - k_y + 1) / (2.0 * tot * math.log(2.0))
    return h_x, mi_plug, mi_mm, k_xy, tot


def main():
    t0 = time.time()
    hi = int(sys.argv[1]) if len(sys.argv) > 1 else (10_000_000 if HAS_NUMBA else 2_000_000)
    flags, primes = py_sieve(hi)
    small_primes = [p for p in primes if p < 16384]
    n_blocks = 100

    if HAS_NUMBA:
        is_p_arr = np.frombuffer(flags, dtype=np.uint8)
        sp_arr = np.array(small_primes, dtype=np.int32)
        hist_blk_np, trans_blk_np = _scan_blocks_numba(LO, hi, n_blocks, is_p_arr, sp_arr)
        hist_tot = hist_blk_np.sum(axis=0).tolist()
        trans_tot = trans_blk_np.sum(axis=0).tolist()
    else:
        hist_blk, trans_blk = _scan_blocks_py(LO, hi, n_blocks, flags, small_primes)
        hist_tot = [sum(hist_blk[b][i] for b in range(n_blocks)) for i in range(HIST_BINS)]
        trans_tot = [
            [sum(trans_blk[b][i][j] for b in range(n_blocks)) for j in range(TRANS_K)]
            for i in range(TRANS_K)
        ]

    h_plug, h_mm, k256, n_samp = entropy_mm_from_counts(hist_tot)
    h32_x, mi_plug, mi_mm, k_xy, n_trans = mi_mm_from_matrix(trans_tot)

    # Information-theoretic invariants (alphabet bounds)
    assert 0.0 < h_plug <= math.log2(HIST_BINS) + 1e-12
    assert 0.0 <= mi_plug <= h32_x + 1e-12 <= math.log2(TRANS_K) + 1e-12

    # Block bootstrap (R = 200 resamples of 100 contiguous blocks)
    rng_seed = 2026
    if HAS_NUMBA:
        rng = np.random.default_rng(rng_seed)
        h_boot = []
        mi_boot = []
        for _ in range(200):
            idx = rng.integers(0, n_blocks, size=n_blocks)
            hc = hist_blk_np[idx].sum(axis=0).astype(np.float64)
            hp = hc[hc > 0] / hc.sum()
            h_boot.append(float(-np.sum(hp * np.log2(hp))))

            tc = trans_blk_np[idx].sum(axis=0).astype(np.float64)
            ts = tc.sum()
            px = tc.sum(axis=1, keepdims=True) / ts
            py = tc.sum(axis=0, keepdims=True) / ts
            pxy = tc / ts
            mask = pxy > 0
            mi_boot.append(float(np.sum(pxy[mask] * np.log2(pxy[mask] / (px * py)[mask]))))
    else:
        import random
        rng = random.Random(rng_seed)
        h_boot = []
        mi_boot = []
        for _ in range(80):
            picks = [rng.randrange(n_blocks) for _ in range(n_blocks)]
            hc = [sum(hist_blk[b][i] for b in picks) for i in range(HIST_BINS)]
            h_boot.append(entropy_mm_from_counts(hc)[0])
            tc = [
                [sum(trans_blk[b][i][j] for b in picks) for j in range(TRANS_K)]
                for i in range(TRANS_K)
            ]
            mi_boot.append(mi_mm_from_matrix(tc)[1])

    h_lo, h_hi = sorted(h_boot)[int(0.025 * len(h_boot))], sorted(h_boot)[int(0.975 * len(h_boot))]
    mi_lo, mi_hi = sorted(mi_boot)[int(0.025 * len(mi_boot))], sorted(mi_boot)[int(0.975 * len(mi_boot))]
    dt = time.time() - t0
    print(
        f"Entropy audit [{LO}, {hi}] ({n_samp:,} evens, mode={'Numba' if HAS_NUMBA else 'Python'}, {dt:.2f}s):\n"
        f"  HIST_BINS={HIST_BINS} (active={k256}): H_plug={h_plug:.6f} bits, H_MM={h_mm:.6f} bits, "
        f"95% block-CI=[{h_lo:.6f}, {h_hi:.6f}] (< log2(256)={math.log2(HIST_BINS):.4f})\n"
        f"  TRANS_K={TRANS_K} (active pairs={k_xy}, n_trans={n_trans:,}): H_32={h32_x:.6f} bits, "
        f"I_plug={mi_plug:.6f} bits, I_MM={mi_mm:.6f} bits, "
        f"95% block-CI=[{mi_lo:.6f}, {mi_hi:.6f}] (I <= H_32 <= log2(32)={math.log2(TRANS_K):.4f}) -> OK"
    )


if __name__ == "__main__":
    main()
