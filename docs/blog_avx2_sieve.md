# Inside `goldbach-simd`: Designing a Cache-Blocked AVX2 Segmented Sieve for Prime-Sum Verification

Verifying additive prime conjectures (Goldbach's $n = p + q$, Lemoine's $n = p + 2q$, Twin-Prime Goldbach) over intervals like $[4, 10^{12}]$ quickly hits a wall if you store a global boolean prime table (`vector<bool>` to $10^{12}$ would take ~125 GB of RAM) or divide by every base prime inside an inner loop. In `src/goldbach.cpp`, a single portable C++17 binary—with runtime CPUID dispatch across AVX2, SSE2, and scalar fallbacks—reduces RAM usage to **~12 MB across 12 threads** and outperforms a standard segmented `vector<bool>` baseline by **33.7× on a single thread** at $N = 10^9$.

## Pipeline Architecture

```mermaid
flowchart LR
    A["5-Pattern L1 Pre-Sieve (Primes 3..47, 26 KB)"] --> B["8x Constant-Mask Wheel (Primes 53..262K)"]
    B --> C["L1-Threshold Bucket Sieve (Large Primes >= 2^18)"]
    C --> D["4-Prime Fused AVX2 Check (SSE2 / Scalar / 64-bit MR)"]
    D --> E["Contiguous-Batch Atomic Checkpoint (GBCKPT1 + FNV-1a)"]
```

1. **Zero-Shift L1 AVX2 Pre-Sieve (Primes 3..47):**
   Instead of crossing off primes $3, 5, \dots, 47$ per segment, we precompute 5 coprime byte-aligned periodic odd bitmasks covering `{3..13}` (15,015 B), `{17..23}` (7,429 B), `{29..31}` (899 B), `{37..41}` (1,517 B), and `{43..47}` (2,021 B) — totaling **26.2 KB**, fitting inside a single core's 32–48 KB L1 data cache. Initializing a 32 KB sieve block reduces to loading five 256-bit `YMM` vectors, ANDing them together, and advancing five cyclic byte cursors with zero divisions or bit-shifts.
2. **8× Constant-Mask Medium Wheel ($53 \le p < 2^{18}$):**
   Every step of `8 * p` bits lands at the *same bit-in-byte remainder* `r = i & 7` while advancing the byte offset by `p`. Unrolling 8 consecutive odd multiples precomputes constant single-byte masks `m0..m7` and byte deltas `d1..d7`, removing variable bit-shifts from the inner L1 loop.
3. **L1-Threshold Bucket Sieve ($p \ge 2^{18}$):**
   Larger base primes hit each 32 KB block at most once per batch of `BATCH_CHUNKS = 8` chunks (~67M span). Batching them upfront eliminates 64-bit divisions across 7 of 8 chunks and scatters hits directly into per-chunk buckets applied while the chunk window is hot in cache.
4. **4-Prime Fused AVX2 Goldbach Check + Miller–Rabin Fallback:**
   Testing 64 consecutive even numbers against a candidate small prime `p` is one shifted OR over an odd-only prime bitmap. Fusing 4 primes per `YMM` register cuts L1 load/store traffic on the coverage bitmap by `4×`. Any even number not resolved by small primes $p < 16{,}384$ falls back to deterministic 12-base 64-bit Miller–Rabin (exact for all $n < 2^{64}$).
5. **Contiguous-Batch Atomic Checkpointing (`GBCKPT1`):**
   Workers record batch completion records (`primes`, `recordP`, `recordN`, `fallback`) under a contiguous watermark, writing temporary files flushed and atomically swapped (`MoveFileExA` on Windows, `rename` on POSIX) with an FNV-1a checksum. Killing and restarting resumes identically across thread counts and SIMD modes.

## Measured Performance (`docs/benchmarks.json`)

Measured on a `12th Gen Intel(R) Core(TM) i5-1235U` (12 logical threads, 15.7 GB RAM, MinGW GCC 6.3.0, portable `-O3 -std=c++14` build without `-march=native` — exact values recorded in [`benchmarks.json`](benchmarks.json)):

| Scale $N$ | `src/baseline.cpp` (1T) | `src/goldbach.cpp` (1T) | `src/goldbach.cpp` (12T) | 12T Portable Throughput |
|---:|---:|---:|---:|---:|
| $10^8$ | 6.082 s | 0.223 s (`27.3×` vs baseline) | **0.163 s** | `307 M evens/s` |
| $10^9$ | 65.946 s | 1.956 s (`33.7×` vs baseline) | **0.359 s** | `1.39 B evens/s` |
| $10^{10}$ | *(1.25 GB RAM)* | 24.257 s | **3.143 s** | `1.59 B evens/s` |

Prior full-scale `-march=native` runs on the same host reached **`4.33 B evens/s`** peak at $10^{10}$ (`1.154 s`), `13.827 s` at $10^{11}$, and `200.813 s` at $10^{12}$ ($\pi(10^{12}) = 37{,}607{,}912{,}018$ verified).

![Benchmark Scaling](../figures/benchmark_scaling.png)

*Reproduce the portable benchmark ledger locally with `bash scripts/reproduce_benchmarks.sh`.*
