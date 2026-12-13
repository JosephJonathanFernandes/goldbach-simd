# goldbach-simd

[![CI](https://github.com/JosephJonathanFernandes/goldbach-simd/actions/workflows/ci.yml/badge.svg)](https://github.com/JosephJonathanFernandes/goldbach-simd/actions/workflows/ci.yml)
[![Live Explorer](https://img.shields.io/badge/Live_Demo-GitHub_Pages-2ea44f)](https://josephjonathanfernandes.github.io/goldbach-simd/)
[![DOI](https://zenodo.org/badge/DOI/10.5281/zenodo.25160796.svg)](https://doi.org/10.5281/zenodo.25160796)
[![License: MIT](https://img.shields.io/badge/License-MIT-yellow.svg)](LICENSE)

> **Status:** Preprint draft — results not yet independently reviewed. | **Interactive Demo:** **[Launch Carry-Optimal Explorer](https://josephjonathanfernandes.github.io/goldbach-simd/)** (hosted from [`explorer.html`](explorer.html))

This repository verifies Goldbach's conjecture up to $10^{12}$, Lemoine's conjecture up to $10^{12}$ (prior work reaches $10^{13}$), and Twin-Prime Goldbach up to $10^{11}$ (confirming OEIS `A007534`) deterministically on a standard CPU. Its cache-blocked AVX2 segmented bucket sieve engine runs up to `1.59 B evens/s` in portable `-O3` builds (`4.33 B evens/s` peak with prior `-march=native` builds) on 12 threads using ~12 MB of RAM at $10^{12}$. Beyond standard verification, the project studies *carry-optimal* Goldbach partitions (minimal binary and base-$b$ addition carries), presenting an elementary Kummer/submask characterization, covering constructions, and candidate exception sequences documented as a preprint draft.

## Table of Contents

- [Highlights](#highlights)
- [Architecture](#architecture)
- [Benchmarks](#benchmarks)
- [Build & Usage](#build--usage)
- [Reproduce](#reproduce)
- [Research & Documentation](#research--documentation)
- [License & Citation](#license--citation)

## Highlights

- **Cache-blocked segmented sieve** with $O(\sqrt{N})$ memory (~12 MB total across 12 threads at $10^{12}$).
- **AVX2 byte-aligned L1 pre-sieve** combining 5 periodic bit patterns (26 KB total, fully L1-resident) to eliminate all odd primes 3..47 at 256 bits per iteration with zero bit-shifts.
- **8× constant-mask unrolled sieve wheel** eliminating variable bit-shifts in the inner L1 loop (`b += p` with fixed byte masks).
- **L1-threshold bucket sieve** ($p \ge 2^{18}$) + **contiguous chunk batching** to amortize 64-bit divisions.
- **Runtime CPUID SIMD dispatch** (AVX2 4-prime fused kernel, SSE2 fallback, and portable scalar fallback for ARM64 / non-AVX2 CPUs without `-march=native`).
- **Deterministic 64-bit Miller–Rabin fallback** (`--self-test-mr`, exact for all $n < 2^{64}$; supported range `[4, 2^64 - 16386]`).
- **Built-in $\pi(N)$ self-check** against known prime counts up to $10^{12}$ and **atomic checksummed checkpoint/resume** support.

## Architecture

```mermaid
flowchart LR
    A["5-Pattern L1 Pre-Sieve (3..47, 26 KB)"] --> B["8x Constant-Mask Wheel (53..262K)"]
    B --> C["L1-Threshold Bucket Sieve (p >= 2^18)"]
    C --> D["4-Prime Fused AVX2 Check (SSE2 / Scalar / 64-bit MR)"]
    D --> E["Contiguous-Batch Atomic Checkpoint (GBCKPT1 + FNV-1a)"]
```

See [`docs/blog_avx2_sieve.md`](docs/blog_avx2_sieve.md) for a walkthrough of each pipeline stage.

## Benchmarks

<!-- BENCHMARK_TABLE_START -->
**Reproduced Hardware & Build Environment** (generated from [`docs/benchmarks.json`](docs/benchmarks.json), commit `77f1da2`, `2026-12-13`):
- **CPU / Threads:** `12th Gen Intel(R) Core(TM) i5-1235U` (12 logical threads)
- **RAM:** `15.7 GB`
- **OS:** `Windows-11-10.0.26300-SP0`
- **Compiler & Flags:** `g++ (MinGW.org GCC-6.3.0-1) 6.3.0` (`-O3 -std=c++14 -Wall -Wextra -Wpedantic -Werror -Iinclude src/goldbach.cpp -o build/goldbach.exe`)
- **External `primesieve` baseline:** Not installed on host

| $N$ | Baseline (`src/baseline.cpp`, 1T) | `src/goldbach.cpp` (1T) | `src/goldbach.cpp` (12T) | Throughput (12T) | Largest min $p$ ($n = p + q$) | $\pi(N)$ |
|---:|---:|---:|---:|---:|---|---:|
| $10^8$ | 6.082 s | 0.223 s | **0.163 s** | 307 M evens/s | `1093` (60,119,912) | `5,761,455` |
| $10^9$ | 65.946 s | 1.956 s | **0.359 s** | **1.39 B evens/s** | `1789` (721,013,438) | `50,847,534` |
| $10^{10}$ | *(1.25 GB RAM)* | 24.257 s | **3.143 s** | **1.59 B evens/s** | `1877` (7,473,202,036) | `455,052,511` |

> Prior full-scale runs on this same host (recorded prior to benchmark automation; not re-timed on every CI pass): $10^{11}$ in `13.827 s` (`3.62 B evens/s`, min $p = 2803$ at `35,884,080,836`, $\pi = 4,118,054,813$), $10^{12}$ in `200.813 s` (`2.49 B evens/s`, min $p = 3457$ at `599,533,546,358`, $\pi = 37,607,912,018$).
<!-- BENCHMARK_TABLE_END -->

![Benchmark Scaling](figures/benchmark_scaling.png)

## Build & Usage

```bash
# Using Make (outputs into build/)
make
make test

# Or directly (Linux / macOS / ARM64 — portable binary with runtime CPUID)
mkdir -p build
g++ -O3 -std=c++17 -Wall -Wextra -Wpedantic -Werror -Iinclude -pthread src/goldbach.cpp -o build/goldbach

# Windows (MinGW)
mkdir build
g++ -O3 -std=c++14 -Wall -Wextra -Wpedantic -Werror -Iinclude src/goldbach.cpp -o build/goldbach.exe
```

Supported range: `[4, 2^64 - 16386]`. CLI syntax:

```bash
./build/goldbach [N] [threads] [checkpoint_file]
./build/goldbach --range LO HI [threads] [checkpoint_file]
./build/goldbach --simd avx2|sse2|scalar [N] [threads]
./build/goldbach --self-test-mr
```

## Reproduce

Run the automated correctness suite, C++ smoke tests, and 14 independent verification suites:

```bash
make test
# or directly:
python3 tests/run_tests.py
python3 scripts/verify_all.py

# Regenerate docs/benchmarks.json and update this README table:
bash scripts/reproduce_benchmarks.sh
```

Reproduce the core Goldbach benchmarks and range shards:

```bash
# Core Goldbach verification runs
./build/goldbach 1e8
./build/goldbach 1e9 1
./build/goldbach 1e10
./build/goldbach 1e12 12 goldbach_1e12.ckpt

# Single-thread baseline comparison
g++ -O3 -march=native -std=c++17 src/baseline.cpp -o build/baseline
./build/baseline 1e8
./build/baseline 1e9

# High-offset range shard (1B-wide window at 10^15)
./build/goldbach --range 1000000000000000 1000001000000000 12
```

## Research & Documentation

Detailed mathematical derivations, conjectures, heuristic bounds, and experiment outputs are maintained outside the README:

- **[`docs/verification.md`](docs/verification.md)** — Independent Phase 4 verification ledger (Theorem 1/2 brute-force checks, standalone Python+Numba re-derivation of `a(1)..a(13)`, entropy estimator/bias/CI audit, and `docs/benchmarks.json`).
- **[`docs/prior_art.md`](docs/prior_art.md)** — Live-verified literature, arXiv preprints (`2304.00024` for Lemoine $10^{13}$), and OEIS lookups (`A007534`, `0` existing matches for candidate sequences).
- **[`RESEARCH.md`](RESEARCH.md)** — Full computational findings: Lemoine's conjecture to $10^{12}$, Twin-Prime Goldbach (`A007534`) to $10^{11}$, Carry-Optimal Goldbach and Universal Base-$b$ theory (`a(1)..a(13)`, bracket on `a(14)`, [`figures/wmax_heuristic_fit.png`](figures/wmax_heuristic_fit.png)), non-standard bases, $k$-bit-flip prime graphs, covering constructions, and minimal-witness information theory.
- **[`OEIS_SUBMISSIONS.md`](OEIS_SUBMISSIONS.md)** — Candidate OEIS sequence drafts (pending prior-art checks and external review).
- **[`paper/carry_optimal_goldbach.tex`](paper/carry_optimal_goldbach.tex)** — LaTeX preprint draft (also packaged with figures in [`paper/arxiv_submission.tar.gz`](paper/arxiv_submission.tar.gz)).
- **[`explorer.html`](explorer.html)** — Single-file interactive web explorer ([live GitHub Pages demo](https://josephjonathanfernandes.github.io/goldbach-simd/)).
- **[`docs/blog_avx2_sieve.md`](docs/blog_avx2_sieve.md)** — Technical post on the cache-blocked AVX2 segmented sieve design.
- **[`docs/RELEASE.md`](docs/RELEASE.md)** — Release workflow & Zenodo DOI archival guide.

## License & Citation

- **License:** Released under the MIT License — see [`LICENSE`](LICENSE).
- **Citation:** Metadata for citing this repository is provided in [`CITATION.cff`](CITATION.cff).
