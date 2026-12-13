# goldbach-simd

[![CI](https://github.com/JosephJonathanFernandes/goldbach-simd/actions/workflows/ci.yml/badge.svg)](https://github.com/JosephJonathanFernandes/goldbach-simd/actions/workflows/ci.yml)
[![License: MIT](https://img.shields.io/badge/License-MIT-yellow.svg)](LICENSE)

> **Status:** Preprint draft — results not yet independently reviewed.

This repository verifies Goldbach's conjecture up to $10^{12}$, Lemoine's conjecture up to $10^{12}$, and Twin-Prime Goldbach up to $10^{11}$ (confirming OEIS `A007534`) deterministically on a standard CPU. Its cache-blocked AVX2 segmented bucket sieve engine peaks at `4.33 B evens/s` on 12 threads using ~12 MB of RAM at $10^{12}$. Beyond standard verification, the project studies *carry-optimal* Goldbach partitions (minimal binary and base-$b$ addition carries), presenting an elementary Kummer/submask characterization, covering constructions, and candidate exception sequences documented as a preprint draft.

## Table of Contents

- [Highlights](#highlights)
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

## Benchmarks

**Hardware & Build Environment (Benchmark Machine):**
- **CPU:** `12th Gen Intel(R) Core(TM) i5-1235U` (10 cores / 12 logical threads)
- **RAM:** `16 GB` (`15.7 GB` usable)
- **OS:** `Windows 11 Home (Build 26300)`
- **Compiler & Flags:** `MinGW GCC 6.3.0` (`g++ -O3 -march=native -std=c++14`)
- **Recorded:** `2026`

| $N$ | Baseline (`src/baseline.cpp`, 1T) | `src/goldbach.cpp` (12T) | Throughput | Largest min $p$ ($n = p + q$) | $\pi(N)$ |
|---:|---:|---:|---:|---|---:|
| $10^8$ | 2.315 s | **0.093 s** | 539 M evens/s | `1093` (60,119,912) | `5,761,455` |
| $10^9$ | 27.261 s | **~0.14 s** (0.757 s 1T) | — | `1789` (721,013,438) | `50,847,534` |
| $10^{10}$ | *(1.25 GB RAM)* | **1.154 s** | **4.33 B evens/s** | `1877` (7,473,202,036) | `455,052,511` |
| $10^{11}$ | *(12.5 GB RAM)* | **13.827 s** | **3.62 B evens/s** | `2803` (35,884,080,836) | `4,118,054,813` |
| $10^{12}$ | *(125 GB RAM)* | **200.813 s** | **2.49 B evens/s** | `3457` (599,533,546,358) | `37,607,912,018` |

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

Run the automated correctness suite, C++ smoke tests, and 11 independent Python verification suites:

```bash
make test
# or directly:
python3 tests/run_tests.py
python3 scripts/verify_all.py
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

- **[`RESEARCH.md`](RESEARCH.md)** — Full computational findings: Lemoine's conjecture to $10^{12}$, Twin-Prime Goldbach (`A007534`) to $10^{11}$, Carry-Optimal Goldbach and Universal Base-$b$ theory (`a(1)..a(13)`, verified bound on `a(14)`), non-standard bases, $k$-bit-flip prime graphs, covering constructions, and minimal-witness information theory.
- **[`OEIS_SUBMISSIONS.md`](OEIS_SUBMISSIONS.md)** — Candidate OEIS sequence drafts (pending prior-art checks and external review).
- **[`paper/carry_optimal_goldbach.tex`](paper/carry_optimal_goldbach.tex)** — LaTeX preprint draft (also packaged with figures in [`paper/arxiv_submission.tar.gz`](paper/arxiv_submission.tar.gz)).
- **[`explorer.html`](explorer.html)** — Single-file interactive web explorer for carry-optimal partitions, sequences, and phase transitions.

## License & Citation

- **License:** Released under the MIT License — see [`LICENSE`](LICENSE).
- **Citation:** Metadata for citing this repository is provided in [`CITATION.cff`](CITATION.cff).
