# goldbach-simd

[![CI](https://github.com/JosephJonathanFernandes/goldbach-simd/actions/workflows/ci.yml/badge.svg)](https://github.com/JosephJonathanFernandes/goldbach-simd/actions/workflows/ci.yml)

High-throughput C++ Goldbach conjecture verifier using a cache-blocked segmented bucket sieve, AVX2 bit-parallel checks, multithreading, and checkpointing.

## Highlights

- **Cache-blocked segmented sieve** with $O(\sqrt{N})$ memory (~12 MB total across 12 threads at $10^{12}$).
- **AVX2 byte-aligned L1 pre-sieve** combining 5 periodic bit patterns (26 KB total, fully L1-resident) to eliminate all odd primes 3..47 at 256 bits per iteration with zero bit-shifts.
- **8× constant-mask unrolled sieve wheel** eliminating variable bit-shifts in the inner L1 loop (`b += p` with fixed byte masks).
- **L1-threshold bucket sieve** ($p \ge 2^{18}$) + **contiguous chunk batching** to amortize 64-bit divisions.
- **4-prime fused AVX2 SIMD kernel** checking 256 even numbers per iteration in YMM registers (with SSE2 and scalar fallbacks).
- **Deterministic 64-bit Miller-Rabin fallback** so no even number can ever be falsely verified.
- **Built-in $\pi(N)$ self-check** against known prime counts up to $10^{12}$ and **checkpoint/resume** support.

## Benchmarks (12 threads)

| $N$ | Baseline (`baseline.cpp`) | `goldbach.cpp` (12T) | Throughput | Largest min $p$ ($n = p + q$) | $\pi(N)$ |
|---:|---:|---:|---:|---|---:|
| $10^8$ | 2.315 s | **0.093 s** | 539 M evens/s | `1093` (60,119,912) | `5,761,455` |
| $10^9$ | 27.261 s | **~0.14 s** (0.757 s 1T) | — | `1789` (721,013,438) | `50,847,534` |
| $10^{10}$ | *(1.25 GB RAM)* | **1.154 s** | **4.33 B evens/s** | `1877` (7,473,202,036) | `455,052,511` |
| $10^{11}$ | *(12.5 GB RAM)* | **13.827 s** | **3.62 B evens/s** | `2803` (35,884,080,836) | `4,118,054,813` |
| $10^{12}$ | *(125 GB RAM)* | **200.813 s** | **2.49 B evens/s** | `3457` (599,533,546,358) | `37,607,912,018` |

![Benchmark Scaling](figures/benchmark_scaling.png)

## Research Frontiers (`research_suite.cpp`, `carry_exact.cpp`, `gosper_hunt.cpp`)

Beyond standard Goldbach verification, [`research_suite.cpp`](research_suite.cpp), [`carry_exact.cpp`](carry_exact.cpp), [`gosper_hunt.cpp`](gosper_hunt.cpp), [`lemoine_carry.cpp`](lemoine_carry.cpp), [`orbit_hunt.cpp`](orbit_hunt.cpp), and [`base_b_carry.cpp`](base_b_carry.cpp) apply our CPU AVX2 sieve engine to four computational number theory & CS directions — full results in **[`RESEARCH.md`](RESEARCH.md)**, **[`OEIS_SUBMISSIONS.md`](OEIS_SUBMISSIONS.md)** (candidate sequence drafts), and the LaTeX preprint draft **[`paper/carry_optimal_goldbach.tex`](paper/carry_optimal_goldbach.tex)**:

1. **Lemoine's Conjecture** ($n = p + 2q$) **to** $10^{12}$: independent deterministic CPU verification of all 500 billion odd integers up to $10^{12}+1$ in **277.8 s** (prior literature has verified up to $10^{13}$), maximal minimal $q = 3079$ at `n = 853,036,242,229`.
2. **Twin-Prime Goldbach to** $10^{11}$: independent deterministic confirmation of OEIS `A007534` across all 50 billion evens in `[4, 10^{11}]` in **413.3 s** (`0` fallbacks) — exactly **34 exceptions in `[4, 10^{11}]`** (35 positive even exceptions including `n = 2`), largest exception `4208`, maximal minimal twin-prime witness **`414,769`** at `n = 35,984,652,098`.
3. **Universal Base-$b$ Carry-Optimal Goldbach & Lemoine Theory** ($1.5 \times 10^{11}$ + Covering Bounds + Multi-Base $10^8$ Censuses): elementary Kummer/submask characterization and covering bounds for Goldbach (all bases $b \ge 2$, $W_{\max}^{(b)}(N) \ge (\frac{2}{b} - o(1))\ln\ln N$) and Lemoine ([`carry_exact.cpp`](carry_exact.cpp), [`base_b_carry.cpp`](base_b_carry.cpp), [`lemoine_carry.cpp`](lemoine_carry.cpp)), completed multithreaded $N = 10^8$ censuses and minimal sequences $a_3(2k), a_4(w), a_{10}(w)$ ([Base-$b$ Phase Transition Figure](figures/base_b_phase_transition.png)), computed $a(1) \dots a(13)$ (`a(13) = 4,706,638,234 = 0x11889999A`; `a(1)..a(11)` and Lemoine `b(2)..b(10)` minimality plus `a(1)..a(13)` validity independently checked in pure Python via [`scripts/verify_nmin.py`](scripts/verify_nmin.py)), established the bound $1.5 \times 10^{11} < a(14) \le 27{,}047{,}582{,}238{,}874$ (`0x18998188089A` — deterministic lower bound via `gosper_hunt --range`, heuristic orbit-search upper bound verified in Python), and mapped Lemoine $b(2) \dots b(11)$. [`carry_variants.cpp`](carry_variants.cpp), [`covering_improve.cpp`](covering_improve.cpp), and [`carry_dual.cpp`](carry_dual.cpp) extend this to ternary/twin/SG/AP variants, sharpened dual-residue coverings (up to $4.93 \times 10^{11}\times$ period reduction), zero-borrow prime gaps, and carryless semiprimes — all inspectable live in **[`explorer.html`](explorer.html)**.
4. **Information Theory of** $p_{\min}(n)$ ($10^{10}$): measured $H(p_{\min}) = 4.8616\text{ bits}$, super-mod-6 lag-1 mutual information $I = 1.5872\text{ bits} > \log_2 3$ (twin-prime witness propagation), and a Chebyshev witness inversion where `p = 31` beats `p = 29`.

## Build & Run

```bash
# Using Make
make
make test

# Or directly (Linux / macOS / MSYS2)
g++ -O3 -march=native -std=c++17 -pthread goldbach.cpp -o goldbach

# Windows (MinGW)
g++ -O3 -march=native -std=c++14 goldbach.cpp -o goldbach.exe
```

Usage:

```bash
./goldbach [N] [threads] [checkpoint_file]
./goldbach --range LO HI [threads] [checkpoint_file]

# Examples
./goldbach 1e10
./goldbach 1e12 12 goldbach_1e12.ckpt
./goldbach --range 1000000000000000 1000001000000000 12   # 1B-wide shard at 10^15 in 1.14 s!
```
