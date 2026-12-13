# Independent Verification Ledger (`goldbach-simd`)

This ledger records what is independently verified without sharing C++ code, what each check actually proves, and what remains unverified or heuristic.

## 1. Audit of `scripts/verify_all.py`

### What `scripts/verify_all.py` checks (`14 / 14` scripts)
1. [`scripts/verify_nmin.py`](../scripts/verify_nmin.py): Pure-Python `bytearray` sieve + `itertools.combinations` + deterministic Miller–Rabin verifying exact **minimality** (`minimal=True`) for Goldbach $a(1)\dots a(11)$, Lemoine $b(2)\dots b(10)$, Base-3 $a_3(2\dots 12)$, Base-4 $a_4(2k \le 50000)$, Base-10 $a_{10}(\le 50000)$; verifies **validity** ($\Delta_c^*(n) > 0$, not minimality) for $a(12), a(13)$, the $a(14)$ witness (`27,047,582,238,874`), $b(11)$, and remaining base-$b$ terms.
2. [`scripts/verify_oeis_programs.py`](../scripts/verify_oeis_programs.py): Executes the exact `%o` Python blocks extracted from [`OEIS_SUBMISSIONS.md`](../OEIS_SUBMISSIONS.md) and confirms exact reproduction of `a(1)..a(8)`, all 55 terms of Submission 2, and `b(2)..b(7)`.
2. [`scripts/verify_theorems_bruteforce.py`](../scripts/verify_theorems_bruteforce.py): Brute-force definition vs Theorem 1 comparison on $[6, 10^6]$ (or $[6, 10^5]$ when Numba is unavailable), plus Theorem 2 explicit construction exhaustive submask check for $w = 1\dots 5$.
3. [`scripts/verify_entropy_stats.py`](../scripts/verify_entropy_stats.py): Independent `HIST_BINS = 256` and `TRANS_K = 32` plug-in estimator, alphabet-bound check ($I \le H^{(32)} \le \log_2 32$), Miller–Madow bias correction, and 95% contiguous block-bootstrap CI at $N = 10^7$ (or $2 \times 10^6$ without Numba).
4. [`scripts/verify_variants.py`](../scripts/verify_variants.py): Pure-Python verification of Ternary $t(1\dots 10)$ and Twin-Prime $a_T(1\dots 17)$.
5. [`scripts/verify_dual_and_covering.py`](../scripts/verify_dual_and_covering.py): Dual-residue covering up to $w = 135$ ($L = 180$), zero-borrow gaps $q_{\min}(2\dots 40)$ + record `10487809`, and first 25 carryless semiprimes + record `67108831`.
6. [`scripts/verify_advanced.py`](../scripts/verify_advanced.py): Zeckendorf $z(1\dots 11)$, negabinary $a_{-2}(1\dots 15)$, and carryless $k$-almost primes ($k = 3, 4, 5$).
7. [`scripts/verify_comet_bt_3class.py`](../scripts/verify_comet_bt_3class.py): 3-class $w = 13$ 62-bit covering (`4095` pairs), comet $G_0(6\dots 50)$ & peak $G_0(983040) = 5763$, and balanced ternary obstruction.
8. [`scripts/verify_gauss_graph_rom.py`](../scripts/verify_gauss_graph_rom.py): Gaussian $g_1(1\dots 12)$, $\mathcal{G}_1(2^{24})$ strips/degrees, Romanov & Stern small slices.
9. [`scripts/verify_flip2_eis_sq.py`](../scripts/verify_flip2_eis_sq.py): $\mathcal{G}_2$ Evil/Odious + mod-6 disconnection, Eisenstein $e_1(1\dots 11)$, 4-squares mod-16 obstruction.
10. [`scripts/verify_flipk_chen_cubes.py`](../scripts/verify_flipk_chen_cubes.py): Chen $c(1\dots 8)$, Waring cubes mod-8 obstruction, $\mathcal{G}_3$/$\mathcal{G}_4$ component invariants.
11. [`scripts/verify_safe_baseb_est.py`](../scripts/verify_safe_baseb_est.py): Safe-prime mod-4 obstruction, Base-10 delicate primes (`A050249`), Base-3 frozen-ones invariant, Estermann $e_{\mathrm{sf}}(1\dots 6)$.
12. [`scripts/verify_const_quat_genlem.py`](../scripts/verify_const_quat_genlem.py): Cousin $a_{\mathrm{cousin}}(1\dots 17)$, Sexy $a_{\mathrm{sexy}}(1\dots 15)$, Quaternary $q_4(1\dots 10)$, Generalized Lemoine dichotomy & sequences.
13. [`scripts/audit_and_package.py`](../scripts/audit_and_package.py): Markdown MathJax macro check, image existence, LaTeX brace/env/ref/cite check, and `paper/arxiv_submission.tar.gz` bundling.

### What `scripts/verify_all.py` does NOT prove
- Full-scale census percentages ($N = 10^8, 10^9, 10^{10}, 10^{11}, 10^{12}$) are computed by C++ binaries and **not** re-swept in full by pure Python (except $a(1)\dots a(13)$ via standalone Python+Numba in `scripts/verify_a1_to_a13_independent.py` below).
- Proof steps in `paper/carry_optimal_goldbach.tex` still require reading by an external number theorist (checked structurally for braces/refs, not mathematically by a proof assistant).

---

## 2. Theorem 1 Brute-Force & Theorem 2 Construction Checks

Command:
```bash
python3 scripts/verify_theorems_bruteforce.py
```
- **Theorem 1 brute-force (`[6, 1,000,000]`, `499,998` even integers, Numba JIT, `8.89 s`):** Computed $\Delta_c^*(n) = \min_{p+q=n} (\mathrm{pop}(p)+\mathrm{pop}(q)-\mathrm{pop}(n)) - v_2(n)$ directly over all odd prime pairs and compared against Theorem 1's binary submask condition:
  - `mismatches = 0` (`499,998 / 499,998` exact agreement)
  - `carry_opt = 476,524` (`95.305%`), `max_excess = 8` (first at $n = 524{,}290$).
- **Theorem 2 explicit constructions ($w = 1 \dots 5$):** Verified $n_w = 2 + \sum_{i=1}^w 2^{i L_w^* + 1}$ for $w = 1..5$ (`n_w = 6, 42, 170, 139810, 2236962`, confirming all $0, 2, 6, 14, 30$ proper submasks fail and every minimum-weight summand has a forced prime divisor $\ell \le 2\lfloor w/2 \rfloor + 1$).

---

## 3. Independent Re-Derivation of $a(1)\dots a(13)$ & Status of $a(14)$

Command:
```bash
python3 scripts/verify_a1_to_a13_independent.py 13
```
Using an independent **Python + Numba** parallel segmented odd-only bitset sieve up to `4,706,638,234` (~294 MB RAM, cross-checked against $\pi(10^9) = 50{,}847{,}534$ in `7.89 s`) and recursive parallel bit-combination search (distinct from `gosper_hunt.cpp`'s colexicographic unranking & byte-pattern AVX2 sieve):
- **All 13 terms `a(1)..a(13)`** (`6, 12, 52, 62, 188, 1448, 5342, 14992, 105274, 689072, 21852554, 743309774, 4706638234`) matched cleanly as the **exact minimum** below their claimed values in **`78.62 s`** total (`a(12)` in `7.45 s`, `a(13)` in `56.33 s`).

### Status of `a(14)` Bracket
- **Lower bound ($a(14) > 150{,}005{,}088{,}256$):** Exhaustive C++ `gosper_hunt --range` sweep across `[0, 150,005,088,256]` (not yet re-run in Numba up to `1.5e11`). Reproducible shard commands:
  ```bash
  ./build/gosper_hunt --range 0            50000000000  14 12 shard1.ckpt
  ./build/gosper_hunt --range 50000000000  100000000000 14 12 shard2.ckpt
  ./build/gosper_hunt --range 100000000000 150005088256 14 12 shard3.ckpt
  ```
- **Upper bound ($a(14) \le 27{,}047{,}582{,}238{,}874 = \texttt{0x18998188089A}$):** Found via heuristic modular-orbit search (`orbit_hunt.cpp` in the `mod 4 {0,3}` family). **Only the witness property** ($\Delta_c^*(n) > 0$ across all `8,191` submask pairs) is proved/verified (in `scripts/verify_nmin.py`); minimality below `2.705e13` is **unproved** (`1.5e11` to `2.705e13` remains open).

---

## 4. Information-Theory Audit (Estimator, Alphabet Bounds, Bias, 95% CI)

Commands:
```bash
./build/research_suite entropy 10000000 1
python3 scripts/verify_entropy_stats.py 10000000
```
- **Binning & Estimator:** Empirical plug-in MLE over `[1,048,576, N]`:
  - Marginal entropy $H(p_{\min})$ uses `HIST_BINS = 256` (first `255` odd primes `3..1619` + `1` overflow bin $\ge 1621$; max possible $\log_2 256 = 8.0\text{ bits}$).
  - Lag-1 mutual information $I(X_t; X_{t+1})$ uses `TRANS_K = 32` (first `31` odd primes `3..131` + `1` overflow bin $\ge 137$).
  - **Alphabet-bound clarification:** Mutual information $I(X_t; X_{t+1})$ is bounded by the `32`-bin marginal entropy $H^{(32)}(X_t) \le \log_2 32 = 5.0\text{ bits}$ (strictly satisfied). The value $\log_2 3 = 1.58496\text{ bits}$ is the entropy of $n \bmod 6$ alone — NOT an upper bound on $I$.
- **Exact Numba cross-check at $N = 10^7$ (`4,475,713` evens, `4,475,712` transitions, `4.70 s`):**
  - Plug-in agreement vs C++ `research_suite`: `H_plug = 4.262494 bits`, `I_plug = 1.602252 bits` (**exact to 6 decimal places**), with `H_32 = 4.183413 bits` ($I \ll H_{32}$).
  - Miller–Madow bias-corrected estimates & 95% contiguous block-bootstrap CIs (`100` blocks, `200` resamples):
    - $H_{\mathrm{MM}} = 4.262512\text{ bits}$ (95% CI: `[4.251357, 4.274350]`, active bins `111`)
    - $I_{\mathrm{MM}} = 1.602160\text{ bits}$ (95% CI: `[1.601379, 1.603226]`, active joint cells `636`)

---

## 5. Asymptotic Heuristic vs Empirical Fit (`W_max(N)`)

- [`scripts/plot_heuristic_fit.py`](../scripts/plot_heuristic_fit.py) generates [`figures/wmax_heuristic_fit.png`](../figures/wmax_heuristic_fit.png).
- Theorem 2 proves $W_{\max}(N) \ge (1 - o(1))\ln\ln N$. The PNT curve $W_{\max}(N) \approx (\frac{2}{\ln 2} + o(1))\ln\ln N$ (`slope 2.8854`) is an **unproved heuristic/conjecture**; over $w = 2\dots 13$, empirical OLS slope against $\ln\ln a(w)$ is **`5.12`**, consistent with non-negligible secondary $\log_2 w + \log_2\ln\ln N$ terms at moderate $N$.

---

## 6. Reproducible Benchmarks & External Baseline

Generated by `bash scripts/reproduce_benchmarks.sh` (`python3 scripts/reproduce_benchmarks.py --update-readme`) into [`docs/benchmarks.json`](benchmarks.json) on commit `77f1da2` (`12th Gen Intel Core i5-1235U`, 12 logical threads, 15.7 GB RAM, MinGW GCC 6.3.0, portable `-O3 -std=c++14`):
- **1-thread fair comparison (`src/goldbach.cpp 1T` vs `src/baseline.cpp 1T`):**
  - $N = 10^8$: `0.223 s` vs `6.082 s` (`27.3×` faster, identical $\pi = 5{,}761{,}455$ and min $p = 1093$ at `60,119,912`)
  - $N = 10^9$: `1.956 s` vs `65.946 s` (`33.7×` faster, identical $\pi = 50{,}847{,}534$ and min $p = 1789$ at `721,013,438`)
- **12-thread portable throughput:** `0.359 s` (`1.39 B evens/s`) at $10^9$ and `3.143 s` (`1.59 B evens/s` vs `24.257 s` 1T) at $10^{10}$.
- **External `primesieve` baseline:** Recorded cleanly as `available: false` (`primesieve` CLI is not installed on this Windows benchmark host).
