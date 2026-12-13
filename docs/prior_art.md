# Prior-Art Audit (`goldbach-simd`)

Every external prior-work claim in `README.md`, `RESEARCH.md`, `OEIS_SUBMISSIONS.md`, and `paper/carry_optimal_goldbach.tex` was checked against live arXiv and OEIS queries on 2026-12-13.

## 1. Lemoine's Conjecture ($n = p + 2q$, odd $n \ge 7$)

- **Prior record (`10^13`):** Computational verification already extends to **$10^{13}$** (surpassing older $10^9$ and $10^{10}$ checks):
  - Zsófia Juhász, Máté Bartalos, Péter Magyar, and Gábor Farkas, *"Empirical verification of a new generalisation of Goldbach's conjecture up to $10^{12}$ (or $10^{13}$) for all coefficients $\le 40$"* (2023): <https://arxiv.org/abs/2304.00024>
  - C. Bertók, L. Hajdu, Zs. Juhász, and Á. Pintér, *"Generalizations of the Goldbach and Lemoine conjectures"* (2023): <https://arxiv.org/abs/2307.01564>
- **Earlier milestones & classical references:**
  - J. S. C. Prentice, *"Lemoine's Conjecture Verified to $10^{10}$"* (2021): <https://arxiv.org/abs/2101.04970>
  - Dann Corbitt ($10^9$), noted in OEIS `A046927`: <https://oeis.org/A046927>
  - OEIS `A194830` (Lemoine representation records): <https://oeis.org/A194830>
  - É. Lemoine, *L'intermédiaire des mathématiciens* **1** (1894), 179; **3** (1896), 151.
  - H. Levy, *"On Goldbach's Conjecture"*, *Math. Gaz.* **47** (1963), 274: <https://www.jstor.org/stable/3613447>
- **Impact on our claims:** Our $10^{12}$ Lemoine sweep (`research_suite lemoine 1e12`, `277.8 s` on 12 threads) is positioned strictly as an **independent deterministic CPU verification and benchmark**, not a new verification record.

## 2. Twin-Prime Goldbach Exceptions (OEIS `A007534`)

- **OEIS `A007534`:** *"Positive even numbers that cannot be written as $p + q$, where $p$ and $q$ are primes each belonging to a twin-prime pair."* — <https://oeis.org/A007534>
- **Live verified OEIS data (35 terms):**
  `2, 4, 94, 96, 98, 400, 402, 404, 514, 516, 518, 784, 786, 788, 904, 906, 908, 1114, 1116, 1118, 1144, 1146, 1148, 1264, 1266, 1268, 1354, 1356, 1358, 3244, 3246, 3248, 4204, 4206, 4208`
- **OEIS verification comments:**
  - `No other k < 10^9` — T. D. Noe (Apr 10, 2007)
  - `No other k < 10^11` — Tushar Pandey (Jul 28, 2026)
- **Impact on our claims:** Our sweep scans `[4, 10^11]`, finding **34** exceptions in `[4, 10^11]` (matching `A007534`'s 35 positive even exceptions minus `n = 2`, which cannot be formed by positive odd primes/twin-primes `>= 3`), with largest exception `4208`. Our run is framed strictly as an **independent confirmation of OEIS `A007534` to $10^{11}$**.

## 3. Binary Carries, Hamming Weight, and Digitally Restricted Goldbach

- **Standard Even Goldbach Conjecture:**
  - T. Oliveira e Silva, S. Herzog, and S. Pardi, *"Empirical verification of the even Goldbach conjecture and computation of prime gaps up to $4 \cdot 10^{18}$"*, *Mathematics of Computation* **83** (2014), 2033–2060: <https://doi.org/10.1090/S0025-5718-2014-02819-6> and <https://sweet.ua.pt/tos/goldbach.html>
  - OEIS `A025018` (Goldbach minimal-prime records): <https://oeis.org/A025018>
- **Kummer's carry identity:**
  - E. E. Kummer (1852), relating $v_b\binom{p+q}{p}$ to the number of base-$b$ carries in $p + q$ (`carries_b(p, q) = (s_b(p) + s_b(q) - s_b(p + q)) / (b - 1)`).
- **Digital restrictions & primes / Goldbach on arXiv:**
  - James Cumberbatch, *"Digitally Restricted Sets and the Goldbach Conjecture: An Exceptional Set Result"* (Feb 2024): <https://arxiv.org/abs/2402.07921> — studies Goldbach representations restricted to sets with missing digits in base $b$ (circle method / Mauduit–Rivat–Maynard–Swaenepoel Fourier techniques). To our search depth on arXiv and OEIS, we did not locate an existing paper studying carry-excess minimization ($\Delta_c^*(n) = \min_{p+q=n} \mathrm{carries}_2(p, q) - v_2(n)$) or the sequences $a(w), b(w)$ below; absence of proof of prior publication should still undergo external number-theory review before formal submission.
- **Digitally delicate primes:** OEIS `A050249` (<https://oeis.org/A050249>) catalogs Base-10 digitally delicate primes (`294001, 505447, 584141, 604171, 971767` $\le 10^6$).

## 4. Live OEIS Sequence Lookups (2026-12-13)

All three candidate sequences in [`OEIS_SUBMISSIONS.md`](../OEIS_SUBMISSIONS.md) returned **0 existing matches** via `https://oeis.org/search?fmt=json`:

| Candidate Sequence | Query | Matches | Query URL |
|---|---|---:|---|
| $a(w)$ (`6, 12, 52, 62, 188, 1448, ...`) | `6,12,52,62,188,1448` | `0` | <https://oeis.org/search?q=6%2C12%2C52%2C62%2C188%2C1448> |
| $a(w)$ tail (`1448, 5342, 14992, 105274`) | `1448,5342,14992,105274` | `0` | <https://oeis.org/search?q=1448%2C5342%2C14992%2C105274> |
| $\Delta_c^*(n) > 0$ evens | `6,10,12,14,18,26,34,36,38,42,50,52,62` | `0` | <https://oeis.org/search?q=6%2C10%2C12%2C14%2C18%2C26%2C34%2C36%2C38%2C42%2C50%2C52%2C62> |
| Lemoine $b(w)$ (`n = 3 mod 4`) | `11,43,59,619,1147,1847` | `0` | <https://oeis.org/search?q=11%2C43%2C59%2C619%2C1147%2C1847> |
