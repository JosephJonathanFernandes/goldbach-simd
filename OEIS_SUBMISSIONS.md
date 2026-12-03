# OEIS Submission Dossier (`goldbach-simd`)

Ready-to-submit entries for the [On-Line Encyclopedia of Integer Sequences (OEIS)](https://oeis.org), backed by exact proofs and reproducible C++/Python verifiers in this repository.

---

## Submission 1: Minimal Carry-Optimal Goldbach Exception of Binary Weight $w$

- **Proposed Name (`%N`):**
  Smallest even integer $n \ge 6$ with $\operatorname{A000120}(n - 2) = w$ such that no Goldbach partition $n = p + q$ ($p, q$ odd primes) achieves the minimal binary carry count $\operatorname{A007814}(n)$.
- **Offset (`%O`):** `1, 1`
- **Data (`%S`):**
  ```text
  6, 12, 52, 62, 188, 1448, 5342, 14992, 105274, 689072, 21852554, 743309774, 4706638234
  ```
- **Comments (`%C`):**
  - By Kummer's theorem in base 2, the number of binary carries generated when adding two odd integers $p + q = n$ is $\operatorname{carries}(p, q) = \operatorname{A000120}(p) + \operatorname{A000120}(q) - \operatorname{A000120}(n) \ge \operatorname{A007814}(n) = v_2(n)$.
  - Theorem 1 (Exact Submask Characterization): Equality $\operatorname{carries}(p, q) = v_2(n)$ holds if and only if $p = 1 \mathbin{|} s$ and $q = 1 \mathbin{|} ((n - 2) \oplus s)$ for some proper non-empty binary submask $s \subset n - 2$ ($0 < s < n - 2$).
  - Theorem 2 (Unconditional Existence for All $w \ge 1$): $a(w)$ exists (is finite) for every $w \ge 1$. Specifically, letting $L_w^* = \operatorname{lcm}\{\operatorname{ord}_\ell(2) : \ell \text{ prime},\; 3 \le \ell \le 2\lfloor w/2 \rfloor + 1\}$, any $n = 2 + \sum_{i=1}^w 2^{k_i L_w^* + 1}$ with $1 \le k_1 < \dots < k_w$ and $2^{k_1 L_w^* + 1} > 2\lfloor w/2 \rfloor + 1$ has $\operatorname{A000120}(n - 2) = w$ and no carry-optimal prime pair (since $\min(r, w - r) \le \lfloor w/2 \rfloor$ forces $2r + 1$ or $2(w-r) + 1$ to share an odd prime factor $\ell \le 2\lfloor w/2 \rfloor + 1$ dividing $1 + s$ or $1 + (n - 2 - s)$).
  - $a(12) = 743309774$ is the unique exception of weight $w = 12$ below $10^9$.
  - $a(13) = 4706638234 = \texttt{0x11889999A}$ has all 13 bits of $a(13) - 2$ at positions $\equiv 0$ or $3 \pmod 4$.
  - $a(14)$ is bracketed by $10^{11} < a(14) \le 27{,}047{,}582{,}238{,}874 = \texttt{0x18998188089A}$ (lower bound proved deterministically via hybrid AVX2 segmented-sieve + Gosper's hack; upper bound found in the $\bmod\text{-}4\ \{0,3\}$ orbit family and verified independently in Python).
- **Formula (`%F`):**
  - Let $W_{\max}(N) = \max\{w : a(w) \le N\}$. Unconditionally, $W_{\max}(N) \ge (1 - o(1))\ln\ln N$; heuristically, $W_{\max}(N) = (\frac{2}{\ln 2} + o(1))\ln\ln N$, i.e. $\ln\ln a(w) \sim \frac{\ln 2}{2} w$.
- **Example (`%e`):**
  - $a(1) = 6$: $6 - 2 = 4 = 100_2$ has Hamming weight 1; $6 = 3 + 3$ generates $\operatorname{carries}(3, 3) = 2 + 2 - 2 = 2 > v_2(6) = 1$.
  - $a(2) = 12$: $8 = 3 + 5$ ($\operatorname{carries}(3,5) = 3 = v_2(8)$) and $10 = 2 + 8$ fails weight 2 ($10 - 2 = 8$, weight 1); for $n = 12$, $12 - 2 = 10 = 8 + 2$ has weight 2, and its unique proper submask pair is $(1+2, 1+8) = (3, 9)$ where $9$ is composite.
- **Python Program (`%o`):**
  ```python
  from sympy import isprime

  def has_carry_optimal_pair(n):
      M = n - 2
      lo = M ^ (1 << (M.bit_length() - 1))
      s = lo
      while s:
          if isprime(1 | s) and isprime(1 | (M ^ s)):
              return True
          s = (s - 1) & lo
      return False

  def a(w):
      n = 6
      while True:
          if (n - 2).bit_count() == w and not has_carry_optimal_pair(n):
              return n
          n += 2
  ```
- **Cross-references (`%Y`):** Cf. `A000120` (binary weight), `A007814` ($2$-adic valuation), `A002375` (Goldbach partitions), `A025018` (Goldbach minimal-prime records).
- **Keywords (`%K`):** `nonn,base,hard,more`
- **Author (`%A`):** Joseph Jonathan Fernandes, 2026.

---

## Submission 2: Even Integers $n \ge 6$ with Positive Goldbach Carry Excess ($\Delta_c^*(n) > 0$)

- **Proposed Name (`%N`):**
  Even integers $n \ge 6$ that admit no carry-optimal odd-prime Goldbach partition (i.e., $\operatorname{A000120}(p) + \operatorname{A000120}(n - p) - \operatorname{A000120}(n) > \operatorname{A007814}(n)$ for all odd primes $p \le n/2$).
- **Offset (`%O`):** `1, 1`
- **Data (`%S`):**
  ```text
  6, 10, 12, 14, 18, 26, 34, 36, 38, 42, 50, 52, 62, 66, 68, 70, 74, 82, 86, 98, 106, 122, 130, 132, 134, 138, 146, 150, 158, 162, 164, 166, 170, 178, 182, 186, 188, 194, 202, 218, 226, 242, 258, 266, 278, 282, 290, 292, 302, 306, 308, 314, 322, 326, 332
  ```
- **Comments (`%C`):**
  - Contains $2^k + 2$ for all $k \ge 2$, and $2^a + 2^b + 2$ ($a > b \ge 2$) whenever at least one of $2^a + 1, 2^b + 1$ is composite.
  - Despite containing infinitely many elements of every binary weight $w = \operatorname{A000120}(n - 2) \ge 1$, this sequence has asymptotic natural density $0$ among the even integers (empirically $1.0204\%$ of even integers $\le 10^8$, and $0.4028\%$ of even integers $\le 10^9$).
- **Python Program (`%o`):**
  ```python
  from sympy import isprime

  def is_A_exception(n):
      M = n - 2
      lo = M ^ (1 << (M.bit_length() - 1))
      s = lo
      while s:
          if isprime(1 | s) and isprime(1 | (M ^ s)):
              return False
          s = (s - 1) & lo
      return True

  print([n for n in range(6, 340, 2) if is_A_exception(n)])
  ```
- **Keywords (`%K`):** `nonn,base`
- **Author (`%A`):** Joseph Jonathan Fernandes, 2026.

---

## Submission 3: Minimal Carry-Optimal Lemoine Exception $b(w)$ for $n \equiv 3 \pmod 4$

- **Proposed Name (`%N`):**
  Smallest odd integer $n \equiv 3 \pmod 4$ ($n \ge 7$) with $\operatorname{A000120}(n - 1) = w$ that admits no zero-carry Lemoine partition $n = p + 2q$ ($p$ odd prime, $q$ prime, $p \mathbin{\&} 2q = 0$).
- **Offset (`%O`):** `2, 1`
- **Data (`%S`):**
  ```text
  11, 43, 59, 619, 1147, 1847, 42551, 112939, 1241231, 28644883
  ```
- **Comments (`%C`):**
  - Since $2q$ has bit 0 clear and $p$ is odd, $\operatorname{carries}(p, 2q) = \operatorname{A000120}(p) + \operatorname{A000120}(q) - \operatorname{A000120}(n) \ge 0$, with equality iff $p \mathbin{\&} 2q = 0$.
  - For $n \equiv 1 \pmod 8$, no zero-carry Lemoine partition ever exists (100% fail); for $n \equiv 5 \pmod 8$, zero-carry holds iff $n - 4$ is prime ($q = 2$). Only $n \equiv 3 \pmod 4$ exhibits a binary-weight phase transition, with $b(w) < \infty$ for all $w \ge 2$ proved via a covering construction (`lemoine_carry theorem`).
  - $b(12) > 10^8$ (zero exceptions across all 18,461,445 integers $n \equiv 3 \pmod 4 \le 10^8$ with $w \ge 12$).
- **Keywords (`%K`):** `nonn,base,hard,more`
- **Author (`%A`):** Joseph Jonathan Fernandes, 2026.
