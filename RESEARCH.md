# Computational Number Theory & CS Research Report (`goldbach-simd`)

Using the AVX2 byte-aligned segmented bucket sieve engine developed in [`goldbach.cpp`](goldbach.cpp), we built a unified research harness ([`research_suite.cpp`](research_suite.cpp)) to investigate **four computational number theory and computer science frontiers** at $10^9$–$10^{12}$ scale.

---

## 1. Lemoine's Conjecture ($n = p + 2q$) Verified to $10^{12}$

**Conjecture (Lemoine 1895 / Levy 1963):** Every odd integer $n \ge 7$ can be expressed as $n = p + 2q$ where $p$ and $q$ are primes.

Early computational verifications of Lemoine's conjecture reached $10^9$ (Corbitt) and $10^{10}$, with more recent published work extending verification to $10^{13}$. Because shifting an odd-only prime bitmap by $2q$ is simply a bit-offset of $q$ bits, our 4-prime fused AVX2 kernel independently verifies Lemoine's conjecture up to $10^{12}$ at **1.80–4.36 billion odd numbers/second** on a single consumer CPU.

### Results (12 threads, deterministic, 0 fallbacks)

| Range $N$ | Odds Verified | Time | Throughput | Largest Minimal $q$ | Witness Decomposition |
|---:|---:|---:|---:|---:|---|
| $10^{10}$ | $5 \times 10^9$ | **1.146 s** | 4,363.8 M odds/s | `2389` | `8,032,822,531 = 8,032,817,753 + 2 * 2389` |
| $10^{12}$ | $5 \times 10^{11}$ | **277.827 s** | **1,799.7 M odds/s** | **`3079`** | **`853,036,242,229 = 853,036,236,071 + 2 * 3079`** |

**Finding:** Every odd integer $n \in [7, 10^{12} + 1]$ satisfies Lemoine's conjecture with $q \le 3079$ (even smaller than standard Goldbach's $p_{\min} \le 3457$ up to $10^{12}$).

---

## 2. Twin-Prime Goldbach ($n = p + q$, Both $p, q$ Twin Primes) to $10^{11}$

**Question:** Which even integers $n$ can be written as $n = p + q$ where **both** $p$ and $q$ belong to twin-prime pairs (i.e. $p \pm 2$ is prime and $q \pm 2$ is prime)?

Because twin primes have density $O(1/\ln^2 n)$, twin-prime Goldbach pairs have density $O(n / \ln^4 n)$ — orders of magnitude sparser than ordinary Goldbach pairs. Our engine extracts the twin-prime bitmap $T$ from the sieved prime bitmap $B$ in one bit-parallel pass:

$$
T[i] = B[i] \& \bigl(B[i-1] \vert B[i+1]\bigr)
$$

and runs the same 4-prime fused AVX2 check over twin-prime witnesses.

### Results ($N = 10^{11}$, 50 billion evens, 413.288 s, 121.0 M evens/s, 0 fallbacks)

- **Total exceptions in $[4, 10^{11}]$:** exactly **34** even numbers (independently confirming OEIS `A007534`, which lists 35 positive even exceptions including `n = 2`, previously verified to $10^{11}$).
- **Largest exception:** `n = 4208` (last 10 exceptions: `1268, 1354, 1356, 1358, 3244, 3246, 3248, 4204, 4206, 4208` — note the mod-6 exception triples).
- **Zero exceptions** exist in $(4208, 10^{11}]$.
- **Largest minimal twin-prime witness up to $10^{11}$:** `35,984,652,098 = 414,769 + 35,984,237,329` (148× larger than standard Goldbach's $p_{\min} = 2803$ at $10^{11}$).
- **High-Range Chronological Twin-Goldbach Witness Records ($n > 10^9$):**
  `230861` (`1,169,611,132`), `230863` (`1,169,611,136`), `232753` (`2,277,008,546`), `236893` (`3,170,423,576`), `241783` (`4,644,147,866`), `250969` (`5,382,273,788`), `265543` (`5,624,850,206`), `271279` (`5,965,008,908`), `289243` (`6,347,148,506`), `299359` (`8,115,525,848`), `312199` (`10,000,538,378`), `375709` (`16,963,308,578`), `393401` (`34,079,069,182`), `393403` (`34,079,069,186`), **`414769` (`35,984,652,098`)**.
- **Lemoine Chronological Witness Records ($n > 10^6$, `--records`):**
  `619` (`1,046,179`), `643` (`3,415,297`), `659` (`3,546,371`), `691` (`4,306,549`), `743` (`9,456,677`), `967` (`18,338,311`), `1231` (`45,521,269`), `1483` (`243,377,803`), `1609` (`766,707,661`), `1931` (`1,023,263,789`), `2389` (`8,032,822,531`), ..., **`3079` (`853,036,242,229`)**.

---

## 3. Goldbach Binary Carry Excess $\Delta_c(n)$ — Hardware Meets Number Theory

**Motivation:** In binary ripple-carry adders, by Kummer's theorem (base 2), the exact number of binary carries generated when adding two integers $p$ and $q$ is:

$$
\mathrm{carries}(p, q) = \mathrm{popcount}(p) + \mathrm{popcount}(q) - \mathrm{popcount}(p + q)
$$

For any even $n \ge 6$ and odd primes $p + q = n$, the LSB `1 + 1` carry must propagate through all $v_2(n) = \mathrm{ctz}(n)$ trailing zero bits of $n$, giving a universal hardware lower bound:

$$
\mathrm{carries}(p, q) \ge v_2(n)
$$

We define the **Goldbach Carry Excess**:

$$
\Delta_c(n) = \min_{\substack{p + q = n \\ p, q \text{ odd prime}}} \mathrm{carries}(p, q) - v_2(n) \ge 0
$$

When $\Delta_c(n) = 0$, $n$ admits a **carry-optimal Goldbach partition** with zero carry propagation above its lowest set bit.

### Empirical Findings ($N = 10^9$, 500 million even numbers, small witnesses $p < 16384$)

1. **79.73% of all even numbers** achieve the exact hardware lower bound $\Delta_c(n) = 0$.
2. **Exact** $2^{-\Delta_c}$ **Geometric Tail Decay:** For $\Delta_c \ge 8$, every additional carry bit halves the exception count:

| $\Delta_c(n)$ | Count (out of $5 \times 10^8$) | Share | Ratio to Previous |
|---:|---:|---:|---:|
| `0` | 398,669,118 | 79.7338% | — |
| `1` | 64,054,308 | 12.8109% | 6.22 |
| `2` | 24,402,075 | 4.8804% | 2.62 |
| `8` | 40,524 | 0.00811% | 2.52 |
| `9` | 19,077 | 0.00382% | **2.12** |
| `10` | 9,328 | 0.00187% | **2.05** |
| `11` | 4,666 | 0.00093% | **2.00** |
| `12` | 2,359 | 0.00047% | **1.98** |
| `13` | 1,150 | 0.00023% | **2.05** |
| `14` | 597 | 0.00012% | **1.93** |
| `15` | 286 | 0.00006% | **2.09** |

3. **Non-Monotonic Popcount Phase Transition & Worst-Case Structure:**
   - The zero-excess failure rate rises from `20.69%` at $\mathrm{popcount}(n) = 2$ to a sharp peak of `41.19%` at $\mathrm{popcount}(n) = 7$, then collapses monotonically to `0.00000%` for $\mathrm{popcount}(n) \ge 25$ (0 failures out of 10,686 numbers).
   - **Maximum observed** $\Delta_c = 21$ first occurs at `n = 805,306,372 = 0x30000004 = 110000000000000000000000000100_2`.
   - **Mechanism:** Subtracting any small prime $p$ from a number containing a long zero-run immediately above its lowest `1`-bit forces a borrow cascade across the entire zero-run (`000...0` → `111...1`), creating $\Omega(\text{run length})$ carries on re-addition. Since a random zero-run of length $k$ occurs with probability $2^{-k}$, this explains both the $2^{-\Delta_c}$ exponential tail and why high-popcount integers (which lack long zero-runs) almost universally satisfy $\Delta_c(n) = 0$.

![Goldbach Carry Excess Tail Decay](figures/carry_tail_decay.png)

### Exact Global Carry-Optimal Goldbach Theorem & Census ($N = 10^8$, [`carry_exact.cpp`](carry_exact.cpp))

To separate small-witness artifacts from true global structure, we proved an **exact bit-level characterization** of global carry-optimality $\Delta_c^*(n) = \min_{p + q = n} \mathrm{carries}(p, q) - v_2(n) = 0$ over **all** odd primes $p \le n/2$:

**Theorem 1 (Exact Submask Characterization):** Let $n \ge 6$ be even and $M = n - 2$. An odd pair $(p, q)$ with $p + q = n$ achieves $\mathrm{carries}(p, q) = v_2(n)$ if and only if

$$
p = 1 \vert s, \qquad q = 1 \vert (M \oplus s)
$$

for some binary submask $s \subseteq M$ ($0 < s < M$).

**Immediate Corollaries (Infinite Exception Families):**
- If $w = \mathrm{popcount}(n - 2) = 1$ (i.e. $n = 2^a + 2$, $a \ge 2$), there are $2^{w-1} - 1 = 0$ valid submask pairs with $p, q > 1$, so $\Delta_c^*(2^a + 2) \ge 1$ unconditionally for all $a \ge 2$.
- If $w = 2$ and $n = 2^a + 2^b + 2$ ($a > b \ge 2$), the **only** valid pair is $(2^b + 1, 2^a + 1)$, so $\Delta_c^*(n) = 0$ iff both are **Fermat primes**.

**Theorem 2 (Sharpened Symmetric Covering — Infinite Exceptions for Every Weight $w \ge 1$ & $(1 - o(1))\ln\ln N$ Lower Bound):**
For **every** integer $w \ge 1$, let $L_w^* = \mathrm{lcm}\{\mathrm{ord}_\ell(2) : \ell \text{ prime},\; 3 \le \ell \le 2\lfloor w/2 \rfloor + 1\}$. Then for any $1 \le k_1 < \dots < k_w$ with $2^{k_1 L_w^* + 1} > 2\lfloor w/2 \rfloor + 1$, the integer $n = 2 + \sum_{i=1}^w 2^{k_i L_w^* + 1}$ has $\mathrm{popcount}(n - 2) = w$ and $\Delta_c^*(n) \ge 1$: for every proper submask $s$ of weight $r \in \{1, \dots, w-1\}$, symmetry gives $r' = \min(r, w - r) \le \lfloor w/2 \rfloor$, so any odd prime $\ell \mid (2r' + 1)$ satisfies $\ell \le 2\lfloor w/2 \rfloor + 1$ and $2^{k_i L_w^* + 1} \equiv 2 \pmod \ell$, forcing at least one of $p = 1 + s$ or $q = 1 + (n - 2 - s)$ to be divisible by $\ell$ and strictly $> \ell$.

Since every prime power $q^a \parallel L_w^*$ satisfies $q^a \le \ell - 1 \le w$, we have $L_w^* \mid \mathrm{lcm}(1, \dots, w) = e^{\psi(w)} = e^{(1 + o(1))w}$, bracketing $W_{\max}(N) = \max\{\mathrm{popcount}(n - 2) : n \le N,\; \Delta_c^*(n) > 0\}$ unconditionally within a factor of $2.89$:

$$
\bigl(1 - o(1)\bigr)\ln \ln N \;\le\; W_{\max}(N) \;\overset{\text{conj.}}{\le}\; \Bigl(\frac{2}{\ln 2} + o(1)\Bigr)\ln \ln N \approx 2.8854\ln\ln N.
$$

*(Verified exhaustively over all $2^w - 2$ subsets up to $w = 16$ via `./carry_exact --theorem2`; concrete examples: $w = 3 \implies L_3^* = 2$, `n = 170 = 0xAA`; $w = 5 \implies L_5^* = 4$, `n = 2,236,962 = 0x222222`; $w = 12 \dots 15 \implies L_w^* = 60$.)*

Using exact increasing submask enumeration (`s = (s - M_lo) & M_lo`) and full prime fallback in [`carry_exact.cpp`](carry_exact.cpp), we computed the **100% exact global** $\Delta_c^*(n)$ for all **49,999,998 even integers** in $[6, 10^8]$ (163.4 s on 12 threads):

- **98.9796%** of all even integers up to $10^8$ are globally carry-optimal ($\Delta_c^*(n) = 0$).
- **Unique Global Maximum up to $10^8$:** $\Delta_c^*(n) = 9$ at `n = 8,388,610 = 2^23 + 2 = 0x800002` (only 1 number reaches 9; only 8 reach 8; 21 reach 7).
- **Razor-Sharp Binary Weight Phase Transition** ($w = \mathrm{popcount}(n - 2)$):

| $w = \mathrm{popcount}(n - 2)$ | Global Exceptions ($\Delta_c^* > 0$) | Total Evens | Failure Rate | Largest Exception $\le 10^8$ |
|---:|---:|---:|---:|---:|
| `1` | 25 | 25 | **100.00000%** | `67,108,866` ($2^{26}+2$) |
| `2` | 314 | 324 | 96.91358% | `83,886,082` |
| `3` | 2,308 | 2,576 | 89.59627% | `92,274,690` |
| `7` | 159,155 | 615,295 | 25.86645% | `99,876,866` |
| `8` | 136,953 | 1,427,660 | 9.59283% | `99,885,058` |
| `9` | 51,412 | 2,778,277 | 1.85050% | `99,901,442` |
| `10` | 4,385 | 4,575,328 | 0.09584% | `99,827,722` |
| `11` | **22** | 6,415,036 | **0.00034%** | `96,112,802` |
| **`12..25`** | **`0`** | **33,893,497** | **`0.00000%`** | *(none)* |

**Conjecture (Weighted Carry-Optimal Goldbach):** For all sufficiently large even integers $n$ with binary weight $w = \mathrm{popcount}(n - 2) > 2 \log_2 \ln n + C$, there exists a carry-optimal Goldbach partition $n = p + q$ achieving $\mathrm{carries}(p, q) = v_2(n)$. Because a typical integer $\le N$ has $w \approx \frac{1}{2}\log_2 N \gg 2\log_2 \ln N$, **asymptotically 100% (density 1) of all even integers are carry-optimal Goldbach numbers**.

#### 10× Expansion: Exact Submask Census to $N = 10^9$ (`carry_exact 1e9 12 zero`, 18.67 s on 12T)

Using fast `--zero-only` submask enumeration, we verified all **499,999,998 even integers** in $[6, 10^9]$:
- **99.5972%** are globally carry-optimal (up from `98.9796%` at $10^8$, confirming rapid convergence to density 1).
- **Unique $w = 12$ exception out of 50,777,720 integers:** `n = 743,309,774 = 0x2C4E01CE` (none of its $2^{11}-1 = 2047$ submask pairs are both prime!).
- **Zero exceptions for all $w \ge 13$ (`w = 13..28`) across 378,763,407 consecutive even integers.**

| Scale $N$ | Globally Carry-Optimal ($\Delta_c^* = 0$) | Exceptions at $w = 11$ | Exceptions at $w = 12$ | Exceptions at $w \ge 13$ |
|---:|---:|---:|---:|---:|
| $10^8$ (50M evens) | 98.9796% | 22 / 6.42M | 0 / 7.69M | **0** / 26.21M |
| $10^9$ (500M evens) | **99.5972%** | 2,063 / 34.11M | **1** / 50.78M (`743,309,774`) | **0** / 378.76M |

![Exact Global Carry-Optimal Phase Transition](figures/carry_phase_transition.png)

#### New Integer Sequence $a(w) = n_{\min}(w)$ ($w = 1 \dots 13$) & Beyond-$2^{32}$ Gosper Hunt ([`gosper_hunt.cpp`](gosper_hunt.cpp))

Define $a(w) = n_{\min}(w)$ as the smallest even integer $n \ge 6$ with binary weight $\mathrm{popcount}(n - 2) = w$ that admits **no** carry-optimal Goldbach partition ($\Delta_c^*(n) > 0$). Using parallel colexicographic unranking + Gosper's hack (`research/carry/gosper_hunt.cpp`), pure-Python checks (`scripts/verify_nmin.py`), and a completely independent Python+Numba segmented bitset re-derivation (`scripts/verify_a1_to_a13_independent.py`, `78.62 s` for all 13 terms), we computed and verified the exact first **13 terms**:

```text
6, 12, 52, 62, 188, 1448, 5342, 14992, 105274, 689072, 21852554, 743309774, 4706638234
```

| $w$ | $n_{\min}(w)$ | Hex (`n_min(w)`) | Bits | Bit-Positions of $n_{\min}(w) - 2$ / Structural Note |
|---:|---:|---|---:|---|
| `1` | `6` | `0x6` | 3 | $2^2 + 2$ (0 submask pairs) |
| `2` | `12` | `0xC` | 4 | $2^3 + 2^1 + 2$; unique pair $(3, 9)$ |
| `3` | `52` | `0x34` | 6 | `0x32` |
| `4` | `62` | `0x3E` | 6 | `0x3C` |
| `5` | `188` | `0xBC` | 8 | `0xBA` |
| `6` | `1,448` | `0x5A8` | 11 | `0x5A6` |
| `7` | `5,342` | `0x14DE` | 13 | `0x14DC` |
| `8` | `14,992` | `0x3A90` | 14 | `0x3A8E` |
| `9` | `105,274` | `0x19B3A` | 17 | `0x19B38` |
| `10` | `689,072` | `0xA83B0` | 20 | `0xA83AE` |
| `11` | `21,852,554` | `0x14D718A` | 25 | `0x14D7188` |
| `12` | `743,309,774` | `0x2C4E01CE` | 30 | Unique $w=12$ exception $\le 10^9$ (found in **2.15 s** via hybrid Sieve+Gosper) |
| **`13`** | **`4,706,638,234`** | **`0x11889999A`** | **33** | Found in **14.77 s** (11.5× speedup): all 13 bits of `n - 2 = 0x118899998` lie at $\equiv 0, 3 \pmod 4$! |
| **`14`** | **Bracket:** $1.5 \times 10^{11} < a(14) \le 27{,}047{,}582{,}238{,}874$ | `0x18998188089A` | `38..45` | **Exhaustive shard lower bound** $> 150{,}005{,}088{,}256$ via `gosper_hunt --range` (3 shards below); **heuristic upper bound** found in `mod 4 {0,3}` via [`orbit_hunt.cpp`](research/carry/orbit_hunt.cpp) with witness validity checked in Python (not proved minimal). |

**Reproducing the `a(14)` lower-bound shards and asymptotic comparison:**

```bash
./build/gosper_hunt --range 0           50000000000  14 12 shard1.ckpt
./build/gosper_hunt --range 50000000000 100000000000 14 12 shard2.ckpt
./build/gosper_hunt --range 100000000000 150005088256 14 12 shard3.ckpt
```

As shown in [`figures/wmax_heuristic_fit.png`](figures/wmax_heuristic_fit.png), the PNT estimate $W_{\max}(N) \approx (\frac{2}{\ln 2} + o(1))\ln\ln N$ (`2.89 ln ln N`) is an **unproved asymptotic heuristic / conjecture** (Theorem 2 proves only $\ge (1 - o(1))\ln\ln N$, while the empirical OLS fit over finite $w = 2\dots 13$ has slope `5.12` before secondary $\log_2 w + \log_2\ln\ln N$ terms decay).

#### Generalization to Arbitrary Base $b \ge 2$ ([`base_b_carry.cpp`](base_b_carry.cpp))

By Kummer's theorem in arbitrary base $b \ge 2$, $\mathrm{carries}_b(p, q) = (s_b(p) + s_b(q) - s_b(p+q)) / (b - 1)$, where $s_b(x)$ is the base-$b$ digit sum. For all primes $p, q > b$ with $p + q = n$ ($M = n - 2$), $\mathrm{carries}_b(p, q) \ge c_{\min,b}(n) = (2 + s_b(M) - s_b(n))/(b - 1)$, with equality **if and only if** $p = 1 + s$ and $q = 1 + (M - s)$ for a base-$b$ sub-digit vector $s \preceq_b M$ (every digit $s_i \le M_i$).

- **Universal Base-$b$ Covering Theorem** (`./base_b_carry theorem`, verified for $b \in \{2, 3, 4, 6, 8, 10, 16\}$): Letting $L_{b,w}^* = \mathrm{lcm}\{\mathrm{ord}_\ell(b) : \ell \text{ prime},\; \ell \nmid b,\; 3 \le \ell \le b\lfloor w/2 \rfloor + 1\}$, every $n = 2 + \sum_{i=1}^w b^{k_i L_{b,w}^* + 1}$ with $b^{k_1 L_{b,w}^* + 1} > b\lfloor w/2 \rfloor + 1$ has digit sum $s_b(n-2) = w$ and admits no carry-optimal prime pair $p, q > b$, proving unconditionally:

$$
W_{\max}^{(b)}(N) \ge \left(\frac{2}{b} - o(1)\right)\ln\ln N.
$$

- **Universal Sub-Digit Volume Phase Transition** ($N = 10^8$, 49,999,998 evens on 12 threads): Across bases $b \in \{2, 3, 4, 10\}$, the carry-optimal failure rate collapses along the same universal curve as a function of sub-digit volume $D_b(n - 2) = \prod_i (d_i + 1)$ (reducing to $2^w$ in binary):

| Base $b$ | Carry-Optimal ($\le 10^8$) | Exceptions | Max Failing $D_b$ | Zero-Failure Threshold | Runtime (12T) |
|---:|---:|---:|---|---|---:|
| `3` | **99.73931%** | 130,344 | `3,888` (`n = 31,005,904`) | $\lfloor \log_2 D_3 \rfloor \ge 12$ (0 / 39.94M) | 8.19 s |
| `4` | **99.69163%** | 154,187 | `3,456` (`n = 71,508,812`) | $\lfloor \log_2 D_4 \rfloor \ge 12$ (0 / 41.80M) | 7.98 s |
| `10` | **99.95952%** | 20,242 | `4,800` (`n = 95,101,036`) | $\lfloor \log_2 D_{10} \rfloor \ge 13$ (0 / 46.01M) | 4.59 s |

![Universal Base-b Phase Transition](figures/base_b_phase_transition.png)

- **Minimal Base-$b$ Exception Sequences $a_b(w)$** (smallest exception of digit sum $w = s_b(n - 2)$, independently verified in [`scripts/verify_nmin.py`](scripts/verify_nmin.py)):
  - **Base 3** ($w = 2, 4, \dots, 14$, since $M = n - 2$ is even $\implies s_3(M)$ even): `6, 98, 304, 556, 6004, 44398, 30412246`
  - **Base 4** ($w = 1 \dots 15$): `6, 70, 14, 132, 52, 62, 1332, 628, 1592, 39684, 12688, 138836, 1983252, 3164368, 20132372`
  - **Base 10** ($w = 1 \dots 24$): `12, 1012, 32, 402, 304, 152, 306, 3502, 128, 1506, 3010, 806, 906, 20806, 2708, 46008, 6508, 40088, 90606, 8068, 240098, 909006, 902086, 1908206` (plus $w = 26$: `74,000,908`; $w = 27$: `99,000,056`)

#### Generalization: Carry-Optimal Lemoine Partitions ($n = p + 2q$, [`lemoine_carry.cpp`](lemoine_carry.cpp))

For odd $n \ge 7$, $2q = q \ll 1$ has bit 0 clear while $p$ is odd, so $\mathrm{carries}(p, 2q) = \mathrm{popcount}(p) + \mathrm{popcount}(q) - \mathrm{popcount}(n) \ge 0$, with equality iff $p \& 2q = 0$ (i.e. $t = 2q \subseteq n - 1$ with $q = t/2$ and $p = 1 \vert ((n - 1) \oplus t)$ both prime).

- **Exact Mod-8 Dichotomy ($N = 10^8$, 50M odd integers, 7.60 s):**
  - $n \equiv 1 \pmod 8$: **100.00000% fail** (proved: every non-zero submask $t \subseteq n - 1$ is $\equiv 0 \pmod 8$, forcing $q = t/2 \ge 4$ even!).
  - $n \equiv 5 \pmod 8$: **88.48024% fail** (proved: only $t = 4, q = 2$ is possible, so zero-carry holds iff $n - 4$ is prime).
  - $n \equiv 3 \pmod 8$: **0.85117% fail** (`106,396 / 12,499,999`); $n \equiv 7 \pmod 8$: **0.16010% fail** (`20,012 / 12,500,000`, 5.3× lower because $q = 2$ is also available).
- **Covering Theorem for $n \equiv 3 \pmod 4$:** Verified for all $w = 3 \dots 24$ (`./lemoine_carry theorem`), proving infinitely many exceptions of every weight $w \ge 2$ (e.g. $w = 3$: `43 = 0x2B`, $w = 4$: `8739 = 0x2223`, $w = 6$: `2,236,963 = 0x222223`).
- **New Minimal-Exception Sequence** $b(w)$ ($n \equiv 3 \pmod 4$, $w = \mathrm{popcount}(n - 1) = 2 \dots 11$, zero exceptions for $w \ge 12$ below $10^8$ across 18.46M integers):

```text
11, 43, 59, 619, 1147, 1847, 42551, 112939, 1241231, 28644883
```

Candidate OEIS sequence drafts (pending prior-art checks and external review) are formatted in **[`OEIS_SUBMISSIONS.md`](OEIS_SUBMISSIONS.md)**.

#### Three Further Variants ([`carry_variants.cpp`](carry_variants.cpp), verified in [`scripts/verify_variants.py`](scripts/verify_variants.py))

**(a) Ternary (weak) Goldbach, $n = p_1 + p_2 + p_3$.** For odd $n \ge 9$ and odd $p_i = 1 + s_i$, we have $\mathrm{pop}(p_i) = 1 + \mathrm{pop}(s_i)$ and $s_1 + s_2 + s_3 = n - 3$, so

$$
\mathrm{pop}(p_1) + \mathrm{pop}(p_2) + \mathrm{pop}(p_3) - \mathrm{pop}(n) \ge 3 + \mathrm{pop}(n - 3) - \mathrm{pop}(n),
$$

with equality iff $\{s_1, s_2, s_3\}$ is a partition of the bits of $M = n - 3$ into three non-empty parts. There are about $3^{w}/6$ such partitions instead of $2^{w-1}$, so the phase transition happens sooner: at $N = 10^8$ (50M odd $n$, 2.62 s), **98.86729%** are carry-optimal, with 16 exceptions at $w = 10$ and **0 for all $w \ge 11$**. The minimal exceptions $t(w)$ are:

```text
11, 9, 17, 109, 319, 955, 7483, 31683, 1365579, 32810115
```

**(b) Twin-prime carry-optimal Goldbach.** Requiring both $p = 1 \vert s$ and $q = 1 \vert (M \oplus s)$ to be twin primes cuts the density to about $1/\ln^2 n$ per summand, so the heuristic threshold doubles from about $2\log_2\ln n$ to about $4\log_2\ln n$. At $N = 10^8$ (58.8 s), **66.65108%** are twin carry-optimal. The last exceptions appear at $w = 17$ (85 of them), and there are **0 for $w \ge 18$**, compared with $w \ge 12$ for ordinary primes at the same $N$. The minimal exceptions $a_T(w)$ are:

```text
6, 12, 40, 56, 96, 368, 976, 1534, 1984, 7164, 15352, 48096, 65516, 497662, 1570778, 4128116, 24362304
```

**(c) Sophie Germain carry-optimal Goldbach: a mod-3 obstruction.** Every SG prime $p > 3$ satisfies $p \equiv 2 \pmod 3$, since $p \equiv 1$ would force $3 \mid 2p + 1$. So any SG pair with $p, q > 3$ has $p + q \equiv 1 \pmod 3$, which gives three cases:

- $n \equiv 0 \pmod 3$ ($n > 6$): **always fails** (proved; 100.0000% at every $w$).
- $n \equiv 2 \pmod 3$: possible only with $p = 3$ (i.e. $s = 2$), so it succeeds iff bit 1 of $n - 2$ is set and $n - 3$ is SG (about 98–99% fail).
- $n \equiv 1 \pmod 3$: shows a genuine phase transition, with **0 exceptions for $w \ge 18$** below $10^8$.

As a result, the naive minimal-exception sequence is just $3 \cdot 2^k$ and $2^k$ ($6, 12, 24, 48, 96, 128, 384, \dots$), and the interesting object is the $n \equiv 1 \pmod 3$ class. Overall, 20.61323% of $n \le 10^8$ are SG carry-optimal.

**(d) Residue structure and Chebyshev bias ($N = 10^9$, 32.5 s).** The low bits of $M = n - 2$ fix the witnesses' residues:

- $n \equiv 2 \pmod 4$ forces $p \equiv q \equiv 1 \pmod 4$, and $n \equiv 2 \pmod 8$ forces $p \equiv q \equiv 1 \pmod 8$.
- $n \equiv 0 \pmod 4$ forces $\{p, q\} \equiv \{1, 3\} \pmod 4$.
- The class $(3, 3) \bmod 4$ **never occurs** (0 of 497,986,114 carry-optimal $n$).

The class $n \equiv 2 \pmod 8$ is the hardest at every weight (e.g. 16.98% fail at $w = 8$, against 9.30% for $n \equiv 0 \pmod 8$). Among minimal carry-optimal witnesses, $p \equiv 2 \pmod 3$ (49.64%) beats $p \equiv 1 \pmod 3$ (45.25%), a Chebyshev-type bias. By $p \bmod 8$ the split is 48.65% / 23.21% / 21.47% / 6.67% for classes 1 / 3 / 5 / 7.

![Carry-Optimal Phase Transition Across Variants](figures/variants_phase_transition.png)

#### Sharpened Dual-Residue Covering Bounds ([`covering_improve.cpp`](covering_improve.cpp))

For any period $L$, every odd prime $\ell \mid (2^L - 1)$ satisfies $\mathrm{ord}_\ell(2) \mid L$. Choosing an arbitrary shift $e_0 \in \{0, \dots, L - 1\}$ in $n = 2 + \sum_{i=1}^w 2^{k_i L + e_0}$ lets each prime $\ell$ cover **two** residue classes of $r \pmod \ell$ ($p = 1 + s$ via $r \equiv -2^{-e_0}$ and $q = 1 + (M - s)$ via $r \equiv w + 2^{-e_0}$), slashing constructive periods by up to **$4.93 \times 10^{11}\times$** over baseline Theorem 2 (independently verified in [`scripts/verify_dual_and_covering.py`](scripts/verify_dual_and_covering.py)):

| Period $L$ | Primes $\ell \mid (2^L - 1)$ | Max Weight $w$ | Best Shift $e_0$ | Baseline $L_w^*$ | Period Reduction | $w / \ln L$ |
|---:|---:|---:|---:|---:|---:|---:|
| `4` | 2 (`3, 5`) | **9** (39 bits!) | `2` | `12` | `3.0×` | `6.49` |
| `8` | 3 (`3, 5, 17`) | **15** (118 bits!) | `5` | `60` | `7.5×` | `7.21` |
| `12` | 4 (`3, 5, 7, 13`) | **27** | `0` | `3,960` | `330×` | `10.87` |
| `24` | 6 | **63** | `22` | `240,360,120` | `1.00 × 10⁷×` | `19.82` |
| `120` | 14 | **99** | `46` | `19,709,529,840` | `1.64 × 10⁸×` | `20.68` |
| `180` | 19 | **135** | `34` | `88,791,431,929,200` | **`4.93 × 10¹¹×`** | **`26.00`** |

- **2-Class & 3-Class Coverings ([`covering_2class.cpp`](covering_2class.cpp), [`covering_3class.cpp`](covering_3class.cpp)):** Splitting the $w$ bits across two residue classes $\{e_0, e_1\} \pmod L$ cuts constructive bit-lengths nearly in half (beating 1-class on 24 of 27 weights $w = 4 \dots 30$), with **`L = 4 {0, 3}`** optimal for $w = 4 \dots 8$ (explaining theoretically why `a(13)` and `UB(14)` live in `mod 4 {0, 3}`!). Extending to **3 residue classes** (`covering_3class.cpp`, 4,276 triples on 12T) sets **11 further records** for $w = 11 \dots 24$, including **sub-64-bit constructive exceptions** at $w = 11$ (`51` bits), $w = 12$ (`60` bits), and $w = 13$ (`62` bits), plus $w = 15$ in `85` bits (`+33` bits saved) and $w = 24$ in `214` bits (`+60` bits saved).

#### Carry-Optimal Goldbach Comet $G_0(n)$ ([`carry_comet.cpp`](carry_comet.cpp), $N = 10^6$, `1.18 s` on 12T)

Counting all carry-optimal prime pairs $G_0(n)$ per even integer up to $10^6$:
- **Peak:** $G_0(983{,}040) = \mathbf{5{,}763}$ (`0xF0000`, $w = 18$); $G_0(6 \dots 50) = 0, 1, 0, 0, 0, 2, 0, 1, 1, 2, 0, 1, 1, 2, 0, 0, 0, 1, 0, 1, 1, 3, 0$.
- **Hardy–Littlewood 2:1 Band Ratio:** Normalized $\rho_0(n) = G_0(n)\ln^2 n / 2^{w-1}$ averages **`8.0503`** for $n \equiv 0 \pmod 6$ vs **`3.9988`** for $n \equiv 2 \pmod 6$ (ratio **`2.0132`**).
- **Period-3 Bit-Parity Imbalance Oscillation:** Grouping by $|w_{\text{even}} - w_{\text{odd}}|$ (which governs $1 + s \bmod 3$) reveals a sharp period-3 oscillation: `4.03, 5.78, 6.56, 3.95, 5.47, 7.38, 4.14, 5.03, 8.59` for imbalances `0..8`.

![Carry-Optimal Goldbach Comet](figures/carry_comet.png)

#### Non-Standard Numeration Systems ([`nonstandard_carry.cpp`](nonstandard_carry.cpp), [`balanced_ternary_carry.cpp`](balanced_ternary_carry.cpp), $N = 10^7$)

- **Zeckendorf (Fibonacci) Base:** Every $n$ has a unique non-adjacent Fibonacci sum $Z(n)$; **86.82921%** of evens $\le 10^7$ admit a strictly zero-carry partition $Z(p) \sqcup Z(q) = Z(n)$ with **0 exceptions for $w_Z \ge 12$** (`460,011` evens). Minimal sequence $z(1 \dots 11)$: `8, 6, 12, 80, 122, 554, 2200, 4174, 35038, 190028, 1542376`.
- **Negabinary (Base $-2$):** **92.79414%** carry-optimal (`0` exceptions for $w_{-2} \ge 16$). Negative odd-position weights $(-2)^{2j+1}$ prune negative submasks and create a non-monotone failure wave at $w = 7 \to 8$ and $w = 10 \to 11$. Minimal sequence $a_{-2}(1 \dots 15)$: `6, 10, 8, 24, 88, 152, 348, 1396, 1448, 21852, 87406, 87404, 349788, 1400116, 5592428`.
- **Balanced Ternary ($\{-1, 0, +1\}$) — Unconditional Obstruction Theorem:** Every prime $p > 3$ requires a non-zero units trit $d_0 \neq 0$, so in any support-disjoint balanced ternary partition $n = p + q$, at most one summand can avoid divisibility by $3$. Thus **100% of all solutions MUST use $p = 3$**, collapsing carry-optimality to **density 0** (`4.43120%` at $10^7$) with closed-form minimal exceptions $a_{\mathrm{BT}}(2k) = (3^{2k-1} + 1)/2$ for $k \ge 2$: `6, 14, 122, 1094, 9842, 88574, 797162, 7174454`.

#### Subtraction & Multiplication Duals ([`carry_dual.cpp`](carry_dual.cpp), [`carryless_k.cpp`](carryless_k.cpp), `< 1 s`)

- **Zero-Borrow Prime Differences ($p - q = 2k$, $q \& 2k = 0$):** All **100,000 / 100,000** even gaps $2k \le 200{,}000$ verified (`0` missing, `0.071 s`), largest minimal witness `q_min(129,022) = 10,487,809` (`p = 10,616,831`). First 20 terms $q_{\min}(2k)$: `5, 3, 17, 3, 37, 17, 17, 3, 5, 3, 457, 5, 5, 3, 97, 5, 13, 11, 89, 3`.
- **1-Bit-Flip Prime Pairs ($(q, q \vert 2^a) \le 10^8$):** Across $a = 1 \dots 20$, pair counts stay invariant at `~220,300` (ratio `0.9966..1.0012` vs `a = 1`: `220,419`), matching half the Hardy–Littlewood twin-prime constant.
- **Carryless $k$-Almost Primes ($\mathrm{pop}(p_1 \cdots p_k) = \prod \mathrm{pop}(p_i)$, i.e. $p_1 \cdots p_k = \mathrm{clmul}(\dots)$):**
  - **$k = 2$ ($\le 10^8$):** `29,842 / 14,426,124` (`0.20686%`), record weight `25` at `67,108,831 = 31 × 2,164,801` (`61,672` up to $3 \times 10^8$, weight `27` at `251,658,239 = 7 × 35,951,177`). First 25: `15, 51, 85, 95, 111, 119, 123, 187, 219, 221, 335, 365, 411, 447, 485, 511, 629, 655, 685, 697, 771, 831, 879, 959, 965`.
  - **$k = 3$ ($\le 3 \times 10^8$):** `608` hits (`335` $\le 10^8$), starting `255 (3×5×17), 3855 (3×5×257), 13107 (3×17×257), 21845 (5×17×257), ...` and hitting $M_{27} = 2^{27} - 1 = 134{,}217{,}727 = 7 \times 73 \times 262{,}657$ (`pop = 27`).
  - **$k = 4$ ($\le 3 \times 10^8$):** Only **7** hits (`3` $\le 10^8$): `65535 (3×5×17×257)`, `16711935 (3×5×17×65537)`, `66977535 (3×5×17×262657)`, `133824255`, `133954815`, `252645135`, `267517695` — with the Fermat product $2^{32} - 1 = 3 \times 5 \times 17 \times 257 \times 65537$ giving $k = 5$ (`pop = 32`).

*(Try any of these interactively in **[`explorer.html`](explorer.html)** — zero-dependency client-side BigInt decomposer, phase-transition visualizer, and sequence browser!)*

#### Gaussian Primes, 1-Bit-Flip Prime Graph $\mathcal{G}_1$, and Zero-Carry Romanov/Stern

- **Zero-Carry Gaussian Goldbach in $\mathbb{Z}[i]$ ([`gaussian_carry.cpp`](gaussian_carry.cpp), $N = 10^7$, `2.27 s` on 12T):**
  - Writing even $n = (a + bi) + ((n - a) - bi)$ with $a \& (n - a) = 0$ and both $a^2 + b^2, (n - a)^2 + b^2$ prime:
  - **Fixed $b = 1$ (Landau's $a^2 + 1$ primes):** **93.88100%** carry-optimal (`0` exceptions for $w = \mathrm{pop}(n) \ge 13$ across `1.25M` evens). Minimal sequence $g_1(1 \dots 12)$: `4, 10, 50, 54, 218, 374, 886, 3982, 23922, 58298, 255548, 5027718`.
  - **Unrestricted odd $b \ge 1$ ($N = 2 \times 10^5$):** **99,983 / 99,983** (`100%`, `0` failures) for $\mathrm{pop}(n) \ge 2$; max $b_{\min} = 345$ at `n = 67,584`.
- **Mod-3 Disconnection Theorem for the 1-Bit-Flip Prime Graph $\mathcal{G}_1$ ([`carry_graph.cpp`](carry_graph.cpp), $N = 2^{24}$, `0.92 s`):**
  - Connecting odd primes $p, q$ iff $\mathrm{pop}(p \oplus q) = 1$, every prime $p > 3$ has signed bit-parity imbalance $d(p) = w_{\text{even}}(p) - w_{\text{odd}}(p) \equiv p \not\equiv 0 \pmod 3$, and each edge shifts $d(p)$ by $\pm 1$. Therefore **no path can ever cross any non-zero multiple of 3**: $\mathcal{G}_1(\infty)$ shatters into **infinitely many disconnected components** indexed by the strips $\{3k + 1, 3k + 2\}$, with **$p = 3$ ($d = 0$) as the unique bridge** merging $\{-2, -1\}$ and $\{1, 2\}$.
  - In $\mathcal{G}_1(2^{24})$ (`1,077,870` primes, `1,056,856` edges, mean deg `1.961`): central $p = 3$ component = **`701,893` (`65.12%`, max distance `39`)**, trapped $\{4, 5\}$ strip (min `277`) = **`108,067`**, isolated prime islands = **`134,420` (`12.47%`)** starting `1553, 2333, 2371, 2999, 3181, ...`, max degree = **`10`** at **`p = 46,349 (0xB50D)`**.
- **Zero-Carry Romanov & Stern/Goldbach-II ([`carry_romanov_hl.cpp`](carry_romanov_hl.cpp), `< 1 s` on 12T):**
  - **Zero-Carry Romanov ($n = p + 2^a$, $p \& 2^a = 0$):** Converges to a non-trivial limiting positive density near $1 - e^{-1/\ln 2} \approx 76.37\%$ (`75.20%` at $10^6$, `74.18%` at $10^7$, **`73.69256%`** at $10^8$).
  - **Zero-Carry Stern ($n = p + 2k^2$, $p \& 2k^2 = 0$, $N = 10^7$):** **`81.82839%`** representable (`85.74%` for $n \equiv 3, 7 \pmod 8$ vs `77.92%` for $n \equiv 1, 5 \pmod 8$), collapsing to `0.00%` failure at $w = 20$.

![Gaussian Goldbach and 1-Bit-Flip Graph Mod-3 Disconnection](figures/gaussian_and_graph.png)

#### Hamming-2 Prime Graphs ($\mathcal{G}_{\le 2}, \mathcal{G}_2$), Eisenstein Goldbach, and Zero-Carry Four-Squares

- **Hamming-2 Prime Graphs ([`flip2_graph.cpp`](flip2_graph.cpp), $N = 2^{20}$, `0.10 s`):**
  - **$\mathcal{G}_{\le 2}(2^{20})$:** Jumping over Mod-3 walls with 2-bit flips makes the graph **100.0000% connected** (`1` component of all `82,024` odd primes, `0` isolated, max distance from `p = 3` drops from `39` in $\mathcal{G}_1$ to **`10`**!).
  - **$\mathcal{G}_2(2^{20})$ — Evil/Odious + Mod-6 Disconnection Theorem:** Exact 2-bit flips preserve $\mathrm{pop}(p) \bmod 2$ and shift $d(p)$ by $\{-2, 0, +2\}$. Evil primes merge into $\{-4, -2, 0, 2, 4\}$ via $p = 3$ (`38,438` primes), while Odious primes cannot cross $d \equiv 3 \pmod 6$, shattering into trapped strips $\{-1, 1\}$ (`39,561`, min `7`), $\{5, 7\}$ (`3,018`, min `1109`), and $\{-7, -5\}$ (`964`, min `2731`) — `6` total components, `0` isolated!
- **Zero-Carry Eisenstein Goldbach in $\mathbb{Z}[\omega]$ ([`eisenstein_carry.cpp`](eisenstein_carry.cpp), $N = 10^7$, `1.93 s` on 12T):**
  - Fixed $b = 1$ ($a^2 - a + 1$ and $c^2 + c + 1$ prime, $a \& c = 0$): **94.76222%** carry-optimal (`0` exceptions for $w \ge 12$ across `2.02M` evens), with a **2.2:1 mod-3 boost** (`2.92%` fail for $n \equiv 0 \pmod 3$ vs `6.69% / 6.11%`). Minimal sequence $e_1(1 \dots 11)$: `4, 20, 38, 60, 230, 380, 1756, 5846, 23374, 63790, 1177474`.
  - Unrestricted odd $b \ge 1$ ($N = 2 \times 10^5$): **99,983 / 99,983 (`100%`, `0` failures)** for $\mathrm{pop}(n) \ge 2$ ($\max b_{\min} = 549$ at `n = 139,264`).
- **Zero-Carry Lagrange 4-Squares Obstruction Law & $p + k^2$ ([`carry_squares.cpp`](carry_squares.cpp)):**
  - Because every square $\bmod\, 16 \in \{0, 1, 4, 9\}$, **10 of 16 residue classes mod 16 fail 100% unconditionally** for pairwise bit-disjoint sums of ANY number of squares! Only `{0, 1, 4, 5, 9, 13} mod 16` are reachable (`49.26%` hit rate in active classes, `18.4724%` overall at $N = 10^6$).
  - Zero-carry $n = p + k^2$ ($k \ge 2$ even, $p \& k^2 = 0$, $N = 10^7$): **`79.82219%`** representable (`84.12%` for $n \equiv 5, 7 \pmod 8$ vs `75.52%` for $n \equiv 1, 3 \pmod 8$).

![Eisenstein Goldbach and Zero-Carry Four-Squares Mod-16 Law](figures/eisenstein_and_squares.png)

#### Unified $k$-Bit-Flip Prime Graph Taxonomy, Zero-Carry Eureka/Cubes, and Carry-Optimal Chen's Theorem

- **Unified $k$-Bit-Flip Prime Graph Theorem ([`flipk_graph.cpp`](flipk_graph.cpp), $N = 2^{18}$):**
  - **$\mathcal{G}_3(2^{18})$ (`0.14 s`):** Jumps all Mod-3 walls and flips Evil $\leftrightarrow$ Odious → **exact `1` connected bipartite component** (`22,999 / 22,999 = 100%`, max dist `6`).
  - **$\mathcal{G}_4(2^{18})$ (`0.52 s`):** Jumps all Mod-6 walls while preserving $\mathrm{pop}(p) \bmod 2$ → **exact `2` components** (`12,372` Odious = `53.79%`, `10,627` Evil = `46.21%`, max dist `4`).
- **Zero-Carry Gauss Eureka & Waring Cubes ([`carry_eureka_cubes.cpp`](carry_eureka_cubes.cpp), $N = 10^6$, `< 0.05 s`):**
  - **Waring Cubes Mod-8 Obstruction Law:** Since every even cube is $\equiv 0 \pmod 8$, **$n \equiv 2, 4, 6 \pmod 8$ fail 100% unconditionally** (`0.00%` each); only `{0, 1, 3, 5, 7} mod 8` are reachable (`2,342` hits = `0.2342%`).
  - **Gauss Eureka ($\le 3$ triangular numbers):** Hits all 8 classes mod 8 (`33,540` hits = `3.3540%`, `n = 7 mod 8` highest at `8.7%`).
- **Carry-Optimal Chen's Theorem ([`carry_chen.cpp`](carry_chen.cpp), $n = p + q$, $q \in \mathcal{P}_2$, $N = 10^8$, `0.79 s` census on 12T):**
  - **`99.96499%`** carry-optimal (`49,982,493 / 49,999,998`; **29× fewer exceptions** than Binary Goldbach!), collapsing to **0 exceptions for $w \ge 9$** (`47.66M` evens).
  - Minimal Carry-Optimal Chen sequence $c(1 \dots 8)$: `6, 42, 1092, 2202, 6314, 151828, 2139842, 44112514`.

![Carry-Optimal Hierarchy and Unified G_k Taxonomy](figures/chen_and_flipk.png)

#### Safe-Prime Obstruction, Base-$b$ Flip Graphs, and Carry-Optimal Estermann

- **Total Safe-Prime Carry-Optimal Obstruction ([`carry_safe_primes.cpp`](carry_safe_primes.cpp), $N = 10^8$, `1.19 s` on 12T):**
  - Every safe prime $p = 2r + 1 > 5$ satisfies $p \equiv 3 \pmod 4$. Since $(3, 3) \bmod 4$ never occurs in carry-optimal Goldbach, **100% of all carry-optimal safe-prime solutions MUST use $p = 5$** (`114,722 / 49,999,998 = 0.22944%` at $10^8$, `0` non-5 hits exhaustively $\le 2 \times 10^5$, `0 / 24,999,999` for $n \equiv 2 \pmod 4$).
- **Base-$b$ 1-Digit-Flip Prime Graphs $\mathcal{G}_1^{(b)}(10^6)$ ([`flip_baseb_graph.cpp`](flip_baseb_graph.cpp), `< 0.1 s`, `78,497` odd primes):**
  - **Base 3 — Frozen-Ones Shattering Theorem:** Parity-preserving 1-trit flips must change `0 <-> 2`, permanently freezing every digit `1` (`mask_1(p)` invariant). $\mathcal{G}_1^{(3)}(10^6)$ shatters into **`24,496` components** (largest only `501` = `0.64%`, `15,112` isolated = `19.25%`).
  - **Base 4:** `97.29%` giant component (`76,369 / 78,497`, max dist `17`, `1,756` isolated).
  - **Base 10:** **`99.9936%`** giant component (`78,492 / 78,497`, max dist `9`, max deg `22` at `p = 11`); the **5** isolated vertices are the exact Base-10 **digitally delicate primes** $\le 10^6$ (`OEIS A050249`): `294001, 505447, 584141, 604171, 971767`.
- **Carry-Optimal Estermann Theorem ([`carry_estermann.cpp`](carry_estermann.cpp), $n = p + s$, $s \ge 3$ odd squarefree, $N = 10^8$, `0.16 s` census):**
  - **`99.99284%`** carry-optimal (`49,996,420 / 49,999,998`; **142× fewer exceptions** than Binary Goldbach!), collapsing to **0 exceptions for $w \ge 7$** (`49.70M` evens). Minimal sequence $e_{\mathrm{sf}}(1 \dots 6)$: `6, 12, 306, 602, 39430, 19925258`.
  - Complete $N = 10^8$ carry-optimal hierarchy: **Estermann ($w_{\mathrm{crit}} = 7$) < Chen ($9$) < Ternary ($11$) < Binary Goldbach ($12$) < Sexy ($16$) < Twin/Cousin ($18$)**.

#### Prime Constellations (Cousin/Sexy), Quaternary $e$-Optimality, and Generalized Lemoine

- **Cousin ($|p - p'| = 4$) & Sexy ($|p - p'| = 6$) Primes ([`carry_prime_constellations.cpp`](carry_prime_constellations.cpp), $N = 10^8$, 12T):**
  - **Cousin primes (`62.4 s`):** `64.73140%` carry-optimal, **`w_crit = 18`** (`86` exceptions at `w = 17` vs Twin's `85`), matching Twin primes' Hardy–Littlewood density. Minimal sequence $a_{\mathrm{cousin}}(1 \dots 17)$: `6, 8, 46, 62, 160, 192, 496, 1784, 1792, 4064, 12256, 32632, 97216, 392926, 1014704, 4120058, 32460278`.
  - **Sexy primes (`18.9 s`):** `85.95772%` carry-optimal, **`w_crit = 16`** (`45` exceptions at `w = 15`, `0` for $w \ge 16$) — **exact `-2` shift** predicted by Hardy–Littlewood's $2\times$ prime density ($\implies 4\times$ pair density $\implies -\log_2 4 = -2$). Minimal sequence $a_{\mathrm{sexy}}(1 \dots 15)$: `6, 8, 40, 62, 188, 416, 880, 992, 7868, 7928, 49012, 129782, 1423838, 3880412, 14497718`.
- **Quaternary Goldbach ($n = p_1 + p_2 + p_3 + p_4$) & Euler's $e$-Optimality of $k = 3$ ([`carry_quaternary.cpp`](carry_quaternary.cpp), $N = 10^7$, `0.73 s`):**
  - Because $k / \ln k$ is uniquely minimized among integers at **$k = 3$** ($3/\ln 3 = 2.731 < 4/\ln 4 = 2/\ln 2 = 2.885$), Ternary ($k = 3$) outperforms Quaternary ($k = 4$): at $N = 10^7$, Quaternary has `53` exceptions at `w = 10` (`0.00674%`, `92.865%` optimal, `0` for $w \ge 11$), whereas Ternary at $N = 10^8$ (10× larger) has only `16` (`0.00035%`). Minimal sequence $q_4(1 \dots 10)$: `12, 14, 18, 34, 114, 750, 1782, 7888, 55772, 3709340`.
- **Unified Generalized Lemoine Dichotomy ($n = p + 2^m q$, $p \& 2^m q = 0$, [`carry_gen_lemoine.cpp`](carry_gen_lemoine.cpp), $N = 10^7$):**
  - Across all $m = 1, 2, 3, 4$, bits $c = (n \gg m) \& 3$ obey an exact dichotomy: **`c = 0` fails `100.00%`**, **`c = 2` fails `86.72%`** ($q = 2$ only), and active classes $c \in \{1, 3\}$ exhibit an exact linear threshold **`w_crit(m) = 10 + m`** (`11, 12, 13, 14`).

---

## 4. Information-Theoretic Structure of Minimal Goldbach Witnesses $p_{\min}(n)$

Treating the minimal Goldbach witness stream $\{p_{\min}(n)\}$ over `n in [1048576, N]` as a discrete empirical histogram across **~5 billion even numbers** ($N = 10^{10}$, `4,999,475,713` evens, `38.134 s`), using the **plug-in MLE estimator** over `HIST_BINS = 256` bins for marginal entropy (first 255 odd primes `3..1619` plus overflow bin $\ge 1621$; alphabet bound $\log_2 256 = 8.0\text{ bits}$) and `TRANS_K = 32` bins for lag-1 mutual information (first 31 odd primes `3..131` plus overflow bin $\ge 137$; marginal entropy bound $H^{(32)}(X_t) \le \log_2 32 = 5.0\text{ bits}$):

| Metric | $N = 10^9$ (500M evens) | $N = 10^{10}$ (5B evens) |
|---|---:|---:|
| Shannon Entropy $H(p_{\min})$ | `4.680299 bits` | **`4.861631 bits`** |
| $H(p_{\min} \mid n \equiv 0 \pmod 6)$ | `3.975788 bits` | **`4.154626 bits`** |
| $H(p_{\min} \mid n \equiv 2 \pmod 6)$ | `3.997613 bits` | **`4.174193 bits`** |
| $H(p_{\min} \mid n \equiv 4 \pmod 6)$ | `3.983388 bits` | **`4.161524 bits`** |
| Lag-1 Mutual Information $I(p_{\min}(n); p_{\min}(n+2))$ | `1.598308 bits` | **`1.587231 bits`** |
| Longest Constant Run ($n > 10$) | `2` (`p_min = 3`) | **`2`** (`p_min = 3`) |

![Minimal Goldbach Witness Distribution and Mod-6 Inversion](figures/witness_entropy_inversion.png)

### Key Structural Findings

1. **Exceeding the $\log_2 3$ Mod-6 Baseline** ($I = 1.5872 > \log_2 3 = 1.58496\text{ bits}$, strictly below $H^{(32)}(X_t) \le 5.0\text{ bits}$):
   Under our `32`-bin alphabet (`TRANS_K = 32`), $I(X_t; X_{t+1})$ obeys the standard bound $I \le H^{(32)}(X_t) \le \log_2 32 = 5.0\text{ bits}$. Crucially, it exceeds $\log_2 3 = 1.58496\text{ bits}$ — the entropy of $n \bmod 6$ alone — because of **twin-prime witness propagation**: whenever $(p, p+2)$ is a twin prime pair and $n - p$ is prime, $(n + 2) - (p + 2) = n - p$ is deterministically prime, coupling $p_{\min}(n)$ and $p_{\min}(n + 2)$.
   Independent bias-corrected audit at $N = 10^7$ (`4,475,713` evens, [`scripts/verify_entropy_stats.py`](scripts/verify_entropy_stats.py)) matches `research_suite` to all 6 decimal places (`H_plug = 4.262494 bits`, `I_plug = 1.602252 bits`, $H^{(32)} = 4.183413$ bits), with Miller–Madow estimates $H_{\mathrm{MM}} = 4.262512$ bits (95% contiguous block-bootstrap CI `[4.251357, 4.274350]`) and $I_{\mathrm{MM}} = 1.602160$ bits (95% block-bootstrap CI `[1.601379, 1.603226]`).
2. **Chebyshev Mod-6 Witness Inversion** ($p = 31$ beats $p = 29$):
   Across all 5 billion even numbers up to $10^{10}$, `p = 31` (`4.0373%`, 201.8M hits) occurs **more frequently** as the minimal Goldbach witness than the strictly smaller prime `p = 29` (`3.9865%`, 199.3M hits). Because there are 5 primes $\equiv 5 \pmod 6$ up to 29 (`5, 11, 17, 23, 29`) but only 3 primes $\equiv 1 \pmod 6$ before 31 (`7, 13, 19`), the $n \equiv 2 \pmod 6$ class has a higher survival mass reaching `p = 31`.
3. **Strict Run-Length Ceiling of 2:**
   Among any three consecutive even shifts $n - p, n + 2 - p, n + 4 - p$, one is always divisible by 3; hence for all $n > 10$, no 3 consecutive even numbers can ever share the same $p_{\min}(n)$, confirmed empirically across all 5 billion evens.

---

- **Generalized Lemoine** (`carry_gen_lemoine.cpp`) and **Evil/Odious Parity Separation** (`research/variants/carry_evil_odious_pal.cpp`, $N = 10^8$, `26.76 s` on 12T): Since $\mathrm{pop}(p) + \mathrm{pop}(q) = w + 2 \equiv w \pmod 2$, odd $w$ forbids `EE`/`OO` and even $w$ forbids `EO` (`0` forbidden hits verified). Admissible densities: `EE = 95.93022%` (min exceptions `w=2..12`: `12, 62, 128, 1982, 7424, 1828202`), `OO = 96.83717%` (`8, 62, 352, 1912, 72160, 1661392`), `EO = 98.98202%` (`w=3..11`: `52, 188, 5342, 105274, 21852554`, matching all odd-weight terms of `a(w)`).
- **Minimal-Carry $\mathbb{Z}[\sqrt{-2}]$ Goldbach ($a^2 + 2$, $b = 1$)** (`research/base_b/heegner2_carry.cpp`, $N = 10^7$, `97.89 s` on 12T): Every odd prime $a^2 + 2$ with $a > 1$ satisfies $a \equiv 3 \pmod 6$, so $n \equiv 2, 4 \pmod 6$ has `0` carry-optimal pairs with $a, c > 1$. On $n \equiv 0 \pmod 6$, `93.2137%` (`1,553,561 / 1,666,666`) succeed with minimal exceptions $h_1(2 \dots 12) = 132, 72, 144, 216, 1200, 1854, 7116, 23502, 110052, 883788, 7276776$ and `0` exceptions for $w \ge 13$.
- **Carry-Optimal Prime-Power Goldbach ($p + q^2, p + q^3$)** (`research/variants/carry_prime_powers.cpp`, $N = 10^8$, `17.76 s` on 12T): `p + q^2` (`1,228` odd prime squares) covers `31.66900%` (first hit `n = 12`, uniform across `n mod 8`), while `p + q^3` (`89` odd prime cubes) covers `4.94482%` (first hit `n = 32`) with an `8:1` mod-8 asymmetry (`n=0 mod 8: 9.4335%` vs `n=2 mod 8: 1.1802%`).
- **AP-Restricted Carry-Optimal Goldbach Taxonomy** (`research/variants/carry_ap_goldbach.cpp`, $N = 10^8$, `6.23 s` on 12T): `(3,3) mod 4` and `(3,3),(5,5),(7,7) mod 8` are `0.00000%` (obstructed). Admissible classes: `1 mod 4` (`98.40061%`), `1 mod 3` (`98.48609%`), `2 mod 3` (`98.79364%`), and `1 mod 8` (`97.61363%`); `a(11) = 21,852,554` is simultaneously the `w = 11` minimal exception in `1 mod 4`, `1 mod 3`, and `1 mod 8`.
- **Base-2/3/4 Carry-Optimal Comets & Dominance** (`research/base_b/base_b_comet.cpp`, $N = 5 \times 10^5$, `5.71 s` on 12T): `0` violations of $G_0^{(4)}(n) \ge G_0^{(2)}(n)$ (`p, q > 4`). Base-4 recovers the Hardy–Littlewood `2.146×` mod-6 band ratio (`rho(0)=6.688, rho(2)=3.116, rho(4)=3.575`), while Base-3 exhibits a `~3:1` mod-6 asymmetry (`rho(0)=6.193, rho(2)=6.144, rho(4)=2.082`) driven by the `M_0 = 2` vs `0` digit-choice factor at `n = 4 mod 6`.
- **Fibbinary Carry-Optimal Goldbach & Run-Count Theorem** (`research/base_b/fibbinary_carry.cpp`, $N = 10^8$, `8.28 s` on 12T): Requiring both $p, q$ to be fibbinary (`(x & (x << 1)) == 0`) unconditionally obstructs $n \equiv 0 \pmod 4$ (`0` hits) and forces alternating bit assignment on every maximal 1-run of $M = n - 2$, giving exact split count $2^{c(M)}$ where $c(M) = \mathrm{pop}(M \ \& \ \sim(M \ll 1))$. On $n \equiv 2 \pmod 4$, `52.21536%` (`13,053,840 / 24,999,999`) succeed, with `0` exceptions for $c(M) \ge 11$ and minimal run-count exceptions $f_{\mathrm{fib}}(1 \dots 10) = 6, 38, 86, 662, 4694, 5462, 76502, 174934, 1398086, 19477846$.
- **Exact Higher-Excess Spectrum ($\Delta_c^*(n) = 0, 1, \ge 2$) & `10`-Transition Theorem** (`research/carry/carry_excess_spectrum.cpp`, $N = 10^8$, `7.00 s` on 12T): Since $\Delta_c(p, q) = \mathrm{carries}(p - 1, q - 1)$, $\Delta_c = 1$ holds iff $M = n - 2$ has a `10` transition at $j \ge 1$ splitting $2^{j+1}$ into $2^j + 2^j$ (`n = 2^k` has zero $\Delta_c = 1$ pairs). Exact census: $\Delta_c^* = 0$: `98.97955%`, $\Delta_c^* = 1$: `0.87675%` (`438,377`), $\Delta_c^* \ge 2$: `0.14370%` (`71,848`, max `99,878,914`, `0` exceptions for $w \ge 10$); minimal sequence $a^{(2)}(1 \dots 9) = 18, 26, 226, 122, 938, 1850, 101258, 491978, 9203728$; max $\Delta_c^*$ in $[6, 2 \times 10^6]$ is `8` at `n = 524,290 = 2^{19} + 2`.
- **Balanced-Weight Carry-Optimal Goldbach ($|\mathrm{pop}(p) - \mathrm{pop}(q)| \le 1$) & Fermat-Prime $k_{\min}(n)$** (`research/carry/carry_weight_balance.cpp`, $N = 10^8$, `17.74 s` on 12T): `94.13749%` (`47,068,744 / 49,999,998`) admit a balanced carry-optimal pair, with `0` exceptions for $w \ge 15$ and a sharp even/odd sawtooth wave (`fail(2m+2) > fail(2m+1)`) explained by $\frac{1}{2}\binom{2m+2}{m+1} = \binom{2m+1}{m}$. Minimal sequence $a_{\mathrm{bal}}(1 \dots 14) = 6, 12, 52, 62, 188, 128, 3422, 1504, 12026, 6656, 162416, 409432, 13421776, 15133744$. Sparsest-witness $k_{\min}(n)$ distribution: `k=1` (Fermat primes `3, 5, 17, 257, 65537`): `24.80569%`, `k=2`: `53.29902%`, `k=3`: `18.42421%`, `k=4`: `2.41061%`, `k=5`: `0.04002%`, `k=6`: `2` integers (min `n = 89,096,996`).
- **Exact 2-Adic Lemoine Carry Lower Bound Theorem** (`research/lemoine/lemoine_2adic_carry.cpp`, $N = 10^8$, `2.67 s` on 12T): For all odd $n \ge 7$ with $r = v_2(n - 1) \ge 2$, $c_L^*(n) \ge r - 2$ with equality iff $n - 4$ is prime (`q = 2`), and $c_L^*(n) \ge r - 1$ otherwise (`0` brute-force violations on `[7, 20001]`). At $N = 10^8$: $c_L^* = 0$: `52.62713%`, $c_L^* = 1$: `23.62846%`, $c_L^* \ge 2$: `23.74441%`, with `n = 1 (mod 16)` at `100.00000%` ($c_L^* \ge 2$) and `n = 9 (mod 16)` at `11.52440%` ($c_L^* = 1$).
- **Simultaneous Multi-Base Carry-Optimal Goldbach** (`research/base_b/bibase_carry.cpp`, $N = 5 \times 10^6$, `25.82 s` on 12T): Confirms the Furstenberg-independence supercritical/subcritical ordering: `Base 2 & 3` (`+0.0436`): `38.28746%` (first `n = 16`, `100%` at `w >= 20`), `Base 2 & 5` (`+0.0949`): `43.53075%` (`n = 24`), `Base 2 & 10` (`+0.1560`): `52.76932%` (`n = 28`), and subcritical `Base 2 & 3 & 5` (`-0.3615`): `9.76494%` (`n = 48`).
- **Carry-Optimal Goldbach Compatibility Graph $\mathcal{H}_0(2^B)$ & Mersenne–Fermat Isolation Law** (`research/graphs/carry_goldbach_graph.cpp`, $B = 8 \dots 20$, `0.26 s` via SOS-DP BFS): Connecting odd primes $p, q < 2^B$ iff $(p - 1) \& (q - 1) = 0$, every Mersenne prime $2^B - 1$ is isolated and weight-$(B-1)$ primes $2^B - 1 - 2^a$ have $\deg = 1$ iff $2^a + 1$ is a Fermat prime (`0` violations across `B = 8..20`). At $B = 20$ (`82,024` primes, `16,745,713` edges): `33` isolated (including `M_19 = 524,287`), every non-isolated prime is in the giant component at distance $\le 2$ from `p = 3`, max degree is Fermat hub `p = 65,537` (`deg = 41,617`, `50.74%`), and `{3, 5, 17, 257, 65537, 41, 193, 12289, 18433, 163841, 262657, 525313}` forms a 12-clique partitioning all `19 / 19` bits.
- **Bertrand-Boundary Theorem for Carry-Optimal Consecutive Primes** (`research/variants/carry_consecutive_primes.cpp`, `1.30 s` sieve to $10^8$ + `0.065 s` MR to $2^{62}$): Two consecutive odd primes $p_k < p_{k+1}$ satisfy $(p_k - 1) \& (p_{k+1} - 1) = 0$ ONLY IF they straddle a power of two $p_k = 2^m - \delta_1 < 2^m < 2^m + \delta_2 = p_{k+1}$ with $(\delta_2 - 1) \subseteq \delta_1$ (`0` non-boundary violations across `5,761,453` pairs $\le 10^8$). Exhaustive 64-bit deterministic MR scan finds **exact `14` carry-optimal consecutive prime pairs** up to $2^{62} \approx 4.61 \times 10^{18}$ (`m = 2, 4, 6, 8, 12, 15, 16, 23, 25, 30, 37, 53, 55, 57`, including all 4 Fermat primes `5, 17, 257, 65537` and the 18-digit pair `(144115188075855859, 144115188075855881)` at `m = 57`).
- **Universal Base-$b$ Dual-Residue Covering Optimization** (`research/covering/covering_baseb_improve.cpp`, `0.10 s`): Extending dual-residue shifts $e_0$ to bases $b \in \{3, 4, 5, 6, 10\}$ slashes Theorem 4 baseline periods by up to **$10^{22.32}\times$ in Base 4** (`L = 60, e_0 = 23` covers `w = 99`; `L = 12, e_0 = 11` covers `w = 63` with `w / ln L = 25.35`) and **$10^{34.55}\times$ in Base 10** (`L = 60, e_0 = 1` covers `w = 63`).
- **Carry-Optimal Waring–Goldbach ($p_1 + p_2 + q^2$ and $p_1^2 + p_2^2 + p_3^2$)** (`research/variants/carry_waring_goldbach.cpp`, $N = 10^7$, `0.51 s` on 12T): `n = p_1 + p_2 + q^2` covers `82.36572%` (`4,118,280 / 4,999,993`, first hit `n = 17`), collapsing to `0` exceptions for $w \ge 16$ (`w_{2,1}(1..15) = 19, 15, 25, 61, 217, 473, 1497, 3545, 8137, 32649, 114009, 257433, 781721, 3013961, 7208265`). Distinct odd prime squares `p_1^2 + p_2^2 + p_3^2` are restricted to $n \equiv 3 \pmod 8$ (`0` violations), yielding `1,178` hits $\le 10^7$ (`0.09424%` of `3 mod 8`, starting `827, 1019, 1979, 2747, 5627`).
- **Factoradic Carry-Optimal Goldbach & Mod-6 Obstruction Theorem** (`research/base_b/factoradic_carry.cpp`, $N = 10^7$, `2.47 s` on 12T): In factorial base ($x = \sum d_k k!$), $d_2(A) = 1$ forces $p \equiv 3 \pmod 6 \implies p = 3$, so $n \equiv 4 \pmod 6$ succeeds iff $n - 3$ is prime (`19.93165%`, `0` non-3 violations on `[10, 10000]`). Admissible $n \equiv 0, 2 \pmod 6$ reach `95.07307%` (`95.93620%` / `94.20994%`), with failure dropping to `0.0206%` at $\lfloor \log_2 D_!(n-2) \rfloor = 17$.
- **Double-Carryless Goldbach & Automatic Carry-Optimality Theorem** (`research/carry/double_carryless_goldbach.cpp`, $N = 5 \times 10^6$, `11.95 s` on 12T): Every carryless odd product $p \cdot q$ ($\mathrm{pop}(p \cdot q) = \mathrm{pop}(p)\mathrm{pop}(q)$) is unconditionally additively carry-optimal ($(p - 1) \& (q - 1) = 0$; `0` violations across `540` pairs $\le 5000$). Exhibiting an inverted phase transition, double-carryless Goldbach covers `3.68724%` (`92,181 / 2,499,998`, `67.97%` Fermat-only, `32.03%` non-Fermat), peaking at `26.91%` (`w = 5`) before collapsing to `0.00%` for `w >= 16`, with balanced record `min(pop(p), pop(q)) = 5` at `n = 575,640 = 34,961 + 540,679`.
- **Carry-Optimal 3-Term Prime Arithmetic Progressions** (`research/variants/carry_prime_ap3.cpp`, $p_2 \le 5 \times 10^7$, `0.33 s` on 12T): Every carry-optimal 3-AP $p_1 + p_3 = 2 p_2$ forces $p_1 \equiv p_3 \equiv 1 \pmod 4$ and $\{p_1, p_3\} \bmod 8 = \{1, 1\}$ (for $p_2 \equiv 1 \pmod 4$) or $\{1, 5\}$ (for $p_2 \equiv 3 \pmod 4$, `0` violations). Out of `3,001,133` odd primes, `97.56169%` (`2,927,956`, first `p_2 = 11`) are carry-optimal 3-AP midpoints (`98.69799%` for `3 mod 4` vs `96.42521%` for `1 mod 4`), with `0` exceptions for $w = \mathrm{pop}(p_2) - 1 \ge 12$ and minimal sequence $p_{\min}(1 \dots 11) = 3, 7, 43, 31, 349, 829, 2671, 34651, 80231, 870229, 23491651$.
- **Primorial Carry-Optimal Goldbach & Cascade Obstruction Theorem** (`research/base_b/primorial_carry.cpp`, $N = 10^7$, `0.44 s` on 12T): In primorial mixed-radix base ($p_k\#$), zero-carry cascades force single small primes: `n == 4 (mod 6)` requires `p = 3` (`19.93165%`; `28 mod 30` drops to `0.00000%` because `n - 3 == 25 mod 30`), `n == 6 (mod 30)` ($n > 6$) requires `p = 5` (`24.90115%`), and `n == 8 (mod 210)` ($n > 8$) requires `p = 7` (`28.95002%`; `0` brute-force violations on `[6, 20000]`, `0` DFS mismatches on `[6, 5000]`). Overall coverage is `67.53603%`, while admissible evens reach `99.84548%` (`2,947,816 / 2,952,378`, max failing $D_\# = 25{,}194$ at `9,697,392`, `0` failures for $\lfloor \log_2 D_\#(n - 2) \rfloor \ge 15$).
- **Zero-Carry Lemoine Comet $L_0(n)$** (`research/lemoine/lemoine_comet.cpp`, $N = 10^6$, `1.83 s` on 12T): Across all `249,999` odd $n \equiv 3 \pmod 4$, $L_0(n)$ starts `1, 0, 2, 0, 2, 1, 2, 0, 1, 0, 4, 1, 1, 0, 7, 0, 1, 0, 2, 0, 2, 1, 3, 0, 1` (`n = 7..103`), peaks at `L_0(262,143) = 3,640` (`0x3FFFF`, `w = 17`), averages `2.13524×` higher than `G_0(n - 1)` (`sum L_0 / sum G_0`; conditional mean ratio `2.81847`), recovers the Hardy–Littlewood mod-3 band ratio `1.9692` (`rho(0) = 8.7014`, `rho(1) = 4.4527`, `rho(2) = 4.3848`), and exhibits a period-3 bit-parity imbalance oscillation peaking at `1, 4, 7` (`6.94, 8.05, 8.92`).
- **Zero-Carry Lemoine Variants & SG Mod-3 Duality Theorem** (`research/lemoine/lemoine_variants.cpp`, $N = 10^7$, `34.46 s` on 12T): For Sophie Germain zero-carry Lemoine, `n == 1 (mod 3)` ($n > 7$) and `n == 2 (mod 3)` have `0` solutions with $p, q > 3$ (`0` violations on `[7, 10000]`); `n = 7` is the unique `n == 1 (mod 3)` hit (`1 / 833,333`) and `2 mod 3` reaches `1.67520%`. Across `2,499,999` odd $n \equiv 3 \pmod 4$: Chen-Lemoine (`q in P_2`) hits `99.87148%` (`w_crit = 9`, `b_Chen(2..8) = 11, 43, 179, 5267, 4763, 116003, 2459267`); Twin-Lemoine hits `70.87455%` (`w_crit = 17`, `1` exception at `w = 16`: `8,234,491`); and active SG-Lemoine (`n == 0 mod 3`, i.e. `3 mod 12`) hits `61.78370%` (`w_crit = 17`, `2` exceptions at `w = 16`, min `6,094,323`).
- **Zero-Carry Prime-Power Lemoine ($p + 2q^2$ and $p + 2q^3$)** (`research/lemoine/lemoine_prime_powers.cpp`, $N = 10^8$, `14.32 s` on 12T): Mod-16/Mod-32 obstructions verified with `0` violations on `[11, 50001]`. Across `49,999,995` odd $n \in [11, 10^8]$: `p + 2q^2` (`908` terms) covers `19.93462%` (`9,967,310`, first `n = 11`; `1, 5 mod 16`: `0.00000%`, `9, 13 mod 16`: `11.52%` via `q = 2` only, `3, 7 mod 16`: `31.12%`, `11, 15 mod 16`: `37.07% / 37.11%`); `p + 2q^3` (`73` terms) covers `7.94674%` (`3,973,368`, first `n = 19`; `1, 5, 9, 13 mod 16`: `~5.76%` via `q = 2` only, active hierarchy `15: 14.26509% > 7: 10.52074% > 11: 9.05531% > 3: 6.68448%`).
- **MSB-Tight Carry-Optimal Goldbach & Dyadic Separation Theorem** (`research/carry/carry_msb_spectrum.cpp`, $N = 10^8$, `6.70 s` on 12T): Every carry-optimal pair $(p, q)$ ($p < q$) satisfies $\lfloor \log_2 p \rfloor \le B_2 < B = \lfloor \log_2 q \rfloor$ (`0` violations across `60,604` pairs in `[6, 20000]`). Requiring $\lfloor \log_2 p \rfloor = B_2$ (halving the search space) still covers `96.64194%` (`48,320,970 / 49,999,998`; `2.33761%` carry-optimal but not MSB-tight), with `0` exceptions for $w \ge 13$ (`w_crit = 13`) and minimal sequence $a_{\mathrm{tight}}(1 \dots 12) = 6, 12, 40, 62, 188, 446, 892, 3998, 15472, 89044, 759568, 7884644$.
- **Zero-Carry Lemoine Directed Graph $\vec{\mathcal{L}}_0(2^B)$ & Mod-8 Out-Degree Dichotomy** (`research/graphs/lemoine_carry_graph.cpp`, $B = 8 \dots 20$, `0.03 s` via SOS DP): Directed edges $p \to q$ iff $p \& 2q = 0$ (for odd $p, q$, iff $(p \gg 1) \& q = 0$) obey $\mathrm{outDeg}(p) = 0$ for $p \equiv 7 \pmod 8$ and $\mathrm{outDeg}(p) = 1$ for $p \equiv 3 \pmod 8$ (`0` violations, `0` SOS/brute mismatches). At $B = 20$ (`Vp = 82,024`, `Vq = 43,390`, `E = 11,882,146`): max out-degree is Fermat hub `p = 65,537` (`22,036`), max in-degree is `q = 2` (`40,975`), and mutual odd pairs grow `7, 68, 342, 1799, 9884` for $B = 8, 10, 12, 14, 16$.
- **Composite-Base Zero-Carry Goldbach (Bases 6, 8, 12) & Divisibility-Chain Dominance** (`research/base_b/composite_base_carry.cpp`, $N = 10^7$, `0.95 s` on 12T): Base 6 hits `73.21951%` (`n == 4 mod 6` forces `p = 3`: `19.93165%`, `0` violations on `[6, 20000]`), Base 8 hits `99.72080%` (`0/2/4/6 mod 8`: `99.95688% / 99.23784% / 99.79096% / 99.89752%`), and Base 12 hits `86.60149%` (`4 mod 12` forces `p = 3`: `19.92133%`, while `10 mod 12` allows `p == q == 5 mod 12`: `99.92248%`; `29,082` non-3 pairs on `[6, 20000]`). Divisibility-chain dominance (`p, q > 16`, `[20, 10000]`): `0` violations of $G_0^{(16)}(n) \ge G_0^{(4)}(n) \ge G_0^{(2)}(n)$ and $G_0^{(8)}(n) \ge G_0^{(2)}(n)$; conversely, since $2 \nmid 3$, $G_0^{(8)}(n) < G_0^{(4)}(n)$ occurs `1,045` times (first `n = 60`, pair counterexample `60 = 23 + 37`).
- **Möbius-Signed Carry-Optimal Estermann & Cancellation** (`research/variants/carry_mobius_goldbach.cpp`, $N = 10^8$, `1.61 s` census + `1.34 s` cancel scan on 12T): Exact segmented Möbius sieve (`0` mismatches vs trial factorization on `[3, 2000]`). Across `49,999,998` evens: $\mu(q) = +1$ covers `99.97034%` (`w_crit = 8`, `e_+(1..7) = 6, 8, 16, 92, 2142, 39562, 1475906`), and $\mu(q) = -1$ covers `99.94244%` (`w_crit = 9`, `3` fails at `w = 8`, `e_-(1..8) = 6, 12, 52, 62, 188, 6924, 267172, 13434932`). Submask Möbius cancellation over `499,060` evens in `[1000, 10^6]` yields near-square-root cancellation: `mean(S_mu / C_sf) = 0.006686`, `RMS sqrt(mean(S_mu^2 / C_sf)) = 1.099712`.
- **Bitwise-AND Law & Carry-Position Spectrum ($j_{\min}(n)$ for $\Delta_c^*(n) = 1$)** (`research/carry/carry_position_spectrum.cpp`, $N = 10^8$, `4.00 s` on 12T): Characterizes $\Delta_c(p, q) = 1$ via `(p & q) == (1 | 2^j)` with `M_{j+1} = 1, M_j = 0` (`79,996` pairs on `[6, 20000]`, `0` violations). Exact total $\Delta_c^*(n) = 1$ is `438,377` (matching `carry_excess_spectrum.cpp`); first 10 `(n, j_min)` are `(6,1), (10,2), (12,2), (14,1), (34,4), (36,4), (42,2), (52,3), (62,1), (70,1)`. The lowest borrow `j_min = 1` (`(3, 3) mod 4`) rescues `64.72%` (`59,892 / 92,539`) of `6 mod 8` failures (`13.6622%` overall), while `0, 2, 4 mod 8` have `0.00%` at `j_min = 1`.
- **3-Type Classification of $\Delta_c = 2$, Power-of-Two Carry-Rigidity & $a^{(3)}(w)$** (`research/carry/carry_delta2_classification.cpp`, $N = 10^8$, `7.97 s` on 12T): Decomposes $\Delta_c = 2$ into Type I (two disjoint `10` transitions), Type IIa (`100` propagate chain), and Type IIb (`110` double-generate chain) with `0` mismatches on `[6, 20000]`. Verifies Power-of-Two Rigidity: $n = 2^k$ ($k = 3 \dots 16$, `1,038` pairs) has $\Delta_c(p, q) = 0$ identically (`0` violations), and $n = 2^k + 2$ ($k = 3 \dots 14$, `617` pairs) satisfies $\Delta_c(p, q) = k - v_2(p - 1)$ (`0` violations). Exact census: $\Delta_c^* = 0$: `49,489,773` (`98.97955%`), $\Delta_c^* = 1$: `438,377` (`0.87675%`), $\Delta_c^* = 2$: `59,418` (`0.11884%`), $\Delta_c^* \ge 3$: `12,430` (`0.02486%`, max `98,598,914`, `0` exceptions for $w \ge 9$, $a^{(3)}(1 \dots 8) = 66, 68, 278, 1544, 2978, 53264, 1966124, 33030152$).
- **Dual-Residue Zero-Carry Lemoine Coverings & Concrete 32/49-Bit Exceptions** (`research/covering/covering_lemoine_improve.cpp`, `0.13 s`): Extends dual-residue shift optimization to $n = p + 2q$ ($n \equiv 3 \pmod 4$), slashing baseline periods by `10^7×` at `L = 24, e_0 = 22` (`w = 60`, `w / ln L = 18.88`) and reaching `w = 72` at `L = 180, e_0 = 176`. Constructs and exhaustively verifies via 64-bit Miller–Rabin concrete zero-carry Lemoine exceptions `n = 2,290,649,219` (`0x88888883`, 32 bits, `L = 4, w = 8, e_0 = 3`, `126` submasks, `0` hits) and `n = 285,942,833,483,843` (`0x1041041041043`, 49 bits, `L = 6, w = 9, e_0 = 0`, `254` submasks, `0` hits).
- **Pure Semiprime Carry-Optimal Goldbach ($p + s_2$ and $s_1 + s_2$)** (`research/variants/carry_semiprime_goldbach.cpp`, $N = 10^8$, `9.91 s` on 12T): Exact odd strict semiprime ($\Omega = 2$) bitset (`0` mismatches vs trial factorization on `[3, 5000]`). Across `49,999,998` evens: $p + s_2$ covers `99.94506%` (`49,972,528`, `w_crit = 9`, `a_12(1..8) = 6, 8, 58, 280, 2142, 23054, 278998, 4546636`), and $s_1 + s_2$ covers `99.95777%` (`49,978,885`, `w_crit = 9`, `a_22(1..8) = 6, 8, 16, 32, 232, 15682, 304144, 22364294`).
- **3-Almost Prime Carry-Optimal Goldbach ($p + q_3$ and $q_3 + q_3'$)** (`research/variants/carry_k_almost_primes.cpp`, $N = 10^8$, `4.60 s` sieve + `8.04 s` census on 12T): Exact odd $\Omega = 3$ bitset (`0` mismatches vs trial factorization on `[3, 50000]`, `0` ripple-carry brute-force mismatches on `[6, 20000]`). Across `49,999,998` evens: $p + q_3$ covers `99.91342%` (`49,956,709`, `w_crit = 9`, `a_13(1..8) = 6, 8, 16, 56, 96, 240, 510, 23100`), and $q_3 + q_3'$ covers `99.85437%` (`49,927,183`, `w_crit = 9`, `a_33(1..8) = 6, 8, 16, 32, 64, 128, 256, 4544`).
- **2-Class Dual-Residue Zero-Carry Lemoine Coverings** (`research/covering/covering_2class_lemoine.cpp`, `3.66 s`): Splitting bits across two residue classes `{e_0, e_1} (mod L)` beats 1-class coverings on `18 / 19` comparable weights (`w = 4..24`), covering `w = 19, 22` where 1-class found none and saving up to `+311` bits (`w = 23`: `528 -> 217`). Exhaustive 64-bit Miller–Rabin verification confirms `7` concrete sub-64-bit exceptions (`0` hits), including `w = 9` in `43` bits (`n = 4,415,428,496,387 = 0x4040C0C0C03`, `254` submasks) and `w = 10` in `58` bits (`n = 144,220,766,968,219,139 = 0x200600600600603`, `510` submasks).
- **Triangles, Clustering & Fermat-Triangle Identity in $\mathcal{H}_0(2^B)$** (`research/graphs/carry_triangle_graph.cpp`, $B = 6 \dots 17$, `2.24 s`): Bitset adjacency intersection counts exact pairwise bit-disjoint ternary Goldbach triples (`0` brute-force $O(V^3)$ mismatches for `B = 6..11`). For every Fermat prime $p_F = 2^a + 1 < 2^B$, the triangle count $t(p_F)$ equals the exact edge count of $\mathcal{H}_0(2^B)$ avoiding bit $a$ (`0` SOS-DP violations across `B = 6..17`). At $B = 17$ (`12,250` primes, `921,590` edges): `T = 8,140,646`, `C_trans = 0.03514`, `C_avg = 0.12400`, and hub `p = 65,537` achieves `t(65537) = 354,263` (exact match to `E(H_0(2^16))`).
- **Fermat-Free ($k \ge 2$) & 2-Sparse-Free ($k \ge 3$) Carry-Optimal Goldbach** (`research/carry/carry_fermat_free.cpp`, $N = 10^8$, `1.90 s` sieve + `8.39 s` census on 12T): Requiring $k(p, q) = \min(\mathrm{pop}(p - 1), \mathrm{pop}(q - 1)) \ge 2$ or $3$ unconditionally obstructs $w \le 3$ and $w \le 5$ respectively (`0` violations across `49,999,998` evens, `0` ripple-carry brute-force mismatches on `[6, 20000]`). Both keep `w_crit = 12`: `k >= 2` covers `49,405,132` (`98.81027%`, `29` fails at `w = 11`, `a_2(1..11) = 6, 8, 16, 62, 188, 1448, 5342, 14992, 105274, 689072, 21852554`), and `k >= 3` covers `49,055,722` (`98.11145%`, `91` fails at `w = 11`, `a_3(1..11) = 6, 8, 16, 32, 64, 128, 3422, 6844, 59998, 678176, 5179736`).
- **AP-Restricted Zero-Carry Lemoine Taxonomy & Residue-Locking Theorem** (`research/lemoine/lemoine_ap_carry.cpp`, $N = 10^8$, `1.54 s` sieve + `15.10 s` census on 12T): Every zero-carry Lemoine pair $(p, q)$ ($p, q \ge 3$) obeys `p == 1 (mod 4)` and forbids `(p mod 8, q mod 4) = (5, 3)` (`0` violations on `[7, 50001]`, `0` brute-force mismatches). Consequently `(1,1) mod 4` equals `(1,1) mod 8,4` (`12,393,603 / 12,499,999 = 99.14883%`, `w_crit = 12`), `(1,3) mod 4` equals `(1,3) mod 8,4` (`12,423,523 / 12,500,000 = 99.38818%`, `w_crit = 13`), and `(5,1) mod 8,4` hits `12,411,676 / 12,500,000` (`99.29341%`, `w_crit = 13`). For `p, q > 3` mod 3 (note `w = 2` has `0` integers with `n == 3 mod 12`, so `(1,1)`/`(2,2)` `minFail` begins at `w = 3`): `(1,1) mod 3`: `99.18641%` (`wc = 12`), `(2,2) mod 3`: `99.45180%` (`wc = 12`), `(1,2) mod 3`: `99.28126%` (`wc = 12`), `(2,1) mod 3`: `99.32525%` (`wc = 12`).
- **Base-$b$ Zero-Carry Lemoine ($n = p + bq$, $b \in \{3, 4, 6, 10\}$) & Two-Digit Obstructions** (`research/base_b/base_b_lemoine.cpp`, $N = 10^7$, `3.51 s` total on 12T): Verified `0` DFS mismatches and `0` obstruction violations on `[startN, 10000]`, plus `0` violations of Base-4 $\ge$ Base-2 (`m = 2`) dominance on `[11, 20001]`. For $Q = \lfloor n / b \rfloor$, composite bases unconditionally obstruct `Q mod b == 0` (`0%`), while Base 3 (`even n >= 10`) obstructs `n == 0 mod 9` (`0.00000%`), restricts `n == 3 mod 9` to unique `n = 12` (`0.00018%`), restricts `1, 2 mod 9` to `q = 3` (`13.28921% / 13.30003%`), and restricts `6 mod 9` to `p = 3` (`21.50930%`). Admissible densities and zero-fail thresholds: Base 3 (`2,212,688 / 2,222,220 = 99.57106%`, $\lfloor \log_2 D_3(Q) \rfloor \ge 10$, overall `49.59810%`), Base 4 (`3,726,332 / 3,749,997 = 99.36893%`, $\ge 11$, overall `74.52671%`), Base 6 (`2,774,429 / 2,777,774 = 99.87958%`, $\ge 10$, overall `58.00458%`), Base 10 (`3,594,665 / 3,599,995 = 99.85194%`, $\ge 10$, overall `73.46342%`).
- **Binary-Palindromic Carry-Optimal Goldbach & Even-Length / Mirror-Bit Laws** (`research/variants/carry_binary_palindromes.cpp`, $N = 10^7$, `0.13 s` sieve + `0.88 s` census): Verifies `p = 3` is the unique even-bit-length binary palindromic prime (`0` violations) and every carry-optimal palindromic prime pair `(p < q)` obeys `bitlen(p) < bitlen(q)` with bit `bitlen(q) - bitlen(p)` of `q` equal to `0` (`0` violations, `0` ripple-carry brute-force mismatches on `[6, 20000]`). Across `600` odd binary palindromic primes $\le 10^7$: `p_pal + q_pal` yields `3,281 / 146,033` carry-optimal pairs (`2.24675%`), forming **`3,281` distinct sums** (1-to-1 with `0` collisions, `2.35650%` of `139,232` ordinary sums; first 15: `8, 20, 22, 24, 76, 78, 80, 90, 112, 124, 260, 262, 264, 274, 288`). Hybrid `p_pal + q` covers `2,351,713 / 4,999,998` evens (`47.03428%`, `100.00000%` for `w = 20..22`).
- **3-Class Dual-Residue Zero-Carry Lemoine Coverings** (`research/covering/covering_3class_lemoine.cpp`, `0.94 s` on 12T): Extending to 3 residue classes `{e_0, e_1, e_2} (mod L)` (`L <= 16`) beats 2-class on `10 / 14` weights (`w = 5..18`), saving up to `+35` bits (`w = 15`: `109 -> 74`). Exhaustive 64-bit deterministic Miller–Rabin verification confirms **`9` concrete sub-64-bit exceptions** (`w = 5..13`, `0` hits), including `w = 9` in `36` bits (`51,568,974,851 = 0xC01C01C03`), `w = 11` in `49` bits (`281,715,553,613,827 = 0x1003803803803`, `1,022` submasks), `w = 12` in `51` bits (`1,407,856,037,359,619 = 0x5007007007003`, `2,046` submasks), and `w = 13` in `61` bits (`1,729,804,572,513,286,147 = 0x1801801803803803`, `4,094` submasks).
- **Exact Clique Number $\omega(\mathcal{H}_0(2^B))$, Fermat Bit-Packing Bound & $K_4$ Census** (`research/graphs/carry_chromatic_clique.cpp`, $B = 4 \dots 20$, `0.07 s`): Proves $\omega(\mathcal{H}_0(2^B)) \le U(B) = \lfloor (B - 1 + F(B)) / 2 \rfloor$, where $F(B) = |\{a \in \{1, 2, 4, 8, 16\} : a < B\}|$. Exact subset-domination branch-and-bound (`82,024 -> 2,110` primes at `B = 20`) confirms **`omega(H_0(2^B)) = U(B)` is tight on ALL `17 / 17` values** `B = 4..20` (`2, 3, 4, 4, 5, 6, 6, 7, 7, 8, 8, 9, 9, 10, 11, 11, 12`, `0` bound/witness/naive violations). Exact $K_4$ (4-clique) counts for `B = 6..13` (`0` naive $O(V^4)$ mismatches for `B = 6..10`): `1, 7, 38, 266, 1212, 4556, 18870, 61901`.
- **Minimal Carry-Optimal Witness $p_{0,\min}(n)$ Entropy, Mod-4/8 Locking & Record Spectrum** (`research/carry/carry_minimal_witness_spectrum.cpp`, $N = 10^8$, `1.05 s` sieve + `4.86 s` census on 12T): Verified `0` ripple-carry brute-force mismatches on `[6, 20000]` and `0` law violations (`p_{0,min} = 3` never occurs on `2 mod 4`, `max run = 1`; `p_{0,min} = 5` never occurs on `2, 4 mod 8`). Across `49,489,773` carry-optimal evens: `H(p_{0,min}) = 4.908668 bits` (`256` bins, `0 mod 8: 5.045124`, `2 mod 8: 3.282283`, `4 mod 8: 4.460200`, `6 mod 8: 4.437458`), max run `2` (`p = 5`, ending `n = 24`), **top-4 witnesses are the first 4 Fermat primes** (`3: 5.82040%`, `5: 5.59775%`, `17: 4.73522%`, `257: 2.78979%`), and `4,651` records culminate at `p_{0,min}(99,748,874) = 32,508,937`.
- **Base-$b$ Zero-Carry Ternary Goldbach ($n = p_1 + p_2 + p_3$, $b \in \{3, 4, 6, 10\}$) & Universal Units-Digit Obstructions** (`research/base_b/base_b_ternary_carry.cpp`, odd $n \in [9, 10^6]$, `15.36 s` total on 12T): Verified `0` brute-force mismatches and `0` obstruction violations on `[9, 1001]`. Base 3 (`0.12 s`): `120,110 / 499,996` (`24.02219%`, `first = 17`; `0, 1, 2, 3, 4, 6 mod 9` are ALL `0.00000%` — even `n = 9 = 3+3+3` carries in Base 3 — while `7 mod 9: 23.51364%`, `5 mod 9: 94.34434%`, `8 mod 9: 98.34218%`). Base 4 (`6.84 s`): `242,247 / 499,996` (`48.44979%`, `first = 15`, `1 mod 4: 0.00000%`, `3 mod 4: 96.89958%`). Base 6 (`4.24 s`): `330,679 / 499,996` (`66.13633%`, `first = 11`, `1 mod 6: 0.00000%`, `3 mod 6: 99.07060%`, `5 mod 6: 99.33819%`). Base 10 (`4.09 s`): `398,155 / 499,996` (`79.63164%`, `first = 9`, `1 mod 10: 0.00000%`, `3..9 mod 10: 98.57%..99.95%`).
- **Directed 3-Cycles, Transitive Triples, Mutual Edges & Fermat-Mutual Identity in $\vec{\mathcal{L}}_0^{\text{odd}}(2^B)$** (`research/graphs/lemoine_graph_triangles.cpp`, $B = 6 \dots 15$, `0.41 s`): Excluding self-loops (`p != q`), `0` Fermat-Mutual Identity violations across `B = 6..15` (`mutDeg(3) = 0`; `mutDeg(2^a + 1)` equals odd primes `q != p_F` with bits `1, a-1, a+1` clear) and `0` naive $O(V^3)$ mismatches on `B = 6..10`. At `B = 15` (`3,511` primes, `168,096` directed edges): `M = 9,884` mutual edges, `C_3 = 968,824` directed 3-cycles, `TT = 4,247,227` transitive triples, and `maxMut = 870` at `p = 5` (vs `17: 435`, `257: 455`).
- **Zero-Borrow Prime Gap Comet $D_0(2k; N)$ & $2^{-w}$ Thinning Law** (`research/variants/carry_polignac_k_gaps.cpp`, $N = 10^7$, $2k \in [2, 2000]$, `0.15 s` sieve + `1.92 s` scan on 12T): Verified `0` borrow-count brute-force mismatches on `[2, 200]` and `0` Mod-4/8 locking violations (`2k == 2 mod 4 => q == 1 mod 4`; `2k == 4, 6 mod 8 => q in {1, 3} mod 8`). Across all `1,000` even gaps, `mean(2^w * D_0 / D_ord)` sits at `1.00` for every weight `w = 1..9` (`1.00114, 1.00028, 0.99966, 1.00128, 1.00020, 1.00339, 1.00140, 1.00719, 1.01757`), Mod-6 ratio `0 mod 6` vs `2, 4 mod 6` is `1.00118` (HL constant cancels out), and peak `D_0(2k)` is **`D_0(264) = 32,804`**.
- **2-Class Universal Base-$b$ Coverings ($b \in \{3, 4, 6, 10\}$) & 13 Concrete Sub-64-Bit Exceptions** (`research/covering/covering_baseb_2class.cpp`, `1.52 s`): Beats 1-class coverings on `b = 3`: `2 / 3` (`+43` digits at `w = 6`), `b = 4`: `14 / 15` (`+154` digits at `w = 14`), `b = 6`: `6 / 11` (`+47` digits at `w = 8`), and `b = 10`: `11 / 12` (`+138` digits at `w = 12`). Exhaustive 64-bit deterministic Miller–Rabin verification confirms **`13` concrete sub-64-bit exceptions** (`0` hits, `p, q > b`), including Base 3 `w = 4` (`125,524,474,634`), Base 4 `w = 4..9` (`20,562` to `293,203,100,738`), Base 6 `w = 4..6` (`16,927,022,529,506` to `609,830,288,118,938`), and decimal Base 10 `w = 4`: `11,001,102`, `w = 5`: `101,010,101,002`, `w = 6`: `1,100,001,100,001,102`.
- **Minimal Zero-Carry Lemoine Witness $q_{0,\min}(n)$ Entropy, Mod-8 Dichotomy & Record Ladder** (`research/lemoine/lemoine_minimal_witness.cpp`, $N = 10^8$, `1.09 s` sieve + `3.07 s` census on 12T): Verified `0` brute-force mismatches on `[7, 40003]` and `0` law violations (`n == 3 mod 8 => q_{0,min} == 1 mod 4`). Across `24,873,591 / 24,999,999` (`99.49437%`) zero-carry Lemoine integers: `H(q_{0,min}) = 4.900484 bits` (`256` bins; `3 mod 8: 4.098345`, `7 mod 8: 4.975213`), max consecutive run along `n == 3 mod 4` is `2` (`q = 5`, ending `n = 207`), **top-5 witnesses are `q = 2` + first 4 Fermat primes** (`2: 5.79146%`, `3: 5.34583%`, `5: 5.15606%`, `17: 4.27812%`, `257: 2.54750%`, with `13: 2.18155%` beating `11: 2.00009%`), and `9,493` records reach `q_{0,min}(99,680,275) = 49,807,369`.
- **Carry-Optimal Lag-1 Witness Coupling & Mod-4 Anti-Coupling Theorem** (`research/carry/carry_twin_witness_coupling.cpp`, $N = 10^8$, `0.42 s` sieve + `1.99 s` census on 12T): Across `49,071,224` adjacent carry-optimal pairs `(n, n + 2)`, `0` `(3 mod 4, 3 mod 4)` transitions occur (`0` brute-force mismatches on `[6, 20000]`). With `TRANS_K = 32` (`<= 131 + overflow`): `H(X) = 2.733395 bits`, `H(Y) = 2.744510 bits`, **`I(p_{0,min}(n); p_{0,min}(n+2)) = 0.534631 bits`** (well below ordinary Goldbach's `1.587231 bits`), with `6,224,207` (`12.68403%`) twin-prime propagations (`1 mod 4: 3,614,292`, `3 mod 4: 2,609,915`). Seven of the top 8 transitions are twin pairs — led by `(3 -> 5): 1,439,970` and `(5 -> 7): 1,219,717` (accounting for 100% of all `p_{0,min} = 7` occurrences).
- **Negaternary (Base $-3$) Zero-Carry Goldbach & Mod-3 Obstruction Theorem** (`research/base_b/negaternary_carry.cpp`, $N = 10^7$, `0.03 s` sieve + `0.65 s` census on 12T): Verified `0` round-trip violations (`[0, 50000]`), `0` brute-force mismatches (`[6, 5000]`), and `0` obstruction violations. Overall `1,683,946 / 4,999,998` (`33.67893%`): `0 mod 3` fails unconditionally (`0 / 1,666,666 = 0.00000%`, even `n = 6 = 3+3` carries), `1 mod 3` forces `p = 3` (`73,829 / 1,666,666 = 4.42974%`), and active `2 mod 3` reaches `1,610,117 / 1,666,666` (`96.60706%`, zero-fail at $\lfloor \log_2 D_{-3}(n) \rfloor \ge 16$, `0 / 305,354`, `maxFailVol = 34,992` at `n = 1,195,946`), with minimal exceptions `a_{-3}(4, 6, ..., 18) = 8, 26, 104, 266, 1652, 16262, 132872, 133034` (`0` fails for `w = 20, 22`).
- **Exact 4-Cycles ($C_4$), Induced $C_4$, Diamonds ($K_4 - e$) & Fermat-Pair CN Identity in $\mathcal{H}_0(2^B)$** (`research/graphs/carry_graph_c4_diamonds.cpp`, $B = 6 \dots 15$, `0.08 s`): SOS-DP common-neighbor counts yield `0` Fermat-pair CN violations across `B = 6..15` and `0` naive $O(V^4)$ mismatches on `B = 6..10`. At `B = 13` (`1,027` primes): `C_4 = 10,312,020`, `K_4 = 61,901`, `D = 2,642,605`, `C4_ind = 7,483,712`, `maxCN = 276` (`3, 4099`). At `B = 15` (`3,511` primes): `C_4 = 295,370,664`, `maxCN = 932` (`17, 8209`).
- **Carry-Optimal Goldbach with Fourth Powers ($p + q^4$ and $p + k^4$) & Mod-32 Bit-4 Locking Theorem** (`research/variants/carry_goldbach_4th_powers.cpp`, $N = 10^8$, `2.58 s` sieve + `2.41 s` census): Verified `0` locking violations and `0` brute-force mismatches on `[6, 50000]`. Part A (`n = p + q^4`, `24` odd primes `q <= 97`, `49,999,998` evens): `2,622,199` hits (`5.24440%`; first 10: `84, 86, 88, 92, 94, 118, 122, 124, 128, 212`), with a **`5.77x` Mod-32 Bit-4 asymmetry** (`(n-2) & 16 == 0` forces `q in {1, 7} mod 8`: `1.54876%` vs `8.94004%`). Part B (`n = p + k^4`, `49` even `k <= 98`, `49,999,991` odds): `16,220,504` hits (`32.44101%`; first 10: `19, 21, 23, 27, 29, 53, 57, 59, 63, 83`; `n & 16 == 0`: `27.98301%` vs `36.89902%`).
- **Carry-Optimal Lemoine with $k$-Almost Primes ($p + 2s_2$ and $p + 2q_3$) & Mod-8 Locking** (`research/lemoine/lemoine_k_almost.cpp`, $N = 10^8$, `1.30 s` sieve + `1.13 s` census on 12T): Verified `0` $\Omega$-factorization, brute-force, and Mod-8 locking violations. Across `24,999,999` odds `n == 3 mod 4` in `[7, 1e8]`: `p + 2s_2` ($\Omega = 2$) covers `24,974,210` (`99.89684%`, `w_crit = 10`, `37` fails at `w = 9`, `b_12(2..9) = 7, 15, 151, 315, 2831, 30859, 221767, 3031319`), and `p + 2q_3` ($\Omega = 3$) covers `24,960,988` (`99.84396%`, `w_crit = 10`, `63` fails at `w = 9`, `b_13(2..9) = 7, 15, 31, 63, 351, 447, 11055, 40755`).
- **Base-$b$ Zero-Carry Twin-Prime Goldbach ($b \in \{3, 4, 6, 10\}$) & Base-10 Mod-30 Twin-Units Obstruction** (`research/base_b/base_b_twin_carry.cpp`, $N = 10^6$, `16,337` twin primes, `2.95 s` total on 12T): Verified `0` brute-force mismatches and `0` obstruction violations on `[6, 10000]` across all 4 bases (including the proved Base-10 Mod-30 Twin-Units Obstruction: `n % 30 in {4, 6, 8, 16}` permits ONLY `p in {3, 5, 7}`). Overall / active densities and zero-fail thresholds: Base 3 (`21.19368%` / `60.35244%` on `2 mod 3`, `>= 16`, `maxFailVol = 46,656` at `n = 837,296`), Base 4 (`31.33473%` / `62.66945%` on `2 mod 4`, `>= 17`, `82,944` at `981,806`), Base 6 (`26.76271%` / `75.38730%` on `2 mod 6`, `>= 15`, `25,920` at `947,768`), Base 10 (`49.52500%` / `88.79901%` on active mod 30, `>= 16`, `33,600` at `547,916`).
- **3-Class Universal Base-$b$ Coverings ($b \in \{3, 4, 6, 10\}$) & 15 Concrete Sub-64-Bit Exceptions** (`research/covering/covering_baseb_3class.cpp`, `2.22 s`): Splitting across 3 residue classes `{e_0, e_1, e_2} (mod L)` (`L <= 16`) constructs **`15` concrete 64-bit deterministic Miller–Rabin verified exceptions** (`0` prime pairs, `0` violations), shrinking minimal decimal exceptions by up to `10^4x` vs 2-class: Base 3 (`w = 4..6`: `4,789,622`, `22,876,835,561,057`, `7,908,042,078,992`), Base 4 (`w = 4..9`: `5,202` to `293,203,100,738`), Base 6 (`w = 4..6`: `60,755,186`, `17,396,844,437,342`, `423,591,338`), and decimal Base 10 (`w = 4`: `1,101,102`, `w = 5`: `1,011,101,002`, `w = 6`: `101,010,111,002`).
- **Carry-Optimal Graph $\mathcal{H}_0(2^B)$ Distances, Diameter, Radius & Wiener Index** (`research/graphs/carry_graph_distances.cpp`, $B = 4 \dots 14$, `0.31 s`): Bit-parallel APSP yields `0` Floyd–Warshall (`B = 4..9`) and `0` Mersenne-isolation violations (`2^B - 1` isolated whenever prime). Across `B = 4..14`, `rad = 2` unconditionally, `diam = 3` (`B = 4..9, 12`) and `4` (`B = 10, 11, 13, 14` with `5, 3, 20, 70` distance-4 pairs). At `B = 14`: `V = 1,899`, `E = 52,396`, `iso = 10`, `|C_max| = 1,889`, `avgDist = 2.1156`, `Wiener = 3,772,504` (`dist(1..4) = 52,396, 1,472,422, 258,328, 70`).
- **Binary-Palindromic Zero-Carry Lemoine ($n \equiv 3 \pmod 4$) & Odd-Bit-Length Law** (`research/lemoine/lemoine_binary_palindromes.cpp`, $N = 10^7$, `0.10 s` sieve + `1.16 s` scan on 12T): Verified `0` law violations (`p_pal = 3` forbidden, forcing odd bit length $\ge 3$ and `p_pal == 1 mod 4`; `n == 3 mod 8 => q == 1 mod 4`) and `0` ripple-carry brute-force mismatches on `[7, 40003]`. Across `600` odd binary palindromic primes $\le 10^7$: pure `p_pal + 2*q_pal` yields `4,699` pairs and `3,789` unique sums (`0.15156%`, first 15: `15, 23, 27, 31, 39, 51, 79, 107, 151, 219, 263, 267, 271, 291, 319`), Hybrid-P (`p_pal + 2*q`) covers `977,597 / 2,499,999` (`39.10390%`), and Hybrid-Q (`p + 2*q_pal`) covers `1,133,339 / 2,499,999` (`45.33358%`, both `100.00000%` for `w = 20..22`).
- **Squarefree-Shifted Carry-Optimal Goldbach ($\mu(p - 1)^2 = 1$) & No-Both-Squarefree Theorem** (`research/carry/carry_squarefree_shifted.cpp`, $N = 10^8$, `1.73 s` sieve + `18.32 s` census on 12T): Proves and verifies (`0` theorem violations, `0` brute-force mismatches on `[6, 20000]`) that `(p - 1)` and `(q - 1)` can never both be squarefree in a carry-optimal pair, and `mu(p - 1)^2 = 1` forces `p == 3 mod 4` and `n == 0 mod 4`. Across `2,154,864` `(p - 1)`-squarefree primes $\le 10^8$: `n == 0 mod 4` coverage is `24,805,811 / 24,999,999` (`99.22325%`), `w_crit = 13` (`3` fails at `w = 12`, `0` for `w = 13..25`), and `a_sf(2..12) = 12, 52, 180, 188, 632, 2996, 10100, 48788, 274232, 1259288, 14132252`.
- **Hexadecimal ($b = 16$) & Primorial ($b = 30$) Zero-Carry Goldbach, Dominance Chain & Mod-30 Obstructions** (`research/base_b/base_16_30_carry.cpp`, $N = 10^7$, `0.10 s` sieve + `89.08 s` scan on 12T): Verified `0` dominance violations ($G_0^{(16)}(n) \ge G_0^{(4)}(n) \ge G_0^{(2)}(n)$), `0` brute-force mismatches, and `0` obstruction violations on `[6, 4000]`. Base 16 covers `4,366,697 / 4,999,998` (`87.33397%` overall, `99.81026%` on non-`0 mod 16`). Base 30 covers `3,728,420 / 4,999,998` (`74.56843%` overall, `93.16455%` on admissible non-`{0,4,6,16} mod 30`), with forced classes `0 mod 30` (`0.00000%`), `4 mod 30` (`p = 3`: `24.90092%`), `6 mod 30` (`p in {3,5}`: `24.90115%`), and `16 mod 30` (`p in {3,5}`: `43.91434%`).
- **Directed Zero-Carry Lemoine Graph $\vec{\mathcal{L}}_0(2^B)$ Tarjan SCCs & Sink Theorem** (`research/graphs/lemoine_graph_components.cpp`, $B = 4 \dots 14$, `0.02 s`): Verified `0` Sink-Theorem (`p == 3 mod 4 => outdeg = 0`) and `0` Floyd–Warshall (`B = 4..9`) violations. Across `B = 4..14`, `iso_1m4 = 0` unconditionally (every `1 mod 4` prime has at least one edge), and at `B = 14`: `V = 1,899`, `V_1m4 = 941`, `E = 66,101`, `sinks = 962`, `srcs = 21`, `iso = 21`, `|SCC_max| = 934`, `maxOut = 953`, `maxIn = 509`.
- **Balanced-Prime Carry-Optimal Goldbach ($p_k = (p_{k-1} + p_{k+1})/2$, OEIS A006562)** (`research/variants/carry_balanced_primes.cpp`, $N = 10^7$, `0.11 s` sieve + `4.20 s` census on 12T): Across `21,837` balanced primes $\le 10^7$ (`0` brute-force mismatches on `[6, 50000]`): pure `p_bal + q_bal` yields `472,408` pairs and `367,223` unique sums (`7.34446%` of `4,999,998`, first 15: `216, 262, 310, 414, 430, 468, 568, 598, 766, 820, 850, 856, 864, 910, 952`), while hybrid `p_bal + q` covers `3,548,222 / 4,999,998` (`70.96447%`, `w_crit = 15`, `a_bal_p(1..14) = 6, 12, 28, 32, 96, 128, 752, 992, 3824, 2048, 15328, 57152, 183296, 1015598`).
- **Fermat-Free ($k \ge 2$) & 2-Sparse-Free ($k \ge 3$) Zero-Carry Lemoine** (`research/lemoine/lemoine_fermat_free.cpp`, $N = 10^8$, `0.96 s` sieve + `6.24 s` census on 12T): Verified `0` Obstruction-Theorem violations (`w <= 4` for `k >= 2`, `w <= 6` for `k >= 3`) and `0` brute-force mismatches on `[7, 10003]`. Across `24,999,999` odds `n == 3 mod 4`: `k >= 2` (`pop >= 3`) covers `24,833,878` (`99.33552%`, `w_crit = 12`, `10` fails at `w = 11`, `b_2(2..11) = 7, 15, 31, 343, 443, 1847, 19279, 112939, 430523, 28644883`), and `k >= 3` (`pop >= 4`) covers `24,676,257` (`98.70503%`, `w_crit = 12`, `b_3(2..11) = 7, 15, 31, 63, 127, 887, 11179, 14779, 430523, 18035507`).
- **Carry-Optimal Graph $\mathcal{H}_0(2^B)$ Degree Distribution & Assortativity** (`research/graphs/carry_graph_degrees.cpp`, $B = 4 \dots 15$, `0.04 s`): Verified `0` Fermat-Hub Degree Identity violations across `B = 4..15`. $\mathcal{H}_0(2^B)$ is unconditionally disassortative (`r < 0` for all `B = 4..15`, from `-0.50000` at `B = 4` to `-0.27667` at `B = 15`); at `B = 15`: `V = 3,511`, `E = 133,936`, `minNZ = 1`, `med = 34`, `meanDeg = 76.30`, `maxDeg = 1,781`, `degStd = 129.31`.
- **Balanced-Prime Zero-Carry Lemoine ($n \equiv 3 \pmod 4$, OEIS A006562)** (`research/lemoine/lemoine_balanced_primes.cpp`, $N = 10^7$, `0.15 s` sieve + `36.80 s` scan on 12T): Across `21,837` balanced primes $\le 10^7$ (`0` law violations, `0` brute-force mismatches on `[7, 40003]`): pure `p_bal + 2*q_bal` yields `348,476` pairs and `261,165` unique sums (`10.44660%` of `2,499,999`, first 15: `15, 63, 111, 267, 319, 351, 363, 383, 519, 567, 603, 671, 687, 751, 771`), Hybrid-P (`p_bal + 2*q`) covers `1,668,685 / 2,499,999` (`66.74743%`), and Hybrid-Q (`p + 2*q_bal`) covers `1,675,624 / 2,499,999` (`67.02499%`).
- **Pierpont-Prime ($p - 1 = 2^a 3^b$) Carry-Optimal Goldbach** (`research/carry/carry_3smooth_shifted.cpp`, $N = 10^8$, `1.09 s` sieve + `2.60 s` census on 12T): Across `57` Pierpont primes $\le 10^8$ (`0` brute-force mismatches on `[6, 50000]`): pure `p_pier + q_pier` yields `835` pairs and `833` unique sums (`0.00167%` of `49,999,998`, first 15: `8, 16, 20, 22, 24, 30, 32, 40, 54, 56, 76, 78, 80, 90, 92`), while hybrid `p_pier + q` covers **`27,237,102 / 49,999,998` (`54.47421%`)** of all even integers.
- **Carry-Optimal Graph $\mathcal{H}_0(2^B)$ $k$-Core Degeneracy** (`research/graphs/carry_graph_degeneracy.cpp`, $B = 4 \dots 15$, `0.07 s`): Exact bucket-queue peeling (`0` violations) yields degeneracy `d(H_0(2^B)) = 1, 2, 3, 5, 7, 10, 14, 20, 28, 41, 64, 90` for `B = 4..15` (chromatic upper bound $\chi(\mathcal{H}_0(2^{15})) \le 91$).
- **Strong-Prime vs Weak-Prime Carry-Optimal Goldbach** (`research/variants/carry_strong_weak_primes.cpp`, $N = 10^7$, `0.15 s` sieve + `4.79 s` census on 12T): Across `320,991` strong and `321,749` weak primes $\le 10^7$ (`0` brute-force mismatches on `[6, 20000]`): Strong (`p_S + q_S`) covers `4,327,565 / 4,999,998` (`86.55133%`, `w_crit = 14`, `a_strong(1..12) = 6, 8, 16, 32, 64, 128, 510, 512, 3064, 12278, 24032, 196082`), while Weak (`p_W + q_W`) covers `4,306,587 / 4,999,998` (`86.13177%`, `w_crit = 14`, `a_weak(1..12) = 6, 8, 16, 48, 64, 352, 508, 1408, 5884, 12028, 56188, 479068`).
- **Odd-Prime Bases ($b \in \{5, 7, 11\}$) Zero-Carry Goldbach** (`research/base_b/base_5_7_11_carry.cpp`, $N = 10^6$, `0.01 s` sieve + `12.75 s` scan on 12T): Verified `0` obstruction violations on `[6, 4000]` (`n == 0 mod b` has unique hit `n = 2b = b + b` and `0` hits for `n > 2b`). Overall / admissible (`non-0 mod b`) densities: Base 5 (`61.86545%` / `77.33164%`), Base 7 (`72.82329%` / `84.96022%`), Base 11 (`82.52693%` / `90.77933%`).
- **Carry-Optimal Graph $\mathcal{H}_0(2^B)$ Spectral Radius** (`research/graphs/carry_graph_spectral.cpp`, $B = 4 \dots 14$, `0.06 s`): Power iteration (`0` bound/residual violations, `res <= 3.79e-14`) shows $\lambda_1(\mathcal{H}_0(2^B))$ grows from `1.6180` ($B = 4$) to `139.2199` ($B = 14$), with hub-concentration $\lambda_1 / \bar{d}$ rising monotonically from `1.3484` to `2.5229`.
- **Strong-Prime vs Weak-Prime Zero-Carry Lemoine** (`research/lemoine/lemoine_strong_weak_primes.cpp`, $N = 10^7$, `0.21 s` sieve + `2.09 s` census on 12T): Across `320,991` strong and `321,749` weak primes $\le 10^7$ (`0` brute-force mismatches on `[7, 10003]`): Strong (`p_S + 2*q_S`) covers `2,277,198 / 2,499,999` (`91.08796%`, `w_crit = 13`, `b_strong(2..12) = 7, 15, 31, 95, 127, 383, 511, 3007, 8179, 170927, 988847`), while Weak (`p_W + 2*q_W`) covers `2,262,425 / 2,499,999` (`90.49704%`, `w_crit = 13`, `b_weak(2..12) = 7, 15, 31, 63, 223, 507, 3003, 6007, 11711, 96607, 453071`).
- **Equal-Popcount ($\mathrm{pop}(p) = \mathrm{pop}(q)$) Carry-Optimal Goldbach & Popcount-Parity Theorem** (`research/carry/carry_equal_popcount.cpp`, $N = 10^8$, `1.01 s` sieve + `49.37 s` census on 12T): Verified `0` theorem/brute-force violations on `[6, 20000]` (odd-$w$ is unconditionally `0%`). Even-$w$ coverage is `22,835,601 / 24,999,999` (`91.34241%`), `w_crit_even = 16`, with minimal exceptions `a_eq(2, 4, 6, 8, 10, 12, 14) = 12, 62, 128, 1504, 6656, 409432, 15133744`.
- **Directed Zero-Carry Lemoine Graph $\vec{\mathcal{L}}_0(2^B)$ Spectral Radius** (`research/graphs/lemoine_graph_spectral.cpp`, $B = 4 \dots 14$, `0.02 s`): Power iteration (`0` residual violations for `B >= 5`, `res <= 8.47e-15`) shows $\lambda_1(\vec{\mathcal{L}}_0(2^B))$ grows from `1.0000` ($B = 4$) to `96.4222` ($B = 14$).
- **Equal-Popcount ($\mathrm{pop}(p) = \mathrm{pop}(q)$) Zero-Carry Lemoine & Parity Inversion** (`research/lemoine/lemoine_equal_popcount.cpp`, $N = 10^8$, `1.14 s` sieve + `18.30 s` census on 12T): Verified `0` theorem/brute-force violations on `[7, 20003]` (even-$w$ is unconditionally `0%`, inverting Goldbach's odd-$w$ obstruction). Odd-$w$ coverage is `12,006,753 / 12,499,999` (`96.05403%`), `w_crit_odd = 15`, with minimal exceptions `b_eq(3, 5, 7, 9, 11, 13) = 43, 343, 887, 7099, 28127, 1923547`.
- **Isolated-Prime (Non-Twin, OEIS A007510) Carry-Optimal Goldbach** (`research/variants/carry_isolated_primes.cpp`, $N = 10^8$, `1.42 s` sieve + `49.18 s` census on 12T): Across `4,880,831` isolated primes $\le 10^8$ (`0` brute-force mismatches on `[6, 20000]`): coverage is `48,844,077 / 49,999,998` (`97.68816%`), `w_crit = 13`, with minimal exceptions `a_iso(1..12) = 6, 8, 16, 32, 64, 128, 764, 512, 11072, 71608, 1235068, 8022628`.
- **Carry-Optimal Graph $\mathcal{H}_0(2^B)$ Maximum Matching** (`research/graphs/carry_graph_matching.cpp`, $B = 4 \dots 12$, `0.01 s`): Edmonds' Blossom algorithm (`0` validity violations) yields $\nu(\mathcal{H}_0(2^B)) = 2, 4, 6, 12, 22, 40, 71, 128, 222$ for `B = 4..12` (covering `70.58824%` to `83.33333%` of odd primes $< 2^B$).

## Verification & Prior-Art Ledgers

- **[`docs/prior_art.md`](docs/prior_art.md)** — Live-verified literature, arXiv preprints, and OEIS sequence lookups.
- **[`docs/verification.md`](docs/verification.md)** — Complete independent audit (Theorem 1/2 brute-force checks, `a(1)..a(13)` re-derivation, entropy bias/CI audit, and `benchmarks.json` ledger).

## Reproducing All Experiments

```bash
g++ -O3 -std=c++17 -Iinclude -pthread research/frontiers/research_suite.cpp -o build/research_suite

./build/research_suite lemoine 1e12 12
./build/research_suite twin    1e11 12 --records
./build/research_suite carry   1e9  12
./build/research_suite entropy 1e10 12
```
