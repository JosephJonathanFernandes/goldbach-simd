# Base-$b$ & Non-Standard Numeration Carry Experiments (`research/base_b`)

Universal base-$b$ theory, Zeckendorf, negabinary, balanced ternary, Gaussian integers $\mathbb{Z}[i]$, and Eisenstein integers $\mathbb{Z}[\omega]$.

| Program | Research Question | Command | Expected Result | Recorded Runtime | Last Verified Commit |
|---|---|---|---|---|---|
| `base_b_carry.cpp` | Universal Base-$b$ Theorem 4 check and multithreaded $N = 10^8$ censuses ($b = 3, 4, 10$). | `./build/base_b_carry theorem`<br>`./build/base_b_carry census 3 1e8` | `b=3`: `99.73931%`, `b=4`: `99.69163%`, `b=10`: `99.95952%`; `a_3, a_4, a_10` verified in `scripts/verify_nmin.py`. | `b=3`: `8.19 s`, `b=4`: `7.98 s`, `b=10`: `4.59 s` (12T) | `b1c5c23` |
| `nonstandard_carry.cpp` | Zero-carry Goldbach in Zeckendorf (Fibonacci) and negabinary (base $-2$) to $10^7$. | `./build/nonstandard_carry 1e7` | Zeckendorf: `86.829%`, `z(1..11)`; Negabinary: `92.794%`, `a_{-2}(1..15)` (`scripts/verify_advanced.py`). | `1e7`: see [`RESEARCH.md`](../../RESEARCH.md) | `b1c5c23` |
| `balanced_ternary_carry.cpp` | Unconditional Balanced Ternary obstruction ($100\%$ via $p = 3$). | `./build/balanced_ternary_carry 1e7` | `4.431%` at $10^7$, `0` non-3 solutions; $a_{\mathrm{BT}}(2k) = (3^{2k-1}+1)/2$ (`scripts/verify_comet_bt_3class.py`). | `1e7`: see [`RESEARCH.md`](../../RESEARCH.md) | `b1c5c23` |
| `gaussian_carry.cpp` | Zero-carry Gaussian Goldbach in $\mathbb{Z}[i]$ ($a^2 + b^2$ primes). | `./build/gaussian_carry 1e7` | Fixed $b=1$: `93.881%`, `g_1(1..12)`; arbitrary odd $b$: `100%` to $2 \times 10^5$ (`scripts/verify_gauss_graph_rom.py`). | `1e7`: `2.27 s` (12T) | `b1c5c23` |
| `eisenstein_carry.cpp` | Zero-carry Eisenstein Goldbach in $\mathbb{Z}[\omega]$ ($a^2 \pm a + 1$ primes). | `./build/eisenstein_carry 1e7` | Fixed $b=1$: `94.762%`, `e_1(1..11)`, `2.2:1` mod-3 ratio (`scripts/verify_flip2_eis_sq.py`). | `1e7`: `1.93 s` (12T) | `b1c5c23` |
| `heegner2_carry.cpp` | Minimal-carry $\mathbb{Z}[\sqrt{-2}]$ Goldbach ($a^2 + 2$, $b = 1$) Mod-6 Obstruction Theorem. | `./build/heegner2_carry 1e7` | `n = 2, 4 mod 6`: `0` hits; `n = 0 mod 6`: `93.2137%`, `h_1(2..12)` (`scripts/verify_topic_batch.py`). | `1e7`: `97.89 s` (12T) | `topic-batch` |
| `base_b_comet.cpp` | Base-2/3/4 carry-optimal comets & exact $G_0^{(4)}(n) \ge G_0^{(2)}(n)$ dominance theorem. | `./build/base_b_comet 5e5` | `0` dominance violations; Base-3 `rho(0)/rho(4) ~ 3:1`; Base-4 HL `2.146`. | `5e5`: `5.71 s` (12T) | `topic-batch-2` |
| `bibase_carry.cpp` | Simultaneous multi-base carry-optimal Goldbach (Base `2&3`, `2&5`, `2&10`, `2&3&5`). | `./build/bibase_carry 5e6` | `2&3`: `38.29%` (first `16`), `2&5`: `43.53%` (`24`), `2&10`: `52.77%` (`28`), `2&3&5`: `9.76%` (`48`). | `5e6`: `25.82 s` (12T) | `topic-batch-4` |
