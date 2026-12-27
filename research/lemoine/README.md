# Carry-Optimal Lemoine Experiments (`research/lemoine`)

Zero-carry Lemoine ($n = p + 2q$, $p \& 2q = 0$) and generalized $n = p + 2^m q$ bit-pair dichotomy experiments.

| Program | Research Question | Command | Expected Result | Recorded Runtime | Last Verified Commit |
|---|---|---|---|---|---|
| `lemoine_carry.cpp` | Mod-8 dichotomy, minimal exception sequence $b(2)\dots b(11)$, and covering theorem for $n = p + 2q$. | `./build/lemoine_carry theorem`<br>`./build/lemoine_carry census 1e8` | `n = 1 mod 8` fails 100%; `b(2..11) = 11, 43, ..., 28644883`; `0` exceptions for $w \ge 12$ at $10^8$. | `1e8` census: `7.60 s`<br>`5e7` census baseline: `3.63 s` | `b1c5c23` |
| `carry_gen_lemoine.cpp` | Generalized Lemoine $n = p + 2^m q$ ($m = 1 \dots 4$) bit-pair dichotomy and threshold scaling $w_{\text{crit}}(m)$. | `./build/carry_gen_lemoine 1e7` | Dichotomy on `(n >> m) & 3`: `0` fails 100%, `2` uses `q = 2` only, `{1,3}` shows $w_{\text{crit}}(m) = 10 + m$ (`scripts/verify_const_quat_genlem.py`). | `1e7`: see [`RESEARCH.md`](../../RESEARCH.md) | `b1c5c23` |
| `lemoine_2adic_carry.cpp` | Exact 2-Adic Lemoine Carry Lower Bound ($c_L^*(n) \ge v_2(n-1)-2$) & $c_L^* \in \{0, 1, \ge 2\}$ census. | `./build/lemoine_2adic_carry 1e8` | `n = 1 mod 16`: `100%` have $c_L^* \ge 2$; `n = 9 mod 16`: `11.5244%` at $c_L^*=1$ (`scripts/verify_topic_batch4.py`). | `1e8`: `2.67 s` (12T) | `topic-batch-4` |
| `lemoine_comet.cpp` | Zero-carry Lemoine comet $L_0(n)$ ($n \equiv 3 \pmod 4$), mod-3 HL ratio & imbalance oscillation. | `./build/lemoine_comet 1e6` | Peak `L_0(262143) = 3640` (`w = 17`); HL ratio `1.9692`; `sum L_0 / sum G_0 = 2.13524` (`scripts/verify_topic_batch7.py`). | `1e6`: `1.83 s` (12T) | `topic-batch-7` |
| `lemoine_variants.cpp` | Chen/Twin/SG zero-carry Lemoine variants & SG Mod-3 Duality Theorem. | `./build/lemoine_variants 1e7` | Chen `99.87148%` (`w_crit=9`); Twin `70.87455%` (`17`); SG `0 mod 3`: `61.78370%` (`17`), `1 mod 3`: `1` hit (`n=7`). | `1e7`: `34.46 s` (12T) | `topic-batch-7` |
| `lemoine_prime_powers.cpp` | Zero-carry prime-power Lemoine ($p + 2q^2$, $p + 2q^3$) & Mod-16/Mod-32 obstructions. | `./build/lemoine_prime_powers 1e8` | `p+2q^2`: `19.93462%` (first `11`, `1,5 mod 16`: `0%`); `p+2q^3`: `7.94674%` (`19`, `15>7>11>3 mod 16`). | `1e8`: `14.32 s` (12T) | `topic-batch-8` |
