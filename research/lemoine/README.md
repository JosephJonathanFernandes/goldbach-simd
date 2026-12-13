# Carry-Optimal Lemoine Experiments (`research/lemoine`)

Zero-carry Lemoine ($n = p + 2q$, $p \& 2q = 0$) and generalized $n = p + 2^m q$ bit-pair dichotomy experiments.

| Program | Research Question | Command | Expected Result | Recorded Runtime | Last Verified Commit |
|---|---|---|---|---|---|
| `lemoine_carry.cpp` | Mod-8 dichotomy, minimal exception sequence $b(2)\dots b(11)$, and covering theorem for $n = p + 2q$. | `./build/lemoine_carry theorem`<br>`./build/lemoine_carry census 1e8` | `n = 1 mod 8` fails 100%; `b(2..11) = 11, 43, ..., 28644883`; `0` exceptions for $w \ge 12$ at $10^8$. | `1e8` census: `7.60 s`<br>`5e7` census baseline: `3.63 s` | `b1c5c23` |
| `carry_gen_lemoine.cpp` | Generalized Lemoine $n = p + 2^m q$ ($m = 1 \dots 4$) bit-pair dichotomy and threshold scaling $w_{\text{crit}}(m)$. | `./build/carry_gen_lemoine 1e7` | Dichotomy on `(n >> m) & 3`: `0` fails 100%, `2` uses `q = 2` only, `{1,3}` shows $w_{\text{crit}}(m) = 10 + m$ (`scripts/verify_const_quat_genlem.py`). | `1e7`: see [`RESEARCH.md`](../../RESEARCH.md) | `b1c5c23` |
