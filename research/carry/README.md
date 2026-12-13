# Binary Carry-Optimal Goldbach & Duals (`research/carry`)

Exact submask censuses, high-weight exception hunts (`a(1)..a(14)`), carry-optimal Goldbach comet, and subtraction/multiplication duals.

| Program | Research Question | Command | Expected Result | Recorded Runtime | Last Verified Commit |
|---|---|---|---|---|---|
| `carry_exact.cpp` | Global $\Delta_c^*(n)$ census up to $10^9$ and Theorem 2 construction verification. | `./build/carry_exact --theorem2`<br>`./build/carry_exact 1e9 12 zero` | `99.5972%` carry-optimal at $10^9$; `1` exception at $w = 12$ (`743309774`); `0` for $w \ge 13$. | Census $10^9$: `18.67 s` (12T)<br>Full $\Delta_c^*$ $10^8$: `163.4 s` (12T) | `b1c5c23` |
| `gosper_hunt.cpp` | Locate minimal binary-weight exceptions $a(w)$ and shard lower bounds for $a(14)$. | `./build/gosper_hunt 11 5e7 4`<br>`./build/gosper_hunt 13 1e10 12`<br>`./build/gosper_hunt --range LO HI 14 12` | `a(13) = 4,706,638,234` (`0x11889999A`); lower bound `a(14) > 150,005,088,256` (python-checked in `scripts/verify_nmin.py`). | `a(13)`: `14.77 s` (12T)<br>`w=11` smoke (`5e7`): `< 1 s` | `b1c5c23` |
| `orbit_hunt.cpp` | Modular-orbit upper-bound heuristic search for $a(14)$. | `./build/orbit_hunt` | Heuristic upper bound `UB(14) = 27,047,582,238,874` (`0x18998188089A`) verified in `mod 4 {0,3}`. | Full scan: see [`RESEARCH.md`](../../RESEARCH.md) (python-checked) | `b1c5c23` |
| `carry_comet.cpp` | Distribution and bit-parity oscillation of carry-optimal pair count $G_0(n)$. | `./build/carry_comet 1e6` | Peak `G_0(983040) = 5763`; HL mod-6 ratio `2.013` (`scripts/verify_comet_bt_3class.py`). | `1e6`: `1.18 s` (12T) | `b1c5c23` |
| `carry_dual.cpp` | Zero-borrow prime gaps $p - q = 2k$ ($q \& 2k = 0$) and carryless odd semiprimes. | `./build/carry_dual 1e8 2e5` | `100,000 / 100,000` gaps covered; record `q_min(129022) = 10,487,809`; `29,842` carryless semiprimes (`scripts/verify_dual_and_covering.py`). | Gaps `2e5`: `0.071 s` (see [`RESEARCH.md`](../../RESEARCH.md)) | `b1c5c23` |
| `carryless_k.cpp` | Carryless $k$-almost primes ($\mathrm{pop}(\prod p_i) = \prod \mathrm{pop}(p_i)$). | `./build/carryless_k 3e8` | `608` carryless $3$-almost primes (`min = 255`); `7` carryless $4$-almost primes (`min = 65535`); Fermat $k = 5$ (`scripts/verify_advanced.py`). | `3e8`: see [`RESEARCH.md`](../../RESEARCH.md) (smoke-tested via Python) | `b1c5c23` |
