# Covering System Constructions (`research/covering`)

Sharpened 1-, 2-, and 3-class dual-residue covering constructions shrinking constructive carry-optimal Goldbach exceptions.

| Program | Research Question | Command | Expected Result | Recorded Runtime | Last Verified Commit |
|---|---|---|---|---|---|
| `covering_improve.cpp` | Optimize single residue shift $(L, e_0)$ modulo $2^L - 1$. | `./build/covering_improve` | `w=9` in `39` bits (`L=4`), `w=135` in `L=180` (`4.93e11x` period reduction, `scripts/verify_dual_and_covering.py`). | `< 1 s` | `b1c5c23` |
| `covering_2class.cpp` | Split bits across two residue classes $\{e_0, e_1\} \pmod L$. | `./build/covering_2class` | Beats 1-class on `24/27` weights (`w=4..30`), including `L=4 {0,3}` matching `a(13)` and `UB(14)`. | `< 1 s` | `b1c5c23` |
| `covering_3class.cpp` | 3-class residue splitting yielding sub-64-bit constructive exceptions. | `./build/covering_3class` | Sub-64-bit exceptions at `w=11` (`51` bits), `w=12` (`60` bits), `w=13` (`62` bits, `scripts/verify_comet_bt_3class.py`). | `< 1 s` | `b1c5c23` |
| `covering_baseb_improve.cpp` | Universal Base-$b$ ($b \in \{2, 3, 4, 5, 6, 10\}$) dual-residue shift optimization. | `./build/covering_baseb_improve` | Base 4 `L=60`: `w=99` (`10^{22.32}x` reduction); Base 10 `L=60`: `w=63` (`10^{34.55}x` reduction, `scripts/verify_topic_batch5.py`). | `0.10 s` | `topic-batch-5` |
| `covering_lemoine_improve.cpp` | Dual-residue shift optimization for zero-carry Lemoine & concrete 32/49-bit exceptions. | `./build/covering_lemoine_improve` | `L=24`: `w=60` (`10^7x`); `L=180`: `w=72`; concrete `2290649219` (32b) & `285942833483843` (49b), `0` MR hits. | `0.13 s` | `topic-batch-10` |
| `covering_2class_lemoine.cpp` | 2-class dual-residue covering optimization for zero-carry Lemoine ($n = p + 2q$, `3 mod 4`). | `./build/covering_2class_lemoine` | Beats 1-class on `18/19` weights (`w=4..24`); 7 concrete sub-64-bit MR-verified exceptions (`w=4..10`, up to `58` bits). | `3.66 s` | `topic-batch-11` |
| `covering_3class_lemoine.cpp` | 3-class dual-residue covering optimization for zero-carry Lemoine ($n = p + 2q$, `3 mod 4`). | `./build/covering_3class_lemoine` | Beats 2-class on `10/14` weights (`w=5..18`); 9 concrete sub-64-bit MR-verified exceptions (`w=5..13`, up to `61` bits). | `0.94 s` (12T) | `topic-batch-13` |
| `covering_baseb_2class.cpp` | 2-class universal base-$b$ coverings ($b \in \{3,4,6,10\}$) & concrete sub-64-bit exceptions. | `./build/covering_baseb_2class` | Beats 1-class on `b=4`: `14/15` (`+154` dig), `b=10`: `11/12` (`+138` dig); `13` MR-verified sub-64-bit exceptions (`0` hits). | `1.52 s` | `topic-batch-15` |
