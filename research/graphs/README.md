# Prime Bit-Flip & Digit-Flip Graphs (`research/graphs`)

Connected components, modular parity walls, Evil/Odious invariants, and digitally delicate primes under Hamming-$k$ and base-$b$ flips.

| Program | Research Question | Command | Expected Result | Recorded Runtime | Last Verified Commit |
|---|---|---|---|---|---|
| `carry_graph.cpp` | Mod-3 Disconnection Theorem in the 1-bit-flip prime graph $\mathcal{G}_1$. | `./build/carry_graph 16777216` | Infinitely many `{3k+1, 3k+2}` strips bridged only at $p=3$; $\max \deg = 10$ at `46349` (`scripts/verify_gauss_graph_rom.py`). | `2^24`: `0.92 s` | `b1c5c23` |
| `flip2_graph.cpp` | Comparison of $\mathcal{G}_{\le 2}$ vs exact 2-bit-flip graph $\mathcal{G}_2$. | `./build/flip2_graph` | $\mathcal{G}_{\le 2}(2^{20})$ 100% connected (`82,024` primes); $\mathcal{G}_2$ separates Evil vs Odious mod-6 strips (`scripts/verify_flip2_eis_sq.py`). | `2^20`: `0.10 s` | `b1c5c23` |
| `flipk_graph.cpp` | Exact $k$-bit-flip taxonomy $\mathcal{G}_3$ and $\mathcal{G}_4$ at $N = 2^{18}$. | `./build/flipk_graph` | $\mathcal{G}_3$: `1` bipartite component (`22,999` primes); $\mathcal{G}_4$: `2` components (`12,372` Odious, `10,627` Evil). | `G_3`: `0.14 s`<br>`G_4`: `0.52 s` | `b1c5c23` |
| `flip_baseb_graph.cpp` | 1-digit-flip prime graphs $\mathcal{G}_1^{(b)}(10^6)$ in bases 3, 4, and 10. | `./build/flip_baseb_graph` | Base 3 Frozen-Ones shatters into `24,496` comps; Base 10 has `5` isolated digitally delicate primes (`A050249`). | `1e6`: `< 0.1 s` | `b1c5c23` |
| `carry_goldbach_graph.cpp` | Carry-optimal Goldbach compatibility graph $\mathcal{H}_0(2^B)$ via SOS-DP BFS & Mersenne–Fermat Isolation Law. | `./build/carry_goldbach_graph 20` | `0` law violations; `82,024` primes, `16.75M` edges, `33` isolated, `maxDist(3)=2`, Fermat hub `65537` (`deg=41,617`), 12-clique. | `B=8..20`: `0.26 s` | `topic-batch-4` |
| `lemoine_carry_graph.cpp` | Zero-carry Lemoine directed graph $\vec{\mathcal{L}}_0(2^B)$ via SOS DP & Mod-8 Out-Degree Dichotomy. | `./build/lemoine_carry_graph 20` | `0` viol./mismatches; `11.88M` edges, `maxOut=22036` (`p=65537`), `maxIn=40975` (`q=2`), `9884` mutual at `B=16`. | `B=8..20`: `0.03 s` | `topic-batch-8` |
| `carry_triangle_graph.cpp` | Triangles, clustering & Fermat-Triangle Identity in $\mathcal{H}_0(2^B)$ (`B = 6..17`). | `./build/carry_triangle_graph 17` | `0` viol./mismatches; `B=17`: `T=8,140,646`, `C_trans=0.03514`, hub `p=65537` (`354,263` = `E(H_0(2^16))`). | `B=6..17`: `2.24 s` | `topic-batch-11` |
