# Frontier Sieve Benchmarks (`research/frontiers`)

Full-scale deterministic frontier sweeps built on the cache-blocked AVX2 segmented sieve.

| Program | Research Question | Command | Expected Result | Recorded Runtime | Last Verified Commit |
|---|---|---|---|---|---|
| `research_suite.cpp` | Lemoine's conjecture ($n = p + 2q$) to $10^{12}$, Twin-Prime Goldbach (`A007534`) to $10^{11}$, Carry-Optimal census, and $p_{\min}$ Shannon entropy / MI at $10^{10}$. | `./build/research_suite lemoine 1e12`<br>`./build/research_suite twin 1e11`<br>`./build/research_suite entropy 1e10` | Lemoine $10^{12}$: `0` exceptions, max $q_{\min} = 3079$; Twin $10^{11}$: `34` exceptions in $[4, 10^{11}]$ (max `4208`); Entropy $10^{10}$: `4.8616 bits` (see [`RESEARCH.md`](../../RESEARCH.md)). | Lemoine $10^{12}$: `277.8 s` (12T)<br>Twin $10^{11}$: `413.3 s` (12T)<br>Entropy $10^{10}$: `38.1 s` (12T) | `b1c5c23` |
