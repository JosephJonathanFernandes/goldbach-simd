---
name: add-research-experiment
description: >-
  Add a new CPU-based experimental number-theory program under research/<topic>/,
  compile and run it, add an independent pure-Python verifier registered in
  scripts/verify_all.py, and update repo documentation. Use when implementing a
  new Goldbach, Lemoine, covering-system, graph, or base-b research topic.
---

# Add Research Experiment

## Steps

1. **Choose the matching topic folder** under `research/`:
   - `base_b/` — non-binary bases, mixed-radix, algebraic integer rings
   - `carry/` — binary carry-excess, submask spectra, exception hunts, duals
   - `covering/` — covering-system residue-shift constructions
   - `frontiers/` — large-scale multi-mode suites
   - `graphs/` — prime flip or compatibility graphs
   - `lemoine/` — Lemoine ($n = p + 2q$) and generalizations
   - `variants/` — restricted prime classes, constellations, additive variants

2. **Create `research/<topic>/<name>.cpp`:**
   - Include `"sieve.hpp"` and reuse `gb::build_odd_bitset` / `gb::is_odd_prime`.
   - Use the portable Win32/`std::thread` wrapper (`GB_WIN32_THREADS`) when multithreaded; do not use `__int128`.
   - Include a built-in brute-force theorem/invariant check on a small range returning non-zero on any violation.
   - Start `N` defaults to finish cleanly on a 12-thread laptop CPU (typically seconds).

3. **Compile with warnings-as-errors and run:**
   - Windows MinGW: `g++ -O3 -std=c++14 -Wall -Wextra -Werror -Wno-format -Iinclude research/<topic>/<name>.cpp -o build/<name>.exe`
   - Linux/macOS: `g++ -O3 -std=c++17 -Wall -Wextra -Werror -Wno-format -Iinclude -pthread research/<topic>/<name>.cpp -o build/<name>`
   - Execute `build/<name>` and record exact stdout counts, sequences, and wall-clock runtimes.

4. **Add an independent pure-Python verifier:**
   - Create `scripts/verify_<name>.py` (or a batch verifier `scripts/verify_topic_batchN.py`) using a different/direct algorithm (e.g., deterministic Miller–Rabin + brute-force submasks).
   - Register it in `VERIFIERS` in `scripts/verify_all.py` immediately before `"scripts/audit_and_package.py"`.
   - Run `python scripts/verify_<name>.py` and verify exit code `0`.

5. **Update repository tracking & docs:**
   - Add `<name>` alphabetically to the extensionless-executable list in `.gitignore`.
   - Add a row to `research/<topic>/README.md` (program, question, command, expected result, runtime, branch/commit).
   - Add a concise bullet with exact verified numbers to `RESEARCH.md` (no `\operatorname`, `\mathbin`, or `\stackrel`).

6. **Verify end-to-end & clean up:**
   - Run `python -u scripts/verify_all.py` and confirm every suite passes.
   - Remove `build/` and run `git checkout -- paper/arxiv_submission.tar.gz` before committing on a feature branch.
