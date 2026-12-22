# `goldbach-simd` Agent Instructions

C++17 / Python HPC engine and experimental number-theory suite for Goldbach/Lemoine verification and carry-optimal additive prime partitions. Preprint draft — results are not yet independently peer-reviewed.

## Architecture Map

- `src/goldbach.cpp`, `src/baseline.cpp` — core engine (runtime CPUID dispatch: AVX2/SSE2/scalar + atomic `GBCKPT1` checkpoints + 64-bit Miller–Rabin fallback) and reference baseline.
- `include/sieve.hpp` — shared odd-only bitset sieve header (`gb::build_odd_bitset`, `gb::is_odd_prime`).
- `research/` — 7 experiment families (`base_b/`, `carry/`, `covering/`, `frontiers/`, `graphs/`, `lemoine/`, `variants/`), each with a `README.md`.
- `tests/run_tests.py` — 6-group engine correctness suite (known $\pi(10^k)$, differential slices, SIMD equivalence, checkpoint/resume & corruption, MR self-test, high-offset `--range`).
- `scripts/` — 20 pure-Python verifiers + `audit_and_package.py` (`21` suites via `scripts/verify_all.py`), standalone `verify_a1_to_a13_independent.py`, `reproduce_benchmarks.py`, `shard_coordinator.py`, and plotting scripts.
- `paper/` — LaTeX preprint draft (`carry_optimal_goldbach.tex`), `references.bib`, and `arxiv_submission.tar.gz`.
- `docs/` — `prior_art.md`, `verification.md`, `benchmarks.json`, `RELEASE.md`, `blog_avx2_sieve.md`.
- `.github/workflows/` — `ci.yml` (Ubuntu/Windows/macOS, sanitizers, LaTeX), `pages.yml` (`explorer.html` on `main`), `release.yml` (`v*` tags → `dist/` binaries + `SHA256SUMS.txt`).

## Exact Build, Test & Audit Commands

Linux / macOS / MSYS2 (`make core` = pedantic `-Werror` core, `make all` = core + `research/*/*.cpp`):

```bash
make core && make all
g++ -O3 -std=c++17 -Wall -Wextra -Wno-format -Iinclude -pthread research/<topic>/<file>.cpp -o build/<name>
```

Windows MinGW 32-bit GCC 6.3.0 (omit `-pthread`, use `-std=c++14`, emit `.exe`):

```powershell
mkdir build
g++ -O3 -std=c++14 -Wall -Wextra -Wpedantic -Werror -Iinclude src/goldbach.cpp -o build/goldbach.exe
g++ -O3 -std=c++14 -Wall -Wextra -Wpedantic -Werror -Iinclude src/baseline.cpp -o build/baseline.exe
```

Sanitizers (Linux CI only):

```bash
g++ -O1 -g -fsanitize=address,undefined -fno-omit-frame-pointer -std=c++17 -Wall -Wextra -Wpedantic -Werror -Iinclude -pthread src/goldbach.cpp -o build/goldbach_asan
g++ -O1 -g -fsanitize=thread -std=c++17 -Wall -Wextra -Wpedantic -Werror -Iinclude -pthread src/goldbach.cpp -o build/goldbach_tsan
```

Tests, verification, benchmarks & LaTeX (`python` on Windows):

```bash
python3 tests/run_tests.py                 # 6 engine correctness groups
python3 scripts/verify_all.py              # 20 verifiers + audit_and_package.py (21 suites)
make test                                  # smoke tests + run_tests.py + verify_all.py
python3 scripts/shard_coordinator.py --self-test
python3 scripts/reproduce_benchmarks.py    # or scripts/reproduce_benchmarks.sh / make bench
cd paper && latexmk -pdf -bibtex -interaction=nonstopmode -halt-on-error carry_optimal_goldbach.tex
```

## Critical Invariants

- **Zero hallucination:** Every number, sequence, runtime, and count written to docs, PRs, or papers must come directly from command output in this repo. Never invent, round silently, or guess unregenerated results.
- **Label claims honestly:** Separate proved theorems, empirical observations, heuristics, and conjectures. Cite live-verified URLs for prior art (`docs/prior_art.md`).
- **Portability first:** Do not use `__int128` (breaks 32-bit MinGW GCC 6.3.0) or `-march=native` in CI/release builds. Use the repo's Win32/`std::thread` wrapper in multithreaded research programs.
- **Before/after benchmarks:** Performance changes to `src/` require identical output across `tests/run_tests.py` and same-machine benchmark comparison.
- **Git hygiene:** Never commit binaries (`build/`, `*.exe`, extensionless experiment binaries), `*.ckpt`, or `*.csv`. Leave untracked local root `*.exe` / `*.ckpt` files untouched. Restore timestamp-only diffs to `paper/arxiv_submission.tar.gz` before committing (`git checkout -- paper/arxiv_submission.tar.gz`).
- **LaTeX/Markdown safety:** Avoid `\operatorname`, `\mathbin`, and `\stackrel` in `.md` files (breaks GitHub MathJax rendering).
- **Workflow:** Work on a dedicated branch per task/batch and open a PR against `main`.
