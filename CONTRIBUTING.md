# Contributing to `goldbach-simd`

## Building Locally

Linux / macOS / MSYS2:

```bash
make
# or compile a single target directly:
mkdir -p build
g++ -O3 -march=native -std=c++17 -Iinclude -pthread src/goldbach.cpp -o build/goldbach
```

Windows (MinGW GCC):

```powershell
mkdir build
g++ -O3 -march=native -std=c++14 -Iinclude src/goldbach.cpp -o build/goldbach.exe
```

## Running Tests

Run the C++ verification smoke tests and all independent Python checks before opening a PR:

```bash
make test
# or directly:
python3 scripts/verify_all.py
```

## Adding an Experiment

1. Place new experiment sources under the matching `research/<topic>/` folder (with a concise entry in that folder's `README.md`) and ensure it compiles cleanly with `-Wall -Wextra -Iinclude`.
2. Include a built-in self-test or theorem/invariant mode where applicable so correctness can be checked independently of full-scale runs.
3. Add or update an independent pure-Python check in `scripts/` (and register it in `scripts/verify_all.py`) to cross-verify new sequences, constructions, or counts.
4. Clearly label heuristics, empirical observations, and conjectures—never present unproved bounds or conjectures as theorems, and include exact reproduction commands and hardware specs for any reported benchmarks.
5. Never commit compiled binaries, `.ckpt` checkpoint files, or temporary `.csv` outputs.

## Opening a Pull Request

- Keep changes focused on a dedicated branch.
- Verify `git status` shows no untracked or committed binaries.
- Confirm `python3 scripts/verify_all.py` passes completely before requesting review.
