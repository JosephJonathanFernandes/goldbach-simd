# Contributing to `goldbach-simd`

## Building Locally

Linux / macOS / MSYS2:

```bash
make
# or compile a single target directly:
g++ -O3 -march=native -std=c++17 -pthread goldbach.cpp -o goldbach
```

Windows (MinGW GCC):

```powershell
g++ -O3 -march=native -std=c++14 goldbach.cpp -o goldbach.exe
```

## Running Tests

Run the C++ verification smoke tests and all independent Python checks before opening a PR:

```bash
make test
# or directly:
python3 scripts/verify_all.py
```

## Adding an Experiment

1. Choose a clear, descriptive filename (matching the topic of the experiment) and compile cleanly with `-Wall -Wextra`.
2. Include a built-in self-test or theorem/invariant mode where applicable so correctness can be checked independently of full-scale runs.
3. Add or update an independent pure-Python check in `scripts/` (and register it in `scripts/verify_all.py`) to cross-verify new sequences, constructions, or counts.
4. Clearly label heuristics, empirical observations, and conjectures—never present unproved bounds or conjectures as theorems, and include exact reproduction commands and hardware specs for any reported benchmarks.
5. Never commit compiled binaries, `.ckpt` checkpoint files, or temporary `.csv` outputs.

## Opening a Pull Request

- Keep changes focused on a dedicated branch.
- Verify `git status` shows no untracked or committed binaries.
- Confirm `python3 scripts/verify_all.py` passes completely before requesting review.
