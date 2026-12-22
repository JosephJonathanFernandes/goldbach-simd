---
description: Build core targets cleanly and run tests/run_tests.py plus scripts/verify_all.py.
agent: verifier
subtask: true
---

Run the full `goldbach-simd` verification flow (optional extra focus: `$ARGUMENTS`):

1. Build `src/goldbach.cpp` and `src/baseline.cpp` into `build/` with `-Wall -Wextra -Wpedantic -Werror -Iinclude` (Windows MinGW 6.3.0: `-std=c++14`, no `-pthread`; Linux/macOS: `-std=c++17 -pthread`).
2. Run `python3 tests/run_tests.py` (`python` on Windows).
3. Run `python3 -u scripts/verify_all.py` (`python -u` on Windows).
4. If `$ARGUMENTS` mentions `shard`, also run `python3 scripts/shard_coordinator.py --self-test`.
5. Report exact pass/fail totals, exit codes, and timings; clean `build/` only if requested.
