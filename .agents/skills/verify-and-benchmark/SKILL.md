---
name: verify-and-benchmark
description: >-
  Run the core C++ engine correctness tests, all 21 verification suites in
  scripts/verify_all.py, shard coordinator self-test, optional sanitizers, and
  reproducible benchmarks. Use before merging PRs or after modifying src/,
  include/, scripts/, or performance-critical code.
---

# Verify and Benchmark

## Steps

1. **Build core binaries pedantically (0 warnings allowed):**
   - Linux/macOS:
     `g++ -O3 -std=c++17 -Wall -Wextra -Wpedantic -Werror -Iinclude -pthread src/goldbach.cpp -o build/goldbach`
     `g++ -O3 -std=c++17 -Wall -Wextra -Wpedantic -Werror -Iinclude src/baseline.cpp -o build/baseline`
   - Windows MinGW GCC 6.3.0: use `-std=c++14`, omit `-pthread`, and emit `.exe`.

2. **Run core engine tests (6 groups):**
   - `python3 tests/run_tests.py` (`python tests/run_tests.py` on Windows).
   - Confirms $\pi(10^1 \dots 10^9)$, boundary differential tests, AVX2/SSE2/scalar equivalence, mid-run checkpoint kill+resume and corruption rejection, 64-bit MR self-test (25 cases), and high-offset `--range` slices ($10^{12}, 10^{15}$).

3. **Run master mathematical verification & audit suite:**
   - `python3 -u scripts/verify_all.py` (must report `N / N VERIFICATION SUITES OK` — currently 20 verifiers + `audit_and_package.py` = 21 suites).
   - If modifying `research/carry/gosper_hunt.cpp` or `a(1)..a(13)`, also run the standalone heavy verifier `python3 scripts/verify_a1_to_a13_independent.py` (~78 s).
   - If distributed sharding changed, run `python3 scripts/shard_coordinator.py --self-test`.

4. **Run Linux sanitizers when changing `src/` or `include/` (if on Linux):**
   - ASan + UBSan: compile `src/goldbach.cpp` and `src/baseline.cpp` with `-O1 -g -fsanitize=address,undefined -fno-omit-frame-pointer` and run `--self-test-mr`, `10000000 2`, `--range 1048576 20000000 2`, and `baseline_asan 1000000`.
   - TSan: compile `src/goldbach.cpp` with `-O1 -g -fsanitize=thread` and run `10000000 4` and `--range 1048576 20000000 4`.

5. **Benchmark performance changes (same machine, before & after):**
   - Run `python3 scripts/reproduce_benchmarks.py` (or `scripts/reproduce_benchmarks.sh`) and record hardware info in `docs/benchmarks.json`.
   - Compare 1-thread vs 1-thread and multi-thread vs multi-thread; verify identical outputs.

6. **Clean temporary outputs:**
   - Remove `build/` and any temporary `*.ckpt` files created during testing.
   - Restore timestamp-only changes to `paper/arxiv_submission.tar.gz` via `git checkout -- paper/arxiv_submission.tar.gz`.
