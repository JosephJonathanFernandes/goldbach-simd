---
trigger: glob
globs:
  - "scripts/**/*.py"
  - "tests/**/*.py"
---

# Python Verifiers & Tests Rules

- Mathematical verifiers in `scripts/verify_*.py` must stay independent from the C++ engine they audit: use straightforward Python algorithms (e.g., direct deterministic Miller–Rabin, brute-force submask/digit checks) rather than shelling out to the same optimized logic under test.
- When adding a new verifier, register it in `VERIFIERS` inside `scripts/verify_all.py` immediately before `"scripts/audit_and_package.py"`.
- Keep tests in `tests/run_tests.py` cross-platform across Linux, macOS, and Windows MinGW (probe `-pthread` support, handle `.exe` extensions, and keep polling/timing robust on fast CI runners).
- Assert exact counts, invariants, and sequences with clear failure messages showing expected vs. observed values.
- Never delete or weaken existing test groups in `tests/run_tests.py` or existing verifiers in `scripts/verify_all.py`.
