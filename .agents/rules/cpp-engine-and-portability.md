---
trigger: glob
globs:
  - "src/**/*.cpp"
  - "include/**/*.hpp"
  - "research/**/*.cpp"
---

# C++ Engine & Portability Rules

- Core targets (`src/goldbach.cpp`, `src/baseline.cpp`) must compile cleanly with `-Wall -Wextra -Wpedantic -Werror` on Linux/macOS (`-std=c++17`) and Windows MinGW 32-bit GCC 6.3.0 (`-std=c++14`).
- New research targets (`research/*/*.cpp`) must compile with `-Wall -Wextra -Werror -Wno-format -Iinclude` and reuse `include/sieve.hpp` (`gb::build_odd_bitset`, `gb::is_odd_prime`) instead of duplicating sieve code. (Legacy targets use `-Wall -Wextra -Wno-format` in `Makefile` and `-Wall -Wno-format` in `.github/workflows/ci.yml`.)
- Never use `__int128` (unsupported on 32-bit MinGW) or `-march=native` in CI/release builds; guard x86 intrinsics for ARM64 scalar builds and preserve runtime CPUID dispatch (`AVX2`/`SSE2`/`SCALAR`).
- Keep atomic checkpoint integrity (`GBCKPT1` header + FNV-1a checksum) and deterministic 64-bit Miller–Rabin self-test (`--self-test-mr`) passing.
- Use the repo's portable `GB_WIN32_THREADS` / `std::thread` wrapper in multithreaded research programs and include `#define __USE_MINGW_ANSI_STDIO 1` when printing `%llu`.
- Keep changes to `src/` accompanied by passing `tests/run_tests.py` and same-machine before/after benchmarks if performance-sensitive.
