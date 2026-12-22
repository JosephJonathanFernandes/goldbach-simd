---
description: Review staged changes (or a provided git diff range) against goldbach-simd invariants and portability rules.
agent: reviewer
subtask: true
---

Review the following diff in `goldbach-simd`. If arguments were passed, inspect `$ARGUMENTS`; otherwise inspect staged changes (`git diff --cached`) and, if empty, unstaged changes (`git diff`).

Check strictly for:
- C++ portability (no `__int128`, no `-march=native` in CI/release, `-Wall -Wextra -Wpedantic -Werror` safety, `include/sieve.hpp` reuse).
- Mathematical & zero-hallucination integrity (exact numbers, theorem vs. conjecture labeling, cited URLs in `docs/prior_art.md`).
- Verifier/hygiene completeness (`scripts/verify_all.py` registration, `.gitignore` entry for new binaries, no `\operatorname`/`\mathbin`/`\stackrel` in `.md`, no committed binaries/`.ckpt`/`.csv`).

Status snapshot:
!`git status --short`

Diff to review:
!`git diff --cached`
