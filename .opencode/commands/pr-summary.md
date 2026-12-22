---
description: Draft a factual pull-request summary from git diff main...HEAD using verified numbers only.
---

Draft a concise GitHub PR title and markdown body comparing `$ARGUMENTS` (default: `main...HEAD`).

Include:
1. A 1–2 sentence overview of the changes.
2. Bullet points grouped by component (`src/`, `research/<topic>/`, `scripts/`, `docs/`, `paper/`).
3. Exact commands run and verification results copied verbatim from tool output (never invent numbers or claim unrun checks passed).
4. Any follow-ups or caveats (e.g., local LaTeX not installed, unreviewed conjectures).

Current branch and commit history:
!`git branch --show-current`
!`git log -n 10 --oneline`

Changed files against `main`:
!`git diff --stat main...HEAD`
