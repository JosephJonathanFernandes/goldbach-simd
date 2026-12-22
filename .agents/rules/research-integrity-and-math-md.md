---
trigger: glob
globs:
  - "RESEARCH.md"
  - "README.md"
  - "OEIS_SUBMISSIONS.md"
  - "docs/**/*.md"
  - "paper/**/*.tex"
---

# Research Integrity & Math Markdown Rules

- Never invent, estimate from memory, or silently alter any number, sequence term, percentage, runtime, or literature claim; every value must trace to a reproducible command in this repo.
- Separate **Theorems** (complete proofs), **Computational observations** (command + range + hardware), and **Conjectures / heuristics** (labeled explicitly).
- Keep conservative framing ("preprint draft", "candidate OEIS sequence", "heuristic upper bound" — never "arXiv-ready" or "proven" without independent review).
- In Markdown files (`.md`), avoid `\operatorname`, `\mathbin`, and `\stackrel` so GitHub MathJax renders every expression cleanly (use `\mathrm{...}`, `\bmod`, or plain text instead).
- Cite live-verified URLs for any prior-art claims in `docs/prior_art.md` and keep BibTeX entries synchronized in `paper/references.bib`.
- Run `python3 scripts/verify_oeis_programs.py` after editing `OEIS_SUBMISSIONS.md`, and run `python3 scripts/audit_and_package.py` after doc/paper updates.
