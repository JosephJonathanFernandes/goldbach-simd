---
name: paper-and-oeis-audit
description: >-
  Update and audit the LaTeX preprint draft, BibTeX references, OEIS candidate
  entries, and prior-art ledger while enforcing theorem vs. conjecture labeling
  and program reproducibility. Use when editing paper/, OEIS_SUBMISSIONS.md,
  docs/prior_art.md, or preparing a publication/release snapshot.
---

# Paper and OEIS Audit

## Steps

1. **Check claim classification before editing:**
   - Place every statement in its exact category: **Theorem** (complete proof), **Computational observation** (exact command + range + hardware), or **Conjecture / heuristic** (explicitly labeled as unproved).
   - Keep wording conservative ("preprint draft", "candidate OEIS sequence", "heuristic upper bound" — never "arXiv-ready" or "proven" without review).

2. **Verify prior art & citations:**
   - Record every literature/arXiv/OEIS claim with a live-verified URL in `docs/prior_art.md`.
   - Ensure corresponding BibTeX entries exist in `paper/references.bib` and are cited in `paper/carry_optimal_goldbach.tex`.

3. **Verify OEIS program reproducibility:**
   - Whenever `OEIS_SUBMISSIONS.md` changes, run `python3 scripts/verify_oeis_programs.py`.
   - Keep only independently verified terms in submitted sequences.

4. **Run the repository audit & packaging check:**
   - Run `python3 scripts/audit_and_package.py` to check Markdown/LaTeX consistency and figures.
   - If only the gzip timestamp of `paper/arxiv_submission.tar.gz` changed (no content change), restore it with `git checkout -- paper/arxiv_submission.tar.gz`.

5. **Compile LaTeX (when TeX Live / latexmk is available):**
   - Run `cd paper && latexmk -pdf -bibtex -interaction=nonstopmode -halt-on-error carry_optimal_goldbach.tex` and ensure zero errors.
   - Otherwise rely on the `latex-build` job in `.github/workflows/ci.yml` and report that local LaTeX was not installed.
