"""Audit Markdown/LaTeX/BibTeX consistency and package a self-contained arXiv tarball."""
import os
import re
import shutil
import tarfile
import tempfile


def main():
    # 1. Audit Markdown files for forbidden GitHub MathJax macros & missing images
    md_files = (
        "README.md",
        "RESEARCH.md",
        "OEIS_SUBMISSIONS.md",
        "CONTRIBUTING.md",
        "docs/README.md",
        "docs/prior_art.md",
        "docs/verification.md",
        "docs/blog_avx2_sieve.md",
        "docs/RELEASE.md",
        "paper/README.md",
    )
    for md in md_files:
        with open(md, encoding="utf-8") as fh:
            txt = fh.read()
        for bad in ("\\operatorname", "\\mathbin", "\\stackrel"):
            assert bad not in txt, f"{bad} found in {md}"
        for m in re.finditer(r"!\[[^\]]*\]\(([^)]+)\)", txt):
            img = m.group(1)
            if img.startswith(("http://", "https://")):
                continue
            rel = os.path.normpath(os.path.join(os.path.dirname(md), img))
            assert os.path.exists(rel) or os.path.exists(img), f"Missing image {img} in {md}"
        print(f"MD audit OK: {md}")

    # 2. Audit LaTeX paper syntax, unescaped &, labels, BibTeX citations, and figures
    tex_path = os.path.join("paper", "carry_optimal_goldbach.tex")
    bib_path = os.path.join("paper", "references.bib")
    with open(tex_path, encoding="utf-8") as fh:
        tex = fh.read()
    with open(bib_path, encoding="utf-8") as fh:
        bib = fh.read()

    assert tex.count("{") == tex.count("}"), f"Unbalanced braces: {tex.count('{')} vs {tex.count('}')}"
    begins = re.findall(r"\\begin\{([^}]+)\}", tex)
    ends = re.findall(r"\\end\{([^}]+)\}", tex)
    assert sorted(begins) == sorted(ends), f"Unbalanced envs: {begins} vs {ends}"

    in_tab = False
    for i, ln in enumerate(tex.splitlines(), 1):
        if r"\begin{tabular}" in ln:
            in_tab = True
        if r"\end{tabular}" in ln:
            in_tab = False
        if not in_tab:
            unescaped = re.findall(r"(?<!\\)&", ln)
            assert not unescaped, f"Unescaped '&' in {tex_path} line {i}: {ln}"

    labels = set(re.findall(r"\\label\{([^}]+)\}", tex))
    refs = set(re.findall(r"\\ref\{([^}]+)\}", tex))
    assert refs <= labels, f"Undefined refs: {refs - labels}"

    bib_keys = set(re.findall(r"@\w+\{([^,\s]+),", bib))
    cited_keys = set()
    for group in re.findall(r"\\cite\{([^}]+)\}", tex):
        for k in group.split(","):
            cited_keys.add(k.strip())
    assert cited_keys <= bib_keys, f"Undefined cites in references.bib: {cited_keys - bib_keys}"

    figs = re.findall(r"\\includegraphics(?:\[[^\]]*\])?\{([^}]+)\}", tex)
    for f in figs:
        rel = os.path.normpath(os.path.join("paper", f))
        assert os.path.exists(rel), f"Missing LaTeX figure: {rel}"
    print(f"LaTeX+BibTeX audit OK: {len(begins)} envs, {len(refs)} refs, {len(cited_keys)} cites, {len(figs)} figs")

    # 3. Package self-contained arXiv tarball with flat figures/ paths + references.bib
    out_tar = os.path.join("paper", "arxiv_submission.tar.gz")
    with tempfile.TemporaryDirectory() as tmp:
        os.makedirs(os.path.join(tmp, "figures"), exist_ok=True)
        arxiv_tex = tex.replace("../figures/", "figures/")
        with open(os.path.join(tmp, "carry_optimal_goldbach.tex"), "w", encoding="utf-8", newline="\n") as fh:
            fh.write(arxiv_tex)
        shutil.copy2(bib_path, os.path.join(tmp, "references.bib"))
        for f in figs:
            src = os.path.normpath(os.path.join("paper", f))
            shutil.copy2(src, os.path.join(tmp, "figures", os.path.basename(src)))
        with tarfile.open(out_tar, "w:gz") as tf:
            tf.add(os.path.join(tmp, "carry_optimal_goldbach.tex"), arcname="carry_optimal_goldbach.tex")
            tf.add(os.path.join(tmp, "references.bib"), arcname="references.bib")
            for f in figs:
                bn = os.path.basename(f)
                tf.add(os.path.join(tmp, "figures", bn), arcname=f"figures/{bn}")

    with tarfile.open(out_tar, "r:gz") as tf:
        print(f"Packaged {out_tar}:")
        for m in tf.getmembers():
            print(f"  {m.name} ({m.size} bytes)")


if __name__ == "__main__":
    main()
