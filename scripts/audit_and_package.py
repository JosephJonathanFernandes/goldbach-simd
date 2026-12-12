"""Audit Markdown/LaTeX consistency and package a self-contained arXiv tarball."""
import os
import re
import shutil
import sys
import tarfile
import tempfile


def main():
    # 1. Audit Markdown files for forbidden GitHub MathJax macros & missing images
    for md in ("README.md", "RESEARCH.md", "OEIS_SUBMISSIONS.md"):
        with open(md, encoding="utf-8") as fh:
            txt = fh.read()
        for bad in ("\\operatorname", "\\mathbin", "\\stackrel"):
            assert bad not in txt, f"{bad} found in {md}"
        for m in re.finditer(r"!\[[^\]]*\]\(([^)]+)\)", txt):
            img = m.group(1)
            if img.startswith(("http://", "https://")):
                continue
            assert os.path.exists(img), f"Missing image {img} in {md}"
        print(f"MD audit OK: {md}")

    # 2. Audit LaTeX paper syntax, labels, citations, and figures
    tex_path = os.path.join("paper", "carry_optimal_goldbach.tex")
    with open(tex_path, encoding="utf-8") as fh:
        tex = fh.read()
    assert tex.count("{") == tex.count("}"), f"Unbalanced braces: {tex.count('{')} vs {tex.count('}')}"
    begins = re.findall(r"\\begin\{([^}]+)\}", tex)
    ends = re.findall(r"\\end\{([^}]+)\}", tex)
    assert sorted(begins) == sorted(ends), f"Unbalanced envs: {begins} vs {ends}"
    labels = set(re.findall(r"\\label\{([^}]+)\}", tex))
    refs = set(re.findall(r"\\ref\{([^}]+)\}", tex))
    assert refs <= labels, f"Undefined refs: {refs - labels}"
    bibs = set(re.findall(r"\\bibitem\{([^}]+)\}", tex))
    cites = set(re.findall(r"\\cite\{([^}]+)\}", tex))
    assert cites <= bibs, f"Undefined cites: {cites - bibs}"
    figs = re.findall(r"\\includegraphics(?:\[[^\]]*\])?\{([^}]+)\}", tex)
    for f in figs:
        rel = os.path.normpath(os.path.join("paper", f))
        assert os.path.exists(rel), f"Missing LaTeX figure: {rel}"
    print(f"LaTeX audit OK: {len(begins)} envs, {len(refs)} refs, {len(cites)} cites, {len(figs)} figs")

    # 3. Package self-contained arXiv tarball with flat figures/ paths
    out_tar = os.path.join("paper", "arxiv_submission.tar.gz")
    with tempfile.TemporaryDirectory() as tmp:
        os.makedirs(os.path.join(tmp, "figures"), exist_ok=True)
        arxiv_tex = tex.replace("../figures/", "figures/")
        with open(os.path.join(tmp, "carry_optimal_goldbach.tex"), "w", encoding="utf-8", newline="\n") as fh:
            fh.write(arxiv_tex)
        for f in figs:
            src = os.path.normpath(os.path.join("paper", f))
            shutil.copy2(src, os.path.join(tmp, "figures", os.path.basename(src)))
        with tarfile.open(out_tar, "w:gz") as tf:
            tf.add(os.path.join(tmp, "carry_optimal_goldbach.tex"), arcname="carry_optimal_goldbach.tex")
            for f in figs:
                bn = os.path.basename(f)
                tf.add(os.path.join(tmp, "figures", bn), arcname=f"figures/{bn}")

    with tarfile.open(out_tar, "r:gz") as tf:
        print(f"Packaged {out_tar}:")
        for m in tf.getmembers():
            print(f"  {m.name} ({m.size} bytes)")


if __name__ == "__main__":
    main()
