# Release & Zenodo DOI Guide (`goldbach-simd`)

## 1. Automated Binary Release Workflow (`.github/workflows/release.yml`)

Pushing any version tag matching `v*` builds portable (non-`-march=native`, runtime-CPUID `AVX2`/`SSE2`/`Scalar`) binaries for Linux and Windows, runs `--self-test-mr` and `1e7` smoke checks on both binaries, creates a source archive plus `SHA256SUMS.txt`, and publishes a GitHub Release:

```bash
git tag v0.1.0-draft
git push origin v0.1.0-draft
```

## 2. Archiving on Zenodo for a Persistent DOI

1. Sign in at [Zenodo GitHub Integration](https://zenodo.org/account/settings/github/) with your GitHub account.
2. Toggle `JosephJonathanFernandes/goldbach-simd` **ON**.
3. Create and push the release tag (`v0.1.0-draft` or later) on GitHub (requires GitHub Release publication, which `.github/workflows/release.yml` performs automatically on tag push).
4. Copy the minted Zenodo DOI badge back into `README.md` and `CITATION.cff`.
