# Pre-Submission Release Checklist (JCIM)

This checklist tracks the remaining author- and publisher-supplied metadata
required to freeze a reviewer-accessible release after the computational and
manuscript rebuild checks pass.

## Automated checks (must pass on the tagged commit)

```bash
# 1. Clean-export rebuild of all figures (1–8 + TOC), SI (S1–S13), LaTeX, and PDFs
OMP_NUM_THREADS=1 MKL_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 \
  python scripts/validation/check_manuscript_rebuild.py

# 2. Five worked-example hash-checked replays
OMP_NUM_THREADS=1 MKL_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 \
  python scripts/validation/check_refactor_oracles.py

# 3. Full CPU unit test suite
OMP_NUM_THREADS=1 MKL_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 \
  python -m pytest tests -q
```

## Author & archival metadata to fill before tagging

1. **Author metadata**: Add co-authors, affiliations, ORCIDs, author
   contributions, funding, and competing interests to
   `manuscript/manuscript_draft_v0.md`, `CITATION.cff`, and `pyproject.toml`.
2. **Versioned code & data release**:
   - Deposit the verified compact archival dataset
     (`zenodo_redox_archive_2026-11-23.tar.gz`, 1,106 files, 581,503 bytes,
     SHA-256 `b8585647233b9f3d94cdb925296d9fdf25b6f45347d76dfaaa8166b10d9c9572`,
     currently staged alongside the repo outside git) and the tagged repository
     snapshot on Zenodo (or equivalent archival repository) to obtain a
     persistent DOI.
   - Replace the `[TODO]` placeholders in `manuscript/manuscript_draft_v0.md`
     (header note, Supporting Information DOI/URL, and Data Availability
     Statement) and `CITATION.cff` with the minted DOI and release tag
     (e.g., `v1.0.0-jcim`).
3. **Final rebuild & tag**:
   - Re-run `scripts/manuscript/build_latex.py` and
     `scripts/validation/check_manuscript_rebuild.py` after filling the DOI and
     metadata.
   - Create an annotated git tag (e.g., `git tag -a v1.0.0-jcim -m "JCIM submission release"`)
     and push the tag so reviewers can inspect the exact frozen commit.
