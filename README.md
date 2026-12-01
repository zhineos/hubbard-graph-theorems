# hubbard-graph-theorems

<p align="center">
  <picture>
    <source media="(prefers-color-scheme: dark)" srcset="docs/figures/overview-banner-dark.svg">
    <img src="docs/figures/overview-banner.svg" width="100%"
         alt="A patch of a triangular lattice with occupied and empty sites. A blue arrow loop carries one particle around a triangle of empty sites; a green arrow pair shows a down-spin hopping onto an up-spin neighbour, creating a virtual doublon of cost U, and returning. Beside it: Weighted triangle identities, the traces of T0 cubed and T0 V depend on h only through C3 = Tr h cubed; Excess-doublon spectral selection, at half filling the excess-one group holds a fraction O(U^-4) of the pair weight.">
  </picture>
</p>

Exact results on finite Hubbard graphs that build on the projected-graph spectral-moment work, with machine-checked proofs where stated. Part of the research programme *Geometry, Spectral Selection and Dynamics in Correlated Fermion Systems*.

Release v1.0.0 is archived on Zenodo as [doi:10.5281/zenodo.24723204](https://doi.org/10.5281/zenodo.24723204); both manuscripts cite this version.

| Paper | Result | Lean | Independent kernel replay |
|---|---|---|---|
| **Weighted Triangle Identities**: *Weighted Triangle Identities for Projected Hubbard Hamiltonians and Virtual Doublon Paths* ([`papers/weighted-triangles/`](papers/weighted-triangles/)) | Two weighted triangle trace identities: the projected third moment and the virtual-doublon cross trace. Both are proportional to $C_3=\mathrm{Tr}h^3$. | 5 modules, 4 audits, 38 declarations | Passed, 29 Nov 2026 ([receipt](docs/weighted_triangle_kernel_replay_receipt_20261129.md)) |
| **Excess-Doublon Spectral Selection**: *Fourth-Power Suppression of Excess-Doublon Weight in Half-Filled Hubbard Pair Spectra* ([`papers/excess-doublon-selection/`](papers/excess-doublon-selection/)) | Cubic amplitude bound into the isolated excess-one group; $R_1/R_{\rm tot}=O(U^{-4})$; complete allocation $R_0/R_{\rm tot}=1-O(U^{-4})$ | 6 modules, 6 audits, 45 declarations | Passed, 29 Nov 2026 ([report](docs/half_filling_cubic_independent_review_20261129.md#independent-lean-kernel-replay--passed)) |

The Riesz-projector representation, the coefficient identification and the grade-support step of the allocation corollary are analytical proofs, not Lean theorems. No publication priority is asserted. See the prior-art notes in `docs/`.

## Relation to `hubbard-spectral-moments`

This repository **depends on** the released library and does not fork it:

- foundational paper: arXiv:2611.19929;
- software: [hubbard-spectral-moments](https://github.com/zhineos/hubbard-spectral-moments), Zenodo concept DOI [10.5281/zenodo.24244236](https://doi.org/10.5281/zenodo.24244236).

`lean/lakefile.toml` requires `HubbardMoments` at the **v1.1.0** release tag, and `lean/lake-manifest.json` pins every dependency, including Mathlib for Lean 4.35.0.

New modules use the module root `HubbardGraphTheorems.*`. Their Lean namespace remains `HubbardMoments`, so declaration names are identical to those in the replayed review archives, e.g. `HubbardMoments.weighted_projected_third_moment`.

## Layout

| Path | Contents |
|---|---|
| `docs/` | Proofs, frozen v1.0 statements, reviews, receipts, prior-art audits; `docs/figures/` holds the README banner and its TikZ source |
| `checks/` | Exact and numerical checks, archive builders, the Lean migration check |
| `lean/` | Lake package: `HubbardGraphTheorems/*.lean` plus `*AxiomAudit.lean` |
| `results/` | Registered outputs with `.sha256` sidecars, and the frozen review archives |
| `papers/weighted-triangles/` | Weighted Triangle Identities manuscript draft (REVTeX), Supplemental Material, bibliography, Figure 1 |
| `papers/excess-doublon-selection/` | Excess-Doublon Spectral Selection manuscript, Supplemental Material, figures, tables and prior-art crosswalk |
| `evidence/finite_density/` | Byte-identical copies of the registered eight-donor records, solvers and verifiers behind Excess-Doublon Spectral Selection Sec. IV ([provenance](evidence/finite_density/README.md)) |
| [`EVIDENCE.md`](EVIDENCE.md) | Every statement of both manuscripts, with its proof or record, the command that reproduces it and any independent check |

## Build and audit

```sh
cd lean
lake build                                    # fetches hubbard-spectral-moments v1.1.0 and Mathlib
for a in *AxiomAudit.lean; do lake env lean "$a"; done
```

Expected: every audited declaration depends on no axioms beyond `propext`, `Classical.choice` and `Quot.sound`, and there is no `sorryAx`. On 29 Nov 2026 all ten audits passed locally, covering 83 declarations.

Python checks need NumPy and SciPy; most records were produced with NumPy 2.3.1, SciPy 1.18.0 and Matplotlib 3.10.5 (two record NumPy 2.5.4; see [`EVIDENCE.md`](EVIDENCE.md)). Run them from the repository root, e.g. `python3 -B checks/half_filling_cubic_control.py --out /tmp/control.json`. [`EVIDENCE.md`](EVIDENCE.md) lists the command for every statement.

## Release packages

`checks/build_paper_release.py` builds a release of Weighted Triangle Identities or Excess-Doublon Spectral Selection from a clean `git archive` export of a commit, so uncommitted edits never enter a release:

```sh
python3 -B checks/build_paper_release.py --paper excess-doublon-selection --tag v1.0.0 --out dist/excess-doublon-selection-v1.0.0
```

The package (in the git-ignored `dist/`) contains:

- the preprint, Supplemental Material and journal PDFs, built with no LaTeX errors, overfull boxes or undefined references;
- the arXiv source bundle, compiled in isolation with pdflatex only and checked to read no file outside itself and to give the same text;
- a snapshot of the whole repository at that commit;
- `RELEASE.md` and `SHA256SUMS`.

Each release must ship its final PDFs and their checksums. A package counts as final only once `\releasedoi` in the paper's `macros.tex` holds the DOI.

## Provenance and frozen records

On 29 November 2026 these files were moved here from uncommitted working files in `hubbard-spectral-moments`. Docs, checks and results were copied byte for byte. The Lean modules moved from `lean/HubbardMoments/` to `lean/HubbardGraphTheorems/`, and their import lines were rewritten; nothing else changed. `python3 -B checks/verify_lean_migration.py` checks this against the frozen archives: 21 files, 23 comparisons.

The sealed manifests `docs/*_v1.0.sha256` and `docs/weighted_triangle_validation.sha256` describe the earlier single-repository layout. They list base-library files and old Lean paths, so verify them against the frozen archives in `results/`, not against this tree. The archives are verified by their `.sha256` sidecars:

- `weighted_triangle_review_v1.0_20261128.tar.gz` (Weighted Triangle Identities);
- `half_filling_cubic_review_v2_20261129.tar.gz` (Excess-Doublon Spectral Selection).

A later review archive, `half_filling_cubic_review_v3_20261129.tar.gz` (v2 plus the allocation corollary and later edits), is not published here: it also contains working records unrelated to these manuscripts. Its SHA-256 remains in `results/half_filling_cubic_review_v3_20261129.tar.gz.sha256`, and referees can request it.

On the same day the Excess-Doublon Spectral Selection manuscript and the finite-density records it cites were moved here from the authors' private working repository (commit `d4e2039`); see [`papers/excess-doublon-selection/README.md`](papers/excess-doublon-selection/README.md) and [`evidence/finite_density/README.md`](evidence/finite_density/README.md). [`EVIDENCE.md`](EVIDENCE.md) maps every statement of the two manuscripts to its proof or record.

Frozen records (files sealed by a manifest, the review archives and dated receipts) are kept byte for byte. Some of them use the earlier numbered working names of the two manuscripts (I for Weighted Triangle Identities, III for Excess-Doublon Spectral Selection) or name the authors' private working repositories, which are not public. Amendments go in new, dated files.

This public repository is exported from the authors' working repository at each release, so its history starts at v1.0.0.

## Citation and license

Author: D. Souza (ORCID 0000-0003-2671-9227). Cite the manuscript you use and this repository: release v1.0.0, [doi:10.5281/zenodo.24723204](https://doi.org/10.5281/zenodo.24723204); see `CITATION.cff`. Licensed under Apache-2.0 (see `LICENSE`), as for the foundational repository.
