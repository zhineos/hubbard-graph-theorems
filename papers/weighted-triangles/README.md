# Weighted Triangle Identities for Projected Hubbard Hamiltonians and Virtual Doublon Paths

Public identity: **Weighted Triangle Identities**. Release archives are named `weighted-triangles-vX.Y.Z`.

**Release v1.0.0**, archived as [doi:10.5281/zenodo.24723204](https://doi.org/10.5281/zenodo.24723204). Target journal: Physical Review B. Author: D. Souza, with no affiliation, as for arXiv:2611.19929. The acknowledgments follow that paper: Claude, GPT and DeepSeek, no external funding. The mathematics and both independent Lean replays are complete. See the [replay receipt](../../docs/weighted_triangle_kernel_replay_receipt_20261129.md).

| File | Content |
|---|---|
| `weighted_triangles.tex` | **Preprint edition**: two-column `zpreprint` style (Libertinus text and math), 6 pages. Build this file for the preprint |
| `weighted_triangles_prb.tex` | **Journal edition** for Physical Review B: REVTeX 4.2, same text |
| `weighted_triangles_body.tex` | The text, shared by both editions |
| `macros.tex` | Macros shared by both editions |
| `weighted_triangles_supplement.tex` | Supplemental Material (one-column `zpreprint`): conventions, full proofs, filling algebra, particle–hole map, variance remainder, three- and six-site examples, comparison with the fcc high-temperature coefficients, Lean map and replay |
| `zpreprint.sty` | Two-column preprint style shared with Excess-Doublon Spectral Selection (keep the copies identical) |
| `references.bib` | Frozen bibliography. Every entry is checked against its DOI landing page, arXiv abstract or the reviewed bibliography of arXiv:2611.19929 |
| `figures/fig_triangle_paths.tex` | Fig. 1(a–c): TikZ routes, drawn at natural size in the visual language of arXiv:2611.19929 |
| `figures/plot_filling.py` → `fig_filling.pdf` | Fig. 1(d,e): closed-form large-$`N`$ coefficients; no data input |
| `figures/plot_ring.py` → `fig_ring.pdf` | Fig. 2: three-site flux contrast; reads `results/triangle_simulator_20261128.json` and `results/three_site_variance_series_20261129.json` after checking their SHA-256 |

## Build

From this directory. Outputs go to the ignored `.build/`, and no LaTeX output is tracked. The release package will carry the final PDFs and their checksums.

```sh
export SOURCE_DATE_EPOCH=1795906800 FORCE_SOURCE_DATE=1
mkdir -p .build
for f in weighted_triangles weighted_triangles_prb weighted_triangles_supplement; do
  pdflatex -output-directory=.build $f.tex
  (cd .build && BIBINPUTS=.:..: bibtex $f)
  pdflatex -output-directory=.build $f.tex
  pdflatex -output-directory=.build $f.tex
done
```

The preprint style needs these TeX Live packages besides the basic scheme: `libertinus`, `libertinus-type1`, `libertinust1math`, `stix`, `titlesec`, `environ`, `trimspaces`, `caption`. Install them with `tlmgr install …`, or `tlmgr --usermode install …` after `tlmgr init-usertree` when the system tree is read-only.

Figures are typeset through Matplotlib's pgf backend with pdflatex, so their labels use the manuscript fonts (`../figstyle.py`). With pdflatex on `PATH`, NumPy and Matplotlib:

```sh
python3 -B figures/plot_filling.py
python3 -B figures/plot_ring.py
```

## Sources of each statement

| Statement | Source in this repository |
|---|---|
| Theorems 1–2, Lemma 1 | [`docs/weighted_triangle_moments.md`](../../docs/weighted_triangle_moments.md), [`docs/weighted_triangle_companion_v1.0.md`](../../docs/weighted_triangle_companion_v1.0.md); Lean `HubbardGraphTheorems.TriangleSector` |
| Exact checks (440 cases) | `checks/triangle_traces.py` |
| Three- and six-site examples, Table I, Fig. 2 | [`docs/triangle_simulator_exact_benchmarks.md`](../../docs/triangle_simulator_exact_benchmarks.md), `checks/triangle_simulator.py`, `results/triangle_simulator_20261128.json` |
| Grand-canonical form, prior-art boundary | [`docs/weighted_triangle_prior_art.md`](../../docs/weighted_triangle_prior_art.md) |
| fcc coefficients versus Henderson–Oitmaa–Ashley (1992), sign convention | `checks/henderson_fcc_comparison.py` → `results/henderson_fcc_comparison_20261129.json` (exact) |
| Three-site series $-8t^3/U+104t^5/U^3$, Table I | `checks/three_site_variance_series.py` → `results/three_site_variance_series_20261129.json` (exact) |
| Independent replays | [`docs/weighted_triangle_independent_review_20261128.md`](../../docs/weighted_triangle_independent_review_20261128.md) (numerical), [`docs/weighted_triangle_kernel_replay_receipt_20261129.md`](../../docs/weighted_triangle_kernel_replay_receipt_20261129.md) (Lean) |

The full statement-by-statement map is [`EVIDENCE.md`](../../EVIDENCE.md#weighted-triangle-identities). No priority is claimed for the triangle mechanism itself; see the Introduction and the prior-art audit.
