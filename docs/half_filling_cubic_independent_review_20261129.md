# Independent review report — 29 November 2026

The reviewer reports reconstructing the Hamiltonian from the hopping entries in the draft, using exact symbolic arithmetic and the projector commutation and idempotency equations rather than contour quadrature or the original residue implementation.

- The effective spin spectrum, simple lowest coefficient \(-48\), and next coefficient \(-32\) reproduced exactly. All local-probe constant, linear and quadratic coefficients vanished in both channels. The limiting rescaled \((U^2R_{\rm tot},U^6R_1,U^4R_1/R_{\rm tot})\) was \((12,48,4)\) for both addition and removal. The analytical cancellation argument and the sharpness witness for the limiting half-filled ground state were independently reviewed.
- The separately reconstructed finite-\(U\) control reproduced the reported normalized residues. The reviewer reports a maximum absolute discrepancy of \(2.94\times10^{-7}\) over all rescaled quantities and a pass of all three new figure checksums. This is independent numerical replay, not a continuous enclosure or an exponent fit.
- The initial eight-file package contained the draft and figure, not the full archive with the proof and Lean sources. The follow-up below supersedes that delivery limitation.

## Follow-up: complete replacement archive

The reviewer received `half_filling_cubic_review_v2_20261129.tar.gz` (outer SHA-256 `0a07f3e402fd571301fca96162802b68372094f72dd855373cc820e3c67da32f`) and reports verifying all 91 archive members, all 90 payload hashes, the unchanged frozen v1.0 manifest, all 11 editorial dependencies and all 18 figure-file checksums. The fresh exact JSON replay was byte-for-byte identical, including all 240 quadratic operator checks; the alternate cubic witness calculation also passed.

The cross-environment finite-\(U\) replay passed with a maximum absolute difference of \(2.94\times10^{-7}\) and maximum relative difference of \(6.12\times10^{-9}\) across the rescaled quantities. The floating-point records were **not** byte-identical across those environments.

The reviewer passed the Lean statement and proof-structure review, explicitly checking that the projected identity uses actual fermionic hopping and onsite pair operators rather than taking the path identity as a hypothesis. At that stage Lean 4.35.0 and Lake were unavailable in the review environment, so kernel execution was deferred.

## Independent Lean kernel replay — passed

The reviewer subsequently installed the pinned Lean 4.35.0 compiler on Linux, retrieved all nine pinned dependencies, and rebuilt the mathematical modules from a fresh extraction of the same verified replacement archive.

| Check | Reviewer-reported result |
|---|---:|
| Project modules built | 20/20 |
| Axiom audit scripts passed | 6/6 |
| Declarations audited | 45/45 |
| `sorryAx` or unexpected axioms | None detected |

This closes the independent kernel replay gate for the formal statements in this archive. It does not extend Lean coverage to the analytical Riesz-projector argument or establish publication priority. The reviewed archive remains byte-for-byte unchanged; this receipt is outside it.
