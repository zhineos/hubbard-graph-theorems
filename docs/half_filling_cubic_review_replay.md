# Half-filled onsite pair suppression — local review handoff

Start with the [strengthening proof](half_filling_pair_cubic_strengthening.md), [exact-witness supplement](half_filling_cubic_witness_supplement.md), and [independent review report](half_filling_cubic_independent_review_20261129.md). The [prior-art crosswalk](half_filling_pair_cubic_prior_art.md), [finite-\(U\) registration](half_filling_cubic_control_registration.md), and [control results](half_filling_cubic_control_results.md) are separate. The two repositories remain separate inside the archive. The older editorial manifest has all eleven dependencies; all five publication-figure manifests have all fifteen files. The flagship figure for the stronger result and its three-page working draft are separate additions.

## Integrity and replay

The complete local archive must have a top-level `BUNDLE.sha256` plus both repository paths; the eight-file packet previously inspected did not. Verify the outer `.tar.gz.sha256` sidecar, then run `shasum -a 256 -c BUNDLE.sha256` from a fresh extraction. From `structure-to-hamiltonian-validation/`:

```sh
shasum -a 256 -c manuscript/followups/spectral_selection/editorial/editorial.sha256
(cd docs/figures/publication && shasum -a 256 -c F?_story.sha256)
```

The archive contains the sources needed to rebuild both editorial PDFs. It contains the input for replotting the **new** cubic figure. The older raw figure-generation datasets are outside the payload; the older figure files and their complete checksum manifests are included for integrity review.

From `hubbard-spectral-moments/`, with NumPy installed:

```sh
shasum -a 256 -c docs/half_filling_spectral_selection_v1.0.sha256
python3 -B checks/pair_disjoint_cubic.py --out /path/to/fresh-exact.json
python3 -B checks/review_pair_cubic_recurrence.py
python3 -B checks/half_filling_cubic_control.py --out /path/to/fresh-control.json
```

The first executable computes exact rational residues in grouped-spin orbital order. The second implements the arithmetic in a different, interleaved orbital order and uses the commutation/idempotency recursion, not contour residues; it checks the exact spin spectrum, the termwise ground witness entries, and the three limits in both channels. It is a local alternate computation, separate from the independent review report. The reference finite-\(U\) record is ordinary floating-point ED; compare with roundoff allowances, not a requirement of identical bytes across different eigensolvers.

## Kernel and mathematical scope

From `hubbard-spectral-moments/lean/`, with the pinned toolchain and Mathlib dependencies available:

```sh
lake build +HubbardMoments.PairProjectedIdentity +HubbardMoments.PairCubicRemainder +HubbardMoments.PairResidueVariational
lake env lean PairProjectedIdentityAxiomAudit.lean
lake env lean PairCubicRemainderAxiomAudit.lean
lake env lean PairDisjointPathsAxiomAudit.lean
lake env lean PairPhysicalBridgeAxiomAudit.lean
lake env lean ExcessDoublonAxiomAudit.lean
lake env lean PairResidueVariationalAxiomAudit.lean
```

Use the targets shown, not unqualified `lake build`; the archive includes the transitive source closure of these modules, not the whole project. The end-to-end atomic projected matrix equality is `half_filled_projected_pair_factor_two`, using the graded nested commutator rather than the earlier path-sum bridge. The theorem `pair_cubic_remainder` gives the norm bound for the absolutely convergent double series from the coefficient estimates and cancellations. The Riesz expansion and identification of its coefficients are not claimed as Lean results. The analytical and numerical review and the [independent Linux kernel replay](half_filling_cubic_independent_review_20261129.md#independent-lean-kernel-replay--passed) have passed.

For the analytical review, check the sign and residue \(+1/2\) against the source/final mixed \(-1\), verify the converse disjointness after the probe in both channels, and check that the variational denominator is used only for the complete local-probe aggregate. For ground sharpness, check the simple \(-48\) effective coefficient and convergence of the fixed-spin ground projector before applying the exact cubic witness. For literature positioning, compare the rotated-electron grade to the charge-shifted \(X\) label. The comparison does not establish priority; the original MacDonald–Girvin–Yoshioka equation numbering was not verified.

The archive is local and allowlisted. It contains no notebook, `FOLLOW_UP.md`, private wavefunctions, Git history, molecular production records, or quenched endpoint result.
