# Paper I — request for an independent Lean kernel replay

**Completed 29 November 2026: passed.** See the [replay receipt](weighted_triangle_kernel_replay_receipt_20261129.md).

**Purpose.** This closes the one open verification gate in the [independent review receipt](weighted_triangle_independent_review_20261128.md). That receipt records that the kernel replay was "not independently replayed because the pinned toolchain/Mathlib build was unavailable to the reviewer". The Paper III reviewer has since installed Lean 4.35.0 and the nine pinned dependencies on Linux ([Paper III receipt](half_filling_cubic_independent_review_20261129.md#independent-lean-kernel-replay--passed)). The same environment should replay Paper I quickly. This file is a request and a local pre-flight record, not a review receipt.

## Bundle

`results/weighted_triangle_review_v1.0_20261128.tar.gz`, SHA-256 `4f36b55c01ff4efecb5caa038e3ec1ea881c5e2783cf31bd33bc127504f95be6`, 48 members. Its `lean/lake-manifest.json` and `lean/lean-toolchain` (`leanprover/lean4:v4.35.0`) are byte-identical to the repository's. They pin the same nine dependencies as Paper III: mathlib, plausible, LeanSearchClient, importGraph, proofwidgets, aesop, Qq, batteries and Cli.

## Replay commands

From a fresh extraction, in `lean/`:

```sh
lake build +HubbardMoments.TriangleSector
lake env lean TriangleSectorAxiomAudit.lean
lake env lean TriangleTraceAxiomAudit.lean
lake env lean TriangleCountsAxiomAudit.lean
lake env lean TriangleAxiomAudit.lean
```

**Pass criterion.** The build succeeds. Every audited declaration depends only on `propext`, `Classical.choice` and `Quot.sound`, with no `sorryAx` or other axioms. The two headline declarations are `HubbardMoments.weighted_projected_third_moment` and `HubbardMoments.weighted_virtual_triangle_cross`. The audits cover 38 declarations in total: 8, 9, 6 and 15 in the four files.

## Local pre-flight, 29 November 2026 (not independent)

On the authors' macOS machine, from a fresh extraction of the bundle above in a scratch directory, with `.lake/packages` linked to the already-built pinned dependencies:

- the build completed (9068 jobs, about 1 min 53 s wall);
- all four audits exited 0;
- every listed declaration reported exactly `[propext, Classical.choice, Quot.sound]`.

This confirms that the bundle builds standalone against the pinned dependencies. It is the same machine and dependency build as the original local replay, so it does **not** change the status "kernel replay was local, not independent".

## What a pass would and would not establish

A pass would close the formal-replay gate for the two weighted trace identities, MATH-01 and MATH-02 in `structure-to-hamiltonian-validation/docs/CLAIMS_AND_EVIDENCE.md`. It would not bound the exact finite-\(U\) remainder, extend Lean coverage to the centered-variance algebra, or establish publication priority. See the [prior-art audit](weighted_triangle_prior_art.md).
