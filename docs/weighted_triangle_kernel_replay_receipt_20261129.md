# Paper I — independent Lean kernel replay receipt (29 November 2026)

**Result: passed.** This closes the formal-replay gate left open in the [independent review receipt](weighted_triangle_independent_review_20261128.md) and requested in the [replay request](weighted_triangle_kernel_replay_request_20261129.md). It is transcribed from the independent reviewer's report.

| Check | Reviewer-reported result |
|---|---:|
| Archive | frozen weighted-triangle companion v1.0 review bundle, fresh extraction |
| Frozen payload checksums | 47/47 |
| Toolchain | pinned Lean 4.35.0 |
| Pinned dependency revisions | 9/9, precompiled Mathlib |
| Project proof modules rebuilt from source | 22/22 |
| Axiom audits | 4/4 |
| Distinct audited declarations | 38/38 |
| `weighted_projected_third_moment` | pass |
| `weighted_virtual_triangle_cross` | pass |
| Axioms used | only `propext`, `Classical.choice`, `Quot.sound`; no `sorryAx` or other axioms |

**Scope.** This establishes an independent kernel check of the two weighted trace identities, MATH-01 and MATH-02 in the claims ledger, as they stand in the frozen v1.0 sources. It does not machine-check the finite-\(U\) remainder or the centered-variance algebra, and it does not establish publication priority.

**Relation to this repository.** The replayed sources use the module root `HubbardMoments.*`. Here the same files use `HubbardGraphTheorems.*`, with import lines as the only change. [`checks/verify_lean_migration.py`](../checks/verify_lean_migration.py) shows that byte for byte against the archive.

**Records to file next to this receipt:** the reviewer's original receipt, the complete audit logs (including their independent triangle-control check) and the archive SHA-256 they recorded. These were supplied as attachments and are not yet in this repository.
