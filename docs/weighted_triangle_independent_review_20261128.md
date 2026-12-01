# Independent review receipt — weighted triangle v1.0

This receipt records the review reported on 2026-11-28. It is separate from the frozen v1.0 manifest and does not change the companion statements.

| Check | Independent result |
|---|---|
| Archive SHA-256 and frozen companion manifest | Pass |
| Statement audit | Pass: actual signed Fock hopping, arbitrary orbital order, \(h=-t_{\rm legacy}\), complete fixed-spin \(P_0\) normalization, and one-doublon virtual trace |
| Gaussian-integer matrix checks | 440 cases, byte-for-byte replay |
| Exact triangle and six-site examples | Byte-for-byte replay |
| Simulator precision study | Numerical replay, maximum stored-field discrepancy \(2.84\times10^{-14}\) |
| Local proof-source inspection | Reviewer found no `sorry` or `admit` declarations |
| Lean kernel replay and axiom audit | Passed in the original local build; **not independently replayed** because the pinned toolchain/Mathlib build was unavailable to the reviewer |

The projected cubic theorem allows complex zero-diagonal hopping without Hermiticity. The virtual-cross theorem assumes Hermiticity and uses it to turn the adjoint entry into the closing hop. The enlarged virtual basis contributes only at the source spin populations because hopping preserves them. Normalization is by \(\binom Na\binom{N-a}{b}\), and the cubic numerator is \(r[n(r-1)-a(a-1)-b(b-1)]\).

This is a statement audit and independent numerical replay, not an independent formal proof replay or a finding on publication priority.
