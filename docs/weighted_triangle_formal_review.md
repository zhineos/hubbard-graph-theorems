# Weighted triangle review: proof, Lean status, and provenance

Read the [general mathematical proof](weighted_triangle_moments.md)
first. This review source bundle is local. It contains that proof,
this note, and the needed Lean modules and pinned toolchain files.
It does not contain the private research notebook or git history.
The existing manuscript and the older formalization audit are
unchanged.

## Checkable claims in the new modules

From `lean/` with the pinned toolchain and Mathlib cache:

```sh
lake build +HubbardMoments.Triangles +HubbardMoments.TriangleTrace +HubbardMoments.TriangleCounts
lake env lean TriangleAxiomAudit.lean
lake env lean TriangleTraceAxiomAudit.lean
lake env lean TriangleCountsAxiomAudit.lean
```

The modules reuse the prior repository's fermionic operators,
weighted hopping, Schrieffer–Wolff `virtualOp`, and pattern-counting
lemmas (baseline commit `70754df743eab17183bf6bb98b8c4871b6348378`).

| Component | Lean result |
|---|---|
| Cubic one-body gauge and ordered/unordered triangle sums | `Triangles.lean` |
| The weighted Fock entry and arbitrary-order fermionic signs | `Triangles.lean` |
| Actual restricted matrix products expand as three-step sums, including the mixed virtual trace | `TriangleTrace.lean`: `projected_cubic_walks`, `virtual_cross_walks` |
| Closure in Fock orbitals forces one moving spin; projected and virtual paths have the stated initial occupation types | `TriangleTrace.lean` |
| Spectator multiplicities for the two local tables, without assuming positive spin populations; their weighted sum is a multiple of \(\operatorname{Tr}h^3\) | `TriangleCounts.lean`: `triangle_pattern_counts`, `triangle_tables_weighted` |

**The two headline many-body identities are not yet end-to-end
Lean theorems.** The remaining bridge is to prove a
weight-preserving bijection between indexed admissible walks in
`walkClosed` and the signed oriented-triangle records summed in
`triangle_tables_weighted`. In particular, the converse
construction should preserve the two intermediate sector
memberships, and account for each admissible temporal order once.
Use \(h^\mathsf T\) for the table's weight on the oriented
physical edge \(x\to y\), since the coefficient is \(h_{yx}\);
then the one-body trace is unchanged by transpose. The existing
closed-path proof gives this bijection mathematically. The code
proves the matrix/path reformulation, necessary local patterns,
local signs and weighted counting, not this final identification.

## Provenance correction

The older `collective-pair-coherence/girth_flux/THEOREM.md` already
contains the explicit \(g=3\) specialization at uniform hopping
modulus: its \(n(r)_2-r[(n_\uparrow)_2+(n_\downarrow)_2]\)
coefficient times the change in triangular cosine weights is
exactly the flux-difference specialization of the weighted
projected cubic trace. The weighted formulation extends the edge
magnitudes and states the absolute trace. The finite-\(U\) identity
extends the earlier two-electron variance direction with the
virtual-doublon path. Treat these as developments of the earlier
closed-path framework, not independent discoveries or publication
priority claims.
