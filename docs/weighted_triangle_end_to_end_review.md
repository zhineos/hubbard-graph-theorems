# Weighted triangle trace proofs: end-to-end Lean review

This review supersedes the Lean-status paragraph in the earlier
[mathematical proof](weighted_triangle_moments.md). The mathematical
statements, hopping-sign convention, and prior-attribution boundaries
are unchanged. No assumption has been made about uniform hopping
magnitudes, bipartiteness, or orbital order.

## Headline theorems

`HubbardMoments.TriangleSector` proves the two normalized fixed-spin
statements:

- `weighted_projected_third_moment`
- `weighted_virtual_triangle_cross`

Their denominator is `N.descFactorial 3`, and the numerators are in
falling-factorial form, including the cases of zero or one particle
of either spin. The first reads \(\operatorname{Tr}_{P_0}(T_0^3)/|P_0|\)
and the second \(\operatorname{Tr}_{P_0}(T_0 T_1^\dagger T_1)/|P_0|\).
In the source, `actualHop h ord` takes `-h` as the legacy \(t\)
input, so its physical hopping coefficient is \(h_{ij}\).
`cubicQ` contains exactly one doubly occupied site; including all
spin populations in that projector changes no trace, since each
hopping term preserves the populations of its initial \(P_0\) state.

The usual centered variance algebra is separate from this trace
proof. In particular, this formalization is not a norm-uniform
bound on the remainder of the true finite-\(U\) spectral block.

## Proof bridge

1. `TriangleTrace.lean` expands both block traces as sums over
   three admissible physical orbital hops, closing in the
   Fock state and recording the two intermediate sector tests.
2. `TriangleBijection.lean` constructs inverse maps between
   these walks and a directed triangle with its first hop and
   its moving spin. If the third orbital is occupied by that
   spin, the temporal order is the exchange with sign \(-1\);
   otherwise it is the relay with sign \(+1\), including a relay
   through an opposite-spin spectator. The bijection preserves
   sector tests and the weighted amplitude. The physical route
   weight uses \(h^\mathsf T\); transpose leaves \(\operatorname{Tr}h^3\)
   unchanged.
3. `TriangleSector.lean` identifies the actual intermediate
   membership gates with the local occupation tables, constructs
   each allowed route once, and sums over the active spin.
4. `TriangleCounts.lean` sums the indicators over the original
   fixed-spin basis and then the weighted triangles. The resulting
   identities are normalized in `TriangleSector.lean`.

## Local replay

From `lean/` with the pinned toolchain and Mathlib artifacts:

```sh
lake build +HubbardMoments.TriangleSector
lake env lean TriangleSectorAxiomAudit.lean
```

The axiom audit for both headline statements and the new bridge
reported only `propext`, `Classical.choice`, and `Quot.sound`.
The review bundle contains the transitive local Lean imports and
pinned configuration, not Mathlib's cache, the whole repository,
git history, or private research notebooks.

The earlier \(g=3\) uniform-modulus flux specialization in
`collective-pair-coherence/girth_flux/THEOREM.md` remains part of
the mathematical provenance. The [prior-art crosswalk](weighted_triangle_prior_art.md)
remains an audit, not a priority claim.
