# Weighted triangle Hubbard traces — companion note v1.0

Frozen locally on 2026-11-28. This is a companion to the projected-graph work, not a revision of the molecular excursion manuscript. It makes no publication-priority claim.

Let the lattice have \(N\ge3\) sites. Fix populations \(a,b\) of the two spins, with \(n=a+b\le N\), \(r=N-n\), and \(D=N(N-1)(N-2)\). The actual spin-preserving one-body hopping is \(h=h^\dagger\), \(h_{ii}=0\), so \(H_t=\sum_{ij,\sigma}h_{ij}c^\dagger_{i\sigma}c_{j\sigma}\). If the hopping term is written with an overall minus, use \(h=-t_{\rm legacy}\). Write \(P_0\) for the fixed-spin zero-doublon sector and \(Q_1\) for the same spin sector with one doubly occupied site. Set \(T_0=P_0H_tP_0\), \(T_1=Q_1H_tP_0\), \(V=T_1^\dagger T_1\), and \(C_3=\operatorname{Tr}h^3=6\sum_{i<j<k}\Re(h_{ij}h_{jk}h_{ki})\).

With the entire \(P_0\) sector weighted uniformly,
\[
\frac{\operatorname{Tr}_{P_0}T_0^3}{\dim P_0}
 = \frac{r[n(r-1)-a(a-1)-b(b-1)]}{D}C_3,
\qquad
\frac{\operatorname{Tr}_{P_0}(T_0V)}{\dim P_0}
 = \frac{2abr}{D}C_3.
\]

## Statement audit

- **Fock operator and sign.** `Defs.lean` defines the basis as sets of occupied orbitals; applying a creation or annihilation operator counts the occupied orbitals below it in the chosen order. `TriangleTrace.actualHop` passes \(-h\) to the weighted legacy hopping; expansion of the entry for \(x\to y\) yields \(+h_{yx}\) times the signed fermionic matrix element. The route sum therefore uses \(h^\mathsf T\), not \(h^\dagger\) or \(-h\). Transposition alone leaves \(\operatorname{Tr}h^3\) invariant. Missing bonds may be zero; there is no uniform-modulus assumption.
- **Sector.** `cubicP` is the injective `configState` image of the entire `basis ι n` at the two specified spin counts. `cubicQ` tests uniqueness of a site whose occupancy is at least two; with `Bool` spins this means precisely one doublon. Although `cubicQ` does not itself restrict spin counts, the hop into it does, so \(T_1^\dagger T_1\) is unchanged on \(P_0\) by imposing that restriction. `virtualOp Q H` has entries \(\sum_{m\in Q}\overline{H_{mb}}H_{ma}\), in target/source indexing. The Hermiticity hypothesis is actually used in turning the conjugate entry into the third physical hop; it is not required for the first identity alone.
- **Normalization.** `card_basis_choose_product` gives \(\binom Na\binom{N-a}{b}=N!/(a!b!r!)\); this is also the cardinality of `cubicP` by injectivity. The Lean statements assume `basis.Nonempty` explicitly; it follows physically from \(a+b\le N\). `N.descFactorial 3` gives \(D\) and is nonzero because \(N\ge3\). The two-factor falling factorial vanishes at counts zero and one, matching the integer count at both endpoints. In the fully occupied projected sector \(r=0\) both expressions vanish.
- **Trace versus response.** The first sum is the ordinary matrix trace with three projected factors, not a trace over a bright subset. The second has one projected hop and one virtual excursion; it is neither a pair-probe spectral residue nor an optical response. Neither identity concerns velocity or current reversal.

The [walk/count proof](weighted_triangle_moments.md) spells out the relay and exchange signs; use the [end-to-end review](weighted_triangle_end_to_end_review.md) instead of the older Lean-status paragraph in that proof. The normalized declarations are `weighted_projected_third_moment` and `weighted_virtual_triangle_cross` in `TriangleSector.lean`. The [three-site exact example](triangle_simulator_exact_benchmarks.md) and [simulator precision study](triangle_simulator_precision.md) are separate consequences/checks, not assumptions.

## Finite-\(U\) interpretation

Because \(\operatorname{Tr}_{P_0}T_0=0\),
\[
\operatorname{Var}_{P_0}(T_0-V/U)
 =\operatorname{Var}_{P_0}(T_0)-\frac{4abr}{UD}C_3+\frac{\operatorname{Var}_{P_0}(V)}{U^2}.
\]
For the exact low block this gives the \(U^{-1}\) term at fixed finite lattice and fixed hopping, via \(H_{\rm eff}=T_0-V/U+O(U^{-2})\). This is not a Lean-certified remainder, nor does it give a uniform-in-volume or general finite-\(U\) sign bound. Balanced cancellation at \(n/N=2/3\) is a cancellation of the projected third moment, not symmetry of the spectrum and not a statement at spinful-band filling \(2/3\).

## Provenance

The earlier uniform-modulus \(g=3\) flux-*difference* theorem already supplies that specialization. The weighted absolute trace and the virtual cross trace above are the companion's subject. The [prior-art crosswalk](weighted_triangle_prior_art.md) is separate from the correctness audit.
