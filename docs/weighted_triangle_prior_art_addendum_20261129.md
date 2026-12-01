# Prior-art addendum for Paper I (29 November 2026)

Supplements the sealed [prior-art audit](weighted_triangle_prior_art.md), which is not edited in place. This records four parallel bibliographic searches made while drafting the manuscript (`papers/I/`). Each reference was checked against Crossref, its DOI landing page or the arXiv API. This is a literature screen, not a novelty clearance.

## Findings

- **No source found stating either identity.** None states the canonical coefficients \(r[n(r-1)-a(a-1)-b(b-1)]/(N)_3\) or \(2abr/(N)_3\), the grand-canonical forms \(A=(x+y-x^2-y^2)/z_0^3\) or \(B=2xy/z_0^3\), or the vanishing of the projected cubic moment at \(\rho=2/3\).
- **Published triangle terms are half-filling spin operators.** Sen–Chitra (1995) Eqs. (3)–(5), Motrunich (2006) Eq. (A4) and Bulaevskii et al. (2008) Eqs. (3)–(4) are effective spin operators at half filling, proportional to \(\operatorname{Im}\) or \(\operatorname{Re}\) of triangle products. None is a trace over the doublon-free block away from half filling. Sen–Chitra show that real hopping gives no odd powers of \(t\) at half filling, consistent with the factor \(r\) in both identities.
- **Bradley, Zhang, Oitmaa and Singh (arXiv:2303.03550) is still unpublished** (v1 only). Its Eqs. (8)–(9) give a general triangular-lattice series. The coefficient tables are in a supplement that is not in the arXiv source, and they must contain the uniform-triangular third-order coefficients at general \(\mu,h,U\). Singh–Oitmaa (2022, §III) name the triangle as the only third-order graph but give no weight for it.
- **Residual risk: classic high-temperature tables.** On lattices with triangles these necessarily contain the \(U=\infty\) triangle coefficient at arbitrary fugacity, and their full texts were not inspected:
  - Plischke (1974);
  - Kubo–Tada (1983, 1984), fcc at \(U=\infty\);
  - Henderson–Oitmaa–Ashley (1992);
  - Oitmaa–Henderson (1993), fcc;
  - Koretsune–Ogata (2002), triangular \(t\)-\(J\).

  The manuscript therefore calls the grand-canonical forms "implicit" in those series and claims only the canonical, finite-sector and complex-weight statements.
- **\(\rho=2/3\) is a known special point.** The fugacity-one point \(x=y=1\) of the infinite-temperature projected model is where \(\mu(T\to\infty)\) changes sign (Haerter–Peterson–Shastry 2006, Sec. III.A) and where the Mott–Heikes thermopower term vanishes (Peterson–Shastry–Haerter 2007). The link to the vanishing cubic moment was not found stated and is now made explicitly in the manuscript.
- **Methodological precedent for fixed-particle-number traces:** French–Ratcliff (1971) and Chang–French–Thio (1971), from statistical spectroscopy.
- **Formal verification.** No prior formalization of a fermionic Fock space, second quantization or Hubbard traces was found. The closest is a Lean formalization of Wick's theorem in an abstract algebra (Tooby-Smith, arXiv:2505.07939).
- **Experiment.** No measurement was found of the energy levels of an interacting spinful three-site ring versus loop phase. The closest proposal is tunnelling spectroscopy of a triangular triple quantum dot (Shim–Delgado–Hawrylak 2009). Particle–hole conjugation maps flux \(0\) to \(\pi\), so two- versus four-fermion loadings at one flux measure the same contrast.

## Published fcc coefficients: exact match (second review, 29 Nov)

The fcc table of Henderson, Oitmaa and Ashley, PRB **46**, 6328 (1992), Appendix B on p. 6335, was checked entry by entry. With \(x=e^{\beta\mu}\) and \(w=e^{-\beta U}\), its ten third-order entries give
\[
F_3=16x-16x^2+\frac{96x^2}{\beta U}+O\big((\beta U)^{-2}\big)+O(w).
\]
Paper I's identities with \(C_3/N=-48t^3\) predict \((\beta t)^3[8A+48B/(\beta U)]\), with \(A=2x(1-x)/z_0^3\) and \(B=2x^2/z_0^3\). That is identical to \(z_0^{-3}F_3\).

- **Sign convention resolved.** The paper prints its hopping term with \(+t\). The table's own \(U\to0\) limit, using all entries including the \(w\) terms, equals the free-fermion triangle term only for actual hopping \(h=-t\). This was checked at \(x=0.3\), \(0.5\) and \(2\). The match is therefore convention-verified internally, without relying on the printed equation.
- **Consequence for priority.** For uniform hopping, the grand-canonical, zero-field specializations of both identities have direct published predecessors, and the cancellation at fugacity one is encoded in the 1992 coefficient. Paper I now says so in its abstract, introduction and Sec. V, and gives the comparison in its Supplemental Material. The claimed contributions are the arbitrary-graph, complex-weight, fixed-spin, finite-sector identities, the two distinct combinatorial laws, the low-band variance interpretation and the formal proofs.
- **Lineage cited by the 1992 paper and verified against Crossref:** Hone–Pincus, PRB 7, 4889 (1973); Beni–Pincus–Hone, PRB 8, 3389 (1973), strong correlation at arbitrary density; Brauneck, Z. Phys. B 28, 291 (1977); Kubo, PTP 64, 758 (1980); Kubo–Tada, PTP 69, 1345 (1983) and 71, 479 (1984). The earliest appearance of the \(U=\infty\) triangle coefficient may be in Beni–Pincus–Hone (1973), which has not yet been checked.
- **Prediction for the Bradley et al. tables.** For the triangular lattice with \(h=-t\), \(x,y=\zeta e^{\pm s}\) and \(s=\beta h/2\), the third-order numerator should be \(4\zeta\cosh s-4\zeta^2\cosh2s+24\zeta^2/(\beta U)\), in the large-\(\beta U\) limit at fixed fugacity.

## Hard-core boson precedent (identified 29 Nov)

The occupation-weighted polygon counting has a direct bosonic precedent in high-temperature series of the spin-\(\tfrac12\) XY model, which is equivalent to hard-core bosons. All five references were verified against Crossref:

| Reference | What it does |
|---|---|
| Betts, Elliott & Lee, Can. J. Phys. **48**, 1566 (1970), doi:10.1139/p70-198 | Exact high-temperature series for the XY model, i.e. a quantum lattice gas; the graph generation starts from simple polygons. |
| Lee, J. Math. Phys. **12**, 61 (1971), doi:10.1063/1.1665488 | Introduces "occurrence factors": the number of ways an ordered product of \(N,N^\dagger\) forms a polygon. In zero field the equilateral triangle term gives \(2^{-3}\) per graph, with lattice constant \(Nqq'=6Np_3\). |
| Rogiers & Dekeyser, Phys. Lett. A **46**, 206 (1973), doi:10.1016/0375-9601(73)90137-0 | The fcc series in a parallel field; the field acts as a particle fugacity. |
| Dekeyser & Rogiers, Physica A **81**, 72 (1975), doi:10.1016/0378-4371(75)90037-0 | Series for a generalized XY Hamiltonian in a field. |
| Dekeyser & Reynaert, Physica A **84**, 197 (1976), doi:10.1016/0378-4371(76)90073-X | An exact expression for the field-dependent internal weight factors of polygon graphs. Orderings are classified by vertex types; only the \(n\) uninterrupted walks around an \(n\)-gon (the relay) have one type-I vertex. On a closed polygon all orderings contribute with positive sign. |

Relation to Paper I: for hard-core bosons, relay and exchange orderings of a triangle add. In the spinful, projected fermionic sector they compete, because same-spin exchange is odd. The virtual-doublon term has no XY analogue. Paper I now cites these five works. Its claim remains the fermionic, spinful, canonical, complex-weight identities and their Lean proofs.

## Not verified

- **Bradley et al.:** the supplementary coefficient tables.
- **Paywalled full texts:** Plischke, Kubo–Tada, Henderson–Oitmaa–Ashley, Oitmaa–Henderson, Koretsune–Ogata, Chaikin–Beni (1976), Nolting (1972) and Harris–Lange (1967) beyond the abstract.
- **Resolved the same day:** the "Lee (1971)" occurrence-factor and "Dekeyser" relay-weight references are spin-\(\tfrac12\) XY-model (hard-core boson) series. See the section above.

Done for Henderson–Oitmaa–Ashley (1992); see above. Still useful: Beni–Pincus–Hone (1973) for the earliest appearance, and the Bradley et al. supplement for the triangular-lattice prediction.
