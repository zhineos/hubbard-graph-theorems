# Weighted triangles in two fixed-spin Hubbard traces

**Scope.** This is a stand-alone follow-on to the projected-graph
paper, not a change to the released preprint or to the molecular
excursion manuscript. Let \(N\ge3\), \(a=n_\uparrow\),
\(b=n_\downarrow\), \(n=a+b\le N\), \(r=N-n\),
and \(D=N(N-1)(N-2)\). Let \(h=h^\dagger\), \(h_{ii}=0\), with
\(H_t=\sum_{ij,\sigma}h_{ij}c^\dagger_{i\sigma}c_{j\sigma}\).
In the older code's \(H_t=-\sum t_{ij}c^\dagger_{i\sigma}c_{j\sigma}\)
convention, the invariant here is formed from **\(h=-t\)**.
Use normalized trace on the whole fixed-spin \(P_0\) sector, of
dimension \(N!/(a!b!r!)\). Set \(T_0=P_0H_tP_0\),
\(T_1=Q_1H_tP_0\) and \(V=T_1^\dagger T_1\), with \(Q_1\) the
one-doublon sector at the same spin counts.

## Two exact identities

\[
\begin{aligned}
C_3&=\operatorname{Tr}h^3
   =6\sum_{i<j<k}\operatorname{Re}(h_{ij}h_{jk}h_{ki}),\\
\left\langle T_0^3\right\rangle&=
  \frac{r\big[n(r-1)-a(a-1)-b(b-1)\big]}{D}C_3,\\
\langle T_0V\rangle&=\frac{2abr}{D}C_3.
\end{aligned}
\]

Zero entries may be kept in the sum. The two cyclic orientations
of each triple contribute conjugates, and there are three cyclic
representatives of each. Under \(h\mapsto DhD^\dagger\) for diagonal
unitary \(D\) the three site phases cancel. This does not assert
that a single changed link always increases or decreases a moment.

### Why the proof is local

Expand a diagonal entry of the trace in ordered hops. Every hop
preserves spin and has distinct source and target. Closed site
occupation implies the directed multigraph of the three edges has
equal in- and out-degree at each site. A finite balanced
directed multigraph is an edge-disjoint union of directed cycles:
follow available edges until a vertex repeats, remove that cycle,
and iterate. Here there are only three edges and no self loops.
A 2-cycle would leave one unmatched nonloop edge. The only
possibility is a single directed triangle on three distinct sites.
Closure of **spin-resolved** occupations forces the incoming and
outgoing edge at each site to carry the same spin, so all three
hops have one moving spin. Opposite-spin particles at sites not
vacated are spectators, including the particle at a virtual
doublon site. In the exterior-product basis each hop carries the
sign needed to sort the new orbital list. Their product is the
sign of the permutation of labels on that list after the three
hops, independent of spectator positions or orbital ordering.

### A. Three projected hops

Fix one unordered triangle and one of its two cyclic orientations.
For a fixed initial occupation there are the following possibilities:

| Initial triangle | Allowed order in that orientation | Sign |
|---|---|---|
| One particle and two empty sites | Start at that particle and take all three edges in cyclic order | \(+\) |
| Two same-spin particles and one empty site | First take the edge into the hole, then the only available next edge, then close | \(-\) |
| Other | None: an edge is blocked or the final spin configuration differs | — |

The minus is the transposition of the two identical-spin labels.
There are three choices of the distinguished site (particle in
row 1, hole in row 2). For each choice the probabilities are
\((a+b)r(r-1)/D\) and \([a(a-1)+b(b-1)]r/D\), respectively:
the occupations are a draw without replacement from \(a\) up,
\(b\) down, and \(r\) empty sites. All the allowed orders
multiply the same three complex hopping weights. Multiply the
probability difference by three, sum both orientations, and use
the displayed identity for \(C_3\). Since \(T_0\) has zero
diagonal, this is also its centered third moment.

### B. One projected hop and one virtual excursion

Cyclically order the trace so the first hop \(x\to y\) lies
entirely in \(P_0\); the second \(y\to w\) enters \(Q_1\) and
the third \(w\to x\) returns to the initial \(P_0\) state.
This is the order in \(\operatorname{Tr}(V T_0)=\operatorname{Tr}(T_0 V)\);
Hermiticity makes \(T_1^\dagger\) the reversed physical hop.
For these three oriented edges to have the required intermediate
sectors, \(x\) begins with the moving spin, \(y\) empty,
and \(w\) with the **opposite** spin. The third hop must move the
same spin out of \(w\) or the initial spin labels would differ.
Thus the same particle circulates and the permutation sign is
positive, even though its middle destination contains an
opposite-spin spectator. For each oriented triple \((x,y,w)\)
the probability is \((abr+bar)/D\). Each orientation of an
unordered triangle admits all three choices of first edge,
with those choices already included in \(C_3\). Summing proves B.

## Consequences and limits

If \(K=T_0-V/U\), then exactly
\[
\operatorname{Var}_{P_0} K
=\operatorname{Var}_{P_0}T_0-\frac{4abr}{UD}C_3
+\frac{\operatorname{Var}_{P_0}V}{U^2}.
\]
For the exact low spectral block at fixed finite \(N\) and \(h\),
the standard Schrieffer–Wolff expansion
\(H_{\rm eff}=T_0-V/U+O(U^{-2})\) in operator norm yields the
stated variance asymptotic. Indeed if \(\|R\|=O(U^{-2})\),
the variance difference for \(K+R\) is bounded by
\(2\sqrt{\operatorname{Var}K}\,\|R\|+\|R\|^2\) by normalized
Hilbert–Schmidt Cauchy–Schwarz. The coefficient of \(U^{-2}\)
for the exact block is **not** in general just \(\operatorname{Var}V\).
No uniform-in-volume large-\(U\) validity or practical remainder
bound is asserted. \(C_3=0\) includes triangle-free hopping, but
also phase or signed-loop cancellation on graphs with triangles.

For balanced spin, \(a=b=n/2\), the cubic numerator becomes
\(nr(N-3n/2)\). Its zero at \(n=2N/3\) is exact when \(N\)
is a multiple of three; the cross-term coefficient there is positive
for \(N\ge3\), even though the actual cross term still needs
nonzero \(C_3\). At imbalance \(m=a-b\), the cubic numerator is
\(r[n(N-3n/2)-m^2/2]\), and the cross-term numerator is
\(r(n^2-m^2)/2\). With \(\rho=n/N\) and polarization
\(p=(a-b)/n\) for \(n>0\), their large-\(N\) coefficients are
\(\rho(1-\rho)[1-(3+p^2)\rho/2]\) and
\(\rho^2(1-\rho)(1-p^2)/2\), respectively. The leading variance
coefficient of \(C_3/U\) is minus twice the latter. A vanishing
third moment does not make the entire spectrum symmetric.

Under full particle–hole conjugation, \(h'=-h^\mathsf{T}\).
A length-\(\ell\) loop acquires \((-1)^\ell\) times its
orientation reverse. Thus \(\operatorname{Tr}(h')^3=-C_3\)
and \(\operatorname{Tr}(h')^2=\operatorname{Tr}h^2\).
For a uniform onsite \(U\), the transformed
Hamiltonian also has \(U(N-n_h)\) in the \(n_h\)-hole sector.
An electron state above half filling with minimum doublon number
has no empties and maps to the no-double-occupancy hole sector.
At \(3/4\) of the spinful electron band this is \(1/4\) of that
band in holes, i.e. \(\rho_h=1/2\) in the projected notation.
The particle–hole statement does **not** identify any projected
trace with an upper-band pole, a pair-addition spectrum or optical
conductivity.

## Validation and prior art

- [`checks/triangle_traces.py`](../checks/triangle_traces.py) assembles
  signed matrices over Gaussian integers and checks the unnormalized
  traces independently of this path proof: 440 fixed-spin cases on
  20 graphs, including complex flux, bipartite negative controls and
  \(C_3=0\) with imaginary oriented triangle products.
- [Figure A](../results/weighted_triangle_filling.png) shows the exact
  balanced grid for \(N=12\) and the large-\(N\) limits at three
  polarizations. The ordinate on the right is the *variance*
  coefficient, not the cross-term coefficient.
- Lean status: the [triangle module](../lean/HubbardMoments/Triangles.lean)
  checks gauge cancellation, the one-body unordered trace
  and its six-orientation decomposition, triangle support for closed
  Fock paths, the compulsory temporal order of the virtual path,
  the weighted hopping entry and local circulation/exchange signs,
  the particle–hole trace transformation, and variance algebra.
  Run `lake build +HubbardMoments.Triangles`
  then `lake env lean TriangleAxiomAudit.lean` in `lean/`.
  The two **full fixed-sector trace identities** above are proved
  on paper here; their Lean path-to-trace reindexing and population
  counting are separate obligations, not claimed proved by Lean.
- See [prior-art audit](weighted_triangle_prior_art.md) before
  attributing novelty to either specialization.
