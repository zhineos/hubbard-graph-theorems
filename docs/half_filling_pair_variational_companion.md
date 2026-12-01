# Half filling: a lower bound on complete local-pair residue

This companion gives the denominator needed to turn the [isolated-group upper bound](half_filling_pair_residue_bounds.md) into a fractional bound. It is separate from the molecular excursion manuscript. The variational argument was proposed in the review of the registered atomic-group continuation.

Let \(L\) be fixed, work at \(N_e=L\) with both spin populations present, and let \(H=T+U\widehat D\), \(J=\|T\|>0\). Assume ordinary spin-preserving one-body hopping with a nonzero off-diagonal edge for at least one spin, and \(P_0 T P_0=0\) after subtraction of a constant onsite contribution. On an edge with nonzero hopping put the moving spin at its source and the other spin at its destination; distribute the remaining spins on the other sites, one per site. This constructs a unit Fock state \(\phi\) with \(a=\|T\phi\|>0\): the indicated hop has a nonzero entry and a single ordered spin/orbital move produces that destination configuration. Every surviving hop from \(\phi\) creates one doublon, so \(\chi=T\phi/a\) is a unit state with \(\widehat D\chi=\chi\) and \(\chi\perp\phi\).

The compression to \((\phi,\chi)\) is
\[
\begin{pmatrix}0&a\\a&U+b\end{pmatrix},\qquad
b=\langle\chi,T\chi\rangle\le J.
\]
Define
\[
\varepsilon(U)=
\frac{2a^2}{\sqrt{(U+J)^2+4a^2}+U+J}.
\]
For \(U\ge J\) this is positive and satisfies \(\varepsilon(U+J+\varepsilon)=a^2\). The trial vector \(a\phi-\varepsilon\chi\) has Rayleigh quotient at most \(-\varepsilon\): replacing \(b\) by \(J\) makes it an eigenvector of the resulting two-by-two compression. Hence \(E_0\le-\varepsilon\).

For any normalized ground state, put \(x=P_0\psi\), \(y=(I-P_0)\psi\), and \(q=\|y\|^2\). Then \(\langle\widehat D\rangle_\psi\ge q\), the \(x\)-diagonal kinetic term vanishes, and
\[
E_0\ge (U-J)q-2J\sqrt{q(1-q)}\ge-2J\sqrt q.
\]
Together the energy bounds imply \(q\ge\varepsilon^2/(4J^2)\). This is statewise throughout the ground eigenspace, so it holds for any trace-one ground ensemble.

## Complete local-probe sum

For each site \(i\) the squared norms of \(B_i^-\psi\) and \(B_i^+\psi\) are the doublon and empty-site probabilities respectively, by the Pauli rules. At \(N_e=L\) the empty and doublon counts coincide on every Fock configuration. Completeness in the final sector gives the integrated weight; thus in **each** channel the full local-probe sum divided by \(L\) satisfies
\[
 R_{\mathrm{total}}=\frac{\langle\widehat D\rangle}{L}
 \ge \frac{\varepsilon^2}{4LJ^2}
 \ge \frac{a^4}{36LJ^2 U^2}.
\]
The last bound uses \(\varepsilon\le a\le J\le U\) and
\(\varepsilon=a^2/(U+J+\varepsilon)\ge a^2/(3U)\).
This is not a lower bound for any specified coherent combination of probes.

For fixed hopping, combine with the previously derived upper bounds in the region \(2\|T_s\|/U<1\), \(2\|T_f\|/U<1\). They apply to each local probe and hence to the normalized sum: \(R_{\mathrm{total}}=\Theta(U^{-2})\), \(R_{\mathrm{extra}}=O(U^{-4})\), and \(R_{\mathrm{extra}}/R_{\mathrm{total}}=O(U^{-2})\) in either channel. Here “extra” means the isolated atomic-connected \(X=1\) **spectral projector**, not an energy window. The denominator alone needs no assumption about isolation. These are fixed-volume statements and do not identify an isolated group with an antibound branch or imply the same law for optical or uniform coherent probes.

## Lean scope

`PairResidueVariational.lean` checks the two-vector Rayleigh step, the Cauchy–Schwarz leakage bound, their statewise combination, the inverse-interaction constant, and the scalar normalized-residue inequality. The operator proof is in a real inner-product space; a Hermitian complex Hubbard sector uses the same norm and the real part of its inner product. The input hypotheses give the trial vectors, atomic split and its \(\widehat D\) inequality, and ground-energy minimality. The Fock trial construction, identification of the per-site spectral sum, and the projector perturbation estimates are the mathematical arguments above and in the earlier note, not additional Lean claims.
