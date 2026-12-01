# Half-filled onsite pairs: cubic transition into the dressed excess-one group

Additive follow-up to the frozen [spectral-selection v1.0](half_filling_spectral_selection_v1.0.md). This is a fixed-volume result for ordinary Hubbard hopping, not an estimate for the registered molecular energy windows. It applies to onsite pair addition and removal separately.

## Hypotheses and bound

Take a half-filled source on \(L\) sites and final charge \(L\pm2\), in the corresponding fixed-spin sectors. Write \(H_c=UX_c+T_c\) after the charge-dependent scalar shift, where \(X_c=\widehat D-\max(0,N_c-L)I\). The two \(T_c\) must be restrictions of the **same** Hermitian, occupancy-independent, spin-preserving one-body hopping on the full Fock space. Off-diagonal hopping may be complex. Let \(B=\sum_i b_i B_i\) be any coherent linear combination of the local pair operators in one channel. Let \(P_j^c\) project onto the atomic \(X_c=j\) eigenspace (zero if absent), with dressed counterpart \(E_j^c\) on the Riesz circle of radius \(U/2\) about \(Uj\). Assume \(\alpha_c=2\|T_c\|/U<1\) for \(c=s,f\). Then
\[
 \|E_1^f B E_0^s\|
 \le
 \frac{\|B\|}{1-\alpha_f}
 \left(\alpha_s\alpha_f^2+\alpha_s^2\alpha_f+
       \frac{\alpha_s^3}{1-\alpha_s}\right).
\]
In particular \(W_1=O(U^{-6})\) for every trace-one preparation supported in \(E_0^s\), at fixed hopping and volume. For the complete per-site local-probe aggregate \(R_1\) this bound combines with the unchanged [ground-ensemble denominator](half_filling_pair_variational_companion.md), \(R_{\rm tot}=\Theta(U^{-2})\), to give \(R_1/R_{\rm tot}=O(U^{-4})\). The denominator requires the stated ground-state, spin and nonzero-hopping hypotheses; it is not a lower bound for a coherent probe.

## Projector coefficient

Use \(\lambda=1/U\) and integrate the resolvent of \(X_c+\lambda T_c\) on the fixed radius-\(1/2\) circle. Write \(E_j^c=\sum_{n\ge0}\lambda^n C_n^{c,j}\). At half filling \(BP_0^s=0\); every nonzero pair action shifts \(X\) by \(-1\) in either channel. With \(M(\lambda)=E_1^f B E_0^s\) the zeroth coefficient is zero. The source first coefficient is \(-P_1^s T_s P_0^s-P_0^s T_s P_1^s\), and \(B\) sends its surviving image into \(P_0^f\), so \(M_1=0\) too.

The identity \(M=E_1^f M E_0^s\) now gives \(M_2=P_1^f M_2 P_0^s\). The only quadratic source path from \(X_s=0\) into a sector contributing to \(P_1^f B\) is \(0\to1\to2\), with residue \(+1/2\) at \(z=0\) of \(1/[z(z-1)(z-2)]\). The mixed term uses the source residue \(-1\) for \(0\to1\) and final residue \(+1\) at \(z=1\) for \(0\to1\); the term with source order zero vanishes. Thus
\[
 K_2=M_2=\tfrac12 P_1^f B P_2^s T_s P_1^s T_s P_0^s
               -P_1^f T_f P_0^f B P_1^s T_s P_0^s .
\]

## Why the two terms cancel

Expand a column on an atomic half-filled basis state and first take \(B=B_i\). On the \(X_s=0\) input every site is singly occupied. A hop can raise the doublon number by one only by moving a spin from a singly occupied site to an oppositely occupied singly occupied site, thereby producing a hole and a doublon. In the left product, both hops raise by one, so the second uses sites disjoint from the first. The probe acts at a hole (addition) or a doublon (removal), marking exactly one of the two hops.

In the right product, the probe acts at the marked endpoint after its creating hop. It flips that endpoint from hole to doublon (addition) or from doublon to hole (removal). Neither endpoint of the marked hop becomes singly occupied. Any final-sector hop raising \(X_f\) by one is therefore disjoint from the marked hop. It has the same Pauli eligibility as if performed on the original column, because the marked hop and probe leave both its sites untouched.

Each ordered contribution on the right has exactly two preimages on the left: put the marked hop first or second and put the probe last. In both preimages the spin labels and orientation of each hop are unchanged. Disjoint even fermionic monomials commute, so both preimages have the same signed matrix element as the right route, including when hopping coefficients are complex. The coefficient products also agree because hopping is the same in the two sectors. These routes exhaust the projected products: any other basis sequence is either Pauli-forbidden or removed by an intermediate atomic projector. Hence, column by column,
\[
 P_1^f B P_2^s T_s P_1^s T_s P_0^s
 =2P_1^f T_f P_0^f B P_1^s T_s P_0^s .
\]
This also holds by linearity for coherent \(B\), and the argument includes empty projected groups. Diagonal one-body terms cannot occur in either of the displayed raising routes. This is not a cancellation between separately chosen hopping arms, or a selection rule for intersite pair probes or density-assisted hopping.

## Remainder and residues

The geometric resolvent estimate gives \(\|\lambda^n C_n^{c,j}\|\le\alpha_c^n\). After the cancellations, the absolutely convergent double series has source order \(m\ge1\) and final order \(k\ge0\) with \(m+k\ge3\); all \(m=0\) terms vanish separately. Sum the three disjoint ranges \(m=1,k\ge2\), \(m=2,k\ge1\), and \(m\ge3,k\ge0\) to obtain the stated operator norm. For a trace-one source ensemble \(\rho\) supported in \(E_0^s\), \(W_1=\operatorname{Tr}(M\rho M^\dagger)\le\|M\|^2\). Averaging local probes preserves the bound (\(\|B_i\|=1\)); combining with the variational lower bound proves the normalized estimate. No thermodynamic-uniform constant follows.

## Exact example: sharp even on the limiting ground state

The four-site fixture uses \(h_{01}=h_{12}=h_{23}=2,\ h_{30}=2i,\ h_{02}=1\), \(h_{ji}=\overline{h_{ij}}\), all other entries zero, and spin populations \((2,2)\to(3,3)\) or \((1,1)\). The matrix convention is \(h_{ij}c^\dagger_{i\sigma}c_{j\sigma}\), with all up orbitals before all down orbitals. The analytic projector coefficients are obtained exactly by projecting onto each occupation level along each word of length \(n\) in the hopping and taking the residue of \(\prod_{\ell=0}^n(z-j_\ell)^{-1}\) at the contour center. The cubic coefficient is \(M_3=\sum_{k=0}^3 C_k^{f,1} B C_{3-k}^{s,0}\), supported in \(P_1^f M_3 P_0^s\) by the same projector identity. The exact computation uses rational residues and Gaussian-integer matrix products.

The source second-order effective operator is \(-P_0^s T_s P_1^s T_s P_0^s\). On the singly occupied space, returning to \(X=0\) in two hops requires using the same bond; its matrix is \(-4|h_{ij}|^2\) on the bond singlet and zero on the bond triplets. Thus the four cross links give \(16\,\mathbf S_A\cdot\mathbf S_B-16I\) for \(A=\{0,2\}\), \(B=\{1,3\}\); the diagonal subtracts \(4\) on the \(A\)-singlet only. The unique minimum is \(-48\), with both sublattice spins \(1\) and total spin \(0\); the next energy coefficient is \(-32\). Eliminating the orthogonal atomic complement of \(P_0^s\) for \(X_s+\lambda T_s\) gives \(\lambda^2[-P_0^s T_s P_1^s T_s P_0^s+O(\lambda)]\) for the low eigenvalues, since \(P_0^s T_s P_0^s=0\). The simple separated minimum implies convergence of the fixed-spin ground projector to the corresponding one-dimensional spin singlet. This step is needed to turn an atomic-space witness into a ground-state one.

For the unnormalized limiting singlet \(g\), with \(\|g\|^2=12\), site \(0\) has a component of \(M_3g\) equal to \(-12-12i\) in addition (destination bit mask 119) and \(12+12i\) in removal (mask 34). With the normalized limiting ground state and the complete four-site local-probe average, the exact limits in **each** channel are
\[
 \lim U^2R_{\rm tot}=12,\qquad
 \lim U^6R_1=48,\qquad
 \lim U^4 R_1/R_{\rm tot}=4.
\]
Indeed, the limiting total comes from the first source coefficient and the limiting numerator from \(M_3\), each applied to the limiting ground vector. Their lower-order coefficients vanish on the whole operator for the respective residue. Thus the cubic amplitude is sharp in operator norm and the two strengthened weight orders are sharp for a half-filled ground ensemble *on this graph*. This is not a lower bound on arbitrary graphs, for each coherent probe, or for the molecular points.

Replay `python3 -B checks/pair_disjoint_cubic.py --out <fresh-json>` from the repository root. The [exact record](../results/pair_disjoint_cubic_20261129.json) includes 240 local matrix-identity cases (76 with a nonzero right side) and both cubic witnesses. The alternate executable `python3 -B checks/review_pair_cubic_recurrence.py` uses a separately implemented interleaved-orbital Fock matrix and obtains all coefficients through order three from commutation and idempotency, without contour residues. It verified the exact source effective spectrum \((-48,-32,-20,-20,-16,0)\), both cubic witness entries, and all three limits in both channels. This is an alternate local calculation, not external verification.

See the [registered finite-\(U\) check](half_filling_cubic_control_results.md) for absolute and normalized weights on this graph, and the [targeted prior-art comparison](half_filling_pair_cubic_prior_art.md) for the relation to the canonical transformation and one-dimensional rotated-electron work.

See the [exact-witness supplement](half_filling_cubic_witness_supplement.md) for the limiting spin vector, the three contributions to a selected cubic entry, and the local squared norms. The [independent review report](half_filling_cubic_independent_review_20261129.md) records successful analytical, exact and finite-\(U\) checks.

## Formal status

`lean/HubbardMoments/PairDisjointPaths.lean` and `PairPhysicalBridge.lean` check the signed path count, the expansion of the physical matrix entries, and path support. The final projected equality is now checked in `lean/HubbardMoments/PairProjectedIdentity.lean` by a different route that avoids a spin reindexing: first check on full Fock space that \([J,[J,B_i]]=0\) for \(J=T_{+1}\), the actual hopping matrix masked to the raising grade. For two disjoint local raising terms their occupancy gates commute with the other's hopping, and at least one term also commutes with \(B_i\). For overlapping terms the two consecutive raises and both mixed `raise, probe, raise` products vanish because the common endpoint cannot become singly occupied. Summing gives the nested identity. Grade projections and \(B_iP_0^s=0\) give `half_filled_projected_pair_factor_two` with the actual hopping and onsite pair matrices. The theorem uses full-Fock embeddings with source spin populations optionally restricted by the input projector; the usual fixed-sector formulation restricts those matrices to the charge blocks they act on.

`lean/HubbardMoments/PairCubicRemainder.lean` proves the absolute convergence comparison and the cubic norm estimate for the double series from its coefficient bounds and order-zero, -one, and -two cancellations. The identification of the series with the spectral projectors, the contour coefficient bounds, and the ground-limit argument remain analytical. Local axiom audits for the new projected product and norm estimate passed with `propext`, `Classical.choice` and `Quot.sound` only. The [independent Linux kernel replay](half_filling_cubic_independent_review_20261129.md#independent-lean-kernel-replay--passed) also passed: 20 project modules built, six axiom audits passed, and 45 declarations audited, with no `sorryAx` or unexpected axioms reported.
