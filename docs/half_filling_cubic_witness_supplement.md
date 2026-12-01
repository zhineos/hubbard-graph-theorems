# Exact cubic coefficient and limiting ground state

This note supplements the Paper III review draft. All values here are exact on the four-site graph, in units \(t=1\). The finite-\(U\) control is separate and is not used to infer the power law.

## Hamiltonian and limiting atomic vector

Use \(h_{01}=h_{12}=h_{23}=2,\ h_{30}=2i,\ h_{02}=1\), the Hermitian reverse entries, and zero otherwise. The kinetic term uses \(h_{ij}c^\dagger_{i\sigma}c_{j\sigma}\). Use \((2,2)\) in the half-filled source and \((3,3)\) or \((1,1)\) in the final sector. For signs, order the eight orbitals as \(0\uparrow,\ldots,3\uparrow,0\downarrow,\ldots,3\downarrow\), and identify an occupied orbital \(k\) with bit \(2^k\). Both creation and annihilation at \(k\) have factor \((-1)^{\#\{\text{occupied orbitals below }k\}}\) on their allowed inputs. The local creator puts the up creation operator on the left; removal is its adjoint.

Write \(H_s/U=X_s+\lambda T_s\), \(\lambda=1/U\), after the sector scalar shift. The singly occupied atomic block has \(P_0^s T_s P_0^s=0\). Eliminating the other blocks at small \(\lambda\) gives the effective coefficient \(-P_0^s T_s P_1^s T_s P_0^s\) at order \(\lambda^2\). Returning in two hops requires the same bond, which contributes \(4|h_{ij}|^2(\mathbf S_i\cdot\mathbf S_j-\tfrac14 I)\). Thus the four cross bonds between \(A=\{0,2\}\), \(B=\{1,3\}\) contribute \(16\,\mathbf S_A\cdot\mathbf S_B-16I\); the \(0\)--\(2\) bond subtracts \(4\) on the \(A\)-singlet only. In the \(S_z=0\) source, the spectrum is
\[
(-48,-32,-20,-20,-16,0).
\]
For sublattice spins \(S_A=S_B=1\), coupling to total spin zero gives \(-48\); the \(S=1,2\) levels yield \(-32,0\). The \(A\)-singlet gives two \(-20\) states; \(S_A=1,\ S_B=0\) gives \(-16\). Simplicity and the finite gap of this effective minimum imply convergence of the fixed-spin ground projector to the span of the following vector:

| Atomic mask | 195 | 165 | 105 | 150 | 90 | 60 |
|---|---:|---:|---:|---:|---:|---:|
| \(g\) in grouped-spin orbital order | \(-1\) | \(-2\) | \(-1\) | \(-1\) | \(-2\) | \(-1\) |

Here \(\lVert g\rVert^2=12\). Equivalently, in site order use coefficient \(2\) for the two alternating-spin configurations and \(-1\) for the other four singly occupied configurations, then apply the sign of reordering the occupied orbitals.

## Exact coefficient derivation

For either charge sector, let \(X=\sum_a aP_a\) and \(E_j=\sum_{n\ge0}\lambda^n C_n^{j}\). Inserting the atomic projectors in the \(n\)-th resolvent coefficient gives
\[
C_n^j=\sum_{a_0,\ldots,a_n}
c_j(a_0,\ldots,a_n)P_{a_n}T P_{a_{n-1}}\cdots T P_{a_0},
\qquad
c_j(\mathbf a)=[w^{r-1}]\!\!\prod_{a_\ell\ne j}(j-a_\ell+w)^{-1},
\]
where \(r\) is the multiplicity of \(j\) in \(\mathbf a\); put \(c_j=0\) for \(r=0\). This follows by setting \(z=j+w\) in the residue of \(\prod_\ell(z-a_\ell)^{-1}\). Expand each noncentral factor by \(\sum_{k\ge0}(-1)^k w^k/(j-a_\ell)^{k+1}\) and truncate at \(r-1\). The only source levels on this graph are \(0,1,2\); the final levels are \(0,1\). The finite hopping words and rational factors specify every entry, without diagonalizing the interacting Hamiltonian.

For a local probe \(B_i\), the constant, linear and quadratic coefficients vanish as operators. The cubic coefficient of \(E_1^f B_i E_0^s\) is
\[
M_{3,i}= C_0^{f,1}B_i C_3^{s,0}
       + C_1^{f,1}B_i C_2^{s,0}
       + C_2^{f,1}B_i C_1^{s,0},
\]
since \(B_i C_0^{s,0}=0\). The exact site-0 entries on the unnormalized \(g\) show how the three terms combine:

| Channel and output mask | \(C_0^{f,1}B_0 C_3^{s,0}g\) | \(C_1^{f,1}B_0 C_2^{s,0}g\) | \(C_2^{f,1}B_0 C_1^{s,0}g\) | Sum |
|---|---:|---:|---:|---:|
| Addition, 119 | \(-36-36i\) | \(24\) | \(24i\) | \(-12-12i\) |
| Removal, 34 | \(36+36i\) | \(-24\) | \(-24i\) | \(12+12i\) |

Evaluating the same word sum at each of the four sites gives \(\|M_{3,i}g\|^2=576\) and \(\|B_i C_1^{s,0}g\|^2=144\), for every \(i\) in either channel. Divide each sum of squared norms by \(4\|g\|^2=48\) and use convergence of the ground projector. The limits are \(48\) for \(U^6R_1\), \(12\) for \(U^2R_{\rm tot}\), and \(48/12=4\) for \(U^4R_1/R_{\rm tot}\). This shows sharpness for the actual half-filled ground state on the stated graph, not just a nonzero entry somewhere in the atomic source space.

The [original exact calculation](../checks/pair_disjoint_cubic.py) implements the residue formula. The [alternate local calculation](../checks/review_pair_cubic_recurrence.py) uses a different orbital order and obtains the coefficients from \([X,C_n]=-[T,C_{n-1}]\) and \(E^2=E\), without contour residues. It checks the three terms in the entry table after converting back to grouped-spin order, and the two squared norms at every site. The [independent reviewer](half_filling_cubic_independent_review_20261129.md) also reports reproducing the effective spectrum, exact zero coefficients through order two at every local probe, and the three limits in both channels.
