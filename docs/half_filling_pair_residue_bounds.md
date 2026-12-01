# Half filling: bounds for an isolated atomic-connected pair group

These are finite-system strong-coupling bounds, not an identification of any previously registered energy window with a dressed group. They apply to an arbitrary coherent onsite pair addition or removal operator \(B\) (and hence to a donor-trace sum of such bounds). There is no thermodynamic-uniform norm assumption.

In each sector subtract \(Ud_{\min}\) from the Hamiltonian, with \(d_{\min}=\max(0,N_e-L)\), and write \(H=UX+T\), \(X=\widehat D-d_{\min}\). Let \(P_j^s,P_j^f\) be the atomic \(X=j\) projectors in the source and destination charge sectors. At half filling, \(BP_0^s=0\) for both probes: with \(X=0\) there is exactly one electron per site. In both directions the exact sector rule is \(B:P_j^s\mapsto P_{j-1}^f\). A single hop changes doublon count by at most one, so \(P_k^s T_s P_0^s=0\) for \(k>1\).

Assume \(2\|T_s\|<U\) and \(2\|T_f\|<U\); denote \(\alpha_c=2\|T_c\|/U\) and \(g_c=\alpha_c/(1-\alpha_c)\), for \(c=s,f\). Bounds on the norms, such as Hermitian row-sum bounds, may be substituted. If the destination \(X=1\) sector is nonempty, its dressed projector \(E_1^f\) is the Riesz projector on the circle of radius \(U/2\) about \(U\); \(E_0^s\) uses the circle about zero. Weyl gives separation at least \(U-2\|T_c\|\) from any adjacent group throughout the straight hopping path. An empty atomic group gives a zero projector under the same hypothesis; an overlapping group is not covered by this argument.

On either circle \(\|(z-UX)^{-1}\|\le2/U\). Integrating the resolvent Neumann series gives
\[
 E_j^c=P_j^c+A_j^c+R_j^c,\quad
 A_j^c=\frac{1}{2\pi i}\oint (z-UX_c)^{-1}T_c(z-UX_c)^{-1}\,dz,\quad
 \|A_j^c\|\le\alpha_c,\quad
 \|R_j^c\|\le\frac{\alpha_c^2}{1-\alpha_c}.
\]
In particular \(\|E_j^c-P_j^c\|\le g_c\). For \(j=0\), the integral has nonzero terms only between \(P_0^s\) and \(P_1^s\): the pole for the \(P_0^s T_s P_0^s\) term is a double pole with zero residue, and one hop cannot reach \(P_{k>1}^s\). Explicitly \(A_0^s=-(P_1^s T_s P_0^s+P_0^s T_s P_1^s)/U\). Therefore \(P_1^f B A_0^s=0\); the only surviving first-order amplitude lies in \(P_0^f\), not \(P_1^f\).

For any normalized state \(\psi\in\operatorname{ran}E_0^s\) (including any ground state), or any trace-one mixture supported there,
\[
 W_{\rm tot}\le \|B\|^2 g_s^2,\qquad
 W_1\le\|B\|^2
  \left[g_f g_s+\frac{\alpha_s^2}{1-\alpha_s}\right]^2.
\]
Here \(W_{\rm tot}=\|B\psi\|^2\) and \(W_1=\|E_1^f B\psi\|^2\) for a pure state. For the first inequality use \(BE_0^s=B(E_0^s-P_0^s)\). For the second split \(E_1^fBE_0^s\) into \((E_1^f-P_1^f)B(E_0^s-P_0^s)+P_1^f B R_0^s\), using both atomic cancellations.

For fixed hopping scale \(t\) with \(\|T_c\|=O(t)\), this proves the upper bounds \(O((t/U)^2)\) for total residue and \(O((t/U)^4)\) for the isolated \(X=1\) residue. A normalized fraction bound \(O((t/U)^2)\) **requires a lower bound** on total residue. For a pure source, for example,
\[
 \|B\psi\|\ge U^{-1}\|B P_1^s T_s P_0^s\psi\|
         -\|B\|\frac{\alpha_s^2}{1-\alpha_s}.
\]
A uniform lower bound \(ct\), \(c>0\), on the first norm along the chosen source family would suffice for large enough \(U\); the selection rule does not supply it. A coherent probe can cancel at first order. The hypotheses must be checked separately for any physical parameter set; a numerical fixed-rank gap check need not imply these explicit norm conditions. The bounds say nothing about whether an isolated group is a bound pair branch.
