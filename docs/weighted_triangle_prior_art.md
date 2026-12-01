# Prior-art boundary for the two weighted triangle traces

This is an initial equation-level audit, not a novelty clearance.
The proposed scope is normalized **finite-system, fixed-particle,
fixed-spin traces of the Hubbard operators**, on an arbitrary
Hermitian weighted graph. Neither the importance of triangular
hopping nor the mere presence of a triangular third-order term
is a new claim.

| Primary source | Relevant overlap and remaining distinction |
|---|---|
| [Singh & Oitmaa, PRA **105**, 033317 (2022)](https://doi.org/10.1103/PhysRevA.105.033317), [§§II–V](https://arxiv.org/html/2201.06677) | Grand-canonical SU(\(N\)) expansion in \(\beta t\), \(e^{-\beta U}\), and \(1/(\beta U)\), with arbitrary fugacity; §III explicitly identifies the triangle as the only three-hop graph. Fig. 1(b) labels the graph. The arXiv text gives the second-order bond weight and several fourth-order weights, but does not tabulate the triangle weight; its principal evaluations are square-lattice. This is a direct methodological precedent, not an independent proof of the finite canonical statements. |
| [Bradley, Zhang, Oitmaa & Singh, arXiv:2303.03550 (2023)](https://arxiv.org/abs/2303.03550), Methods and Eq. (8)–(9) | The closest explicit overlap: triangular Hubbard linked-cluster coefficients through eighth order, depending on both chemical potential and field. The paper discusses a third-order term in the density. Its formal series already contains the uniform-triangular grand-canonical specializations below. The advertised coefficient supplement was not in the arXiv v1 source archive inspected here; check it before making any priority claim. The fixed-spin finite trace and complex weighted extension are distinct statements, not a distinct triangle mechanism. |
| [Morera et al., PR Research **5**, L022048 (2023)](https://doi.org/10.1103/PhysRevResearch.5.L022048), [preprint](https://arxiv.org/abs/2209.05398) | Kinetic magnetism from interference of hopping trajectories near one electron per site. The high-temperature argument makes the sign difference of odd-length hole paths explicit, and spin configurations can make paths distinguishable. Its magnetization/susceptibility results are thermally or differently sector averaged, not the normalized Hamiltonian traces here. |
| [Perepelitsky et al., PRB **94**, 235115 (2016)](https://doi.org/10.1103/PhysRevB.94.235115), [preprint](https://arxiv.org/abs/1608.01600) | High-temperature dynamical spectral moments at arbitrary density and finite/infinite \(U\). These are operator-weighted response moments of spectral functions, self-energy or transport, not \(\operatorname{Tr}_{P_0}(T_0^3)\) or \(\operatorname{Tr}_{P_0}(T_0 T_1^\dagger T_1)\). |
| [Koretsune & Ogata, PRL **89**, 116401 (2002)](https://doi.org/10.1103/PhysRevLett.89.116401) and [Haerter, Peterson & Shastry, PRB **74**, 245118 (2006)](https://doi.org/10.1103/PhysRevB.74.245118) | Earlier triangular \(t\)-\(J\) thermodynamics and kinetic frustration; the first explicitly compares signs in a high-temperature expansion. A projected \(J=0\) specialization can contain the cubic moment, so compare series coefficients, not just stated observables. The \(O(1/U)\) comparison must include the Hubbard three-site hopping, not just spin exchange. |

## A coefficient-level crosswalk

In the low-block expansion, use spin fugacities \(x,y\) and
\(z_0=1+x+y\) before introducing hopping. The product probabilities
of an empty, up, and down site are \(1/z_0,x/z_0,y/z_0\).
Either by averaging the canonical results over the multinomial
sector ensemble or by using those probabilities directly, the
coefficients multiplying \(C_3\) are
\[
A_\mathrm{gc}=(x+y-x^2-y^2)/z_0^3,\qquad
B_\mathrm{gc}=2xy/z_0^3.
\]
The corresponding hopping-degree-three terms in the low-block
\(\log Z\) are \(-\beta^3 A_\mathrm{gc}C_3/6\) and
\(-\beta^2 B_\mathrm{gc}C_3/U\). At this order centering introduces
no product of lower degree traces because \(T_0\) is traceless in
every sector. At nearest-neighbor triangular \(h=-t\) in the
thermodynamic lattice, \(C_3/N=-12t^3\). Thus the per-site
coefficients of \((\beta t)^3\) and \((\beta t)^3/(\beta U)\) are
\(2(x+y-x^2-y^2)/z_0^3\) and \(24xy/z_0^3\), respectively.
This crosswalk is a derivation from the two traces, **not** a
replay of the earlier authors' tables. Keep also any
\(\beta t^3/U^2\) term separate; it belongs to the mean of the
next effective Hamiltonian, not the variance cross term.

At balanced fugacity \(x=y\), the cubic coefficient cancels
when \(x=y=1\), i.e. \(\rho=2/3\) in the zeroth-order projected
ensemble. The exact fixed-spin finite-size cancellation need not
be stated as a new bulk phenomenon: the bulk term is already
encoded by a triangular high-temperature expansion. A defensible
follow-on focuses on the closed canonical formulas, arbitrary
complex edge weights and explicit signs, and the proof-checked
distinction between the projected and virtual processes.
