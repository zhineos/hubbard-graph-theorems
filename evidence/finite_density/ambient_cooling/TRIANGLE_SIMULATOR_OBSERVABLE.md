# A simulator observable for the triangle identities

This is a separate experiment concept from the κ-Cl/κ-Br optical
track. Start with three sites, fixed hopping magnitudes, and two
calibrated gauge-invariant fluxes that change the sign of
\(C_3=6\operatorname{Re}(h_{12}h_{23}h_{31})\) without changing
\(\operatorname{Tr}h^2\). Define the flux from the *actual* hopping
coefficients of \(c_i^\dagger c_j\), including any overall minus
convention. Compare the one-particle sector with the fixed
\((1,1)\) no-doublon sector. The latter is balanced at \(n/N=2/3\).

The directly targeted mathematical observable would be a
phase-sensitive trace of the propagator, not a mean particle
displacement or optical spectrum. In units with \(\hbar=1\), average
the **complex return amplitude**, not its squared modulus, over an
equal mixture of site Fock preparations in the chosen sector.
For exactly projected hopping this is
\[
Z_0(\tau)=d^{-1}\operatorname{Tr}_{P_0}e^{-i\tau T_0},
\qquad
\operatorname{Im}Z_0(\tau)=\frac{\tau^3}{6}\langle T_0^3\rangle+O(\tau^5).
\]
The one-particle cubic coefficient is \(C_3/3\) in the
Hamiltonian moment, whereas the \((1,1)\) sector's cubic
coefficient vanishes for all fluxes. Measuring that cancellation
would require control of sector weights and an interferometric
phase reference; site-return *probabilities* alone do not give
this odd trace moment.

The finite-\(U\) balanced-sector prediction is different:
\(\Delta\operatorname{Var}=-2C_3/(3U)+O(U^{-2})\) on the triangle,
relative to the same \(T_0\) moment. Test it on a **qualified
low spectral block** or a validated effective \(T_0-V/U\)
Hamiltonian. Simply starting in bare \(P_0\) and Taylor-expanding
the full Hubbard evolution is not this test:
\(P_0H^2P_0=T_0^2+V\), so the short-time quadratic coefficient
of that unfiltered protocol includes \(V\) without \(1/U\)
suppression. Isolation/preparation of the low block, and
control of energy centering, finite-\(U\) remainder, drive-induced
terms and calibration drift are prerequisites. No measured
signal or platform feasibility is claimed.

For the κ salts, compare qualified loop ratios first. They do
not yet have a justified coordinate on a material \(U/W\) axis.
Measure or calculate screened interactions, identify an
accessible excitation, then use the number-conserving polarized
current operator for a separate optical proposal. Neither approach
tests superconductivity by itself.
