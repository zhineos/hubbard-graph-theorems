# Finite-density pair spectroscopy: convention registration and next benchmark

**Registered scope:** a one-cell electron-basis convention check, not a
survival test. No new two-particle manuscript result, material interaction,
or optical prediction. Use the frozen four-molecule directed rows for
nominal, raw \(b_2\) reversal, and the existing bandwidth-matched arm.
Fold displacements modulo a \(1\times1\) periodic cell by summing each
directed contribution exactly once. Distinct images may land on the
same edge; do not reassign loop topology to the folded graph.

| Fixed convention | Choice |
|---|---|
| Hamiltonian | \(\sum h_{ij}c^\dagger_{i\sigma}c_{j\sigma}+\sum_i U_i n_{i\uparrow}n_{i\downarrow}+\sum_{i<j}V_{ij}n_in_j\); no \(-\mu N\) in saved matrices |
| Initial and final sectors | \((3,3)\to(4,4)\) and \((3,3)\to(2,2)\) for four orbitals, in electron notation |
| Parameters | \(U=0\) and \(U=2.36119564\) eV shared by all arms, \(V=0\); model choices, not screened material values |
| Basis | All up orbitals then all down, each ordered by cell then frozen donor index |
| Pair probes | Uniform normalized onsite singlet and each of four individual donors; \(q=0\) only |
| Arithmetic | Dense sector eigensolvers, independent spin-product/direct-bit matrix checks \(10^{-12}\) eV; free ground energies and first three spectral moments \(10^{-10}\) absolute in the relevant units |
| Ground state | Uniform projector over lowest multiplet within \(10^{-10}\) eV; if next level lies \(\le10^{-8}\) eV away, stop as unresolved |
| Resource limit | Local only, one numerical-library thread, 30-second wall cap; no retries, larger tori, Callisto work or GPU work under this registration |

The \((4,4)\) sector is one-dimensional, so an addition pole there says
nothing about survival. The one-cell benchmark only checks conventions.
Verify `ambient_cooling/finite_density_pair_conventions.sha256` before
executing `python3 -B -m ambient_cooling.run_finite_density_pair_conventions
--out <new-local-json>` under the wall cap. The convention run is not
the manuscript's quenched endpoint; do not invoke that separate code.

## Spectral convention

Use \(O_+=B^\dagger_{q,f}\), \(O_-=B_{q,f}\), with
\(B^\dagger_{q,f}=N_c^{-1/2}\sum_{R,i}e^{iq\cdot R}f_i
c^\dagger_{Ri\uparrow}c^\dagger_{Ri\downarrow}\) and
\(\sum_i|f_i|^2=1\). This is the **cell** Fourier convention:
with translations \(T_a c^\dagger_{Ri}T_a^\dagger=c^\dagger_{R+a,i}\),
the creation operator transforms by \(e^{-iq\cdot a}\). The removal
operator is its exact adjoint; the momentum transfer is opposite.
An embedded operator uses an additional \(e^{iq\cdot\tau_i}\);
keep that and the cell convention labeled separately. Under a one-body
unitary \(h\mapsto D h D^\dagger\) with \(D_{ii}=e^{i\theta_i}\),
rotate the onsite amplitudes \(f_i\mapsto e^{2i\theta_i} f_i\).

Save both nonnegative measures on their canonical
\(E_\pm=E_m^{N\pm2}-E_0^N\) axes. These energies need not both be
positive. A common **display** convention for a chosen chemical
potential is \(\omega_+=E_+-2\mu\), \(\omega_-=-E_- -2\mu\).
Do not infer a thermodynamic \(\mu\) from these clusters or silently
reset each curve to its first visible pole. Save sticks, weights,
moment zero even for dark channels, and all degeneracy/solver checks.

With \(X_\pm=H_{N\pm2}O_\pm-O_\pm H_N\), compare Lehmann moments
\(m_0,m_1,m_2\) to the ground-projector traces of \(O_\pm^\dagger
O_\pm,\ O_\pm^\dagger X_\pm,\ X_\pm^\dagger X_\pm\), respectively.
For local probes \(m_0^+=1-\langle n_i\rangle+\langle
n_{i\uparrow}n_{i\downarrow}\rangle\), \(m_0^-=\langle n_{i\uparrow}
n_{i\downarrow}\rangle\); the sum over donors of their differences
is \(4-N=-2\). For a coherent Fourier probe use its full norm,
not the local double occupancy. Keep the exact bipartite onsite
\(\eta\)-commutator, free-fermion, atomic, gauge, and direct-time
checks as controls, not hypotheses about the signed molecular lattice.

## First model spectroscopy run — prepared, not activated here

Use both \(2\times1\) and \(1\times2\) periodic tori and all their
cell momenta. These have 8 orbitals and spin-balanced dimensions
784, 64 and 3136 in \(N,N+2,N-2\), respectively. Start with the
same three frozen arms, two \(U\) points and \(V=0\). Shared \(U\),
same filling, operator, and geometry are required; the matched arm
uses the parent's bandwidth scaling, **not** refitting each folded
torus. Both small shapes have sparse momentum samplings; they do
not resolve a bulk linewidth or velocity.

Use spectral matrices for the four donor channels and their coherent
uniform combination. Save canonical energies, absolute and fractional
weights, first three moments, and cumulative weight. For the common
\(U>0\) diagnostic, also report the weight in the preregistered
atomic-reference window \([U-W_{\rm nom}/2,U+W_{\rm nom}/2]\) on
the addition axis and \([-U-W_{\rm nom}/2,-U+W_{\rm nom}/2]\) on
the removal-cost axis. Keep the same windows for the free controls;
these are diagnostic windows, not spectral isolation tests. Compare
the window weight to the whole spectrum and to the free control,
examine whether a candidate feature can be followed from the dilute
sector in a separately registered filling control, and test whether
it persists beyond one channel and one small cluster. Plot sticks
first; any broadening must be labeled as display broadening.
Resolve momentum sectors and compare low-cost complete references
to Krylov moments and continued fractions before use of sparse
production. Freeze sparse depth, termination, error budgets,
machine/wall cap and criteria for interpretation in a separate
execution registration. Do not call a finite-size gap to nearby
sticks a gap to a thermodynamic many-body continuum.

Qualified DFT/Wannier Hamiltonians and jointly defined screened
\(U_i,V_{ij}\) are prerequisites for the κ-Cl/κ-Br cases. An optical
calculation must stay in \(N\) and use the Peierls current along
\(a,c\), including molecular embeddings, diamagnetic terms for the
conductivity, and a finite-size optical sum-rule check. This is
not interchangeable with \(N\pm2\) spectral weight.
