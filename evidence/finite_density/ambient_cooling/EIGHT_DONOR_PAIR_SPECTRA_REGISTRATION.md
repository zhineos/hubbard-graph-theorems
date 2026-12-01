# Eight-donor pair spectra at three-quarter electron filling

This is separate from both the four-donor convention check and the
molecular real-time endpoint registration. Use only the same frozen
nominal/raw/matched Hamiltonians (no extracted Cl/Br comparison), on
periodic \(2\times1\) and \(1\times2\) tori. Use \(U=0,2.36119564\) eV
and \(V_{ij}=0\). This is a spin-balanced model study, not an assigned
material interaction. No twist, fields, finite-size extrapolation,
next interaction values or additional fillings under this registration.

Initial sector \((6,6)\); addition \((7,7)\), removal \((5,5)\).
Resolve both cell-translation characters using the exact signed
fermion permutation. Use four onsite singlet probes and their
normalized uniform combination. Compute complete real symmetric
blocks, no artificial smoothing or Lanczos termination. Save
final-minus-initial energies and all donor spectral Gram matrices,
including dark levels, grouped within \(10^{-10}\) eV. Average
the complete lowest multiplet within \(10^{-10}\) eV across both
momenta, rejecting a gap to the next level \(\le10^{-8}\) eV.
Checks: folded hopping Hermiticity, translation, initial/final
momentum selection, eigensystem residual \(<10^{-10}\) eV, free
sector bottoms, three matrix moments to \(2\times10^{-9}\) absolute
in their respective units, and particle–hole sector/probe parity
to \(10^{-12}\) absolute. Check the implementation against a
direct synthetic dense Lehmann reference before execution. Stop
on any failure or timeout; report the batch as unqualified. Do
not modify guards or rescue a case by changing this registration.

Probe \(q=0,\pi\) along the doubled lattice axis. Save the atomic
reference windows centered on \(+U_*,+2U_*\) for addition and
\(-U_*,-2U_*\) for removal, all with half width \(W/2\), also for
the \(U=0\) controls.
Here \(U_*=2.36119564\) eV and \(W=1.18059782\) eV. These are
diagnostic integration windows, **not** gaps to a continuum.
The canonical removal energy cost can be negative. Record absolute
weight, fraction (not applicable in a dark channel), and the total
doublon number in the energy-window-projected uniform probe state.
The last is a property of a filtered state and is not an onsite
pair order parameter or a proof of a bound pair. No broadening,
lifetime or spectroscopic selection-rule inference is registered.

In \(P_0\)-like **minimum-doublon electron** configurations at this
filling there is no empty site, so an onsite addition probe annihilates
the atomic ground manifold. Onsite removal remains active. The exact
atomic **sector-bottom** changes at this density are \(+2U,-2U\);
that is distinct from a local removal probe sending a doublon to
an empty site at cost \(-U\). Absence of addition weight near \(+U\)
alone is not a pair diagnostic. The exact
full particle–hole transformation maps \(h_e\mapsto-h_e^T\) and
\((6,6)\mapsto(2,2)\); the fixed-sector energy shift is
\(U(n_e-8)\) for zero-diagonal hopping. The pair probes swap with
a minus sign and conjugated form factor (real for these two momenta).
Thus \(E_e^\pm=E_h^\mp\pm2U\), with equal residues. Check both
Hamiltonian intertwiners and pair-operator signs directly, without
a second unneeded eigensolve. This does not map onto a fourth
electron arm at the original hopping signs.

Run on the local laptop only, one numerical library thread, hard
180-second tool/driver cap, no Callisto/GPU, no repeat after failure.
Use `python3 -B -m ambient_cooling.run_eight_donor_pair_spectra
--out <fresh-local-base>`. Save a report and compressed NumPy archive
locally; these contain energies, weights and checks but no eigenvectors.

## Separately planned filling comparison (not an execution authorization)

Use the same two shapes and arm labels at \(n_e=0,4,8,12\), i.e. empty
band, quarter, half and three-quarter of the spinful band. The vacuum
addition creates exactly two electrons and is the correct dilute
benchmark for the static two-electron eigenproblem on **these**
tori, not for the driven manuscript observable. Vacuum removal has
zero available source weight and no target sector. Use the absolute
and normalized weight plus local empty-site and doublon sum rules
before classifying a weak addition channel. Follow energy and weight
compared with the free reference, both \(q\)'s, all arms and both
shapes; archive candidate separation from nearby finite-size poles
without inferring a bulk gap or linewidth. Keep the full
particle–hole comparison at the **reversed/transposed** hopping,
not just the same arm at quarter filling. Freeze the exact workload,
solver, tolerances, memory/wall caps and rules for tracking a candidate
across filling in a separate manifest before execution.
