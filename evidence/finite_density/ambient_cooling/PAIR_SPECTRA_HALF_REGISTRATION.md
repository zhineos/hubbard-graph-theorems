# Half-filled eight-donor spectral benchmark

Run only \(\nu=N_e/(2L)=1/2\), \(L=8\), using the established
\(2\times1,1\times2\) periodic tori and nominal, raw and matched
hopping tables. Use \(U=0, U_*=2.36119564\) eV and \(V=0\), with
initial \((4,4)\), addition \((5,5)\), removal \((3,3)\).
Use the previously checked dense real symmetric momentum blocks,
ground-projector rank and gap guards, the matrix and probe
particle–hole intertwiners with \(-h^\mathsf T\), free sector
ground energies, three matrix sum rules, and Pauli-availability
closure. Record all discrete spectral Gram matrices, no broadened
lines or Hamiltonian eigenvectors.

Keep canonical energies and each final-sector ground cost. Use
the final-ground-relative axis for the fixed \(U_*\)-centered
window of half-width \(W_{\rm nom}/2\) in both channels. Also
apply the transferred arm's own vacuum-addition window and the
common nominal-vacuum-addition window, with the same \(W_{\rm nom}/4\)
padding from the sealed vacuum anchors. For removal these last
two windows are **numerical energy comparisons only**: there was
no removal spectral measure in the vacuum. Do not conflate
window sensitivity with continuation of an eigenstate. The
required outputs include absolute and normalized weights,
momentum-resolved cumulative weights, the spectral box integrals,
and the coherent filtered state's extra doublon count. The latter
is not an incoherent average of diagonal eigenstate expectations.

Sum both removal momentum blocks to reconstruct the physical
onsite pair matrix and save \(\lambda_{\max}\),
\(\lambda_{\max}/\operatorname{Tr}P\) when defined, and the squared
off-diagonal Frobenius norm. Keep occupancy and the corresponding
add/remove atomic availability separate; both onsite probes are
dark at strictly atomic half filling.

The run is local, one numerical-library thread, 180 seconds hard
wall cap. Stop on any model, guard, or resource failure. Do not
substitute parameters, soften a guard, run further fillings, or
start Callisto jobs under this registration.
