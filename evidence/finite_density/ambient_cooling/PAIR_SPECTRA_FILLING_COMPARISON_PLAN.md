# Follow the pair probe across filling — next model run

This is a design, not yet an executable registration. Preserve the
[three-quarter-filled result](EIGHT_DONOR_PAIR_SPECTRA_RESULTS.md)
and reuse its two 8-donor tori, hopping tables, probes and momentum
frames. Reuse identical \(U=0,U_*\) and \(V=0\) for nominal, raw,
and matched; do not use a material \(U\) or sweep \(U\).

| Spinful-band filling | Initial \((N_\uparrow,N_\downarrow)\) | Initial, addition, removal dimensions | Atomic local-probe check |
|---|---|---|---|
| Vacuum | \((0,0)\) | 1, 64, absent | Addition has unit weight per normalized coherent probe; compare all poles with the direct two-electron Hamiltonian on exactly the same torus. |
| \(1/4\) | \((2,2)\) | 784, 3136, 64 | Four empty sites and no doublons in the minimum-\(D\) manifold. Local addition remains available; removal is dark in this limit. |
| \(1/2\) | \((4,4)\) | 4900, 3136, 3136 | No empty sites and no doublons in the minimum-\(D\) manifold. Both onsite probes are dark strictly in the atomic limit. |
| \(3/4\) | \((6,6)\) | 784, 64, 3136 | Four doublons and no empty sites in the minimum-\(D\) manifold. Reuse the sealed reference, no duplicate solve. |

Use the translation blocks and full lowest-sector projector,
including open-shell multiplets. If a dense half-filled block
violates the resource cap or gap guard, record which data are
missing; do not silently substitute a particular symmetry-adapted
ground eigenvector or broadening. Check the hole Hamiltonian and
pair-operator intertwiners in all mapped sectors, preserving
their constant energy shifts. In particular, do not identify the
quarter-filled original arms with the three-quarter electron
problem, which maps to **negated transposed hoppings**.

For each \(q\) and probe save sticks/Gram matrices, local empty-site
and double-occupation probabilities, absolute and fractional pole
or window shares, and spectral-projector-filtered doublon counts.
Use raw \(E_m^{N\pm2}-E_0^N\) axes and additionally label the exact
sector bottom on each axis; a bottom-aligned plot is a secondary
comparison, not an energy replacement. Report candidate clusters
by their edges and adjacent *finite-cluster* poles, including
any bright/dark dependence on the donor combination. Do not
equate a peak near \(U\) with the same excitation across sectors.
Treat a dark operator as uninformative unless an alternative
accessible probe also lacks weight. The initial test for continuity
of interpretation is a recognizable redistribution from the vacuum
control across filling and under bandwidth matching, not literal
eigenvector overlaps between different many-particle sectors.

Keep exact sector matrices, weight checks and machine caps in
the future execution registration. A persistent small-cluster
feature motivates larger independent size checks; it is not
an established two-dimensional branch or lifetime.
