# Registered vacuum and quarter-filled pair spectroscopy

Local-only follow-up to the eight-donor run; no Callisto solver changes.
Use the same two tori, three hopping arms, \(U=0,U_*\), \(V=0\),
momentum blocks, ground-multiplet checks and four onsite donor probes.
The filling is \(\nu=N_e/(2L)\), with \(L=8\).
Stage 1 uses \((0,0)\to(1,1)\). Stage 2 uses
\((2,2)\to(3,3)\) and \((2,2)\to(1,1)\). Do not run half filling
or repeat the sealed three-quarter runs.

**Vacuum gate.** Check both blocks together against an independent
two-coordinate matrix \(h\otimes I+I\otimes h+U P_{\rm contact}\),
including ordered spectrum and matrix entries. At shared nonzero
\(U_*=2.36119564\) eV, identify the upper four eigenvalues in each
momentum sector (rank of the local contact space), counting
multiplicity. Require a gap \(>10^{-8}\) eV from the fifth-highest
level and mean contact probability \(>1/2\) in the upper four.
Qualify all six geometry/arm vacuum cases before stage 2. Reuse
these data in stage 2 by an independently checked hash.

**Window transfer.** Save final-minus-initial poles and the
global final-sector ground cost; use their difference for
the secondary excitation axis. For each geometry/arm/momentum,
take the interval from the lowest to the highest qualified upper
vacuum energy, relative to the vacuum final-sector ground, and
pad both edges by the frozen \(W_{\rm nom}/4\). Use this same
window for quarter-filled addition at both interactions, after
subtracting each final-sector ground cost. Apply it also to vacuum
free and interacting spectra on their relative axes. This is an
operational comparison: a shifted branch can fall outside it and
unrelated excitations can fall inside it. For both operators report
an additional final-ground-relative \([U_*-W_{\rm nom}/2,U_*+W_{\rm nom}/2]\)
window. There is no vacuum removal sector or transferable
vacuum-removal window.

Save the full spectral Gram matrices. Report uniform weight and
the donor trace per \(q\), including each window's weight; sum the
donor traces over both \(q\)'s and divide by 8 for the per-site
weight. At fixed initial filling these total addition and
removal weights must equal the mean empty-site and doublon
probabilities measured in the initial ground multiplet. Report
window weight as a fraction of that availability, not instead
of the absolute weight. In each window record the uniform filtered
state's doublon expectation and its excess over the final-sector
ground-multiplet average. Record spectral span and centroid
over all donor channels with visible residue \(>10^{-8}\) per
grouped pole, an interpretative display threshold only. Check the
exact electron–hole intertwiners at quarter filling; no material
interaction or optical observable is inferred.

Stages each use one numerical-library thread, local only, and a
90-second wall cap. Capture failures before further stages. No
resolution, sampling, size, threshold, or arm substitution.
