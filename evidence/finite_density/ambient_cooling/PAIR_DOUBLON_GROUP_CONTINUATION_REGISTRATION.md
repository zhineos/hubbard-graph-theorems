# Bounded atomic-group comparison: quarter and half filling

Local-only benchmark, separate from the vacuum-window comparisons and from
the driven two-electron certificate. Use the **nominal \(2\times1\)** periodic
eight-donor model, \(V=0\), and \(U/U_*=1,1.5,2\). Initial balanced sectors
\((2,2),(4,4)\); both addition and removal. Do not change the geometry,
continue to additional physical interaction values, or use Callisto.

Use both translation characters and the original four donor probes and
uniform coherent combination. Reuse the established eigensystem,
multiplet and sum-rule checks. At \(U_*\) require total per-site probe
weights to reproduce the sealed quarter- and half-filled results.
In each contributing momentum block compare the zeroth, first and
second donor Gram moments on the final-ground-relative axis against
direct Hamiltonian applications, without selecting any energy bins.

**No energy windows.** In each final momentum block, use atomic
\(X=\hat D-\max(0,N_e^{\rm final}-8)\) eigenvalues \(0,1,\ldots\).
The target group has \(X=1\) at zero hopping. Count atomic multiplicities
in that block, and continue the same ordered eigenvalue ranks along
\(U\hat D+\lambda H_t\), \(0\le\lambda\le1\), only if each existing
neighboring gap stays open. For each interval ending at evaluated
\(\lambda_a,\lambda_b\), use a row-sum upper bound \(J\) for the symmetric
block of \(H_t\). Accept the interval if both endpoint gap minima
exceed \(J(\lambda_b-\lambda_a)+10^{-8}\) eV; the gap is
\(2J\)-Lipschitz by Weyl, using the nearer endpoint. Otherwise bisect
on the fixed dyadic tree to depth four. Gap closure, missing atomic
rank, or exhaustion of this numerical continuity screen is
**unqualified**, not evidence of absence. The gap checks use ordinary
floating point with a guard, not interval certification. The auxiliary
\(\lambda\) checks are not extra physical \(U\) samples. If a probe has
nonzero source weight in an unqualified destination block, leave its
aggregate group weight undefined.

Report absolute donor-trace group residue per site, normalized by
total availability as a separate statistic, plus uniform-probe weights.
Save the group energy edges on the final-ground-relative axis and the
mean Hellmann–Feynman slope \(\operatorname{Tr}(P\hat D)/\operatorname{rank}P-
\langle\hat D\rangle_{\rm final\ ground}\). This mean is invariant under
rotations within the group; the ground reference is the equal-weight
ground-multiplet average, not necessarily a branch derivative at a
crossing. This is not the coherent filtered-state expectation.
Save adjacent-\(U\) projector overlaps for identically
ranked, qualified groups. The overlap is a comparison at the sampled
points, not an isolation proof at intermediate \(U\). Compare relative
trends without fitting or claiming an asymptotic exponent from three
points, or interpreting an isolated-\(X=1\) group as a bound branch.

Run on the local laptop, one numerical-library thread, 240-second
wall cap. Retain incomplete qualifications verbatim. Do not relax
guards or retry the same physical job with shifted boundaries.
