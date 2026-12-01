# Atomic-connected \(X=1\) pair groups: six registered cases

Completed locally using the unchanged [registration](PAIR_DOUBLON_GROUP_CONTINUATION_REGISTRATION.md), with nominal \(2\times1\) hopping and no energy windows. All six cases passed the eigensystem, availability and donor Gram moment checks, including agreement with both sealed \(U_*\) baselines. This is separate from the frozen manuscript.

The guarded fixed-rank screen qualified **18/24** channel/momentum blocks (9/12 aggregate channels). All six unqualified blocks were at \(U_*\): both momenta for quarter addition, half addition, and half removal. They exhausted the prescribed depth cap; no actual gap closure was established. No alternative windows or guards were tried. The result is an ordinary floating-point screen, not an interval certificate.

| Filling | \(U/U_*\) | Channel | Total/site | Qualified group/site | Group/total |
|---|---:|---|---:|---:|---:|
| Quarter | 1 | Add | 0.502093 | — | — |
| Quarter | 1.5 | Add | 0.500516 | 0.497202 | 0.993379 |
| Quarter | 2 | Add | 0.500296 | 0.498526 | 0.996462 |
| Quarter | 1 | Remove | 0.00209278 | at numerical zero | at numerical zero |
| Quarter | 1.5 | Remove | 0.000516364 | \(4.91\times10^{-12}\) | \(9.50\times10^{-9}\) |
| Quarter | 2 | Remove | 0.000296384 | \(1.16\times10^{-12}\) | \(3.91\times10^{-9}\) |
| Half | 1 | Add | 0.0439971 | — | — |
| Half | 1 | Remove | 0.0439971 | — | — |
| Half | 1.5 | Add | 0.0223119 | \(5.25\times10^{-8}\) | \(2.35\times10^{-6}\) |
| Half | 1.5 | Remove | 0.0223119 | \(4.72\times10^{-8}\) | \(2.11\times10^{-6}\) |
| Half | 2 | Add | 0.0132052 | \(7.88\times10^{-9}\) | \(5.96\times10^{-7}\) |
| Half | 2 | Remove | 0.0132052 | \(7.00\times10^{-9}\) | \(5.30\times10^{-7}\) |

Dashes mean undefined because the group was unqualified, not zero. The quarter-removal values are too small to support any scaling claim. The qualified quarter-addition group is the zero-based rank range `[280,1120)`, or 840 states per momentum block; it is a broad group, not a narrow pole. At the two higher \(U\)'s the atomic-connected \(X=1\) groups receive almost all available quarter addition weight but very little half-filled weight in either direction despite appreciable total availability. This compares atomic-connected groups, not the transferred vacuum window, and does not identify a bound branch. Ground-relative edges, uniform coherent weights, mean Hellmann–Feynman slopes and adjacent-\(U\) overlaps are in the [raw record](pair_doublon_group_20261128.json). The mean squared principal-angle cosine may hide a small poorly tracked part; a future registration should also record the smallest singular value, without changing this one.

## Norm check against the analytical hypotheses

For balanced populations \((n,n)\), the full-sector kinetic extrema are twice the sums of the \(n\) smallest and \(n\) largest eigenvalues of the nominal one-body hopping matrix. The table gives \(J/U\) from these extrema, computed numerically and separate from the more conservative row-sum bounds used in the registered screen.

| \(U/U_*\) | \(n=1\) | \(n=2\), quarter source | \(n=3\) | \(n=4\), half source | \(n=5\) |
|---:|---:|---:|---:|---:|---:|
| 1 | 0.5692 | 0.9373 | 1.3054 | 1.3811 | 1.3054 |
| 1.5 | 0.3795 | 0.6249 | 0.8703 | 0.9207 | 0.8703 |
| 2 | 0.2846 | 0.4687 | 0.6527 | 0.6905 | 0.6527 |

Quarter transfers use final \(n=1,3\), half transfers \(n=3,5\). The half-source condition \(U\ge J_s\) of the variational lower bound holds at the higher two points. The projector expansion requiring \(2J_s/U<1\) and \(2J_f/U<1\) holds at **none** of the half-filled points, regardless of numerical isolation. Thus the observed decline is consistent with suppression but is not a quantitative test of the asymptotic upper bound or an estimate of its exponent.
