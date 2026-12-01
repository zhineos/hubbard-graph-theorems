# Four-site strong-coupling control — results

The three [fixed fixture](half_filling_four_site_control.md) points and both onsite channels passed the stated checks. The kinetic bounds are \(J_s=5.50t\) and \(J_f=3.75t\), so the largest \(2J_s/U\) and \(2J_f/U\) are 0.34375 and 0.234375. Each final \(X=1\) group has rank four. The minimum certified-by-Weyl separator using those bounds is \(21t\) for the source and \(24.5t\) for the final sectors, over the full atomic-to-dressed path. The norm bounds use the exact dyadic row sums of this fixture; spectral weights and recomputed levels are floating point.

| \(U/t\) | Total residue/site | \(X=1\) residue/site | \(X=1\) fraction |
|---:|---:|---:|---:|
| 32 | \(1.6294\times10^{-3}\) | \(2.4379\times10^{-10}\) | \(1.4962\times10^{-7}\) |
| 64 | \(4.0750\times10^{-4}\) | \(3.8662\times10^{-12}\) | \(9.4876\times10^{-9}\) |
| 128 | \(1.0188\times10^{-4}\) | \(6.0629\times10^{-14}\) | \(5.9509\times10^{-10}\) |

Addition and removal agree to the precision displayed. Neither the measured suppression nor the inequalities imply saturation of the analytical upper bound. Indeed the explicit fraction bound is above one at all three points, so it is quantitatively vacuous here; it proves decay asymptotically at fixed kinetic matrix, not the measured fractions. The full [record](../results/half_filling_four_site_control_20261128.json) includes the lower and upper bounds, unrounded weights and group edges. No exponent is fitted.
