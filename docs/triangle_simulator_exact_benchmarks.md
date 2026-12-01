# Three-site flux benchmark and nonbipartite six-site control

No material parameters or experimental hardware are assumed.
Take the actual hopping entries to be \(+t\) on all triangle
edges at flux \(0\), and \(-t\) at flux \(\pi\). This realizes
equal magnitudes and opposite cubic loop products. The spin
sector \((1,1)\) has nine states and six low-block states for
the \(U/t\) range checked here.

In units \(t=1\), write \(u=U/t\) and \(\epsilon=\pm1\) for
the hopping sign. The three triplet energies are
\(-2\epsilon,\epsilon,\epsilon\). In each singlet momentum
block the undoubled basis vector has diagonal \(d\), the
doubled vector has diagonal \(u\), and their squared coupling
is \(g\). Use \((d,g)=(2\epsilon,8)\) at \(k=0\) and
\((-\epsilon,2)\) at \(k=\pm2\pi/3\). The low eigenvalue is
\[
d-\frac{2g}{u-d+\sqrt{(u-d)^2+4g}} .
\]
Compute the centered variance on these three lower singlets and
the three triplets. An independent direct nine-state matrix
reproduces the entire spectrum throughout the chosen grid and
confirms the high/low separation there.

The exact expression gives the leading contrast predicted by
the weighted trace, and an additional cancellation specific to
this comparison: the \(u^{-2}\) coefficients of the two
variances are identical. In fact the low singlet expansion is
\(d-g/u-gd/u^2+(g^2-gd^2)/u^3+\cdots\);
sign reversal takes the variance series at \(1/u\) to the
series at \(-1/u\). Thus
\[
\operatorname{Var}(0)-\operatorname{Var}(\pi)
=-\frac{8 t^3}{U}+\frac{104 t^5}{U^3}
 +O(t^7/U^5).
\]
This is an expansion of the exact two-flux triangle solution,
not a uniform-in-graph remainder theorem.

| \(U/t\) | Exact block contrast in \(t^2\) | Relative deviation from leading term |
|---:|---:|---:|
| 4 | −1.13108 | 43.45% |
| 8 | −0.82965 | 17.04% |
| 16 | −0.47565 | 4.87% |
| 32 | −0.24686 | 1.26% |
| 64 | −0.12460 | 0.32% |

The contrast is a target for a qualified low-block measurement,
not for an unfiltered short-time quench from bare site states.
See the [observable design](../../structure-to-hamiltonian-validation/ambient_cooling/TRIANGLE_SIMULATOR_OBSERVABLE.md).

## Six sites at two-thirds filling: cancellation without bipartiteness

Use triangles \(012\) and \(345\) with respective edge weights
\((1,2,3)\) and \((1,1,-2)\) in cyclic order, joined by edge
\(03\) of weight 1. In the \((2,2)\) projected sector,
take up spins initially at 0 and 3, down at 4 and 5.
The allowed configuration cycle moving the first up spin
\(0\to1\to2\to0\) has nonzero matrix-element product 6.
The 90-state projected configuration graph is therefore not
bipartite. Yet the exact integer traces are
\[
C_3=24,\qquad \operatorname{Tr}_{P_0}T_0^3=0,\qquad
\operatorname{Tr}_{P_0}(T_0V)=288 .
\]
The cancellation is a sector trace statement; individual
configuration loops need not cancel.

Replay: `python3 -B checks/triangle_simulator.py --out <fresh-json>`.
The [local grid record](../results/triangle_simulator_20261128.json)
contains exact-form/dense cross-checks and the explicit odd cycle.
