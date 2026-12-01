# Triangle simulator: flux and calibration budget

This is a theoretical test on three sites, not an existing
experimental capability. Prepare the \((1,1)\) sector and access
the isolated six-state low block at two loop phases near \(0,\pi\),
with the **same** hopping magnitudes and detunings in both
measurements. Determine the six energies or their equally
weighted characteristic function; using only bright peaks
does not reproduce a normalized sector trace.

The [exact benchmark](triangle_simulator_exact_benchmarks.md)
has analytic equilateral endpoint spectra. The
[new numerical record](../results/triangle_simulator_tolerances_20261128.json)
retains all nine eigenvalues at 17 fluxes for each of
\(U/t=8,16,32\). Opposite flux arms were also evaluated on
finite grids: each bond changes by up to \(\pm5\%\) and each
site energy by up to \(\pm0.05t\), shared between flux arms,
with independent endpoint flux offsets of \(\pm5^\circ\).
Common constant site-energy shifts have no effect on variance.

| \(U/t\) | Ideal contrast / \(t^2\) | Sampled joint-corner contrast / \(t^2\) | Minimum sampled high/low gap / \(t\) |
|---:|---:|---:|---:|
| 8 | −0.82965 | [−0.94413, −0.72049] | 6.12 |
| 16 | −0.47565 | [−0.54788, −0.40821] | 13.96 |
| 32 | −0.24686 | [−0.28540, −0.21110] | 29.87 |

These are **corner samples**, not interval bounds on the entire
box. Shared detuning alone moved the \(U/t=16\) contrast by less
than \(5\times10^{-6}t^2\) in the tested patterns. Shared hopping
scale uncertainty is much larger and makes precision work on the
\(U^{-3}\) correction dependent on independent calibration.

One useful deterministic calibration bound is this: for a fixed
six-level low block, if each ordered level moves by at most
\(\eta\), then
\[
|\Delta\operatorname{Var}| \le 2\sqrt{\operatorname{Var}}\eta+\eta^2 .
\]
The same statement applies to level-spectroscopy uncertainty
if it encloses all six levels. For a Hamiltonian error take
\(\eta\le\|\delta H\|\) by Weyl. For example, per-bond absolute
matrix-element error at most \(\epsilon t\) and per-site energy
error at most \(\delta t\) give
\(\|\delta H\|\le(4\epsilon+2\delta)t+|\delta U|\) in this
two-electron sector. Also require the calibration and measurement
errors to leave the isolated six-level block unambiguous.
Apply the bounds independently to both flux arms; matched errors
should not be assumed to cancel without verification.

At \(U/t=16\) a target total uncertainty **\(\le0.05t^2\)
per arm**, including low-block visibility, comfortably resolves
the sign at the sampled contrasts. Distinguishing the ideal
\(0.02435t^2\) deviation from the leading \(-8t^3/U\) would
instead need a combined uncertainty appreciably below that,
e.g. \(\le0.006t^2\) per arm **after** calibration of the theory
inputs. This is a precision target, not a shot-count prediction.
No material prediction or unfiltered quench equivalence is claimed.
