# Pair spectra: window sensitivity and half-filled benchmark

## Quarter filling: no new eigensolves

The [cumulative addition plots](../reports/molecular_pair_cumulative_quarter/cumulative_plus.png)
put all arms on the same final-sector-ground-relative energy axis
for each geometry and momentum. Left: absolute donor-trace weight.
Right: fraction of that arm's full trace at that momentum.
The old arm-specific windows and registered scores are immutable;
the common window, union and intersection are exploratory.

| Geometry | Comparison | Nominal | Raw | Matched |
|---|---|---:|---:|---:|
| \(2\times1\) | Own vacuum window | 21.37% | 27.07% | 19.96% |
| \(2\times1\) | Common nominal window | 21.37% | 0.37% | 12.08% |
| \(1\times2\) | Own vacuum window | 7.15% | 15.62% | 14.88% |
| \(1\times2\) | Common nominal window | 7.15% | 8.89% | 23.76% |

Percentages in the table sum both momenta and use total available
onsite addition weight as their denominator. In \(2\times1\),
\(q=0\), the own windows shift from **3.051–3.962 eV** (nominal)
to **2.648–3.369 eV** (raw) and **2.816–3.624 eV** (matched).
The CDFs distinguish this energy shift from a change in weight.
The free addition weights stay effectively dark under these rules
including the union, with maximum absolute per-site weight below
\(2\times10^{-30}\) from numerical residues.
The interaction-generated quarter-filled signal does not depend on
one arm’s window choice, but the **direction of the raw enhancement
does**. Even in the intersection each interacting arm has nonzero
weight in the two-momentum aggregate.

## Half filling

All **12/12** [separately registered cases](PAIR_SPECTRA_HALF_REGISTRATION.md)
passed locally in **75.41 s** on one numerical-library thread. Exact
particle–hole sector/probe intertwiners, free energies, spectral
moments, Pauli availability and equal-time pair reductions passed.
Both [addition](../reports/molecular_pair_cumulative_half/cumulative_plus.png)
and [removal](../reports/molecular_pair_cumulative_half/cumulative_minus.png)
CDFs preserve the full discrete distributions.

- Per-site addition and removal availability at half filling are
  equal, **0.01767–0.04400** for the interacting arms, compared
  with **0.25** in all free controls. This is consistent with
  both onsite probes being dark in the strictly atomic limit.
- In the own transferred addition windows the interacting weight
  is **\(7.2\times10^{-8}\)–\(1.24\times10^{-6}\) per site**,
  or **0.00041–0.00322%** of available addition weight. The
  common-window and union checks do not restore a substantial
  transferred feature. The suppression therefore persists after
  correcting for availability.
- The **99%** cumulative point is already below **1.725 eV** for
  addition and **1.500 eV** for removal in every interacting
  momentum row. Nearly all measured onsite probe weight is below
  the vacuum-transfer band on the relative energy axis. This
  does not rule out a shifted or dark excitation; in particular,
  the lowest final state itself changes with particle number
  and interaction, and is not a branch-identification reference.
- From the onsite pair matrix, \(\operatorname{Tr}P=0.1414\)–0.3520,
  \(\lambda_{\max}=0.03467\)–0.08591, and
  \(\lambda_{\max}/\operatorname{Tr}P=24.28\%\)–24.66%.
  The squared real-space off-diagonal norm is
  **0.00155–0.01231**, versus **0.11973–0.40889** free.
  The normalized fraction alone obscures that decrease.

The [summary](pair_spectra_half_20261128.json) and
[Gram and cumulative arrays](pair_spectra_half_20261128.npz)
include both operators in all arms. The
[standalone reducer](verify_pair_half_archive.py) rechecked all
48 stored records (including windows and pair matrices); it does
not replay eigensystems or filtered doublon expectations.
There is no reported bulk
pair gap, lifetime, optical signal or macroscopic coherence.

## Follow-up design, not a continuation run

If the quarter-filled candidate is pursued, preregister a small
\(U\)-grid at fixed geometry, filling and hopping. Choose candidate
groups with explicit neighboring-level gaps, not one eigenvalue
matched by energy rank through a crossing. Within an isolated
multiplet the first derivatives are eigenvalues of the projected
\(\hat D=\sum_i n_{i\uparrow}n_{i\downarrow}\); the group trace
derivative gives its average. Subtract the corresponding
final-sector ground energy derivative, treating degeneracies
the same way. Archive principal-angle overlaps between successive
group projectors, integrated spectral residue and its availability
denominator. Compare coherent-filtered doublon expectations and
incoherent spectral-weighted diagonal expectations separately.
A slope near one supports additional-doublon character, not
binding or a thermodynamic lifetime.
