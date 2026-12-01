# Eight-donor model spectroscopy: first finite-density comparison

The [four-donor pilot](finite_density_pair_conventions_20261128.json)
passed its registered checks for all six arm/interaction cases.
Its interacting uniform addition weights were 0.0422 (nominal),
0.0275 (raw), and 0.0392 (matched), versus 0.25 in the free control.
The one-dimensional final sector makes this a convention result.

The [separately registered eight-donor run](EIGHT_DONOR_PAIR_SPECTRA_REGISTRATION.md)
passed **12/12** cases (2 shapes × 3 arms × 2 interaction values)
in **15.93 s** locally, one numerical-library thread. Both momentum
characters, addition and removal, and all four donor operators
passed matrix-moment and particle–hole checks. The [JSON](eight_donor_pair_spectra_20261128.json)
has the uniform-channel summaries; its companion
[NPZ](eight_donor_pair_spectra_20261128.npz) has energies and full
four-donor spectral Gram matrices, including dark levels.
The full electron–hole map exchanges addition and removal with
equal residues and a canonical \(\pm 2U\) energy shift on these
finite tori. This was checked as a Hamiltonian and probe
intertwiner, not assumed from a plot.
The standalone archive verifier re-reduces all 48 records,
checks positive semidefinite spectral weights and confirms the
onsite-pair commutator without importing the solver.

## What the spectra say so far

| Doubled axis | \(q\) | Uniform addition: nominal / raw / matched | Fraction of uniform removal weight near \(-U_*\): nominal / raw / matched |
|---|---|---|---|
| \(a\) | \(0\) | 0.02056 / 0.01349 / 0.01970 | 1.8% / 86.3% / 5.6% |
| \(a\) | \(\pi\) | 0.01319 / 0.00757 / 0.01144 | 12.5% / 88.3% / 61.9% |
| \(c\) | \(0\) | 0.01861 / 0.01484 / 0.02126 | 30.2% / 38.5% / 3.0% |
| \(c\) | \(\pi\) | 0.00947 / 0.00957 / 0.01379 | 45.8% / 45.8% / 20.3% |

The table uses the shared nonzero model \(U_*=2.36119564\) eV,
with a removal window of half width \(W_{\rm nom}/2\). Absolute
uniform addition weights across all interacting cases were
**0.00757–0.02126** versus **0.10159–0.18750** at \(U=0\).
The strongest addition poles in the interacting calculations are
at **5.16–5.76 eV** in the canonical energy convention. They
are above \(+U_*\); only two cases put appreciable addition
weight in the separate \(+2U_*\) window. At this filling even the
atomic sector-bottom addition cost is \(2U\), while the atomic
onsite pair-addition operator has no available empty site. Small
weight near \(+U_*\) is therefore not a sensible test of survival.

The removal window shows substantial differences, but they are
not stable across both shapes and momentum choices. Much of the
raw difference disappears, or changes, under the bandwidth
control. Window edges can cut through discrete sticks; the
window statistic is not a linewidth, gap, or bound-state test.
The [absolute-stick figure](../reports/molecular_pair_finite_density/B_eight_donor_sticks.png)
shows the relevant redistribution without broadening or renormalization.
Do not infer a dispersive branch from just two momenta or
compare these separately prepared backgrounds as a driven test.

The next informative comparison is the [planned vacuum,
quarter-, half-, and three-quarter-filling sequence](PAIR_SPECTRA_FILLING_COMPARISON_PLAN.md).
Track local
Pauli availability as well as the excitation's weight and
separation, and compare the electron spectrum to the **correct
sign-reversed hole model**. This batch does not establish that
a dilute antibound branch survives, or fails to survive, at
material filling. No screened material calculation or optical
response was run.

## Provenance

The [first setup checksum](eight_donor_pair_spectra_registration.sha256)
records an indentation error caught by the synthetic preflight
before any model solve. The [execution checksum](eight_donor_pair_spectra_execution.sha256)
seals the indentation correction and its manifest reference;
the scientific rules and tested arms were unchanged. The
execution used CPython 3.13.11, NumPy 2.3.1, SciPy 1.18.0;
a SciPy warning concerned a future default integer-to-float
diagonal dtype conversion on the free path, not a failed gate.
