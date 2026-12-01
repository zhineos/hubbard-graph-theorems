# Vacuum to quarter filling: a candidate high-energy feature

Both stages of the [registered comparison](PAIR_SPECTRA_DILUTE_REGISTRATION.md)
passed, **12/12 cases each**. Vacuum took 0.50 s; quarter filling
took 18.29 s locally, with one numerical-library thread. No
half-filled run, Callisto simulation, or materials calculation
was added. Save \(\nu=N_e/(2L)\), \(L=8\) and the canonical
energies separately from the final-sector-ground-relative
energies used for window transfer.

All 12 interacting vacuum momentum blocks have a separated
upper four-level group: the smallest gap to the next lower
level is **1.187 eV**, and the lowest mean onsite contact weight
is **0.936**. The full 64-state spectra agree with the independent
two-coordinate assembly. Between **93.7% and 97.2%** of the total
donor-trace addition weight lies in the registered padded
upper-vacuum intervals; the free controls have zero weight there
at the numerical resolution.

## Quarter filling

The transferred final-ground-relative addition windows
contain weight at nonzero \(U\) in **both shapes and all three
arms**, but are dark at the displayed precision for \(U=0\).

| Geometry | Arm | Addition window weight per site | Window share of onsite availability | Uniform-probe share (sum over \(q\)) |
|---|---|---:|---:|---:|
| \(2\times1\) | Nominal | 0.10729 | 21.37% | 43.62% |
| \(2\times1\) | Raw | 0.13551 | 27.07% | 46.16% |
| \(2\times1\) | Matched | 0.09996 | 19.96% | 37.53% |
| \(1\times2\) | Nominal | 0.03595 | 7.15% | 22.53% |
| \(1\times2\) | Raw | 0.07852 | 15.62% | 34.28% |
| \(1\times2\) | Matched | 0.07502 | 14.88% | 34.13% |

Per-site onsite addition availability is **0.5006–0.5043**
(free: 0.5625), so the drop from vacuum is not just the smaller
number of empty sites. The uniform filtered states have
**0.827–0.954 more doublons** than the final-sector ground
ensemble, across the interacting momentum probes in the padded
window. Raw reversal increases the window share on both tori,
but the bandwidth-matched contrast changes direction between
them. These are **candidates for follow-up**, not proof that an
isolated branch has survived: the window can admit other bright
many-body states, and the poles sample only two momenta per shape.

## Equal-time onsite matrix from the same sticks

Summing removal Gram matrices in each momentum block and
Fourier-transforming restores all eight physical sites, including
intercell elements. For interacting quarter filling
\(\operatorname{Tr}P=0.00457\)–0.03415 and
\(\lambda_{\max}(P)=0.00233\)–0.01612. Although
\(\lambda_{\max}/\operatorname{Tr}P\) reaches 51%, its denominator
is very small; the squared off-diagonal norm is
\(3.6\times10^{-6}\)–\(3.5\times10^{-4}\). Vacuum removal is dark
and the normalized leading fraction is undefined. These are not
measurements of coherence of prepared doublons.

The same [read-only reduction](pair_gram_context_20261128.json)
reproduces the reviewer’s three-quarter results:
interacting average empty-site probability **0.40–0.63%** versus
**6.25%** free; onsite leading fraction **12.73–12.87%**
versus **15.28%** free. The aggregate removal-window fractions
are **52.24/91.94/71.48%** (\(2\times1\)) and
**72.19/71.85/58.04%** (\(1\times2\)). The off-diagonal norm
and pair-matrix spectra for all three fillings are in the JSON.
Keep the registered ground-ensemble choice, especially the
fourfold free multiplet at three-quarter filling.

Sources: [vacuum summaries](pair_spectra_vacuum_20261128.json),
[quarter summaries](pair_spectra_quarter_20261128.json),
[paired figure](../reports/molecular_pair_finite_density/dilute_window_shares.png).
Each stage's NPZ retains all Gram matrices, without eigenvectors.
Onsite correlations do not replace the separate number-conserving
optical calculation, and no thermodynamic coherence is inferred.
