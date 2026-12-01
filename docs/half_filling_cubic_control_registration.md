# Four-site cubic control — fixed execution design

Local follow-up registered on 2026-11-29 before finite-\(U\) execution. This is neither the earlier v1.0 control nor a continuation of the molecular run. The graph was selected for the nonzero **exact** cubic coefficient, not from finite-\(U\) measurements; this is a check of the witness, not an independent search for a favorable exponent.

- Use fixed spin populations \((2,2)\to(3,3)\) and \((2,2)\to(1,1)\), \(h_{01}=h_{12}=h_{23}=2,\ h_{30}=2i,\ h_{02}=1\) in units \(t=1\), Hermitian reverse entries, and all other entries zero. Use **only** \(U/t=64,128,256,512\), both channels, all four local onsite probes with equal weight, and the complete ground projector. This fixture must return a numerically separated simple fixed-spin ground state (gap \(>10^{-8}\)); otherwise stop.
- Require the source and final Hermitian row bounds \(J_s=16\) and \(J_f=10\) (sum of absolute real and imaginary parts), so \(2J_c<U\) throughout the straight hopping path. Use sorted spectral ranks \(12\)–\(15\) inclusive, zero-based, for final \(X=1\) in both channels, not a fit or window. Check its energy edges against \(U\pm J_f\) with \(10^{-10}\) arithmetic allowance. Require Frobenius eigensystem residual \(\le10^{-10}\) and orthogonality defect \(\le10^{-12}\).
- Compute the residue as the sum of squared projection amplitudes, not a difference of weights. Record the raw total, projected weight and fraction, the rescalings \(U^2 R_{\rm tot}\), \(U^6 R_1\), and \(U^4 R_1/R_{\rm tot}\), and their exact asymptotic reference values \(12,48,4\). Do not fit an exponent or use approach to those reference values as a gate. Check availability against the local total (absolute tolerance \(10^{-13}\)); check the denominator variational bound with atomic mask \(165\), trial hopping norm squared \(32\), and the cubic numerator upper bound using the stated row bounds. The finite-\(U\) eigensystem is floating-point, not interval-certified.
- Keep the complete JSON with no eigenvectors. No extension in \(U\), no change of graph, and no relaxation of thresholds to resolve a failed check under this registration.

From the repository root verify the following SHA-256 values, then run:

```sh
python3 -B checks/half_filling_cubic_control.py --out results/half_filling_cubic_control_20261129.json
```

```text
e18a9a9e3f11876b5c2ff10ad5e3be0e8270019c7536b1b8b0a429a442fd2219  checks/half_filling_cubic_control.py
474f0de900cecbf06ba8b1371beaec5a063b924661259fa0604010a1602c524e  checks/pair_disjoint_cubic.py
80013d63d8ddf693ca8117c7620c69c6d6bce2b9769395db28201b44b051ce34  results/pair_disjoint_cubic_20261129.json
```
