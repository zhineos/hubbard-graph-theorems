# Four-site cubic control — local replay result

The [separately registered control](half_filling_cubic_control_registration.md) passed all finite-\(U\) checks in both channels. The sufficient source and final gaps along the entire hopping path are \(U-32\) and \(U-20\), respectively; the final dressed group has rank four. The complete fixed-spin ground ensemble has rank one at all four registered points.

| \(U/t\) | \(U^2R_{\rm tot}\), both | \(U^6R_1\), add / remove | \(U^4R_1/R_{\rm tot}\), add / remove |
|---:|---:|---:|---:|
| 64 | 11.880347 | 47.936453 / 47.820744 | 4.034937 / 4.025197 |
| 128 | 11.969922 | 47.998059 / 47.982366 | 4.009889 / 4.008578 |
| 256 | 11.992470 | 47.999913 / 47.997911 | 4.002504 / 4.002337 |
| 512 | 11.998117 | 47.999940 / 47.999689 | 4.000623 / 4.000602 |
| Exact limit | 12 | 48 / 48 | 4 / 4 |

The exact limits are from the [cubic coefficient on the limiting ground state](half_filling_pair_cubic_strengthening.md), not from a fit. The [JSON](../results/half_filling_cubic_control_20261129.json) saves the unscaled residues alongside the table quantities, all gap and weight bounds, and the eigensystem checks. SHA-256: `6a78dabc5cbed604c7df5039e8a94bd88833604b260dcccc6ba28c90cb2bac29`. Both the exact coefficient calculation and the finite-\(U\) check reproduced their JSON byte-for-byte on local replay. These finite-\(U\) calculations are numerical checks on one fixed graph, not interval enclosures or molecular results.
