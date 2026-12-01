#!/usr/bin/env python3
"""Exact 1/U series of the three-site flux contrast of the low-block variance (Weighted Triangle Identities, Sec. VI).

Sector (1,1) of the three-site ring with actual hopping eps*t on every edge (eps = +1 at
flux 0, -1 at flux pi), u = U/t, lam = 1/u. The six low-block levels are the triplets
(-2eps, eps, eps) and the lower eigenvalue of each singlet momentum block [[d, sqrt g],
[sqrt g, u]], with (d, g) = (2eps, 8) at k = 0 and (-eps, 2) at k = +-2pi/3.

The lower singlet eigenvalue is d - g/(u-d) + g^2/(u-d)^3 - 2g^3/(u-d)^5 + ..., expanded
here exactly in lam to order ORDER with fractions.Fraction. The script checks:

1. the contrast Var(0) - Var(pi) = -8 lam + 104 lam^3 + O(lam^5) (units t = 1), with
   identical lam^0, lam^2 and lam^4 coefficients of the two variances;
2. the closed form evaluated in floating point reproduces the recorded contrasts in
   results/triangle_simulator_20261128.json to 1e-12, and Table I of the main text to the
   printed five decimals.

Usage: python3 -B checks/three_site_variance_series.py --out results/new.json
"""

import argparse
from fractions import Fraction as Q
import json
from math import sqrt
from pathlib import Path

ORDER = 5
ROOT = Path(__file__).resolve().parents[1]
TABLE_I = {4: "-1.13108", 8: "-0.82965", 16: "-0.47565", 32: "-0.24686", 64: "-0.12460"}


def mul(a, b):
    out = [Q(0)] * (ORDER + 1)
    for i, x in enumerate(a):
        for j, y in enumerate(b):
            if i + j <= ORDER:
                out[i + j] += x * y
    return out


def inv_u_minus_d(d):
    """1/(u - d) = lam / (1 - d lam) = sum_k d^k lam^(k+1)."""
    return [Q(0)] + [Q(d) ** k for k in range(ORDER)]


def lower_singlet(d, g):
    """Series of ((d+u) - sqrt((u-d)^2 + 4g)) / 2 in lam, from the binomial series in g/(u-d)^2."""
    s = inv_u_minus_d(d)
    out = [Q(d)] + [Q(0)] * ORDER
    # (u-d)/2 * (1 - sqrt(1 + 4g s^2)) with s = 1/(u-d): sum_{n>=1} c_n (4g)^n s^(2n-1) / 2 * (-1)
    power = s[:]                      # s^(2n-1), starting at n = 1
    s2 = mul(s, s)
    n, binom = 1, Q(1, 2)             # binom(1/2, n)
    while 2 * n - 1 <= ORDER:
        coeff = -binom * Q(4 * g) ** n / 2
        out = [o + coeff * p for o, p in zip(out, power)]
        power = mul(power, s2)
        binom = binom * (Q(1, 2) - n) / (n + 1)
        n += 1
    return out


def levels(eps):
    singlets = [lower_singlet(2 * eps, 8), lower_singlet(-eps, 2), lower_singlet(-eps, 2)]
    triplets = [[Q(e)] + [Q(0)] * ORDER for e in (-2 * eps, eps, eps)]
    return singlets + triplets


def variance(lv):
    m1 = [sum(c) / 6 for c in zip(*lv)]
    m2 = [sum(c) / 6 for c in zip(*(mul(x, x) for x in lv))]
    return [a - b for a, b in zip(m2, mul(m1, m1))]


def closed_contrast(u):
    def var(eps):
        e = [-2 * eps, eps, eps]
        for d, g in ((2 * eps, 8), (-eps, 2), (-eps, 2)):
            e.append(d - 2 * g / (u - d + sqrt((u - d) ** 2 + 4 * g)))
        mean = sum(e) / 6
        return sum((x - mean) ** 2 for x in e) / 6
    return var(1) - var(-1)


def main():
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    ap.add_argument("--out", type=Path, required=True)
    out = ap.parse_args().out

    v0, vpi = variance(levels(1)), variance(levels(-1))
    contrast = [a - b for a, b in zip(v0, vpi)]
    assert contrast == [0, -8, 0, 104, 0, contrast[5]], contrast
    assert contrast[5] != 0

    recorded = json.loads((ROOT / "results" / "triangle_simulator_20261128.json").read_text())["triangle"]
    worst = max(abs(closed_contrast(r["U_over_t"]) - r["contrast_over_t2"]) for r in recorded)
    assert worst < 1e-12, worst
    table = {u: f"{closed_contrast(u):.5f}" for u in TABLE_I}
    assert table == TABLE_I, table

    record = {
        "model": "three-site ring, sector (1,1), actual hopping eps*t, units t = 1, lam = t/U",
        "variance_series_flux_0": [str(c) for c in v0],
        "variance_series_flux_pi": [str(c) for c in vpi],
        "contrast_series": [str(c) for c in contrast],
        "statement": "Var(0) - Var(pi) = -8 t^3/U + 104 t^5/U^3 + O(t^7/U^5)",
        "closed_form_vs_recorded_max_abs_difference_below": 1e-12,
        "table_I_five_decimals": {str(u): v for u, v in table.items()},
    }
    out.parent.mkdir(parents=True, exist_ok=True)
    with out.open("x") as fh:
        fh.write(json.dumps(record, indent=2) + "\n")
    print(f"contrast series {[str(c) for c in contrast]}; recorded values agree; wrote {out}")


if __name__ == "__main__":
    main()
