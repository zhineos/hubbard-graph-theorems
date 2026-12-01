#!/usr/bin/env python3
"""Compare the weighted triangle traces with the published fcc third-order coefficients.

Source: J. A. Henderson, J. Oitmaa and M. C. B. Ashley, Phys. Rev. B 46, 6328 (1992),
Appendix B, p. 6335. Their series is

    -beta F / N = ln z0 + sum_r (beta t)^r z0^(-r) F_r,
    F_r = sum_{p,m,l} f_{rpml}(y) (beta U)^(p-r) x^m w^l,

with x = exp(beta mu), y = exp(beta h) and w = exp(-beta U). TABLE below lists the ten
nonzero fcc entries (p, m, l; f_{3pml}(1)), transcribed from that appendix.

All arithmetic is exact (fractions.Fraction); no floating point is used for any
decision. Checks:

1. fcc closed three-walks: C3/N = Tr h^3 / N = 48 s t^3 for h = s t on nearest-neighbour bonds.
2. Leading terms of the table: F_3 = 16x - 16x^2 + 96x^2/(beta U) + O((beta U)^-2) + O(w).
3. The prediction of the weighted triangle traces at x = y, h = -t:
   -beta^3 A C3/(6N) - beta^2 B C3/(U N) = (beta t)^3 z0^-3 [16x - 16x^2 + 96x^2/(beta U)],
   with A = 2x(1-x)/z0^3 and B = 2x^2/z0^3. Compared coefficient by coefficient.
4. Sign convention: the table's U -> 0 limit (all entries, including w terms) must equal
   the free-fermion triangle term, which for h = s t is -16 s x(1-x)(1+x)^3 in F_3.
   The poles in beta U must cancel, and the finite part fixes s.

Usage: python3 -B checks/henderson_fcc_comparison.py --out results/new.json
"""

import argparse
from fractions import Fraction as Q
from itertools import product
import json
from math import factorial
from pathlib import Path

TABLE = [(1, 2, 0, -96), (1, 2, 1, 96), (1, 4, 1, 96), (1, 4, 2, -96), (2, 2, 0, 96),
         (2, 4, 1, -96), (3, 1, 0, 16), (3, 2, 0, -16), (3, 4, 1, 16), (3, 5, 2, -16)]
R = 3


def poly_add(a, b, scale=Q(1)):
    out = dict(a)
    for k, v in b.items():
        out[k] = out.get(k, Q(0)) + scale * v
    return {k: v for k, v in out.items() if v != 0}


def poly_mul(a, b):
    out = {}
    for (i, u), (j, v) in product(a.items(), b.items()):
        out[i + j] = out.get(i + j, Q(0)) + u * v
    return {k: v for k, v in out.items() if v != 0}


def poly_eval(a, x):
    return sum((v * x**k for k, v in a.items()), Q(0))


def show(a):
    return {str(k): str(v) for k, v in sorted(a.items())}


def fcc_closed_three_walks():
    """Closed three-step walks per site on the fcc nearest-neighbour graph."""
    nn = [v for v in product((-1, 0, 1), repeat=3) if sorted(map(abs, v)) == [0, 1, 1]]
    assert len(nn) == 12
    nn_set = set(nn)
    walks = 0
    for a in nn:
        for b in nn:
            c = tuple(-(p + q) for p, q in zip(a, b))
            walks += c in nn_set
    return walks


def leading_terms():
    """Coefficients of (beta U)^0 and (beta U)^-1 at w = 0, as polynomials in x."""
    order0, order1 = {}, {}
    for p, m, l, f in TABLE:
        if l == 0 and p - R == 0:
            order0 = poly_add(order0, {m: Q(f)})
        if l == 0 and p - R == -1:
            order1 = poly_add(order1, {m: Q(f)})
    return order0, order1


def u_to_zero_coefficients():
    """Laurent coefficients in u = beta U of F_3 with w = exp(-u), for u^-2, u^-1, u^0."""
    coeff = {n: {} for n in (-2, -1, 0)}
    for p, m, l, f in TABLE:
        for n in coeff:
            k = n - (p - R)          # power of u taken from exp(-l u)
            if k >= 0:
                coeff[n] = poly_add(coeff[n], {m: Q(f) * Q((-l) ** k, factorial(k))})
    return coeff


def main():
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    ap.add_argument("--out", type=Path, required=True)
    out = ap.parse_args().out

    walks = fcc_closed_three_walks()
    assert walks == 48, walks
    c3_per_site_over_t3 = {"h=+t": walks, "h=-t": -walks}

    order0, order1 = leading_terms()
    assert order0 == {1: Q(16), 2: Q(-16)} and order1 == {2: Q(96)}

    # Weighted triangle traces at x = y, h = -t (C3/N = -48 t^3): bracket multiplying (beta t)^3 z0^-3.
    c3 = Q(-walks)
    a_num = {1: Q(2), 2: Q(-2)}          # A z0^3 = 2x(1-x)
    b_num = {2: Q(2)}                    # B z0^3 = 2x^2
    pred0 = {k: -v * c3 / 6 for k, v in a_num.items()}   # -beta^3 A C3/(6N)
    pred1 = {k: -v * c3 for k, v in b_num.items()}       # -beta^2 B C3/(U N), per (beta U)^-1
    assert pred0 == order0 and pred1 == order1

    lim = u_to_zero_coefficients()
    assert lim[-2] == {} and lim[-1] == {}, "poles in beta U do not cancel"
    one_plus_x_cubed = {0: Q(1), 1: Q(3), 2: Q(3), 3: Q(1)}
    free = {s: poly_mul({1: Q(-16 * s), 2: Q(16 * s)}, one_plus_x_cubed) for s in (1, -1)}
    matches = [s for s in (1, -1) if free[s] == lim[0]]
    assert matches == [-1], matches
    samples = {xs: [str(poly_eval(lim[0], Q(xs))), str(poly_eval(free[-1], Q(xs)))]
               for xs in ("3/10", "1/2", "2")}

    record = {
        "source": "Henderson, Oitmaa, Ashley, Phys. Rev. B 46, 6328 (1992), Appendix B, p. 6335",
        "table_p_m_l_f3pml_at_y1": TABLE,
        "fcc_closed_three_walks_per_site": walks,
        "C3_per_site_over_t3": c3_per_site_over_t3,
        "table_leading": {"betaU^0_at_w0": show(order0), "betaU^-1_at_w0": show(order1)},
        "paper_I_prediction_h_minus_t": {"betaU^0": show(pred0), "betaU^-1": show(pred1)},
        "leading_terms_identical": True,
        "U_to_0": {"u^-2": show(lim[-2]), "u^-1": show(lim[-1]), "u^0": show(lim[0]),
                   "free_fermion_s_plus1": show(free[1]), "free_fermion_s_minus1": show(free[-1]),
                   "matching_sign_s": matches[0],
                   "samples_x_table_vs_free_s_minus1": samples},
        "conclusion": ("The table corresponds to actual hopping h = -t despite the printed +t; "
                       "Paper I's two traces reproduce its O((beta U)^0) and O((beta U)^-1) "
                       "third-order coefficients exactly."),
    }
    out.parent.mkdir(parents=True, exist_ok=True)
    with out.open("x") as fh:
        fh.write(json.dumps(record, indent=2) + "\n")
    print(f"fcc walks {walks}; leading terms identical; U->0 fixes s = {matches[0]}; wrote {out}")


if __name__ == "__main__":
    main()
