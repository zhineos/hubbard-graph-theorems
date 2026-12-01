#!/usr/bin/env python3
"""Cross-check the cubic witness in interleaved orbital order without residues."""

from fractions import Fraction as Q
import json
from pathlib import Path

import numpy as np


ROOT = Path(__file__).resolve().parents[1]


def mm(a, b):
    return (a[0] @ b[0] - a[1] @ b[1], a[0] @ b[1] + a[1] @ b[0])


def mat(n, m):
    return np.zeros((2, n, m), dtype=object)


def act(mask, operators):
    sign = 1
    for orbital, create in operators:
        bit = 1 << orbital
        if bool(mask & bit) == create:
            return None
        sign *= (-1) ** (mask & (bit-1)).bit_count()
        mask ^= bit
    return mask, sign


def count(mask, spin):
    return sum(bool(mask & (1 << (2*j+spin))) for j in range(4))


def sector(n, hops):
    masks = [m for m in range(256) if count(m, 0) == count(m, 1) == n]
    levels = [sum((m >> (2*j)) & 3 == 3 for j in range(4)) - max(0, 2*n-4) for m in masks]
    rows = {m: i for i, m in enumerate(masks)}
    t = mat(len(masks), len(masks))
    for col, m in enumerate(masks):
        for i, j, re, im in hops:
            for a, b, imag in ((i, j, im), (j, i, -im)):
                for s in (0, 1):
                    result = act(m, [(2*b+s, False), (2*a+s, True)])
                    if result is not None:
                        k, sg = result
                        t[0, rows[k], col] += re*sg
                        t[1, rows[k], col] += imag*sg
    assert np.array_equal(t[0], t[0].T) and np.array_equal(t[1], -t[1].T)
    return masks, levels, t


def probe(source, final, site, plus):
    rows = {m: i for i, m in enumerate(final)}
    b = mat(len(final), len(source))
    right_spin = int(plus)
    for col, m in enumerate(source):
        result = act(m, [(2*site+right_spin, plus), (2*site+1-right_spin, plus)])
        if result is not None:
            k, sg = result
            b[0, rows[k], col] = sg
    return b


def coeff(t, x, center):
    """Use [X,E_n]=-[T,E_(n-1)] and the coefficient of E²=E."""
    proj = np.zeros_like(t)
    proj[0] = np.diag([int(z == center) for z in x])
    e = [proj]
    for n in range(1, 4):
        left, right = mm(t, e[-1]), mm(e[-1], t)
        comm = np.array(left) - np.array(right)
        low = sum((np.array(mm(e[j], e[n-j])) for j in range(1, n)), np.zeros_like(t))
        d = np.zeros_like(t)
        for i, a in enumerate(x):
            for j, b in enumerate(x):
                if a != b:
                    d[:, i, j] = [Q(-v, a-b) for v in comm[:, i, j]]
                else:
                    assert not any(comm[:, i, j])
                    d[:, i, j] = (1 - 2*(a == center))*low[:, i, j]
        e.append(d)
        assert np.array_equal(sum(np.array(mm(e[j], e[n-j])) for j in range(n+1)), d)
    return e


def squared(a):
    return sum(Q(v)**2 for part in a for v in part.flat)


def grouped_sign_and_mask(m):
    ups, dns = ([j for j in range(4) if m & (1 << (2*j+s))] for s in (0, 1))
    return (-1)**sum(i < j for i in dns for j in ups), sum(1 << i for i in ups)+sum(1 << (i+4) for i in dns)


def run():
    r = json.loads((ROOT / "results/pair_disjoint_cubic_20261129.json").read_text())["cubic_ground_witness"]
    source, x, t = sector(2, r["hoppings_i_j_re_im"])
    e = coeff(t, x, 0)
    low = [k for k, y in enumerate(x) if y == 0]
    high = [k for k, y in enumerate(x) if y == 1]
    p10, p01 = t[:, high][:, :, low], t[:, low][:, :, high]
    eff = -np.array(mm(p01, p10))
    spectrum = (-48, -32, -20, -20, -16, 0)
    power = eff
    for exponent in range(1, len(low)+1):
        assert (np.trace(power[0]), np.trace(power[1])) == (sum(q**exponent for q in spectrum), 0)
        power = np.array(mm(power, eff))
    # These power sums determine the degree-six characteristic polynomial.
    g = mat(len(source), 1)
    record = dict(r["ground_nonzero_components"])
    for i in low:
        sg, m = grouped_sign_and_mask(source[i])
        ups = m & 15
        g[0, i, 0] = 2 if ups in (5, 10) else -1
        assert sg*g[0, i, 0] == record[m]
    assert squared(g) == 12 and np.array_equal(mm(eff, g[:, low]), -48*g[:, low])
    print("Exact source second-order spectrum:", spectrum)
    for saved in r["channels"]:
        plus = saved["channel"] == "addition"
        final, y, t = sector(3 if plus else 1, r["hoppings_i_j_re_im"])
        f = coeff(t, y, 1)
        tot = group = Q(0)
        for site in range(4):
            b = probe(source, final, site, plus)
            terms = [[np.array(mm(f[j], mm(b, e[k-j]))) for j in range(k+1)] for k in range(4)]
            m = [sum(t) for t in terms]
            assert not any(np.any(v) for v in m[:3])
            assert np.array_equal(m[3], mm(f[0], mm(m[3], e[0])))
            cubic_g = mm(m[3], g)
            group_i, tot_i = squared(cubic_g), squared(mm(b, mm(e[1], g)))
            assert (group_i, tot_i) == (576, 144)
            group += group_i / 48
            tot += tot_i / 48
            if site == 0:
                i, sg = next((i, sg) for i, mask in enumerate(final)
                             for sg, msk in [grouped_sign_and_mask(mask)]
                             if msk == saved["destination_bits"])
                assert [sg*z[i, 0] for z in cubic_g] == [
                    Q(v) for v in saved["selected_M3_times_unnormalized_ground_re_im"]]
                sign = 1 if plus else -1
                assert [tuple(sg*z[i, 0] for z in mm(t, g)) for t in terms[3]] == [
                    (-36*sign, -36*sign), (24*sign, 0), (0, 24*sign), (0, 0)]
        assert (tot, group, group/tot) == tuple(
            Q(saved[k]) for k in ("limit_U2_Rtotal", "limit_U6_R1", "limit_U4_R1_over_Rtotal"))
        print(f"{saved['channel']}: exact rescaled limits {tot}, {group}, {group/tot}; witness entry agrees")


if __name__ == "__main__":
    run()
