#!/usr/bin/env python3
"""Finite-U control for the exact four-site cubic witness."""

import argparse
import json
from pathlib import Path

import numpy as np

from pair_disjoint_cubic import Sector, probe


HOPS = ((0, 1, 2, 0), (1, 2, 2, 0), (2, 3, 2, 0), (3, 0, 0, 2), (0, 2, 1, 0))
U_VALUES = (64, 128, 256, 512)
L = 4


def as_complex(a):
    return np.asarray(a[0], dtype=float) + 1j * np.asarray(a[1], dtype=float)


def norm_bound(a):
    # Exact upper bound from |a_ij| <= |Re a_ij| + |Im a_ij| for Hermitian a.
    return int((np.abs(a[0]) + np.abs(a[1])).sum(axis=1).max())


def eigensystem(c, u):
    h = as_complex(c.t) + np.diag(u * c.x)
    w, v = np.linalg.eigh(h)
    residual = float(np.linalg.norm(h @ v - v * w))
    orthogonality = float(np.linalg.norm(v.conj().T @ v - np.eye(len(w))))
    assert residual <= 1e-10 and orthogonality <= 1e-12
    return w, v, {"eigen_residual_frobenius": residual, "orthogonality_frobenius": orthogonality}


def run():
    s = Sector(L, 2, 2, HOPS)
    j_s = norm_bound(s.t)
    f = {"addition": Sector(L, 3, 3, HOPS), "removal": Sector(L, 1, 1, HOPS)}
    j_f = {name: norm_bound(c.t) for name, c in f.items()}
    assert j_s == 16 and set(j_f.values()) == {10}
    trial = s.states.index(165)
    assert s.x[trial] == 0 and not np.any(s.t[:, s.x != 1, trial])
    a2 = int(sum(x*x for x in s.t[:, :, trial].flat))
    assert a2 == 32
    result = {
        "hoppings_i_j_re_im": HOPS, "source_row_bound": j_s, "final_row_bounds": j_f,
        "trial_mask": 165, "trial_hopping_norm_squared": a2,
        "exact_target_limits_in_both_channels": {
            "U2_Rtotal": 12, "U6_R1": 48, "U4_R1_over_Rtotal": 4
        },
        "rows": [],
    }
    for u in U_VALUES:
        assert 2*j_s < u and all(2*j < u for j in j_f.values())
        a_s = 2*j_s/u
        eps = 2*a2 / (np.sqrt((u+j_s)**2 + 4*a2) + u+j_s)
        lower = float(eps**2 / (4*L*j_s**2))
        total_upper = (a_s/(1-a_s))**2
        levels, vectors, audit = eigensystem(s, u)
        ground_gap = float(levels[1] - levels[0])
        assert ground_gap > 1e-8 and levels[0] < -eps
        psi = vectors[:, 0]
        weights = abs(psi)**2
        availability = float(np.dot(s.x, weights) / L)
        leakage = float(weights[s.x != 0].sum())
        assert lower <= leakage/L <= availability <= total_upper
        row = {
            "U_over_t": u, "ground_rank": 1, "ground_energy": float(levels[0]),
            "ground_gap": ground_gap, "source_atomic_group_gap_lower": u-2*j_s,
            "total_lower": lower, "total_upper": total_upper,
            "source_numerical_audit": audit, "channels": {},
        }
        for name, c in f.items():
            w, v, audit = eigensystem(c, u)
            start, stop = int(np.sum(c.x < 1)), int(np.sum(c.x <= 1))
            assert (start, stop) == (12, 16)
            lo, hi = float(w[start]), float(w[stop-1])
            assert u-j_f[name]-1e-10 <= lo <= hi <= u+j_f[name]+1e-10
            e = v[:, start:stop]
            tot = group = 0.
            for i in range(L):
                seed = as_complex(probe(s, c, i, name == "addition")) @ psi
                tot += float(np.linalg.norm(seed)**2) / L
                group += float(np.linalg.norm(e.conj().T @ seed)**2) / L
            np.testing.assert_allclose(tot, availability, atol=1e-13, rtol=0)
            a_f = 2*j_f[name]/u
            upper = ((a_s*a_f**2 + a_s**2*a_f + a_s**3/(1-a_s))/(1-a_f))**2
            assert lower <= tot <= total_upper and 0 < group <= upper
            assert group/tot <= upper/lower
            row["channels"][name] = {
                "atomic_group_gap_lower": u-2*j_f[name],
                "group_rank": stop-start, "group_energy_edges": [lo, hi],
                "numerical_audit": audit,
                "Rtotal": tot, "R1": group, "R1_over_Rtotal": group/tot,
                "R1_upper": upper, "R1_over_Rtotal_upper": upper/lower,
                "U2_Rtotal": u**2*tot, "U6_R1": u**6*group,
                "U4_R1_over_Rtotal": u**4*group/tot,
            }
        result["rows"].append(row)
    return result


if __name__ == "__main__":
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--out", required=True, type=Path)
    args = ap.parse_args()
    out = run()
    with args.out.open("x") as fh:
        json.dump(out, fh, indent=2, allow_nan=False)
        fh.write("\n")
