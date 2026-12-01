#!/usr/bin/env python3
"""Controlled four-site comparison of exact diagonalization and residue bounds."""

import argparse
from itertools import combinations, product
import json
from pathlib import Path

import numpy as np


L = 4
HOPS = ((0, 1, 1), (1, 2, .75), (2, 0, .5j), (2, 3, .625), (3, 0, -.375))


def edit(bits, i, create):
    if bool(bits & (1 << i)) == create:
        return None
    return bits ^ (1 << i), (-1) ** (bits & ((1 << i) - 1)).bit_count()


def sector(n):
    half = [sum(1 << i for i in c) for c in combinations(range(L), n)]
    states = [u | (d << L) for u, d in product(half, repeat=2)]
    index = {b: i for i, b in enumerate(states)}
    doublons = np.array([(b & (b >> L)).bit_count() for b in states])
    kin = np.zeros((len(states), len(states)), dtype=complex)
    for k, b in enumerate(states):
        for i, j, h in HOPS:
            for p, q, v in ((i, j, h), (j, i, np.conj(h))):
                for spin in (0, L):
                    removed = edit(b, q + spin, False)
                    if removed is not None:
                        added = edit(removed[0], p + spin, True)
                        if added is not None:
                            kin[index[added[0]], k] += v * removed[1] * added[1]
    np.testing.assert_array_equal(kin, kin.conj().T)
    return states, doublons, kin


def pair(src, dst, site, plus):
    index = {b: i for i, b in enumerate(dst)}
    op = np.zeros((len(dst), len(src)))
    order = (site + L, site) if plus else (site, site + L)
    for k, b in enumerate(src):
        first = edit(b, order[0], plus)
        if first is not None:
            second = edit(first[0], order[1], plus)
            if second is not None:
                op[index[second[0]], k] = first[1] * second[1]
    return op


def row_norm(kin):
    # All nonzero entries have exactly representable, dyadic magnitudes in this fixture.
    return float(np.abs(kin).sum(axis=1).max())


def diagonalize(kin, counts, u):
    h = kin + np.diag(u * counts)
    levels, vectors = np.linalg.eigh(h)
    np.testing.assert_allclose(h @ vectors, vectors * levels, atol=1e-10, rtol=0)
    return levels, vectors


def run():
    src, counts, kin = sector(2)
    js = row_norm(kin)
    zero = counts == 0
    assert not np.any(kin[np.ix_(zero, zero)])
    # Choose a legitimate atomic trial independent of U, with maximum kinetic column norm.
    trial = int(np.flatnonzero(zero)[np.argmax(np.linalg.norm(kin[:, zero], axis=0))])
    a2 = float(np.vdot(kin[:, trial], kin[:, trial]).real)
    assert a2 > 0 and not np.any(kin[counts != 1, trial])
    out = {"L": L, "source_kinetic_bound": js, "trial_state_bits": src[trial],
           "trial_a_squared": a2, "rows": []}
    for u in (32., 64., 128.):
        assert 2 * js < u
        a_s = 2 * js / u
        g_s = a_s / (1 - a_s)
        eps = 2 * a2 / (np.sqrt((u + js) ** 2 + 4 * a2) + u + js)
        levels, vectors = diagonalize(kin, counts, u)
        keep = levels - levels[0] < 1e-10
        rank = int(keep.sum())
        assert rank == len(levels) or levels[rank] - levels[0] > 1e-8
        gs = vectors[:, keep]
        assert levels[0] <= -eps
        leakage = np.linalg.norm(gs[~zero]) ** 2 / rank
        availability = float((counts[:, None] * abs(gs) ** 2).sum() / (L * rank))
        lower = float(eps ** 2 / (4 * L * js ** 2))
        total_upper = g_s ** 2
        assert lower <= leakage / L <= availability <= total_upper
        row = {"U_over_t": u, "ground_energy": float(levels[0]), "ground_rank": rank,
               "source_gap_lower": u - 2 * js, "ground_leakage": leakage,
               "total_per_site_lower": lower, "total_per_site_upper": total_upper, "channels": {}}
        for n, name in ((3, "plus"), (1, "minus")):
            dst, nd, kd = sector(n)
            jf = row_norm(kd)
            assert 2 * jf < u
            a_f = 2 * jf / u
            g_f = a_f / (1 - a_f)
            evals, eigvecs = diagonalize(kd, nd, u)
            x = nd - max(0, 2 * n - L)
            start, stop = int(np.sum(x < 1)), int(np.sum(x <= 1))
            assert start < stop
            proj = eigvecs[:, start:stop]
            tot, group = 0., 0.
            for site in range(L):
                op = pair(src, dst, site, n == 3)
                src_i, dst_i = np.nonzero(op.T)
                assert np.all(x[dst_i] == counts[src_i] - 1)
                seeds = op @ gs
                tot += np.linalg.norm(seeds) ** 2 / (L * rank)
                group += np.linalg.norm(proj.conj().T @ seeds) ** 2 / (L * rank)
            upper = (g_f * g_s + a_s ** 2 / (1 - a_s)) ** 2
            assert group <= upper and group / tot <= upper / lower
            np.testing.assert_allclose(availability, tot, atol=1e-13, rtol=0)
            row["channels"][name] = {
                "final_kinetic_bound": jf, "final_gap_lower": u - 2 * jf,
                "group_rank": stop - start, "group_energy_edges": evals[[start, stop - 1]].tolist(),
                "total_per_site": tot, "group_per_site": group,
                "group_fraction": group / tot, "group_per_site_upper": upper,
                "group_fraction_upper": upper / lower,
            }
        out["rows"].append(row)
    return out


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--out", type=Path, required=True)
    args = p.parse_args()
    record = run()
    with args.out.open("x") as f:
        json.dump(record, f, indent=2, allow_nan=False)
        f.write("\n")
