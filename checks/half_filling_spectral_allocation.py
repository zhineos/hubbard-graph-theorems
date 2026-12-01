"""Numerical illustration of the complete spectral-allocation corollary.

UNREGISTERED. Floating-point illustration only; not a proof, not a registered
control, and not evidence for an asymptotic exponent by itself. The proof is
in docs/half_filling_pair_spectral_allocation.md.

For a half-filled source and final charge L+2 (addition) or L-2 (removal),
K_c = X_c + lam*T_c with lam = 1/U and X_c the excess-doublon grade. E_j^c is
the spectral projector of the cluster of K_c within 1/2 of j. Reported:

  amp_j  = max_i ||E_j^f B_i E_0^s||                (operator norm)
  R_j    = (1/L) sum_i Tr(rho_g B_i^dag E_j^f B_i)  (ground ensemble)
  R_exc  = sum_{j>=1} R_j,  R_0/R_tot

Predicted orders: amp_0 = O(U^-1), amp_1 = O(U^-3), amp_j = O(U^-(j+1)) for
j >= 2; hence R_exc = O(U^-6) and 1 - R_0/R_tot = O(U^-4). Slopes are
log-log differences between consecutive U values (upper bounds can be beaten
on particular graphs).

Usage: python3 -B checks/half_filling_spectral_allocation.py --out result.json
"""
import argparse
import json
import platform

import numpy as np
import scipy
import scipy.sparse as sp


def fock_ops(L):
    """Annihilators a_m, m = 2*i + s (s=0 up, 1 down), Jordan-Wigner order m."""
    dim = 1 << (2 * L)
    states = np.arange(dim)
    ops = []
    for m in range(2 * L):
        occ = (states >> m) & 1
        src = states[occ == 1]
        below = src & ((1 << m) - 1)
        parity = np.array([bin(x).count("1") & 1 for x in below])
        ops.append(sp.csr_matrix(((-1.0) ** parity, (src ^ (1 << m), src)),
                                 shape=(dim, dim)))
    return ops


def sector(L, a, b):
    dim = 1 << (2 * L)
    st = np.arange(dim)
    up = sum((st >> (2 * i)) & 1 for i in range(L))
    dn = sum((st >> (2 * i + 1)) & 1 for i in range(L))
    return np.nonzero((up == a) & (dn == b))[0]


def kinetic(h, ops, L):
    T = sp.csr_matrix(ops[0].shape, dtype=complex)
    for i in range(L):
        for j in range(L):
            if h[i, j] != 0:
                for s in range(2):
                    T = T + h[i, j] * (ops[2 * i + s].T @ ops[2 * j + s])
    return T


def doublons(ops, L):
    return sum((ops[2 * i].T @ ops[2 * i]) @ (ops[2 * i + 1].T @ ops[2 * i + 1])
               for i in range(L))


def restrict(M, rows, cols):
    return M[rows][:, cols].toarray()


def clusters(T, X, lam):
    K = X + lam * T
    e, v = np.linalg.eigh(K)
    groups = {}
    for j in range(int(round(X.diagonal().real.max())) + 1):
        sel = np.abs(e - j) < 0.5
        if sel.any():
            groups[j] = v[:, sel]
    return e, v, groups


def run_graph(name, h, channels=("addition", "removal"), multipliers=(2, 4, 8, 16)):
    L = h.shape[0]
    assert np.allclose(h, h.conj().T)
    ops = fock_ops(L)
    T = kinetic(h, ops, L)
    D = doublons(ops, L)
    a = b = L // 2
    src = sector(L, a, b)
    Ts, Ds = restrict(T, src, src), restrict(D, src, src).real
    out = {"graph": name, "L": L, "source_sector": [a, b], "channels": {}}
    for ch in channels:
        da = 1 if ch == "addition" else -1
        fin = sector(L, a + da, b + da)
        Tf, Df = restrict(T, fin, fin), restrict(D, fin, fin).real
        shift = max(0, (a + b + 2 * da) - L)
        Xs, Xf = np.diag(np.diag(Ds)), np.diag(np.diag(Df) - shift)
        normT = max(np.linalg.norm(Ts, 2), np.linalg.norm(Tf, 2))
        Bs = []
        for i in range(L):
            up, dn = ops[2 * i], ops[2 * i + 1]
            Bop = (up.T @ dn.T) if ch == "addition" else (dn @ up)
            Bs.append(restrict(Bop, fin, src))
        rows = []
        for c in multipliers:
            U = c * 2 * normT
            lam = 1.0 / U
            es, vs, gs = clusters(Ts, Xs, lam)
            ef, vf, gf = clusters(Tf, Xf, lam)
            ground = vs[:, np.abs(es - es[0]) < 1e-9 * max(1.0, abs(es[0]))]
            V0 = gs[0]
            amp = {j: max(np.linalg.norm(Vj.conj().T @ B @ V0, 2) for B in Bs)
                   for j, Vj in gf.items()}
            R = {}
            for j, Vj in gf.items():
                R[j] = sum(np.linalg.norm(Vj.conj().T @ B @ ground) ** 2
                           for B in Bs).real / (L * ground.shape[1])
            Rtot = sum(R.values())
            Dg = np.trace(ground.conj().T @ Ds @ ground).real / ground.shape[1]
            rows.append({
                "U": U, "U_over_2normT": c, "ground_degeneracy": ground.shape[1],
                "amp": {str(j): float(x) for j, x in amp.items()},
                "R": {str(j): float(x) for j, x in R.items()},
                "R_tot": float(Rtot), "D_over_L": float(Dg / L),
                "R_exc": float(Rtot - R[0]), "one_minus_R0_over_Rtot": float(1 - R[0] / Rtot),
            })
        def slopes(key, j=None):
            vals = [(r["U"], (r[key][str(j)] if j is not None else r[key])) for r in rows]
            return [float(np.log(abs(v2) / abs(v1)) / np.log(u2 / u1))
                    for (u1, v1), (u2, v2) in zip(vals, vals[1:])]
        grades = sorted(int(j) for j in rows[0]["amp"])
        out["channels"][ch] = {
            "final_sector": [a + da, b + da], "final_grades": grades,
            "isolation": "U > 2 max(||T_s||, ||T_f||) at every sampled U",
            "rows": rows,
            "slopes": {
                **{f"amp_{j}": slopes("amp", j) for j in grades},
                **{f"R_{j}": slopes("R", j) for j in grades},
                "R_exc": slopes("R_exc"),
                "one_minus_R0_over_Rtot": slopes("one_minus_R0_over_Rtot"),
            },
            "max_rel_sumrule_defect": max(abs(r["R_tot"] - r["D_over_L"]) / r["D_over_L"] for r in rows),
        }
    return out


def witness():
    h = np.zeros((4, 4), complex)
    for (i, j, v) in [(0, 1, 2), (1, 2, 2), (2, 3, 2), (3, 0, 2j), (0, 2, 1)]:
        h[i, j] = v
        h[j, i] = np.conj(v)
    return h


def strip(L, rng, complex_phases):
    """2 x (L/2) ladder with one diagonal per plaquette (non-bipartite)."""
    def s(x, y):
        return 2 * x + y
    h = np.zeros((L, L), complex)
    edges = [(s(x, 0), s(x, 1)) for x in range(L // 2)]
    for x in range(L // 2 - 1):
        edges += [(s(x, 0), s(x + 1, 0)), (s(x, 1), s(x + 1, 1)), (s(x, 0), s(x + 1, 1))]
    for i, j in edges:
        v = rng.uniform(0.7, 1.3) * (np.exp(1j * rng.uniform(0, 2 * np.pi))
                                     if complex_phases else rng.choice([-1.0, 1.0]))
        h[i, j] = v
        h[j, i] = np.conj(v)
    return h


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--out", required=True)
    args = ap.parse_args()
    rng = np.random.default_rng(20261129)
    results = [
        run_graph("four-site witness (exact-witness supplement)", witness(),
                  multipliers=(2, 4, 8, 16, 32)),
        run_graph("2x3 triangular strip, random complex hopping", strip(6, rng, True)),
        run_graph("2x4 triangular strip, random real signed hopping", strip(8, rng, False),
                  channels=("addition",)),
    ]
    meta = {"status": "UNREGISTERED numerical illustration; not a proof",
            "seed": 20261129, "python": platform.python_version(),
            "numpy": np.__version__, "scipy": scipy.__version__}
    with open(args.out, "w") as f:
        json.dump({"meta": meta, "results": results}, f, indent=1)
    for res in results:
        print(f"== {res['graph']} (L={res['L']})")
        for ch, d in res["channels"].items():
            print(f"  {ch}: final grades {d['final_grades']}, "
                  f"sum-rule defect {d['max_rel_sumrule_defect']:.1e}")
            for k, v in d["slopes"].items():
                print(f"    slope {k:>24}: {np.round(v, 3).tolist()}")
            last = d["rows"][-1]
            print(f"    at U={last['U']:.1f}: U^2 R_tot={last['U']**2*last['R_tot']:.6f}, "
                  f"U^6 R_exc={last['U']**6*last['R_exc']:.6f}, "
                  f"U^4(1-R0/Rtot)={last['U']**4*last['one_minus_R0_over_Rtot']:.6f}")


if __name__ == "__main__":
    main()
