"""Exact particle-hole control for the programmable-triangle variance contrast.

Verifier for the draft registration
structure-to-hamiltonian-validation/ambient_cooling/TRIANGLE_PARTICLE_HOLE_CONTROL_REGISTRATION.md.
Independent implementation (own Fock-space builder); it does not import
checks/triangle_simulator.py.

Conventions follow docs/triangle_simulator_exact_benchmarks.md: actual hopping
entries +t on all three edges at flux 0 and -t at flux pi (t = 1), Hubbard U,
optional spin-independent site detunings delta_i n_i. Particles: sector (1,1).
Holes: sector (2,2). Low block: the six lowest levels. V = population
variance of the low block. Delta = V(flux 0) - V(flux pi).

Exact statements checked with ABSOLUTE tolerance TOL (no relative tolerance,
no min-subtraction):
  (1) E_holes^(k)(h', -delta) = E_particles^(k)(h, delta) + U - 2 sum_i delta_i,
      h' = -h, all k (the constant comes from delta_i n_i -> 2 delta_i - delta_i n_i).
  (2) Delta_holes(delta) = -Delta_particles(-delta). With
      A = (Delta_p - Delta_h)/2 and Z = (Delta_p + Delta_h)/2, A is exactly
      the even part and Z the odd part of Delta_particles in delta.

Usage: python3 -B checks/triangle_particle_hole_control.py --out result.json
"""
import argparse
import json
import platform

import numpy as np

TOL = 1e-12
L = 3


def annihilators():
    dim = 1 << (2 * L)
    ops = []
    for m in range(2 * L):          # m = 2*i + s
        a = np.zeros((dim, dim))
        for st in range(dim):
            if st >> m & 1:
                a[st ^ (1 << m), st] = (-1) ** bin(st & ((1 << m) - 1)).count("1")
        ops.append(a)
    return ops


OPS = annihilators()
N_UP = [OPS[2 * i].T @ OPS[2 * i] for i in range(L)]
N_DN = [OPS[2 * i + 1].T @ OPS[2 * i + 1] for i in range(L)]


def sector(a, b):
    st = np.arange(1 << (2 * L))
    up = sum((st >> (2 * i)) & 1 for i in range(L))
    dn = sum((st >> (2 * i + 1)) & 1 for i in range(L))
    return np.nonzero((up == a) & (dn == b))[0]


def hamiltonian(sign, U, delta):
    h = np.zeros((L, L))
    for i, j in [(0, 1), (1, 2), (2, 0)]:
        h[i, j] = h[j, i] = sign * 1.0
    H = np.zeros_like(OPS[0])
    for i in range(L):
        for j in range(L):
            if h[i, j]:
                for s in range(2):
                    H += h[i, j] * OPS[2 * i + s].T @ OPS[2 * j + s]
        H += U * N_UP[i] @ N_DN[i] + delta[i] * (N_UP[i] + N_DN[i])
    return H


def levels(sign, U, delta, sec):
    idx = sector(*sec)
    return np.linalg.eigvalsh(hamiltonian(sign, U, delta)[np.ix_(idx, idx)])


def low_var(e):
    return float(np.sort(e)[:6].var())


def contrast(U, delta, sec):
    return low_var(levels(+1, U, delta, sec)) - low_var(levels(-1, U, delta, sec))


EDGES = [(0, 1), (1, 2), (2, 0)]


def calibrated_var(U, sign, mags, flux_offset, sec):
    """Six-level variance with bond magnitudes `mags` on EDGES and a flux offset
    (radians) placed on the (2,0) bond; `sign` = +1 (flux 0 arm), -1 (flux pi arm)."""
    h = np.zeros((L, L), complex)
    for k, (i, j) in enumerate(EDGES):
        v = sign * mags[k] * (np.exp(1j * flux_offset) if k == 2 else 1.0)
        h[i, j], h[j, i] = v, np.conj(v)
    H = np.zeros(OPS[0].shape, complex)
    for i in range(L):
        for j in range(L):
            if h[i, j] != 0:
                for s in range(2):
                    H += h[i, j] * OPS[2 * i + s].T @ OPS[2 * j + s]
        H += U * N_UP[i] @ N_DN[i]
    idx = sector(*sec)
    return low_var(np.linalg.eigvalsh(H[np.ix_(idx, idx)]))


def calibration_study(U=8.0):
    """A and Z under calibration errors that are the same in both loadings.
    Identity checked: Z = [S(m_0) - S(m_pi)]/2 with S(m) = V_p(0;m) + V_p(pi;m),
    so Z vanishes for any common magnitude profile and any common flux offset,
    but not for an arm-to-arm magnitude mismatch."""
    ideal, dist = (1.0, 1.0, 1.0), (1.03, 0.98, 1.01)
    cases = [("ideal", ideal, ideal, 0.0),
             ("common flux offset 0.1 rad", ideal, ideal, 0.1),
             ("common bond anisotropy (1.03,0.98,1.01)", dist, dist, 0.0),
             ("flux-0 arm distorted only", dist, ideal, 0.0),
             ("flux-pi arm distorted only", ideal, dist, 0.0)]
    out, worst = [], 0.0
    for name, m0, mpi, phi in cases:
        vp0, vppi = calibrated_var(U, +1, m0, phi, (1, 1)), calibrated_var(U, -1, mpi, phi, (1, 1))
        vh0, vhpi = calibrated_var(U, +1, m0, phi, (2, 2)), calibrated_var(U, -1, mpi, phi, (2, 2))
        dp, dh = vp0 - vppi, vh0 - vhpi
        A, Z = (dp - dh) / 2, (dp + dh) / 2
        S = lambda m: calibrated_var(U, +1, m, phi, (1, 1)) + calibrated_var(U, -1, m, phi, (1, 1))
        resid = Z - (S(m0) - S(mpi)) / 2
        worst = max(worst, abs(resid))
        out.append({"case": name, "U_over_t": U, "mags_flux0_arm": list(m0),
                    "mags_fluxpi_arm": list(mpi), "flux_offset": phi, "A": A, "Z": Z,
                    "Z_minus_profile_difference": resid})
    return out, worst


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--out", required=True)
    args = ap.parse_args()
    P, Hh = (1, 1), (2, 2)
    zero = np.zeros(L)
    rows, worst_shift = [], 0.0
    for U in (4.0, 8.0, 16.0, 32.0, 64.0):
        for sign in (+1, -1):   # identity (1): holes with -h vs particles with h
            ep = np.sort(levels(sign, U, zero, P))
            eh = np.sort(levels(-sign, U, zero, Hh))
            worst_shift = max(worst_shift, float(np.max(np.abs(eh - (ep + U)))))
            # spectral separation of the six-level low block in both sectors
        gaps = {}
        for name, sec in (("particles", P), ("holes", Hh)):
            for sign in (+1, -1):
                e = np.sort(levels(sign, U, zero, sec))
                gaps[f"{name}_{'0' if sign > 0 else 'pi'}"] = float(e[6] - e[5])
        dp, dh = contrast(U, zero, P), contrast(U, zero, Hh)
        rows.append({"U_over_t": U, "Delta_particles": dp, "Delta_holes": dh,
                     "A": (dp - dh) / 2, "Z": (dp + dh) / 2,
                     "low_block_gap_to_7th_level": gaps})
    # detuning study: identity (1) with reversed detuning, and A/Z = even/odd parts
    rng = np.random.default_rng(20261129)
    det_rows, worst_det = [], 0.0
    for U in (8.0, 16.0, 32.0):
        for scale in (0.01, 0.02, 0.04, 0.08):
            d = scale * rng.standard_normal(L)
            for sign in (+1, -1):
                ep = np.sort(levels(sign, U, d, P))
                eh = np.sort(levels(-sign, U, -d, Hh))
                worst_det = max(worst_det, float(np.max(np.abs(eh - (ep + U - 2 * d.sum())))))
            dp, dh = contrast(U, d, P), contrast(U, d, Hh)
            dp_minus = contrast(U, -d, P)
            A, Z = (dp - dh) / 2, (dp + dh) / 2
            det_rows.append({
                "U_over_t": U, "delta": d.tolist(), "rms_delta": float(np.sqrt(np.mean(d ** 2))),
                "A": A, "Z": Z,
                "A_minus_even_part": A - (dp + dp_minus) / 2,
                "Z_minus_odd_part": Z - (dp - dp_minus) / 2,
            })
    worst_parts = max(max(abs(r["A_minus_even_part"]), abs(r["Z_minus_odd_part"])) for r in det_rows)
    cal_rows, worst_cal = calibration_study()
    common = [r for r in cal_rows if r["mags_flux0_arm"] == r["mags_fluxpi_arm"]]
    checks = {
        "spectral_shift_identity_max_abs": worst_shift,
        "spectral_shift_with_reversed_detuning_max_abs": worst_det,
        "Z_ideal_max_abs": max(abs(r["Z"]) for r in rows),
        "A_even_Z_odd_identity_max_abs": worst_parts,
        "Z_profile_difference_identity_max_abs": worst_cal,
        "Z_common_calibration_errors_max_abs": max(abs(r["Z"]) for r in common),
        "tolerance_abs": TOL,
    }
    checks["pass"] = all(v <= TOL for k, v in checks.items() if k.endswith("max_abs"))
    out = {"meta": {"status": "exact-arithmetic-in-floating-point verifier; theoretical predictions only",
                    "python": platform.python_version(), "numpy": np.__version__,
                    "seed": 20261129},
           "ideal": rows, "detuning_study": det_rows, "calibration_study": cal_rows,
           "checks": checks}
    with open(args.out, "w") as f:
        json.dump(out, f, indent=1)
    print("U/t   Delta_particles  Delta_holes        A            Z")
    for r in rows:
        print(f"{r['U_over_t']:>4.0f}  {r['Delta_particles']:+.5f}        {r['Delta_holes']:+.5f}     "
              f"{r['A']:+.5f}   {r['Z']:+.1e}")
    print("calibration study at U/t=8 (errors shared by both loadings):")
    for r in cal_rows:
        print(f"  {r['case']:42s} A={r['A']:+.6f}  Z={r['Z']:+.6f}")
    print("detuning study (rms delta -> |Z|, A):")
    for r in det_rows:
        print(f"  U/t={r['U_over_t']:>4.0f} rms={r['rms_delta']:.4f}  |Z|={abs(r['Z']):.2e}  A={r['A']:+.5f}")
    print("checks:", json.dumps(checks))


if __name__ == "__main__":
    main()
