"""An ambient-only Schur diagnostic on the frozen four-band Mori blocks."""

import json
from hashlib import sha256

import numpy as np

from ambient_cooling.run_band_projection_audit import (
    GRIDS, SHELL, SOURCE, SOURCE_SHA256, adjoint, bloch, blocks, check, fermi_level, maxabs,
    projector, summarize,
)


LEVEL_SOURCE = SOURCE.with_name("band_projection_audit.json")
LEVEL_SHA256 = "67c094412b613fd7110eeff8ebfad2fe1bb19831c489d9f734e9c80b6c9ffe59"
DOUBLET_GAP = .002
GATE = {"rms_eV": .002, "max_eV": .005, "min_overlap_squared": .99,
        "energy_convergence_eV": .0001, "overlap_convergence": .001}


def load(path, digest):
    raw = path.read_bytes()
    check(sha256(raw).hexdigest() == digest, f"Frozen input changed: {path.name}")
    return json.loads(raw)


def resolvent_sandwich(B, l, E):
    return (B / (E - l)[..., None, :]) @ adjoint(B)


def nonlinear_check(u, l, B):
    """Independently solve both upper roots at an 80x80 subset of the finest grid."""
    stride = len(u) // 80
    check(len(u) == 80*stride, "Nonlinear cross-check mesh must divide the sampling mesh.")
    grid = np.s_[::stride, ::stride]
    a, poles, b = u[grid], l[grid], B[grid]
    u_eig = np.linalg.eigvalsh(a)
    v_norm = np.sqrt(np.linalg.eigvalsh(b @ adjoint(b))[..., -1])
    out = []
    for j in (0, 1):
        # The lower bound starts at the lower Ritz value, above both poles.
        # The upper bound is Weyl applied to diag(U,L) plus the off-diagonal V.
        low = u_eig[..., 0]
        high = np.maximum(u_eig[..., 1], poles[..., 1]) + v_norm + 1e-10

        def residual(e):
            return np.linalg.eigvalsh(a + resolvent_sandwich(b, poles, e[..., None]))[..., j] - e

        check(np.min(low-poles[..., 1]) > 0 and np.min(residual(low)) > -1e-12
              and np.max(residual(high)) < 0, "Could not bracket the upper Schur roots.")
        for _ in range(44):
            mid = (low+high)*.5
            upper = residual(mid) <= 0
            low, high = np.where(upper, low, mid), np.where(upper, mid, high)
        out.append((low+high)*.5)
    return np.stack(out, axis=-1), grid


def compare(k_model, lift, exact, upper_states, shell, mu, cluster):
    eps, u = np.linalg.eigh(k_model)
    dp = fermi_level(eps, len(eps)**2)
    delta = eps - exact
    lifted = lift @ u
    lifted /= np.linalg.norm(lifted, axis=-2)[..., None, :]
    fidelity = abs(np.sum(upper_states.conj()*lifted, axis=-2))**2
    active_clusters = cluster & shell.any(axis=-1)
    if np.any(active_clusters):
        orthogonal, _ = np.linalg.qr(lifted[active_clusters], mode="reduced")
        overlaps = adjoint(upper_states[active_clusters]) @ orthogonal
        score = np.linalg.eigvalsh(adjoint(overlaps) @ overlaps)[..., 0]
        fidelity[active_clusters] = score[..., None]
    return {"filling_level_eV": dp, "delta_level_eV_model_minus_molecular": dp-mu,
            "raw": summarize(delta[shell]), "level_centered": summarize((delta-(dp-mu))[shell]),
            "whole_zone_max_abs_error_eV": maxabs(delta),
            "min_squared_fidelity": float(fidelity[shell].min()),
            "median_squared_fidelity": float(np.median(fidelity[shell]))}, eps


def fourier_control(sigma, original):
    n = len(sigma)
    f = np.fft.fft2(sigma, axes=(0, 1)) / n**2
    opposite = (-np.arange(n)) % n
    check(maxabs(f.imag) < 1e-12
          and maxabs(f - adjoint(f[opposite[:, None], opposite[None, :]])) < 1e-12,
          "Correction Fourier blocks violate reality or Hermiticity.")
    total = np.sum(abs(f)**2)
    check(abs(total-np.mean(np.sum(abs(sigma)**2, axis=(-2, -1)))) < 1e-13,
          "Correction Fourier Parseval check failed.")
    retained = {}
    outside = f.real.copy()
    for (i, j), t in original.items():
        keep = t != 0
        retained[i, j] = np.where(keep, f[i, j].real, 0.)
        outside[i, j][keep] = 0

    def group(items):
        old = [original[i, j][a, b] for i, j, a, b in items]
        corr = [retained[i, j][a, b] for i, j, a, b in items]
        return {"static_mean_eV": float(np.mean(old)), "correction_mean_eV": float(np.mean(corr)),
                "correction_min_eV": float(min(corr)), "correction_max_eV": float(max(corr))}

    # Report archived representatives for each orbit; both directions are retained in the control.
    strongest = np.unravel_index(np.argmax(abs(outside)), outside.shape)
    disp = lambda i: int((i+n//2) % n - n//2)
    return retained, {
        "onsite": group([(0, 0, a, a) for a in (0, 1)]),
        "stack": group([(0, 1, a, a) for a in (0, 1)]),
        "diagonal_AB": group([(i, j, 0, 1) for i in (-1, 0) for j in (0, 1)]),
        "fraction_correction_parseval_weight_outside_original_support": float(np.sum(outside**2)/total),
        "strongest_omitted": {"signed_eV": float(outside[strongest]),
                               "R_ac": [disp(i) for i in strongest[:2]],
                               "from_to_sublattice": ["AB"[i] for i in strongest[2:]]},
    }


def mesh(m, d, e0, n):
    p, q = projector(m)
    w = np.hstack((p, q))
    k = 2*np.pi*np.arange(n)/n
    x, y = k[:, None], k[None, :]
    H = w.T @ bloch(m, x, y) @ w
    hs, states = np.linalg.eigh(H)
    uu, ll, v = H[..., :2, :2], H[..., 2:, 2:], H[..., :2, 2:]
    l, z = np.linalg.eigh(ll)
    B = v @ z
    upper = hs[..., 2:]
    mu = fermi_level(hs, 3*n*n)
    shell = abs(upper-mu) <= SHELL
    active = shell.any(axis=-1)
    cluster = (upper[..., 1]-upper[..., 0]) <= DOUBLET_GAP
    gap = e0 - SHELL - l[..., 1]
    # Eigenvalue Lipschitz allowance from the projected lower-sector real-space blocks.
    pole_allowance = np.pi/n * sum((abs(i)+abs(j))*np.linalg.norm(q.T @ a @ q, 2)
                                   for (i,j), a in m.items())
    check(float(gap.min()) > pole_allowance, "Lower-sector pole could enter the fixed-energy shell.")
    check(np.min(upper[..., 0]-l[..., 1]) > 0 and np.max(hs[..., 1]) < e0,
          "Upper/nonlinear or lower occupation separation failed.")
    sigma = resolvent_sandwich(B, l, e0)
    corrected = uu+sigma
    mapping = z @ (adjoint(B)/(e0-l)[..., :, None])
    dressed = np.concatenate((np.broadcast_to(np.eye(2), mapping.shape), mapping), axis=-2)
    bare = np.vstack((np.eye(2), np.zeros((2, 2))))
    upper_states = states[..., :, 2:]
    static, _ = compare(uu, bare, upper, upper_states, shell, mu, cluster)
    fixed, e_fixed = compare(corrected, dressed, upper, upper_states, shell, mu, cluster)
    saved_support, real_space = fourier_control(sigma, d)
    reduced, _ = compare(uu+bloch(saved_support, x, y), dressed, upper, upper_states, shell, mu, cluster)
    # Schur inertia: no lower-sector pole crosses E0. Counts below that energy in the upper pair
    # must match those from K, apart from floating point ties exactly at the reference.
    tol = 1e-11
    for side in (-1., 1.):
        check(np.all(np.sum(side*(upper-e0) > tol, axis=-1) ==
                     np.sum(side*(e_fixed-e0) > tol, axis=-1)), "Schur inertia mismatch at E0.")
    s = np.linalg.eigvalsh(sigma[active])
    scalar = s.mean(axis=-1)
    derivative = B[active] / ((e0-SHELL-l[active])[..., None, :])
    slope = float(np.max(np.linalg.eigvalsh(derivative @ adjoint(derivative))[..., -1]))
    out = {
        "mesh": n, "molecular_level_eV": mu, "shell_state_count": int(shell.sum()),
        "shell_near_doublet_momenta": int(np.sum(cluster & active)),
        "static": static, "fixed_energy_full": fixed, "fixed_energy_original_support_only": reduced,
        "continuous_lower_bound_distance_from_poles_in_fixed_shell_eV": float(gap.min()-pole_allowance),
        "sigma_fixed_real_space": real_space,
        "sigma_near_filling": {"half_trace_range_eV": [float(min(scalar)), float(max(scalar))],
                               "half_trace_std_eV": float(np.std(scalar)),
                               "traceless_op_norm_max_eV": float(np.max((s[:, 1]-s[:, 0])/2)),
                               "max_derivative_op_norm_on_shell_momenta": slope},
    }
    if n == GRIDS[-1]:
        roots, grid = nonlinear_check(uu, l, B)
        root_error = maxabs(roots-upper[grid])
        residuals, lower = [], []
        for i in (0, 1):
            E, full = upper[..., i], upper_states[..., :, i]
            u = full[..., :2, None]
            reduced_at_root = uu+resolvent_sandwich(B, l, E[..., None])
            residuals.append(float(np.max(np.linalg.norm((reduced_at_root@u)[..., 0]-E[..., None]*u[..., 0],
                                                         axis=-1))))
            obtained = z @ ((adjoint(B)@u)/(E[..., None, None]-l[..., :, None]))
            lower.append(maxabs(obtained[..., 0]-full[..., 2:]))
        check(max(root_error, *residuals, *lower) < 1e-10, "Exact Schur or lower-lift check failed.")
        out["exact_schur_checks"] = {
            "root_mesh": 80, "max_bisection_vs_full_eigenvalue_error_eV": root_error,
            "max_schur_eigenpair_residual_eV_on_full_mesh": max(residuals),
            "max_lower_amplitude_reconstruction_error_on_full_mesh": max(lower),
            "min_upper_root_distance_from_lower_sector_poles_eV": float(np.min(upper[..., 0]-l[..., 1])),
        }
    return out


def verdict(meshes, model):
    def metrics(row):
        v = row[model]
        return np.array([v["raw"]["rms_eV"], v["raw"]["max_abs_eV"], v["level_centered"]["max_abs_eV"],
                         v["min_squared_fidelity"]])

    previous, fine = (metrics(row) for row in meshes[-2:])
    shifts = abs(fine-previous)
    converged = bool(np.max(shifts[:3]) <= GATE["energy_convergence_eV"] and
                     shifts[-1] <= GATE["overlap_convergence"])
    within = bool(fine[0] <= GATE["rms_eV"] and max(fine[1:3]) <= GATE["max_eV"]
                  and fine[3] >= GATE["min_overlap_squared"])
    return {"passes": converged and within, "fine_mesh_within_tolerances": within, "converged": converged,
            "absolute_mesh_shifts_rms_rawMax_centeredMax_overlap": shifts.tolist()}


def audit():
    data = load(SOURCE, SOURCE_SHA256)
    ref = load(LEVEL_SOURCE, LEVEL_SHA256)
    check(ref["source_sha256"] == SOURCE_SHA256 and ref["cutoff_bohr_archived"] == 10,
          "Incompatible reference audit.")
    levels = {(r["temperature_K"], r["conformer"]): r["meshes"][-1]["molecular_filling_level_eV"]
              for r in ref["rows"]}
    rows = []
    for r in data["rows"]:
        key = r["temperature_K"], r["conformer"]
        if key not in levels:
            continue
        x = r["measured"]["10_bohr"]
        m, d = (blocks(x[name]) for name in ("molecular_blocks", "projected_dimer_blocks"))
        e0 = levels[key]
        meshes = [mesh(m, d, e0, n) for n in GRIDS]
        check(abs(meshes[-1]["molecular_level_eV"]-e0) < 1e-12, "Reference filling level failed to reproduce.")
        rows.append({"temperature_K": key[0], "conformer": key[1], "reference_energy_eV": e0,
                     "meshes": meshes, "gate": {k: verdict(meshes, k) for k in (
                         "fixed_energy_full", "fixed_energy_original_support_only")}})
    check(len(rows) == len(levels) == 3, "Missing archived endpoint data.")
    return {"mori_sha256": SOURCE_SHA256, "band_projection_audit_sha256": LEVEL_SHA256,
            "cutoff_bohr_archived": 10, "metric": "orthonormal effective model, no realignment",
            "shell_half_width_eV": SHELL, "doublet_tolerance_eV": DOUBLET_GAP, "tolerances": GATE,
            "rows": rows}


if __name__ == "__main__":
    print(json.dumps(audit(), indent=2))
