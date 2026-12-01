"""Audit the canonical orthonormal lift of the frozen ambient Schur reduction."""

import json

import numpy as np

from ambient_cooling.run_band_downfolding_diagnostic import DOUBLET_GAP, GATE, compare, load, verdict
from ambient_cooling.run_band_projection_audit import (
    GRIDS, SHELL, SOURCE, SOURCE_SHA256, adjoint, bloch, blocks, check, fermi_level, maxabs, projector,
)


SCHUR_RESULTS = SOURCE.with_name("band_downfolding_diagnostic.json")
SCHUR_SHA256 = "8f3fe81f37dba41a8c96d7c747277ad3bbc05c62a0a75f2b6178d7270b0e6e6f"
RADII = (0, 1, 2, 3, 4, 6, 8)
OFF_MESH_SEED = 9163
OFF_MESH_POINTS = 41


def canonical(h, e0):
    uu, ll, v = h[..., :2, :2], h[..., 2:, 2:], h[..., :2, 2:]
    x = np.linalg.solve(e0*np.eye(2)-ll, adjoint(v))
    lift = np.concatenate((np.broadcast_to(np.eye(2), x.shape), x), axis=-2)
    metric = adjoint(lift) @ lift
    s, y = np.linalg.eigh(metric)
    inverse_root = (y / np.sqrt(s)[..., None, :]) @ adjoint(y)
    w = lift @ inverse_root
    return w, x, metric, s, inverse_root, uu+v@x


def molecular_frame(m, e0, ka, kc):
    """Return the full 4x2 canonical embedding in the archived molecular cell gauge."""
    local = np.hstack(projector(m))
    h = bloch(m, np.asarray(ka), np.asarray(kc))
    return local @ canonical(local.T @ h @ local, e0)[0]


def off_mesh_checks(m, local, e0):
    x = 2*np.pi*(np.arange(7)+.29)/7
    y = 2*np.pi*(np.arange(7)+.53)/7

    def eval_frame(a, b):
        h = local.T @ bloch(m, a, b) @ local
        return canonical(h, e0)[0]

    w = eval_frame(x, y)
    error = max(maxabs(eval_frame(x+2*np.pi, y)-w), maxabs(eval_frame(x, y+2*np.pi)-w))
    check(error < 1e-12, "Canonical frame is not periodic.")
    h = local.T @ bloch(m, x, y) @ local
    metric = canonical(h, e0)[2]
    v, ll = h[..., :2, 2:], h[..., 2:, 2:]
    step = 1e-5
    upper, lower = (v @ np.linalg.solve(e*np.eye(2)-ll, adjoint(v)) for e in (e0+step, e0-step))
    metric_error = maxabs(metric-(np.eye(2)-(upper-lower)/(2*step)))
    check(metric_error < 1e-9, "Finite-difference check of Schur metric failed.")
    return {"max_frame_periodicity_error": error, "max_metric_error_vs_finite_difference": metric_error}


def seeded_checks(m, local, e0, rng):
    """Cross-check the positive root without diagonalizing the metric."""
    ka, kc = rng.uniform(-np.pi, np.pi, (2, OFF_MESH_POINTS))
    molecular = bloch(m, ka, kc)
    h = local.T @ molecular @ local
    identity = np.eye(2)
    # Construct the graph lift separately from canonical().
    x = np.linalg.solve(e0*identity-h[..., 2:, 2:], adjoint(h[..., :2, 2:]))
    s = identity + adjoint(x) @ x
    det = np.linalg.det(s)
    check(maxabs(det.imag) < 1e-13 and np.min(det.real) > 0, "Metric determinant is not positive.")
    d = np.sqrt(det.real)
    trace = np.trace(s, axis1=-2, axis2=-1).real
    root = (s+d[:, None, None]*identity)/np.sqrt(trace+2*d)[:, None, None]
    lift = np.concatenate((np.broadcast_to(identity, x.shape), x), axis=-2)
    w = local @ lift @ np.linalg.inv(root)
    frame_error = maxabs(w-molecular_frame(m, e0, ka, kc))
    check(frame_error < 1e-14, "Closed-form positive-root frame differs from archived construction.")
    full = np.linalg.eigvalsh(molecular)
    ritz = np.linalg.eigvalsh(adjoint(w) @ molecular @ w)
    violation = max(0., float(np.max(full[..., :2]-ritz)), float(np.max(ritz-full[..., 2:])))
    check(violation < 1e-13, "Off-mesh Ritz interlacing failed.")
    counts = state_count_mismatches(full, ritz, e0)
    check(not any(counts.values()), "Off-mesh state counts differ at E0.")
    return {"points": OFF_MESH_POINTS, "max_closed_form_vs_eigen_root_frame_error": frame_error,
            "max_ritz_interlacing_violation_eV": violation, "state_count_mismatched_k": counts}


def state_count_mismatches(full, reduced, e0):
    tol = 1e-11

    def classes(e):
        return {"below": e < e0-tol, "above": e > e0+tol, "at": abs(e-e0) <= tol}

    a, b = classes(full), classes(reduced)
    return {key: int(np.sum(mask.sum(axis=-1) != b[key].sum(axis=-1)+(2 if key == "below" else 0)))
            for key, mask in a.items()}


def nearest_frame_changes(w):
    """Periodic differences in the fixed cell basis, not eigenvector phase differences."""
    dk = 2*np.pi/len(w)
    out = {}
    for i, name in ((0, "ka"), (1, "kc")):
        diff = np.roll(w, -1, axis=i)-w
        norm = np.linalg.norm(diff, axis=(-2, -1))
        out[name] = {"max_neighbor_Frobenius_change": float(norm.max()),
                     "max_change_over_grid_step": float(norm.max()/dk),
                     "max_seam_change_over_grid_step": float(np.take(norm, -1, axis=i).max()/dk)}
    return out


def fourier(a):
    n = len(a)
    f = np.fft.fft2(a, axes=(0, 1))/n**2
    check(abs(np.sum(abs(f)**2) - np.mean(np.sum(abs(a)**2, axis=(-2, -1)))) < 1e-12,
          "Fourier Parseval check failed.")
    check(maxabs(f.imag) < 1e-12, "Unexpected complex Fourier entries in the archived real gauge.")
    r = (np.arange(n)+n//2) % n - n//2
    radius = np.maximum(abs(r[:, None]), abs(r[None, :]))
    return f.real, r, radius


def frame_range(w_mol):
    f, r, radius = fourier(w_mol)
    by_cell = np.sum(f**2, axis=2)  # each canonical column separately
    norms = np.sum(by_cell, axis=(0, 1))
    inner = np.einsum("xyia,xyib->ab", f, f)
    check(maxabs(inner-np.eye(2)) < 1e-12, "Fourier frame lost orthonormality.")
    distance2 = r[:, None]**2 + r[None, :]**2
    return {
        "squared_column_norms": norms.tolist(),
        "RMS_cell_radius_about_own_cell_origin": np.sqrt(
            np.sum(by_cell*distance2[..., None], axis=(0, 1))/norms).tolist(),
        "squared_weight_beyond_radius_inf_by_column": {
            str(s): (by_cell[radius > s].sum(axis=0)/norms).tolist() for s in RADII},
    }


def hopping_range(k, original):
    f, r, radius = fourier(k)
    reverse = (-np.arange(len(k))) % len(k)
    check(maxabs(f - adjoint(f[reverse[:, None], reverse[None, :]])) < 1e-12,
          "Fourier Hamiltonian lost Hermiticity.")
    onsite = np.diag(f[0, 0]).tolist()
    # Count A↔B in the reference cell as hopping; omit only the two onsite entries.
    f[0, 0, 0, 0] = f[0, 0, 1, 1] = 0.
    weight = float(np.sum(f**2))
    out = f.copy()
    for (i, j), t in original.items():
        out[i, j][t != 0] = 0.
    peak = np.unravel_index(np.argmax(abs(out)), out.shape)
    d = float(out[peak])
    return {"onsite_eV": onsite,
            "stack_R01_AA_eV": float(f[0, 1, 0, 0]), "diagonal_R00_AB_eV": float(f[0, 0, 0, 1]),
            "hopping_norm_squared_eV2": weight, "hopping_weight_outside_original_support": float(
                np.sum(out**2)/weight),
            "hopping_weight_beyond_radius_inf": {str(s): float(np.sum(f[radius > s]**2)/weight)
                                                 for s in RADII},
            "max_abs_hopping_eV_beyond_radius_inf": {str(s): maxabs(f[radius > s]) for s in RADII},
            "largest_outside_original_support": {
                "R_ac": [int(r[i]) for i in peak[:2]], "from_to": ["AB"[i] for i in peak[2:]], "signed_eV": d}}


def mesh(m, d, local, e0, n):
    k = 2*np.pi*np.arange(n)/n
    h = local.T @ bloch(m, k[:, None], k[None, :]) @ local
    ll = h[..., 2:, 2:]
    q = local[:, 2:]
    pole_bound = np.pi/n * sum((abs(i)+abs(j))*np.linalg.norm(q.T@t@q, 2) for (i, j), t in m.items())
    min_pole_gap = e0 - float(np.max(np.linalg.eigvalsh(ll)[..., 1])) - pole_bound
    check(min_pole_gap > 0, "Cannot bound the lower-sector poles away from E0 on the continuous zone.")

    w, x, metric, s, mroot, K = canonical(h, e0)
    orth = adjoint(w) @ h @ w
    sym = mroot @ (K+e0*(metric-np.eye(2))) @ mroot
    congruence = mroot @ (K-e0*np.eye(2)) @ mroot
    alg = {
        "max_WdagW_minus_I": maxabs(adjoint(w)@w-np.eye(2)),
        "max_Horth_hermiticity_error_eV": maxabs(orth-adjoint(orth)),
        "max_direct_vs_closed_formula_eV": maxabs(orth-sym),
        "max_E0_congruence_error_eV": maxabs((orth-e0*np.eye(2))-congruence),
        "max_metric_error_vs_I_plus_XdagX": maxabs(metric-(np.eye(2)+adjoint(x)@x)),
    }
    check(max(alg.values()) < 1e-12 and np.min(s) >= 1-1e-12, "Canonical algebra tests failed.")
    # The direct Ritz result is Hermitian algebraically. Symmetrize last-bit arithmetic only.
    orth = (orth + adjoint(orth))/2
    eps, vec = np.linalg.eigh(h)
    mu = fermi_level(eps, 3*n*n)
    upper = eps[..., 2:]
    shell = abs(upper-mu) <= SHELL
    cluster = upper[..., 1] - upper[..., 0] <= DOUBLET_GAP
    gated, e_orth = compare(orth, w, upper, vec[..., :, 2:], shell, mu, cluster)

    mismatches = state_count_mismatches(eps, e_orth, e0)
    check(not any(mismatches.values()), "Canonical state count differs at the reference energy.")
    split = e_orth[..., 1]-e_orth[..., 0]
    edge = {"ka_pi": maxabs(split[n//2, :]), "kc_pi": maxabs(split[:, n//2])}
    check(max(edge.values()) < 1e-12, "Unexpected splitting of the folded edge doublet.")
    out = {"mesh": n, "molecular_filling_level_eV": mu, "shell_state_count": int(shell.sum()),
           "shell_near_doublet_momenta": int((cluster & shell.any(axis=-1)).sum()),
           "canonical": gated, "algebra": alg, "state_count_mismatched_k": mismatches,
           "canonical_max_edge_splitting_eV": edge,
           "continuous_pole_separation_lower_bound_eV": min_pole_gap,
           "min_max_metric_eigenvalues": [float(s.min()), float(s.max())],
           "max_metric_condition_number": float(np.max(s[..., 1]/s[..., 0])),
           "frame_neighbor_changes": nearest_frame_changes(w)}
    if n == GRIDS[-1]:
        out["frame_real_space"] = frame_range(local@w)
        out["canonical_hopping_range"] = hopping_range(orth, d)
        out["fixed_schur_hopping_range"] = hopping_range(K, d)
    return out


def audit():
    data = load(SOURCE, SOURCE_SHA256)
    frozen = load(SCHUR_RESULTS, SCHUR_SHA256)
    check(frozen["mori_sha256"] == SOURCE_SHA256 and frozen["tolerances"] == GATE
          and frozen["doublet_tolerance_eV"] == DOUBLET_GAP and frozen["shell_half_width_eV"] == SHELL,
          "Schur reference and gates do not match.")
    refs = {(r["temperature_K"], r["conformer"]): r["reference_energy_eV"] for r in frozen["rows"]}
    rng = np.random.default_rng(OFF_MESH_SEED)
    rows = []
    for r in data["rows"]:
        key = r["temperature_K"], r["conformer"]
        if key not in refs:
            continue
        source = r["measured"]["10_bohr"]
        m, d = (blocks(source[k]) for k in ("molecular_blocks", "projected_dimer_blocks"))
        local = np.hstack(projector(m))
        e0 = refs[key]
        meshes = [mesh(m, d, local, e0, n) for n in GRIDS]
        check(abs(meshes[-1]["molecular_filling_level_eV"]-e0) < 1e-12, "Frozen filling level changed.")
        rows.append({"temperature_K": key[0], "conformer": key[1], "reference_energy_eV": e0,
                     "off_mesh_checks": off_mesh_checks(m, local, e0),
                     "seeded_off_mesh_checks": seeded_checks(m, local, e0, rng), "meshes": meshes,
                     "gate": verdict(meshes, "canonical")})
    check(len(rows) == len(refs) == 3, "Missing a frozen endpoint branch.")
    return {"mori_sha256": SOURCE_SHA256, "schur_results_sha256": SCHUR_SHA256, "cutoff_bohr": 10,
            "shell_half_width_eV": SHELL, "doublet_tolerance_eV": DOUBLET_GAP, "tolerances": GATE,
            "radius": "max(abs(R_a), abs(R_c)) in archived cell-index units",
            "off_mesh_seed": OFF_MESH_SEED,
            "rows": rows}


if __name__ == "__main__":
    print(json.dumps(audit(), indent=2))
