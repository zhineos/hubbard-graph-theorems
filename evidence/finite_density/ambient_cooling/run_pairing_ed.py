"""Matched finite-torus Hubbard benchmarks using the frozen κ-Cl canonical frame."""

import argparse
from dataclasses import dataclass
from functools import lru_cache
from itertools import combinations, product
import json
import math
import resource
import sys
from time import perf_counter

import numpy as np
from scipy.sparse import coo_matrix, csr_matrix
from scipy.sparse.linalg import ArpackNoConvergence, LinearOperator, eigsh
from threadpoolctl import threadpool_limits

from ambient_cooling.run_band_downfolding_diagnostic import LEVEL_SHA256, LEVEL_SOURCE, load
from ambient_cooling.run_band_projection_audit import SOURCE, SOURCE_SHA256, adjoint, bloch, blocks, check, maxabs
from ambient_cooling.run_orthonormal_downfolding_audit import SCHUR_RESULTS, SCHUR_SHA256, molecular_frame


WSTAR = .5991320416246578
SEED = 62031
RESIDUAL = 2e-7
MODELS = ("molecular", "projected", "local")
LABELS = ("nominal", "spin", "add_one", "add_pair", "remove_one")


def inputs(temp):
    data = load(SOURCE, SOURCE_SHA256)
    frozen = load(SCHUR_RESULTS, SCHUR_SHA256)
    bandwidth = load(LEVEL_SOURCE, LEVEL_SHA256)
    check(next(row for row in bandwidth["rows"] if row["temperature_K"] == 100)["meshes"][-1]
          ["molecular_upper_pair_span_eV"] == WSTAR, "Primary bandwidth scale changed.")
    label = "ordered" if temp == 100 else "A"
    row = next(r for r in data["rows"] if (r["temperature_K"], r["conformer"]) == (temp, label))
    e0 = next(r["reference_energy_eV"] for r in frozen["rows"]
              if (r["temperature_K"], r["conformer"]) == (temp, label))
    return blocks(row["measured"]["10_bohr"]["molecular_blocks"]), e0


def torus(temp, shape, twist):
    terms, e0 = inputs(temp)
    cells = np.array(list(product(*(range(n) for n in shape))))
    k = (2*np.pi*cells+np.pi*np.array(twist))/np.array(shape)
    h = bloch(terms, *k.T)
    w = molecular_frame(terms, e0, *k.T)
    phase = np.exp(1j*(cells @ k.T))/np.sqrt(len(cells))

    def transform(a):
        z = np.einsum("rk,kma,sk->rmsa", phase, a, phase.conj(), optimize=True)
        check(maxabs(z.imag) < 1e-12, "Expected real periodic or antiperiodic real-space matrices.")
        return z.real.reshape(len(cells)*a.shape[-2], len(cells)*a.shape[-1])

    hreal, f = transform(h), transform(w)
    check(maxabs(hreal-hreal.T) < 1e-12 and maxabs(f.T@f-np.eye(f.shape[1])) < 1e-12,
          "Finite-torus Hermiticity or canonical CAR failed.")
    return (hreal+hreal.T)/2, f, cells, k, h, w


@dataclass
class Electronic:
    h: np.ndarray
    constant: float
    rows: np.ndarray
    coefficients: np.ndarray

    def holes(self):
        # The diagonal of each rank-one row projector is not a unit trace in general.
        p = np.einsum("ia,ia->i", self.rows, self.rows)
        h = -self.h.T - self.rows.T @ ((self.coefficients*p)[:, None]*self.rows)
        const = self.constant + 2*np.trace(self.h) + self.coefficients@(p*p)
        return h, float(const)


def electronic_models(h, f, u):
    m, a = f.shape
    q = 1-np.sum(f*f, axis=1)
    ha = f.T@h@f
    const = float(2*(np.trace(h)-np.trace(ha))+u*(q@q))
    retained = ha + u*f.T@(q[:, None]*f)
    all_models = {"molecular": Electronic(h, 0., np.eye(m), np.full(m, u)),
                  "projected": Electronic(retained, const, f, np.full(m, u)),
                  "local": Electronic(retained, const, np.eye(a), u*np.sum(f**4, axis=0))}
    check(abs(all_models["molecular"].holes()[1]-all_models["projected"].holes()[1]) < 1e-11,
          "Frozen-core and molecular filled-sector energies differ.")
    return all_models


class Fock:
    def __init__(self, m, n):
        self.m, self.n = m, n
        self.occupied = np.array(list(combinations(range(m), n)), dtype=np.intp)
        self.masks = np.sum(1 << self.occupied, axis=1, dtype=np.int64)
        self.lookup = np.full(1 << m, -1, dtype=np.int32)
        self.lookup[self.masks] = np.arange(len(self))
        self.ann = None
        self.hops = None

    def __len__(self):
        return len(self.masks)

    def annihilators(self):
        if self.ann is None:
            prev = basis(self.m, self.n-1)
            out = []
            for i in range(self.m):
                cols, order = np.nonzero(self.occupied == i)
                masks = self.masks[cols] ^ (1 << i)
                out.append(csr_matrix((1-2*(order%2), (prev.lookup[masks], cols)),
                                      shape=(len(prev), len(self)), dtype=float))
            self.ann = out
        return self.ann

    def one_body(self, h):
        if self.hops is None:
            r, c, a, b, signs = [], [], [], [], []
            for j in range(self.m):
                columns, jorder = np.nonzero(self.occupied == j)
                reduced = self.masks[columns] ^ (1 << j)
                for i in range(self.m):
                    keep = (reduced & (1 << i)) == 0
                    rows = self.lookup[reduced[keep] | (1 << i)]
                    col = columns[keep]
                    iorder = np.sum((self.occupied[col] < i), axis=1) - int(j < i)
                    r.extend(rows)
                    c.extend(col)
                    a.extend([i]*len(rows))
                    b.extend([j]*len(rows))
                    signs.extend(1-2*((iorder+jorder[keep])%2))
            self.hops = tuple(np.array(x, dtype=int) for x in (r, c, a, b, signs))
        r, c, a, b, s = self.hops
        mat = coo_matrix((s*h[a, b], (r, c)), shape=(len(self), len(self))).tocsr()
        mat.eliminate_zeros()
        return mat


@lru_cache(maxsize=None)
def basis(m, n):
    check(0 <= n <= m, "Invalid spin population.")
    return Fock(m, n)


def operators(model, n_up, n_down):
    h, const = model.holes()
    f, u = model.rows, model.coefficients
    m = len(h)
    up, dn = basis(m, n_up), basis(m, n_down)
    hu, hd = up.one_body(h), dn.one_body(h)
    diag = None
    interactions = []
    if np.array_equal(f, np.eye(m)):
        if np.any(u):
            lookup = np.zeros(1 << m)
            ar = np.arange(len(lookup))
            for i, value in enumerate(u):
                lookup += value*((ar >> i) & 1)
            diag = lookup[up.masks[:, None] & dn.masks[None, :]]
    else:
        for row, strength in zip(f, u, strict=True):
            if strength == 0:
                continue
            a = row[:, None]*row[None, :]
            interactions.append((up.one_body(a).toarray()*strength, dn.one_body(a).toarray()))

    def action(x):
        psi = x.reshape(len(up), len(dn))
        ans = hu@psi + (hd@psi.T).T
        if diag is not None:
            ans += diag*psi
        for a, b in interactions:
            ans += a@psi@b.T
        return ans.ravel()

    return up, dn, h, const, action


class BudgetExceeded(RuntimeError):
    pass


def solve(model, n_up, n_down, seed, deadline, state=False):
    start = perf_counter()
    up, dn, hh, const, action = operators(model, n_up, n_down)
    dim = len(up)*len(dn)
    iterations = 0
    report = {"holes_up_down": [n_up, n_down], "dimension": dim, "seed": seed}
    v = None

    def guard(x):
        nonlocal iterations
        iterations += 1
        if iterations > 360 or perf_counter() > min(start+100, deadline):
            raise BudgetExceeded("sector or batch budget")
        return action(x)

    try:
        if not np.any(model.coefficients):
            levels, orbitals = np.linalg.eigh(hh)
            val = levels[:n_up].sum() + levels[:n_down].sum()
            if state:
                pu = np.linalg.det(orbitals[up.occupied, :n_up])
                pd = np.linalg.det(orbitals[dn.occupied, :n_down])
                v = np.outer(pu, pd).ravel()
                report["absolute_residual_eV"] = float(np.linalg.norm(action(v)-val*v))
            report["spin_shell_gaps_eV"] = [
                float(levels[n]-levels[n-1]) if 0 < n < len(levels) else None for n in (n_up, n_down)]
            report["method"] = "analytic Slater"
        else:
            rng = np.random.default_rng(seed)
            lin = LinearOperator((dim, dim), matvec=guard, dtype=np.float64)
            evals, ev = eigsh(lin, k=1, which="SA", ncv=min(24, dim),
                              tol=1e-10, v0=rng.standard_normal(dim))
            val, v = evals[0], ev[:, 0]
            report["method"] = "matrix-free eigsh"
            report["absolute_residual_eV"] = float(np.linalg.norm(action(v)-val*v))
        report["energy_eV"] = float(val+const)
        report["status"] = "converged" if report.get("absolute_residual_eV", 0.) <= RESIDUAL else "residual failed"
    except (ArpackNoConvergence, BudgetExceeded) as ex:
        report.update(status="not converged", failure=str(ex))
    report.update(seconds=perf_counter()-start, matvecs=iterations)
    return report, (v.reshape(len(up), len(dn)) if state and report["status"] == "converged" else None)


def singlets(m):
    return [(i, j) for i in range(m) for j in range(i, m)]


def singlet_product(a, b):
    m = len(a)
    pairs = np.array(singlets(m))
    i, j = pairs.T
    s = (i != j)/np.sqrt(2)
    t = np.where(i == j, 1., 1/np.sqrt(2))
    # Compress a ⊗ b by the normalized symmetric pair embedding.
    return ((t[:, None]*t)*a[i[:, None], i]*b[j[:, None], j]
            +(t[:, None]*s)*a[i[:, None], j]*b[j[:, None], i]
            +(s[:, None]*t)*a[j[:, None], i]*b[i[:, None], j]
            +(s[:, None]*s)*a[j[:, None], j]*b[i[:, None], i])


def rdms(psi, m, n, f, *, holes):
    """Balanced nominal sector; use the common active spin-singlet operator frame."""
    fo = basis(m, n)
    n_active = f.shape[1]
    local = fo.annihilators()
    a = [sum(f[i, j]*op for i, op in enumerate(local) if f[i, j] != 0)
         for j in range(n_active)]
    up_states = [op@psi for op in a]
    dn_states = [op@psi.T for op in a]
    g = []
    for states in (up_states, dn_states):
        g.append(np.array([[np.vdot(x, y).real for y in states] for x in states]))
    identity = np.eye(n_active)
    del dn_states
    pairs = singlets(n_active)
    vec = np.empty((len(pairs), len(basis(m, n-1))**2))
    for index, (i, j) in enumerate(pairs):
        component = (a[j] @ up_states[i].T).T
        if i != j:
            component = (component+(a[i]@up_states[j].T).T)/np.sqrt(2)
        vec[index] = component.ravel()
    pair = vec@vec.T
    if holes:
        check(maxabs(g[0]-g[0].T) < 1e-10 and maxabs(g[1]-g[1].T) < 1e-10,
              "Unexpected complex/non-symmetric hole density.")
        pair = (np.eye(len(pairs))-singlet_product(g[0].T, identity)
                -singlet_product(identity, g[1].T)+pair.T)
        g = [identity-x.T for x in g]
    raw = (pair+pair.T)/2
    connected = raw-singlet_product(*g)
    check(np.linalg.eigvalsh(raw)[0] >= -1e-9, "Electron pair density lost positivity.")
    return raw, connected, g


def spin_squared(psi, m, n):
    """At balanced filling <S^2> = ||S^+ psi||^2 (holes or electrons)."""
    minus = basis(m, n).annihilators()
    plus = basis(m, n+1).annihilators()
    target = np.zeros((len(basis(m, n+1)), len(basis(m, n-1))))
    for a, b in zip(plus, minus, strict=True):
        target += a.T @ (b@psi.T).T
    return float(np.vdot(target, target).real)


def pair_summary(raw, connected, densities):
    def eig(x):
        e, v = np.linalg.eigh(x)
        return {"leading": float(e[-1]), "leading_gap": float(e[-1]-e[-2]),
                "leading_vector": v[:, -1].tolist(), "eigenvalues": e.tolist()}
    return {"raw": eig(raw), "connected": eig(connected),
            "raw_matrix": raw.tolist(), "connected_matrix": connected.tolist(),
            "electron_active_1RDM_spin_up_down": [x.tolist() for x in densities]}


def dense_electron(model, n):
    """Independent at two cells: use products of electron annihilator matrices, no hole signs."""
    fo = basis(len(model.h), n)
    a = fo.annihilators()

    def one(matrix):
        return sum(matrix[i, j]*(x.T@y).toarray()
                   for i, x in enumerate(a) for j, y in enumerate(a) if matrix[i, j] != 0)

    h, I = one(model.h), np.eye(len(fo))
    hamiltonian = model.constant*np.eye(len(fo)**2)+np.kron(h, I)+np.kron(I, h)
    for row, u in zip(model.rows, model.coefficients, strict=True):
        if u != 0:
            reduced = sum(c*a[i] for i, c in enumerate(row) if c != 0)
            v = (reduced.T@reduced).toarray()
            hamiltonian += u*np.kron(v, v)
    return hamiltonian


def validate_small(models, f, solved, psi_m, raw_m, connected_m):
    full = dense_electron(models["molecular"], 6)
    exact = np.linalg.eigvalsh(full)
    # The columns are active Slaters wedged with the full complement in each spin.
    _, vec = np.linalg.eigh(np.eye(len(f))-f@f.T)
    core = vec[:, -4:]
    target, act = basis(8, 6), basis(4, 2)
    lift = np.column_stack([np.linalg.det(np.column_stack((core, f[:, sites]))[target.occupied])
                            for sites in act.occupied])
    J = np.kron(lift, lift)
    projected = dense_electron(models["projected"], 2)
    compression = maxabs(J.T@full@J-projected)
    check(max(maxabs(J.T@J-np.eye(J.shape[1])), compression) < 1e-10, "Independent core compression failed.")
    specs = {"molecular": exact, "projected": np.linalg.eigvalsh(projected),
             "local": np.linalg.eigvalsh(dense_electron(models["local"], 2))}
    error = max(abs(s[0]-solved[k]["sectors"]["nominal"]["energy_eV"]) for k, s in specs.items())
    check(error < 1e-9, "Hole Lanczos and dense electron-sector energies disagree.")
    ho = basis(8, 2)
    comp = target.lookup[((1<<8)-1)^ho.masks]
    sign = 1-2*(ho.occupied.sum(axis=1)%2)
    epsi = np.empty_like(psi_m)
    epsi[np.ix_(comp, comp)] = psi_m*sign[:, None]*sign[None, :]
    raw, connected, _ = rdms(epsi, 8, 6, f, holes=False)
    pair_error = max(maxabs(raw-raw_m), maxabs(connected-connected_m))
    check(pair_error < 1e-9, "Direct electron pair matrix disagrees with hole reconstruction.")
    return {"frozen_core_compression_max_error_eV": compression, "ground_energy_max_error_eV": float(error),
            "pair_matrix_max_error": pair_error,
            "lowest_four_Sz0_energies_eV": {k: s[:4].tolist() for k, s in specs.items()}}


def observables(s, n):
    def e(name):
        row = s.get(name, {})
        return row.get("energy_eV") if row.get("status") == "converged" else None
    g, spin, p, pp, rem = (e(name) for name in LABELS)
    return {"energy_per_cell_eV": None if g is None else g/n,
            "Sz1_minus_Sz0_eV": None if spin is None or g is None else spin-g,
            "electron_addition_eV": None if p is None or g is None else p-g,
            "electron_addition_binding_eV": None if None in (pp, g, p) else pp+g-2*p,
            "addition_removal_charge_gap_eV": None if None in (p, rem, g) else p+rem-2*g}


def score(cluster):
    baseline = cluster["runs"][0]["models"]
    for run in cluster["runs"][1:]:
        result = run["models"]
        run["comparison_to_molecular"] = {}
        for k in ("projected", "local"):
            a, b = result[k], result["molecular"]
            scores = {}
            for key in b["observables"]:
                w, x, y, z = (r["observables"][key] for r in (a, baseline[k], b, baseline["molecular"]))
                scores[key] = None if None in (w, x, y, z) else {
                    "raw_error_eV": w-y, "u0_error_eV": x-z, "change_error_eV": (w-x)-(y-z),
                    "passes": abs((w-x)-(y-z)) <= .01*WSTAR}
            if "pairs" in a and "pairs" in b:
                p, q = a["pairs"], b["pairs"]
                err = float(np.linalg.norm(np.array(p["connected_matrix"])-q["connected_matrix"]))
                gap = min(p["connected"]["leading_gap"], q["connected"]["leading_gap"])
                overlap = (float(abs(np.dot(p["connected"]["leading_vector"],
                                            q["connected"]["leading_vector"]))**2) if gap > .001 else None)
                scores["pair_cumulant"] = {"difference_frobenius": err, "passes": err <= .05,
                                          "connected_leading_mode_squared_overlap": overlap}
            else:
                scores["pair_cumulant"] = None
            run["comparison_to_molecular"][k] = scores


def case(temp, shape, twist, strengths, deadline, retry):
    start = perf_counter()
    h, f, _, k, hh, ww = torus(temp, shape, twist)
    n = math.prod(shape)
    u0 = electronic_models(h, f, 0)
    full_band = np.linalg.eigvalsh(hh)
    active_band = np.linalg.eigvalsh(adjoint(ww)@hh@ww)
    cluster = {"temperature_K": temp, "conformer": "ordered" if temp==100 else "A",
               "shape_ac": shape, "twist_pi_ac": twist, "sampled_ka_kc": k.tolist(),
               "u0_folded_molecular_bands_eV": full_band.tolist(), "u0_folded_active_bands_eV": active_band.tolist(),
               "u0_matched_upper_pair_error_max_eV": maxabs(active_band-full_band[:, 2:]),
               "u0_matched_upper_pair_error_rms_eV": float(np.sqrt(np.mean((active_band-full_band[:, 2:])**2))),
               "u0_frozen_core_constant_eV": u0["projected"].constant,
               "pair_indices_on_active_lattice": singlets(2*n), "runs": []}
    counts = [(n, n), (n+1, n-1), (n-1, n), (n-1, n-1)] + ([(n+1, n)] if n == 2 else [])
    for fraction in strengths:
        u = fraction*WSTAR
        models = electronic_models(h, f, u)
        run = {"u_over_W": fraction, "u_eV": u, "models": {},
               "local_U_eV": models["local"].coefficients.tolist(),
               "projected_core_constant_eV": models["projected"].constant}
        molecular_validation = None
        for name in MODELS:
            model = models[name]
            m = len(model.h)
            entry = {"sectors": {}}
            run["models"][name] = entry
            for label, (a, b) in zip(LABELS, counts):
                print(f"{temp} {shape} {twist} u/W={fraction:g} {name} {label} "
                      f"dim={math.comb(m,a)*math.comb(m,b)}", file=sys.stderr, flush=True)
                if m == 16 and perf_counter() > deadline and u > 0:
                    entry["sectors"][label] = {"status": "skipped: batch budget",
                                                "dimension": math.comb(m, a)*math.comb(m, b)}
                    continue
                res, psi = solve(model, a, b, SEED, deadline if m==16 else math.inf, state=label=="nominal")
                entry["sectors"][label] = res
                if label == "nominal" and psi is not None:
                    frame = f if name=="molecular" else np.eye(2*n)
                    cost = perf_counter()
                    raw, connected, g = rdms(psi, m, n, frame, holes=True)
                    if u == 0:
                        check(np.linalg.norm(connected) < 1e-9, "Free Slater connected pair cumulant is nonzero.")
                    entry["pairs"] = pair_summary(raw, connected, g)
                    entry["S_squared_nominal"] = spin_squared(psi, m, n)
                    entry["pair_and_spin_measurement_seconds"] = perf_counter()-cost
                    if name == "molecular" and n == 2:
                        molecular_validation = (psi, raw, connected)
                    if retry and temp==100 and n==4 and fraction==.25 and name=="molecular":
                        rep, _ = solve(model, a, b, SEED+1, deadline)
                        entry["repeat_nominal"] = rep
                        if rep["status"] == "converged":
                            entry["repeat_nominal_energy_difference_eV"] = abs(rep["energy_eV"]-res["energy_eV"])
            entry["observables"] = observables(entry["sectors"], n)
        if n == 2:
            check(molecular_validation is not None, "Cannot validate the small-cluster nominal result.")
            run["independent_small_cluster_validation"] = validate_small(
                models, f, run["models"], *molecular_validation)
        cluster["runs"].append(run)
    score(cluster)
    cluster["wall_seconds"] = perf_counter()-start
    return cluster


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("stage", choices=("small100", "large100", "small298", "large298"))
    a = parser.parse_args()
    start = perf_counter()
    with threadpool_limits(limits=1):
        if a.stage == "small100":
            rows = [case(100, (2, 1), (0, 0), (0, .25, .5, 1), math.inf, False),
                    case(100, (1, 2), (0, 1), (0, .25), math.inf, False)]
        elif a.stage == "small298":
            rows = [case(298, (2, 1), (0, 0), (0, .25, .5), math.inf, False)]
        else:
            t = int(a.stage[-3:])
            rows = [case(t, (2, 2), (0, 0), (0, .25, .5) if t == 100 else (0, .25), start+600, True)]
    print(json.dumps({"stage": a.stage, "u_scale_Wstar_eV": WSTAR, "clusters": rows,
                      "wall_seconds": perf_counter()-start, "max_rss_macos_bytes": resource.getrusage(resource.RUSAGE_SELF).ru_maxrss,
                      "inputs_sha256": {"mori_comparison.json": SOURCE_SHA256,
                                         "band_downfolding_diagnostic.json": SCHUR_SHA256,
                                         "band_projection_audit.json": LEVEL_SHA256}}, indent=2))


if __name__ == "__main__":
    main()
