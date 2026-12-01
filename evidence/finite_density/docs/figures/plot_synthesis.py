#!/usr/bin/env python3
"""Reduce archived inputs and render F1--F6. No Hamiltonian or trajectory solver."""

import argparse
from fractions import Fraction
from hashlib import sha256
from io import BytesIO
import json
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D
from matplotlib.ticker import MaxNLocator
import numpy as np


ROOT = Path(__file__).resolve().parents[2]
AMBIENT = ROOT / "ambient_cooling"
MATH = ROOT.parent / "hubbard-spectral-moments"
ARMS = ("nominal", "raw", "matched")
GEOM = ((2, 1), (1, 2))
BLUE, ORANGE, GREEN, PURPLE = "#126782", "#bd5128", "#367851", "#765496"
COLOR = dict(zip(ARMS, (BLUE, ORANGE, GREEN), strict=True))
MARKER = {(2, 1): "o", (1, 2): "s"}
NU = (0, .25, .50, .75)
NU_TEXT = ("0", "¼", "½", "¾")
plt.rcParams.update({
    "font.family": "DejaVu Sans", "font.size": 8.5, "axes.titlesize": 9,
    "axes.labelsize": 8.5, "legend.fontsize": 7.5, "axes.spines.top": False,
    "axes.spines.right": False, "axes.linewidth": .7, "lines.linewidth": 1.3,
    "pdf.fonttype": 42, "savefig.facecolor": "white", "axes.axisbelow": True,
})


def identity(blob):
    return sha256(blob).hexdigest()


class Sources:
    def __init__(self):
        self.hashes = {}

    def blob(self, path):
        b = path.read_bytes()
        self.hashes[str(path.relative_to(ROOT.parent))] = identity(b)
        return b

    def js(self, path):
        return json.loads(self.blob(path))

    def seal(self, root, manifest, paths):
        entries = {}
        for row in self.blob(root / manifest).decode().splitlines():
            h, p = row.split("  ", 1)
            entries[root / p] = h
        for p in paths:
            if identity(self.blob(p)) != entries[p]:
                raise ValueError(f"Changed sealed input: {p}")


def set_labels(axs, letters):
    for ax, letter in zip(np.asarray(axs).flat, letters, strict=True):
        ax.text(.01, .99, letter, transform=ax.transAxes, va="top", ha="left",
                fontsize=9, fontweight="bold")
        ax.grid(axis="y", alpha=.18, linewidth=.6)


def gridpanels(n, height=3):
    return plt.subplots(1, n, figsize=(7.1, height), layout="constrained")


def legend_arms(fig, extra=()):
    handles = [Line2D([], [], color=COLOR[a], marker="o", lw=0, label=a.capitalize())
               for a in ARMS]
    handles += [Line2D([], [], color=".25", marker=MARKER[g], lw=0,
                       label=f"{g[0]}×{g[1]}") for g in GEOM]
    handles += list(extra)
    fig.legend(handles=handles, loc="outside upper center", frameon=False,
               ncol=len(handles), columnspacing=1.05, handletextpad=.4)


def offsets(case):
    return ((ARMS.index(case["arm"]) - 1) * .033
            + (GEOM.index(tuple(case["shape"])) - .5) * .014)


def point(ax, x, y, case, hollow=False, alpha=1, size=4.8):
    c = COLOR[case["arm"]]
    ax.plot(x, y, marker=MARKER[tuple(case["shape"])], color=c,
            markerfacecolor="none" if hollow else c, ls="", ms=size, alpha=alpha)


def f1(s):
    s.blob(MATH / "docs/weighted_triangle_companion_v1.0.md")
    rows, discrete = [], []
    for p in (0., .5, 1.):
        for rho in np.linspace(0, 1, 201):
            rows.append({"rho": rho, "p": p,
                         "c3": rho * (1-rho) * (1-(3+p*p)*rho/2),
                         "c_virtual": rho*rho*(1-rho)*(1-p*p)/2})
    nsite = 12
    den = nsite * (nsite-1) * (nsite-2)
    for a in range(7):
        n, r = 2*a, nsite-2*a
        discrete.append({"N": nsite, "a": a, "b": a, "rho": n/nsite,
                         "c3": r*(n*(r-1)-2*a*(a-1))/den,
                         "c_virtual": 2*a*a*r/den})
    fig, axs = gridpanels(2, 2.7)
    for ax, key, ylabel in zip(axs, ("c3", "c_virtual"),
                               (r"Projected coefficient $c_3$", r"Virtual cross coefficient $c_V$"),
                               strict=True):
        for p, color, style in ((0, BLUE, "-"), (.5, ORANGE, "--"), (1, GREEN, ":")):
            q = [v for v in rows if v["p"] == p]
            ax.plot([v["rho"] for v in q], [v[key] for v in q], color=color,
                    ls=style, label=rf"$p={p:g}$")
        ax.plot([v["rho"] for v in discrete], [v[key] for v in discrete], "o", ms=3.6,
                mec=BLUE, mfc="white", label=r"$N=12$, balanced")
        ax.axhline(0, color=".45", lw=.65)
        ax.axvline(2/3, color=".65", lw=.7, ls=":")
        ax.set(xlim=(-.02, 1.02), xlabel=r"Projected density $\rho=(a+b)/N$", ylabel=ylabel)
    axs[1].legend(*axs[0].get_legend_handles_labels(), frameon=False, loc="upper left",
                  bbox_to_anchor=(.04,.96), handlelength=1.7)
    set_labels(axs, "ab")
    return fig, {"scope": "Coefficients multiply C3; leading variance coefficient is −2 c_V.",
                 "continuum": rows, "finite_balanced": discrete}


def read_f2(s):
    rows = []
    for nu, stage, manifest in (
        (0, "vacuum", "pair_spectra_vacuum_20261128.sha256"),
        (.25, "quarter", "pair_spectra_dilute_20261128.sha256"),
        (.50, "half", "pair_spectra_half_20261128.sha256"),
    ):
        path = AMBIENT / f"pair_spectra_{stage}_20261128.json"
        s.seal(ROOT, f"ambient_cooling/{manifest}", [path])
        for case in s.js(path)["cases"]:
            if case["U_eV"] <= 0:
                continue
            base = case["aggregate"]["plus"]
            w = base["windows"]["vacuum_transfer"]
            rows.append({**{k: case[k] for k in ("shape", "arm", "U_eV")}, "nu": nu,
                         "channel": "plus", "window": "own vacuum-transfer, final-ground relative",
                         "total_per_site": base["total_per_site"], "weight_per_site": w["per_site"],
                         "fraction": w["fraction_of_availability"]})
    stem = "eight_donor_pair_spectra_20261128"
    p, q = (AMBIENT / f"{stem}{ext}" for ext in (".json", ".npz"))
    s.seal(ROOT, f"ambient_cooling/{stem}.sha256", [p, q])
    with np.load(BytesIO(s.blob(q))) as arrays:
        for case in s.js(p)["cases"]:
            if case["U_eV"] <= 0:
                continue
            total = selected = 0.
            for r in case["channels"]:
                if r["operator"] != "minus":
                    continue
                key = r["array_key"]
                energy = arrays[key + "_eV"]
                weights = np.trace(arrays[key+"_gram"], axis1=1, axis2=2)
                lo, hi = r["windows"][0]["energy_range_eV"]
                total += weights.sum()/8
                selected += weights[(lo <= energy) & (energy <= hi)].sum()/8
            if not 0 <= selected <= total:
                raise ValueError("Invalid three-quarter removal window")
            rows.append({**{k: case[k] for k in ("shape", "arm", "U_eV")}, "nu": .75,
                         "channel": "minus", "window": "registered near −U, canonical energy",
                         "total_per_site": total, "weight_per_site": selected,
                         "fraction": selected/total})
    if len(rows) != 24:
        raise ValueError("Unexpected filling/arm/geometry count")
    return rows


def f2(s):
    rows = read_f2(s)
    fig, axs = gridpanels(2, 3.25)
    for v in rows:
        x = v["nu"] + offsets(v)
        point(axs[0], x, v["total_per_site"], v, hollow=True, alpha=.75)
        point(axs[0], x, v["weight_per_site"], v)
        point(axs[1], x, v["fraction"], v)
    for ax, k in zip(axs, ("Weight per site", "Fraction of available weight"), strict=True):
        ax.axvline(.625, lw=.7, c=".55", ls="--")
        for x, lbl in ((.25, "Addition"), (.75, "Removal")):
            ax.text(x, .15, lbl, transform=ax.get_xaxis_transform(), ha="center", fontsize=8)
        ax.set(yscale="log", ylim=(3e-8, 2), xlim=(-.09, .84), xticks=NU,
               xticklabels=NU_TEXT, xlabel=r"Spinful-band filling $\nu=N_e/(2L)$", ylabel=k)
    axs[0].text(.03, .04, "Open: total   Filled: window", transform=axs[0].transAxes, fontsize=7.5)
    legend_arms(fig)
    set_labels(axs, "ab")
    return fig, {"scope": "U=U*: own vacuum-window addition, and a separate canonical removal window.", "rows": rows}


def f3(s):
    path = AMBIENT / "pair_doublon_group_20261128.json"
    s.seal(ROOT, "ambient_cooling/pair_doublon_group_20261128.sha256", [path])
    rows = []
    for case in s.js(path)["cases"]:
        for k, c in case["channels"].items():
            w = c["group_per_site"]
            numerical_zero = (case["filling"], case["ratio"], k) == ("quarter", 1, "minus")
            if numerical_zero and not 0 <= w < 1e-28:
                raise ValueError("Expected a floating-point zero in the known control")
            rows.append({"filling": case["filling"], "U_over_Ustar": case["ratio"], "channel": k,
                         "total_per_site": c["total_per_site"], "group_per_site": w,
                         "group_fraction": c["group_fraction"],
                         "log_status": "numerical zero" if numerical_zero else
                         "unqualified" if w is None else "plotted",
                         "qualified_q": [g["q_final"] for g in c["groups"] if g["qualified"]]})
    fig, axs = gridpanels(2, 3.0)
    for (f, k), (color, marker, ls) in {
        ("quarter", "plus"): (BLUE, "o", "-"), ("quarter", "minus"): (GREEN, "v", "--"),
        ("half", "plus"): (ORANGE, "^", "-."), ("half", "minus"): (PURPLE, "s", ":"),
    }.items():
        data = [v for v in rows if (v["filling"], v["channel"]) == (f, k)]
        dx = (0.012 if k == "minus" else -.012) if f == "half" else 0.
        x = [v["U_over_Ustar"] + dx for v in data]
        for ax, key in zip(axs, ("group_fraction", "group_per_site"), strict=True):
            y = [v[key] if v["log_status"] == "plotted" else np.nan for v in data]
            ax.plot(x, y, ls, color=color, marker=marker, ms=5,
                    mfc="white" if k == "minus" else color,
                    label=f"{f.capitalize()} {'addition' if k == 'plus' else 'removal'}")
    for ax, ylabel, lim in zip(axs, (r"$X=1$ fraction of available weight", r"$X=1$ weight per site"),
                               (1e-9, 1e-13), strict=True):
        ax.set(yscale="log", ylim=(lim, 3), xlim=(.94, 2.06), xticks=[1, 1.5, 2],
               xlabel=r"Interaction $U/U_*$", ylabel=ylabel)
        ax.text(1.025, 2.0*lim, r"$U_*$: no log point", fontsize=7.5)
    axs[1].legend(loc="center left", frameon=False)
    set_labels(axs, "ab")
    return fig, {"scope": "Atomic-connected rank group, no window or exponent fit. No inferred U* values.",
                 "rows": rows}


def f4(s):
    p = AMBIENT / "pair_gram_context_20261128.json"
    q = AMBIENT / "pair_spectra_half_20261128.json"
    s.seal(ROOT, "ambient_cooling/pair_spectra_half_20261128.sha256", [q])
    stages = s.js(p)["stages"] + [{"filling": .5, "cases": s.js(q)["cases"]}]
    keys = ("lambda_max", "lambda_max_over_trace", "offdiagonal_frobenius_squared")
    rows = [{**{k:v[k] for k in ("shape", "arm", "U_eV")}, "nu": d["filling"],
             **{k:v["pair_matrix"][k] for k in (*keys, "trace")}}
            for d in stages for v in d["cases"]]
    if len(rows) != 48 or not all((v[keys[1]] is None) == (v["nu"] == 0) for v in rows):
        raise ValueError("Expected complete Gram context and undefined vacuum fractions")
    fig, axs = gridpanels(3, 3.05)
    for ax, key, title in zip(axs, keys, (r"$\lambda_{\max}(P)$",
                             r"$\lambda_{\max}(P)/\mathrm{Tr}\,P$",
                             r"$\sum_{i\ne j}|P_{ij}|^2$"), strict=True):
        for y in sorted(rows, key=lambda z: z["U_eV"]):
            if y[key] is not None:
                free = y["U_eV"] == 0
                point(ax, y["nu"]+offsets(y)+(-.003 if free else .003), y[key], y, hollow=free)
        ax.set(xlim=(-.075, .825), xticks=NU, xticklabels=NU_TEXT,
               xlabel=r"Filling $\nu$", ylabel=title)
        if key != keys[1]:
            ax.set_yscale("symlog", linthresh=.0001)
        else:
            ax.set_ylim(0, .6)
            ax.text(.02, .06, "Vacuum undefined", transform=ax.transAxes, fontsize=7)
    leg = [Line2D([], [], marker="o", lw=0, color=".24", mfc="white", label=r"$U=0$"),
           Line2D([], [], marker="o", lw=0, color=".24", label=r"$U=U_*$")]
    legend_arms(fig, leg)
    axs[0].set_ylim(-.000015, 1.5)
    axs[2].set_ylim(-.000015, .8)
    set_labels(axs, "abc")
    return fig, {"scope": "Equal-time onsite removal Gram, not a condensate measure.", "rows": rows}


def f5(s):
    p = MATH / "results/triangle_simulator_tolerances_20261128.json"
    q = MATH / "results/triangle_simulator_20261128.json"
    s.seal(MATH, "results/triangle_simulator_tolerances_20261128.sha256", [p])
    s.seal(MATH, "results/triangle_simulator_20261128.sha256", [q])
    archive = s.js(p)["U_over_t"]
    exact = {x["U_over_t"]: x for x in s.js(q)["triangle"]}
    fig, axs = plt.subplots(2, 2, figsize=(7.1, 5.25), layout="constrained")
    rows = []
    for u, c, style in ((8, ORANGE, "-"), (16, BLUE, "--"), (32, GREEN, ":")):
        record = archive[str(u)]
        trace = [{k: v[k] for k in ("phi_over_pi", "variance_over_t2")} for v in record["flux_series"]]
        axs[0,0].plot([a["phi_over_pi"] for a in trace], [a["variance_over_t2"] for a in trace],
                      style, color=c, label=rf"$U/t={u}$")
        corner = record["matched_joint_corners"]
        rows.append({"U_over_t": u, "flux": trace, "contrast": record["nominal"],
                     "corner_min": corner["contrast_min_over_t2"],
                     "corner_max": corner["contrast_max_over_t2"],
                     "corner_gap_lower_sample": corner["min_gap_over_t"],
                     "relative_leading_deviation": exact[u]["relative_to_leading"]})
    axs[0,0].set(xlabel=r"Loop phase $\phi/\pi$", ylabel=r"Six-level variance ($t^2$)")
    axs[0,0].legend(frameon=False)
    split = []
    for flux, trip in ((0, [-2.,1.,1.]), (1, [-1.,-1.,2.])):
        endpoints = archive["16"]["flux_series"][16*flux]
        singlet = list(endpoints["energies_over_t"][:6])
        for t in trip:
            j = min(range(len(singlet)), key=lambda i:abs(singlet[i]-t))
            if abs(singlet.pop(j)-t) > 1e-12:
                raise ValueError("Triplet levels are not in the supplied low block")
        split.append({"phi_over_pi": flux, "singlet": singlet, "triplet": trip})
        for j, (name, v, c) in enumerate((("Singlet", singlet, BLUE), ("Triplet", trip, ORANGE))):
            x = flux + (.13 if j else -.13)
            for k, e in enumerate(v):
                axs[0,1].plot(x+.047*(k-1), e, marker="_", color=c, ms=3.9, ls="",
                              label=name if (flux,k) == (0,0) else None)
    axs[0,1].set(xticks=[0,1], xticklabels=[r"$0$",r"$\pi$"], xlim=(-.32,1.32), ylim=(-2.65,2.65),
                  xlabel="Loop phase", ylabel=r"Low levels at $U/t=16$ ($t$)")
    axs[0,1].legend(frameon=False, loc="upper center", ncol=2)
    for j, v in enumerate(rows):
        lo, hi, e = v["corner_min"], v["corner_max"], v["contrast"]
        axs[1,0].errorbar(j, e, yerr=[[e-lo],[hi-e]], color=BLUE, fmt="o", capsize=4, ms=4)
        axs[1,0].plot(j, -8/v["U_over_t"], marker="_", ms=10, ls="", c=ORANGE)
    axs[1,0].set(xlabel=r"$U/t$", ylabel=r"$0-\pi$ contrast ($t^2$)",
                 xticks=[0,1,2], xticklabels=["8","16","32"])
    axs[1,0].legend(handles=[Line2D([],[],color=BLUE,marker="o",label="Sampled corner span"),
                             Line2D([],[],color=ORANGE,marker="_",ls="",label=r"$-8t^3/U$")],
                    frameon=False, loc="lower right")
    budget = (("Sign target, per arm", .05), ("Higher-order target, per arm", .006),
              ("Ideal correction at 16", abs(rows[1]["contrast"]+8/16)))
    axs[1,1].barh([k for k,_ in budget][::-1], [v for _,v in budget][::-1],
                  color=[ORANGE, PURPLE, BLUE], height=.55)
    axs[1,1].set(xlabel=r"Variance scale ($t^2$)", xlim=(0,.055), ylim=(-.55,2.65))
    axs[1,1].xaxis.set_major_locator(MaxNLocator(4))
    set_labels(axs, "abcd")
    return fig, {"scope": "Sampled model sensitivity, not a tolerance-box or feasibility certificate.",
                 "rows": rows, "U16_spin_levels": split, "precision_targets_in_t2": dict(budget)}


def f6(s):
    p = AMBIENT / "matched_cl_br_series.json"
    s.seal(ROOT, "ambient_cooling/matched_cl_br_series.sha256", [p])
    rows = []
    for temp, d in sorted(s.js(p)["temperatures"].items(), key=lambda kv:int(kv[0])):
        for salt in ("Cl", "Br"):
            for cut in (10,16):
                record = d[salt]["data"]["cutoffs"][f"{cut}_bohr"]
                loop = next(x for x in record["triangles"] if "b2" in x["family"])
                rows.append({"salt": salt, "T_K": int(temp), "cutoff_bohr": cut,
                             "signed_ratio": float(Fraction(record["P_b2_over_P_b1_exact"])),
                             "b2_normalized": loop["normalized_by_W3"]})
    fig, axs = gridpanels(2, 2.75)
    for salt,c in (("Cl",BLUE), ("Br",ORANGE)):
        for cut,ls,mark in ((10,"-","o"), (16,"--","s")):
            subset = [v for v in rows if (v["salt"],v["cutoff_bohr"]) == (salt,cut)]
            for ax, key, scale in zip(axs, ("signed_ratio","b2_normalized"), (1,1e4), strict=True):
                ax.plot([v["T_K"] for v in subset], [scale*v[key] for v in subset],
                        color=c, ls=ls, marker=mark, ms=4, mfc=c if cut==10 else "white",
                        label=f"κ-{salt}, {cut} bohr")
    for ax in axs:
        ax.set(xlabel="Structure temperature (K)", xticks=[100,150,200,250,298])
    axs[0].set_ylabel(r"Signed loop ratio $P_{b_2}/P_{b_1}$")
    axs[0].set_ylim(.359,.391)
    axs[1].set_ylabel(r"$10^{4} P_{b_2}/W^3$")
    axs[0].legend(frameon=False, ncol=2, loc="center")
    set_labels(axs, "ab")
    return fig, {"scope": "Level-I ordered/major conformers only; cutoff sensitivity, not error bars.",
                 "rows": rows}


def main():
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--out", type=Path, required=True)
    ap.add_argument("--only", choices=[f"F{i}" for i in range(1,7)])
    args = ap.parse_args()
    args.out.mkdir(parents=True, exist_ok=True)
    for i, fn in enumerate((f1,f2,f3,f4,f5,f6), 1):
        name = f"F{i}"
        if args.only and name != args.only:
            continue
        paths = {ext:args.out/f"{name}.{ext}" for ext in ("json","pdf","png","sha256")}
        if any(p.exists() for p in paths.values()):
            raise FileExistsError(f"Already present in {args.out}: {name}")
        sources = Sources()
        fig, data = fn(sources)
        result = {"figure": name, "sources": sources.hashes, **data}
        paths["json"].write_text(json.dumps(result, indent=2, allow_nan=False) + "\n")
        fig.savefig(paths["pdf"], metadata={"CreationDate": None, "ModDate": None})
        fig.savefig(paths["png"], dpi=240)
        plt.close(fig)
        paths["sha256"].write_text("".join(f"{identity(paths[k].read_bytes())}  {paths[k].name}\n"
                                         for k in ("json","pdf","png")))
        print(name, "rendered from", len(sources.hashes), "archived inputs")


if __name__ == "__main__":
    main()
