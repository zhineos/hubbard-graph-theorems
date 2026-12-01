#!/usr/bin/env python3
"""Fig. 2 of Weighted Triangle Identities: flux contrast of the low-block variance on the three-site ring.

(a) |Var(0) - Var(pi)| / t^2 against U/t: the exact two-flux solution (closed form), the
    leading term 8 t^3/U of Theorem 2, the two-term series 8t^3/U - 104 t^5/U^3, and the
    recorded exact-diagonalization values of results/triangle_simulator_20261128.json.
(b) Relative deviation 1 - C/C_lead from the leading term, with its asymptote 13 t^2/U^2
    (= 104/8, from the exact series in results/three_site_variance_series_20261129.json).

The recorded inputs are checked against their .sha256 sidecars. No fit.

Usage, from papers/I: python3 -B figures/plot_ring.py   (writes figures/fig_ring.pdf)
"""
import hashlib
import json
import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parents[3]
sys.path.insert(0, str(ROOT / "papers"))
sys.path.insert(0, str(ROOT / "checks"))
import figstyle as fs  # noqa: E402
from three_site_variance_series import closed_contrast  # noqa: E402

fs.use()
import matplotlib.pyplot as plt  # noqa: E402
import numpy as np  # noqa: E402


def sealed(name):
    path = ROOT / "results" / name
    manifest = (ROOT / "results" / name.replace(".json", ".sha256")).read_text().splitlines()
    digest = next(h for h, f in (row.split(None, 1) for row in manifest) if f.strip() in (name, f"results/{name}"))
    raw = path.read_bytes()
    if hashlib.sha256(raw).hexdigest() != digest:
        raise ValueError(f"changed record: {path}")
    return json.loads(raw)


def main():
    rows = sealed("triangle_simulator_20261128.json")["triangle"]
    series = sealed("three_site_variance_series_20261129.json")["contrast_series"]
    c1, c3 = float(series[1]), float(series[3])          # -8 and 104
    u_rec = np.array([r["U_over_t"] for r in rows], float)
    c_rec = np.array([r["contrast_over_t2"] for r in rows])
    u = np.geomspace(3.2, 110, 300)
    exact = np.array([closed_contrast(x) for x in u])
    lead, two = c1 / u, c1 / u + c3 / u ** 3

    fig, (ax, bx) = plt.subplots(2, 1, figsize=(fs.COLUMNWIDTH, 3.55), sharex=True,
                                 gridspec_kw={"height_ratios": [1.35, 1.0], "hspace": 0.06})
    fig.subplots_adjust(left=0.165, right=0.965, bottom=0.115, top=0.985)
    ax.plot(u, -exact, color=fs.INK, lw=1.3, label="exact two-flux solution", zorder=3)
    ax.plot(u, -lead, color=fs.BLUE, ls=(0, (4, 2)), lw=1.1, label=r"leading term $8t^3/U$")
    ax.plot(u, -two, color=fs.GREEN, ls=(0, (1, 1.3)), lw=1.3, label=r"with $-104\,t^5/U^3$")
    ax.plot(u_rec, -c_rec, "o", mfc="white", mec=fs.VERMILLION, mew=1.0, ms=4.2,
            label="exact diagonalization", zorder=4)
    ax.set(xscale="log", yscale="log", ylim=(0.06, 3.0),
           ylabel=r"$|\mathrm{Var}(0)-\mathrm{Var}(\pi)|\,/\,t^2$")
    ax.legend(loc="lower left", fontsize=7.6, borderaxespad=0.3)
    fs.panel_label(ax, "a", x=0.90)

    dev = 1 - exact / lead
    bx.plot(u, dev, color=fs.INK, lw=1.3)
    bx.plot(u, -c3 / c1 / u ** 2, color=fs.GREEN, ls=(0, (1, 1.3)), lw=1.3)
    bx.plot(u_rec, 1 - c_rec / (c1 / u_rec), "o", mfc="white", mec=fs.VERMILLION, mew=1.0, ms=4.2, zorder=4)
    bx.text(10.5, 0.33, r"$13\,t^2/U^2$", color=fs.GREEN, fontsize=8)
    bx.set(xscale="log", yscale="log", xlim=(3.2, 110), ylim=(1.5e-3, 1.4),
           xlabel=r"interaction $U/t$", ylabel=r"$1-C/C_{\mathrm{lead}}$")
    bx.set_xticks([4, 8, 16, 32, 64]); bx.set_xticklabels(["4", "8", "16", "32", "64"])
    fs.panel_label(bx, "b", x=0.90)
    fs.save(fig, Path(__file__).resolve().parent / "fig_ring.pdf")


if __name__ == "__main__":
    main()
