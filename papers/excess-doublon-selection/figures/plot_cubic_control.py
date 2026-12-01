#!/usr/bin/env python3
"""Fig. 1(b) of Excess-Doublon Spectral Selection: registered four-site control, rescaled, with the exact limits.

Reads results/half_filling_cubic_control_20261129.json (checked against its SHA-256) and
plots U^2 R_tot, U^6 R_1 and U^4 R_1/R_tot against U/t for addition and removal. The dashed
lines are the exact limits (12, 48, 4) of the cubic witness, not fits. Channels are offset
horizontally by the factors recorded in the JSON extract, for legibility only.

Writes figures/fig_cubic_control.pdf and figures/fig_cubic_control.json (the plotted data).

Usage, from papers/III: python3 -B figures/plot_cubic_control.py
"""
import hashlib
import json
import sys
from pathlib import Path

HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[2]
sys.path.insert(0, str(ROOT / "papers"))
import figstyle as fs  # noqa: E402

fs.use()
import matplotlib.pyplot as plt  # noqa: E402
from matplotlib.lines import Line2D  # noqa: E402

SOURCE = ROOT / "results" / "half_filling_cubic_control_20261129.json"
DIGEST = "6a78dabc5cbed604c7df5039e8a94bd88833604b260dcccc6ba28c90cb2bac29"
METRICS = (("U2_Rtotal", r"$U^2R_{\mathrm{tot}}/t^2$", (11.85, 12.04)),
           ("U6_R1", r"$U^6R_1/t^6$", (47.79, 48.04)),
           ("U4_R1_over_Rtotal", r"$U^4R_1/(t^4R_{\mathrm{tot}})$", (3.993, 4.045)))
OFFSET = {"addition": 0.965, "removal": 1.036, "both": 1.0}


def main():
    raw = SOURCE.read_bytes()
    if hashlib.sha256(raw).hexdigest() != DIGEST:
        raise ValueError(f"changed record: {SOURCE}")
    data = json.loads(raw)
    u = [r["U_over_t"] for r in data["rows"]]
    assert u == [64, 128, 256, 512]
    limits = data["exact_target_limits_in_both_channels"]

    fig, axes = plt.subplots(3, 1, figsize=(0.485 * fs.TEXTWIDTH, 2.48), sharex=True,
                             gridspec_kw={"hspace": 0.12})
    fig.subplots_adjust(left=0.235, right=0.905, bottom=0.135, top=0.975)
    for k, (ax, (key, label, ylim)) in enumerate(zip(axes, METRICS)):
        ax.axhline(limits[key], color=fs.GREY, lw=0.7, ls=(0, (3, 2)), zorder=1)
        ax.text(1.015, limits[key], f"{limits[key]:g}", transform=ax.get_yaxis_transform(),
                va="center", ha="left", fontsize=8, color=fs.GREY)
        if k == 0:
            assert all(abs(r["channels"]["addition"][key] - r["channels"]["removal"][key]) < 1e-12
                       for r in data["rows"])
            v = [r["channels"]["addition"][key] for r in data["rows"]]
            ax.plot(u, v, "D", ms=3.6, color=fs.INK, zorder=3)
        else:
            for name, color, marker, mfc in (("addition", fs.BLUE, "o", fs.BLUE),
                                             ("removal", fs.VERMILLION, "s", "white")):
                v = [r["channels"][name][key] for r in data["rows"]]
                ax.plot([x * OFFSET[name] for x in u], v, marker, ms=3.9, mec=color, mfc=mfc,
                        mew=0.9, zorder=3)
        ax.set_ylim(ylim)
        ax.set_ylabel(label)
        ax.yaxis.set_major_locator(plt.MaxNLocator(3))
        ax.set_xscale("log", base=2)
        ax.set_xlim(52, 620)
        ax.minorticks_off()
        ax.tick_params(axis="y", which="minor", left=False, right=False)
    axes[-1].set_xticks(u, [str(x) for x in u])
    axes[-1].set_xlabel(r"interaction $U/t$")
    fs.panel_label(axes[0], "b", x=0.03, y=0.92)
    handles = [Line2D([], [], marker="D", color=fs.INK, ls="none", ms=3.6, label="both channels"),
               Line2D([], [], marker="o", color=fs.BLUE, ls="none", ms=3.9, label="addition"),
               Line2D([], [], marker="s", mec=fs.VERMILLION, mfc="white", mew=0.9, ls="none",
                      ms=3.9, label="removal")]
    axes[0].legend(handles=handles, loc="lower right", fontsize=7.3, handletextpad=0.3,
                   borderaxespad=0.25, labelspacing=0.25)
    fs.save(fig, HERE / "fig_cubic_control.pdf")
    extract = {"source": SOURCE.name, "source_sha256": DIGEST, "U_over_t": u, "limits": limits,
               "display_offset_factors": OFFSET,
               "data": {key: {name: [r["channels"][name][key] for r in data["rows"]]
                              for name in ("addition", "removal")} for key, *_ in METRICS}}
    (HERE / "fig_cubic_control.json").write_text(json.dumps(extract, indent=2) + "\n")


if __name__ == "__main__":
    main()
