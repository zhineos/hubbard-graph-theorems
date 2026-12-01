#!/usr/bin/env python3
"""Supplemental Figs. S5-S7 of Excess-Doublon Spectral Selection, redrawn in the manuscript style.

The data are the sealed JSON extracts accompanying/F2.json, F3.json and F4.json, which
evidence/finite_density/docs/figures/plot_synthesis.py derived from the registered records.
Each extract is checked against its accompanying/F*.sha256 before use. Data selection,
offsets, scales and markers follow plot_synthesis.py; only the typography and axes change.

Writes figures/fig_supp_weight.pdf (S5), fig_supp_group.pdf (S6), fig_supp_coherence.pdf (S7).

Usage, from papers/III: python3 -B figures/plot_accompanying.py
"""
import hashlib
import json
import sys
from pathlib import Path

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parents[1]))
import figstyle as fs  # noqa: E402

fs.use()
import matplotlib.pyplot as plt  # noqa: E402
from matplotlib.lines import Line2D  # noqa: E402
import numpy as np  # noqa: E402

ARMS = ("nominal", "raw", "matched")
GEOM = ((2, 1), (1, 2))
COLOR = dict(zip(ARMS, (fs.BLUE, fs.ORANGE, fs.GREEN)))
MARKER = {(2, 1): "o", (1, 2): "s"}
NU = (0, .25, .50, .75)
NU_TEXT = (r"$0$", r"$\frac14$", r"$\frac12$", r"$\frac34$")


def extract(name):
    acc = HERE / "accompanying"
    raw = (acc / f"{name}.json").read_bytes()
    sums = dict(reversed(r.split("  ", 1)) for r in (acc / f"{name}.sha256").read_text().splitlines())
    if hashlib.sha256(raw).hexdigest() != sums[f"{name}.json"]:
        raise ValueError(f"changed extract: {name}.json")
    return json.loads(raw)["rows"]


def offsets(case):
    return (ARMS.index(case["arm"]) - 1) * .033 + (GEOM.index(tuple(case["shape"])) - .5) * .014


def point(ax, x, y, case, hollow=False, alpha=1, size=4.2):
    c = COLOR[case["arm"]]
    ax.plot(x, y, marker=MARKER[tuple(case["shape"])], color=c, mfc="white" if hollow else c,
            mew=0.9, ls="", ms=size, alpha=alpha)


def arm_legend(fig, extra=(), y=1.0):
    handles = [Line2D([], [], color=COLOR[a], marker="o", lw=0, ms=4.2, label=a) for a in ARMS]
    handles += [Line2D([], [], color=fs.INK, marker=MARKER[g], lw=0, ms=4.2, label=f"${g[0]}\\times{g[1]}$")
                for g in GEOM]
    fig.legend(handles=handles + list(extra), loc="upper center", bbox_to_anchor=(0.5, y),
               ncol=len(handles) + len(extra), columnspacing=1.2, handletextpad=0.35)


def filling_axis(ax, xlim):
    ax.set_xlim(*xlim)
    ax.set_xticks(NU, NU_TEXT)
    ax.tick_params(axis="x", which="minor", bottom=False, top=False)


def weight():
    rows = extract("F2")
    fig, axs = plt.subplots(1, 2, figsize=(fs.SUPPWIDTH, 2.55))
    fig.subplots_adjust(left=0.085, right=0.985, bottom=0.17, top=0.83, wspace=0.27)
    for v in rows:
        x = v["nu"] + offsets(v)
        point(axs[0], x, v["total_per_site"], v, hollow=True, alpha=.8)
        point(axs[0], x, v["weight_per_site"], v)
        point(axs[1], x, v["fraction"], v)
    for ax, lab in zip(axs, ("weight per site", "fraction of available weight")):
        ax.axvline(.625, lw=.6, c=fs.GREY, ls=(0, (3, 2)))
        for x, txt in ((.25, "addition"), (.75, "removal")):
            ax.text(x, .1, txt, transform=ax.get_xaxis_transform(), ha="center", fontsize=8, style="italic")
        ax.set_yscale("log")
        ax.set_ylim(3e-8, 2)
        filling_axis(ax, (-.09, .84))
        ax.set(xlabel=r"spinful-band filling $\nu=N_e/(2L)$", ylabel=lab)
    axs[0].text(.03, .035, "open: total\\quad filled: window", transform=axs[0].transAxes, fontsize=7.5)
    for ax, k in zip(axs, "ab"):
        fs.panel_title(ax, k)
    arm_legend(fig)
    fs.save(fig, HERE / "fig_supp_weight.pdf")


def group():
    rows = extract("F3")
    fig, axs = plt.subplots(1, 2, figsize=(fs.SUPPWIDTH, 2.45))
    fig.subplots_adjust(left=0.085, right=0.985, bottom=0.17, top=0.92, wspace=0.27)
    styles = {("quarter", "plus"): (fs.BLUE, "o", "-"), ("quarter", "minus"): (fs.GREEN, "v", "--"),
              ("half", "plus"): (fs.ORANGE, "^", "-."), ("half", "minus"): (fs.PURPLE, "s", ":")}
    for (f, k), (color, marker, ls) in styles.items():
        data = [v for v in rows if (v["filling"], v["channel"]) == (f, k)]
        dx = (0.012 if k == "minus" else -.012) if f == "half" else 0.
        x = [v["U_over_Ustar"] + dx for v in data]
        for ax, key in zip(axs, ("group_fraction", "group_per_site")):
            y = [v[key] if v["log_status"] == "plotted" else np.nan for v in data]
            ax.plot(x, y, ls=ls, color=color, marker=marker, ms=4.2, lw=1.0, mew=0.9,
                    mfc="white" if k == "minus" else color,
                    label=f"{f} {'addition' if k == 'plus' else 'removal'}")
    for ax, lab, lim in zip(axs, (r"$X=1$ fraction of available weight", r"$X=1$ weight per site"),
                            (1e-9, 1e-13)):
        ax.set_yscale("log")
        ax.set_ylim(lim, 3)
        ax.set_xlim(.94, 2.06)
        ax.set_xticks([1, 1.5, 2], ["1", "1.5", "2"])
        ax.tick_params(axis="x", which="minor", bottom=False, top=False)
        ax.set(xlabel=r"interaction $U/U_*$", ylabel=lab)
        ax.text(1.025, 2.2 * lim, r"$U_*$: no log point", fontsize=7.5)
    axs[1].legend(loc="center left", fontsize=7.5)
    for ax, k in zip(axs, "ab"):
        fs.panel_title(ax, k)
    fs.save(fig, HERE / "fig_supp_group.pdf")


def coherence():
    rows = extract("F4")
    keys = ("lambda_max", "lambda_max_over_trace", "offdiagonal_frobenius_squared")
    labels = (r"$\lambda_{\max}(P)$", r"$\lambda_{\max}(P)/\mathrm{Tr}\,P$", r"$\sum_{i\ne j}|P_{ij}|^2$")
    fig, axs = plt.subplots(1, 3, figsize=(fs.SUPPWIDTH, 2.35))
    fig.subplots_adjust(left=0.075, right=0.99, bottom=0.18, top=0.83, wspace=0.42)
    for ax, key, lab in zip(axs, keys, labels):
        for y in sorted(rows, key=lambda z: z["U_eV"]):
            if y[key] is not None:
                free = y["U_eV"] == 0
                point(ax, y["nu"] + offsets(y) + (-.003 if free else .003), y[key], y, hollow=free, size=3.8)
        filling_axis(ax, (-.075, .825))
        ax.set(xlabel=r"filling $\nu$", ylabel=lab)
        if key != keys[1]:
            ax.set_yscale("symlog", linthresh=1e-4)
            ax.tick_params(axis="y", which="minor", left=False, right=False)
        else:
            ax.set_ylim(0, .6)
            ax.text(.04, .05, "vacuum undefined", transform=ax.transAxes, fontsize=7.5, style="italic")
    axs[0].set_ylim(-1.5e-5, 1.5)
    axs[2].set_ylim(-1.5e-5, .8)
    for ax, k in zip(axs, "abc"):
        fs.panel_title(ax, k)
    extra = [Line2D([], [], marker="o", lw=0, color=fs.INK, mfc="white", ms=4, label=r"$U=0$"),
             Line2D([], [], marker="o", lw=0, color=fs.INK, ms=4, label=r"$U=U_*$")]
    arm_legend(fig, extra)
    fs.save(fig, HERE / "fig_supp_coherence.pdf")


if __name__ == "__main__":
    weight()
    group()
    coherence()
