#!/usr/bin/env python3
"""Fig. 1(d,e) of Weighted Triangle Identities: large-N filling coefficients of the two triangle traces.

  c_3(rho, p) = rho (1 - rho) [1 - (3 + p^2) rho / 2]   (projected cubic moment)
  c_V(rho, p) = rho^2 (1 - rho) (1 - p^2) / 2           (virtual cross trace)

Closed forms of Theorems 1-2 at N -> infinity; no data input. Typeset with the
manuscript fonts through ../../figstyle.py (pgf backend, pdflatex).

Usage, from papers/I: python3 -B figures/plot_filling.py   (writes figures/fig_filling.pdf)
"""
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[2]))
import figstyle as fs  # noqa: E402

fs.use()
import matplotlib.pyplot as plt  # noqa: E402
import numpy as np  # noqa: E402


def main():
    fig, (ax, bx) = plt.subplots(1, 2, figsize=(fs.TEXTWIDTH, 2.3),
                                 gridspec_kw={"width_ratios": [1.0, 1.0], "wspace": 0.24})
    fig.subplots_adjust(left=0.065, right=0.985, bottom=0.17, top=0.97)

    # (d) sign of c_3 in the (rho, |p|) plane
    p = np.linspace(0.0, 1.0, 401)
    rho0 = 2.0 / (3.0 + p ** 2)
    ax.fill_betweenx(p, 0.0, rho0, color=fs.shade(fs.BLUE, 0.16), lw=0)
    ax.fill_betweenx(p, rho0, 1.0, color=fs.shade(fs.VERMILLION, 0.16), lw=0)
    ax.plot(rho0, p, color=fs.INK, lw=1.1)
    ax.plot([2 / 3], [0.0], "o", color=fs.INK, ms=4.2, clip_on=False, zorder=5)
    ax.annotate(r"$\rho=2/3$", xy=(2 / 3, 0.0), xytext=(0.715, 0.10), fontsize=8,
                arrowprops={"arrowstyle": "-", "color": fs.INK, "lw": 0.5, "shrinkB": 2.5})
    ax.text(0.30, 0.45, r"relay dominates" "\n" r"$c_3>0$", color=fs.BLUE, ha="center", va="center")
    ax.text(0.85, 0.45, r"exchange" "\n" r"$c_3<0$", color=fs.VERMILLION, ha="center", va="center")
    ax.annotate(r"$c_3=0$:\ $\rho=2/(3+p^2)$", xy=(2 / (3 + 0.88 ** 2), 0.88), xytext=(0.06, 0.88),
                fontsize=8, va="center", arrowprops={"arrowstyle": "-", "color": fs.INK, "lw": 0.5, "shrinkB": 1.5})
    ax.set(xlim=(0, 1), ylim=(0, 1), xlabel=r"projected density $\rho=n/N$",
           ylabel=r"polarization $|p|=|a-b|/n$")
    fs.panel_label(ax, "d")

    # (e) virtual cross coefficient c_V
    rho = np.linspace(0.0, 1.0, 401)
    for pv, f, ls in ((0.0, 1.0, "-"), (0.5, 0.7, "--"), (0.8, 0.45, (0, (1, 1.4)))):
        bx.plot(rho, rho ** 2 * (1 - rho) * (1 - pv ** 2) / 2, ls=ls, color=fs.shade(fs.GREEN, f),
                label=rf"$|p|={pv:g}$")
    bx.axvline(2 / 3, color=fs.GREY, lw=0.6, ls=(0, (3, 2)))
    bx.text(0.685, 0.004, r"$\rho=2/3$", color=fs.GREY, fontsize=8, ha="left", va="bottom")
    bx.set(xlim=(0, 1), ylim=(0, 0.08), xlabel=r"projected density $\rho=n/N$",
           ylabel=r"virtual coefficient $c_V$")
    bx.legend(loc="upper left", bbox_to_anchor=(0.06, 0.88))
    fs.panel_label(bx, "e")
    fs.save(fig, Path(__file__).resolve().parent / "fig_filling.pdf")


if __name__ == "__main__":
    main()
