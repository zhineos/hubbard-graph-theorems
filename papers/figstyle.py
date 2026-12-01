"""Shared matplotlib style for the papers in this repository.

Figures are typeset through the pgf backend with pdflatex, so every label uses the
fonts of the manuscript (Libertinus text and math, as loaded by zpreprint.sty). They
are drawn at the exact column or text width of the two-column layout and included
without rescaling. Axes are boxed, with inward major and minor ticks on all sides.

Colours follow the concept figure of arXiv:2611.19929 (Okabe-Ito): connectivity blue,
exchange vermillion, virtual doublon green.

Requires pdflatex on PATH with the libertinus, libertinust1math and stix packages.
"""
import os

import matplotlib as mpl

TEXTWIDTH = 7.10      # inches: zpreprint two-column text width
COLUMNWIDTH = 3.415   # inches: one column
SUPPWIDTH = 6.00      # inches: one-column supplement text width

BLUE, VERMILLION, GREEN = "#0072B2", "#D55E00", "#009E73"
SKY, ORANGE, PURPLE, INK, GREY = "#56B4E9", "#E69F00", "#7B4F9E", "#1A1A1A", "#7F7F7F"
ACCENT = "#1B3A5C"     # zpreprint heading colour

PREAMBLE = "\n".join([r"\usepackage[T1]{fontenc}", r"\usepackage{libertinus}",
                      r"\usepackage{libertinust1math}", r"\usepackage{xcolor}"])


def use():
    """Select the pgf backend and the house style. Call before creating figures."""
    os.environ.setdefault("SOURCE_DATE_EPOCH", "1795906800")
    mpl.use("pgf")
    mpl.rcParams.update({
        "pgf.texsystem": "pdflatex", "pgf.rcfonts": False, "pgf.preamble": PREAMBLE,
        "font.family": "serif", "font.size": 8.5, "axes.labelsize": 9, "axes.titlesize": 9,
        "xtick.labelsize": 8, "ytick.labelsize": 8, "legend.fontsize": 8,
        "axes.linewidth": 0.6, "lines.linewidth": 1.25, "lines.markersize": 4,
        "xtick.direction": "in", "ytick.direction": "in", "xtick.top": True, "ytick.right": True,
        "xtick.minor.visible": True, "ytick.minor.visible": True,
        "xtick.major.size": 3.4, "ytick.major.size": 3.4, "xtick.minor.size": 1.8,
        "ytick.minor.size": 1.8, "xtick.major.width": 0.6, "ytick.major.width": 0.6,
        "xtick.minor.width": 0.45, "ytick.minor.width": 0.45, "xtick.major.pad": 3,
        "ytick.major.pad": 3, "legend.frameon": False, "legend.handlelength": 1.8,
        "axes.labelpad": 2.5, "savefig.dpi": 600, "figure.dpi": 150,
    })


def shade(color, f):
    """Mix a colour with white: f=1 gives the colour, f=0 white."""
    r, g, b = mpl.colors.to_rgb(color)
    return (f * r + 1 - f, f * g + 1 - f, f * b + 1 - f)


def panel_label(ax, letter, x=0.035, y=0.955, **kw):
    ax.text(x, y, rf"\textbf{{({letter})}}", transform=ax.transAxes, ha="left", va="top",
            fontsize=9.5, **kw)


def panel_title(ax, letter):
    """Panel letter above the top-left corner, clear of the data."""
    ax.set_title(rf"\textbf{{({letter})}}", loc="left", fontsize=9.5, pad=3)


def save(fig, path):
    path = str(path)
    fig.savefig(path, metadata={"Creator": "figstyle.py"} if path.endswith(".pdf") else None)
    print(f"wrote {path}")
