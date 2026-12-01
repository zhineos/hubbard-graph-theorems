#!/usr/bin/env python3
"""Figure A: analytical filling/spin coefficients, not a material prediction."""

import argparse
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np


def plot(path):
    x = np.linspace(0,1,501)
    fig, axes = plt.subplots(1,2,figsize=(9,3.8),layout="constrained")
    for p,col in ((0,"#146d84"),(.5,"#a95b17"),(1,"#665085")):
        a = x*(1-x)*(1-x*(3+p*p)/2)
        b = -x*x*(1-x)*(1-p*p)
        for ax,y in zip(axes,(a,b),strict=True):
            ax.plot(x,y,label=f"|p| = {p:g}",color=col)
    nsite = 12
    n = np.arange(0,nsite+1,2)
    denom = nsite*(nsite-1)*(nsite-2)
    a = n*(nsite-n)*(nsite-1.5*n)/denom
    b = -n*n*(nsite-n)/denom
    for ax,y in zip(axes,(a,b),strict=True):
        ax.plot(n/nsite,y,"o",mec="#146d84",mfc="white",ms=4,
                label="balanced, N = 12")
        ax.axhline(0,color=".45",lw=.8)
        ax.set(xlabel=r"Projected filling $\rho=n/N$",xlim=(0,1))
        ax.grid(alpha=.2)
    axes[0].axvline(2/3,color=".55",ls=":",lw=.8)
    axes[0].set(title="A1 | Projected third moment",ylabel=r"Coefficient of $C_3$")
    axes[1].set(title="A2 | Leading variance correction",ylabel=r"Coefficient of $C_3/U$")
    axes[0].legend(fontsize=8)
    fig.suptitle(r"Universal triangle coefficients; lines are large-$N$ limits")
    fig.savefig(path,dpi=170)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("out",type=Path)
    args = parser.parse_args()
    if args.out.exists():
        parser.error("Use a fresh output file")
    plot(args.out)
