"""Render the saved eight-donor absolute spectral sticks, without solving."""

import argparse
from hashlib import sha256
import json
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D
import numpy as np


COLORS = {"nominal":"#166986","raw":"#bb4424","matched":"#796699"}


def main():
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("base",type=Path)
    ap.add_argument("out",type=Path)
    args = ap.parse_args()
    if args.out.exists():
        ap.error("Provide a fresh figure path")
    x = json.loads(args.base.with_suffix(".json").read_text())
    npz = args.base.with_suffix(".npz")
    if sha256(npz.read_bytes()).hexdigest()!=x["spectra_sha256"]:
        ap.error("Array archive digest mismatch")
    cut = 1e-5
    fig,axs = plt.subplots(4,2,figsize=(9,9),layout="constrained",sharex="col",sharey=True)
    with np.load(npz,allow_pickle=False) as arrays:
        for case in x["cases"]:
            if case["U_eV"]==0:
                continue
            axis = "a" if case["shape"]==[2,1] else "c"
            for row in case["channels"]:
                key = row["array_key"]
                q = row["q_index"]
                col = int(row["operator"]=="minus")
                ax = axs[(0 if axis=="a" else 2)+q,col]
                energies = arrays[key+"_eV"]
                w = arrays[key+"_gram"].sum(axis=(1,2))/4
                mask = w>=cut
                ax.vlines(energies[mask],cut,w[mask],color=COLORS[case["arm"]],alpha=.8,lw=1.1)
                if case["arm"]=="nominal":
                    for j,window in enumerate(row["windows"]):
                        ax.axvspan(*window["energy_range_eV"],color=".4",alpha=(.09,.17)[j],zorder=0)
                    if col==0:
                        ax.text(.04,.80,f"{axis} doubled, q = {'π' if q else '0'}",
                                transform=ax.transAxes,fontsize=9)
                ax.set(yscale="log",ylim=(cut,.35))
                ax.grid(axis="y",alpha=.17)
    axs[0,0].set(title="Onsite pair addition")
    axs[0,1].set(title="Onsite pair removal")
    axs[-1,0].set(xlabel=r"$E_m^{N+2}-E_0^N$ (eV)",xlim=(1.6,9.6))
    axs[-1,1].set(xlabel=r"$E_m^{N-2}-E_0^N$ (eV)",xlim=(-5.5,3.3))
    fig.supylabel("Absolute spectral weight per grouped pole")
    axs[0,1].legend(handles=[Line2D([0],[0],color=c,label=k) for k,c in COLORS.items()],
                    loc="upper right",fontsize=8,ncol=3)
    fig.suptitle("B | Eight-donor model, three-quarter electron filling, U = 2.361 eV\n"
                 "No broadening; shaded atomic reference windows; weights below 10⁻⁵ omitted from display")
    fig.savefig(args.out,dpi=160)


if __name__ == "__main__":
    main()
