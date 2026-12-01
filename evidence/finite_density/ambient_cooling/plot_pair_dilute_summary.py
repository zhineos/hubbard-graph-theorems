"""Plot absolute and availability-normalized weights from the read-only reduction."""

import argparse
import json
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("summary",type=Path)
    p.add_argument("out",type=Path)
    a = p.parse_args()
    if a.out.exists():
        p.error("Use a fresh figure path")
    x = json.loads(a.summary.read_text())["stages"]
    fig,axs = plt.subplots(2,2,figsize=(9,6),layout="constrained")
    names = ("nominal","raw","matched")
    for j,shape in enumerate(((2,1),(1,2))):
        cases = {s["filling"]:{r["arm"]:r for r in s["cases"]
                 if tuple(r["shape"])==shape and r["U_eV"]>0} for s in x}
        loc = np.arange(3)
        def w(fill,kind,window,key):
            return np.array([cases[fill][k]["availability"][kind]["windows"][window][key]
                             for k in names])
        axs[0,j].bar(loc-.23,100*w(0,"plus","vacuum_transfer","fraction_of_availability"),
                     width=.22,label="Vacuum donor trace",color="#43717e")
        axs[0,j].bar(loc,100*w(.25,"plus","vacuum_transfer","fraction_of_availability"),
                     width=.22,label="Quarter donor trace",color="#c57937")
        axs[0,j].bar(loc+.23,100*w(.25,"plus","vacuum_transfer","uniform_fraction_of_q_sum"),
                     width=.22,label="Quarter uniform probe",color="#6b5694")
        axs[0,j].set(title=f"{shape[0]} × {shape[1]} torus",ylim=(0,106),
                     ylabel="Addition weight in window (%)")
        axs[1,j].bar(loc,w(.25,"plus","vacuum_transfer","per_site"),
                     width=.42,color="#c57937")
        axs[1,j].set(ylim=(0,.155),ylabel="Quarter: absolute weight per site")
        for ax in axs[:,j]:
            ax.set(xticks=loc,xticklabels=names)
            ax.grid(axis="y",alpha=.25)
    axs[0,1].legend(fontsize=8)
    fig.suptitle("Vacuum-window transfer to quarter filling • interacting eight-donor model\n"
                 "Window alignment at the final-sector ground; no broadening or branch assignment")
    fig.savefig(a.out,dpi=165)


if __name__=="__main__":
    main()
