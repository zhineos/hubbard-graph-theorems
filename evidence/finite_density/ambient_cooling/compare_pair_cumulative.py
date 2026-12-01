"""Read stored Gram matrices: cumulative traces and explicit window sensitivity."""

import argparse
from hashlib import sha256
import json
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D
from matplotlib.patches import Patch
import numpy as np


COLORS = {"nominal":"#17647d","raw":"#af482b","matched":"#735691"}


def load(base):
    report = json.loads(base.with_suffix(".json").read_text())
    npz = base.with_suffix(".npz")
    if sha256(npz.read_bytes()).hexdigest()!=report["spectra_sha256"]:
        raise ValueError("Changed spectral NPZ")
    menu = {}
    with np.load(npz,allow_pickle=False) as inventory:
        for row in report["cases"]:
            for ch in row["channels"]:
                if "final_ground_cost_eV" not in ch:
                    raise ValueError("Need final-sector ground cost")
                a = ch["array_key"]
                e = inventory[a+"_eV"] - ch["final_ground_cost_eV"]
                g = inventory[a+"_gram"]
                w = g.trace(axis1=1,axis2=2)
                if (np.min(w)<-1e-12 or not all(np.isfinite(t).all() for t in (e,w))
                        or abs(w.sum()-ch["total_donor_trace"])>1e-9):
                    raise ValueError("Spectral trace failed")
                key = (tuple(row["shape"]),ch["q"],row["arm"],row["U_eV"],ch["operator"])
                if key in menu:
                    raise ValueError("Duplicate channel")
                menu[key] = e,w,{b["name"]:b["relative_range_eV"] for b in ch["windows"]}
    return report,menu


def window_masks(x,original,ar):
    valid = {k:(x>=lo)&(x<=hi) for k,(lo,hi) in original.items()}
    return {"own":valid[ar],"nominal":valid["nominal"],
            "union":np.logical_or.reduce(list(valid.values())),
            "intersection":np.logical_and.reduce(list(valid.values()))}


def chosen(windows):
    return windows.get("vacuum_transfer",windows["U_relative"])


def reduce(menu):
    out = []
    for shape in ((2,1),(1,2)):
        for u in sorted({k[3] for k in menu}):
            for kind in ("plus","minus"):
                for arm in COLORS:
                    tag = {"shape":shape,"operator":kind,"U_eV":u,"arm":arm,"rows":[]}
                    for q in (0,1):
                        original = {a:chosen(menu[shape,q,a,u,kind][2]) for a in COLORS}
                        e,w,_ = menu[shape,q,arm,u,kind]
                        score = {k:float(w[m].sum()) for k,m in window_masks(e, original,arm).items()}
                        tag["rows"].append({"q":q,"total_absolute":float(w.sum()),"windows":original,
                                            "weight_absolute":score})
                    total = sum(t["total_absolute"] for t in tag["rows"])
                    x = {k:sum(t["weight_absolute"][k] for t in tag["rows"])
                         for k in tag["rows"][0]["weight_absolute"]}
                    tag["ground_availability_per_site"] = total/8
                    tag["results"] = {k:{"absolute_per_site":v/8,
                                         "fraction_of_availability":v/total if total>1e-10 else None}
                                      for k,v in x.items()}
                    out.append(tag)
    return out


def plot(menu,kind,stage,out):
    u = max(k[3] for k in menu)
    fig,axs = plt.subplots(4,2,figsize=(10,9),layout="constrained")
    for row,(shape,q) in enumerate(((s,q) for s in ((2,1),(1,2)) for q in (0,1))):
        d = {a:menu[shape,q,a,u,kind] for a in COLORS}
        high = max(e[-1] for e,_,_ in d.values())+.15
        for ax in axs[row]:
            ax.set(xlim=(0,high))
            ax.grid(alpha=.18)
        for a,color in COLORS.items():
            e,w,win = d[a]
            energy = np.r_[0.,np.maximum(e,0.),high]
            absw = np.r_[0.,np.cumsum(w),w.sum()]
            for col,ax in enumerate(axs[row]):
                if col==1 and w.sum()<=1e-10:
                    continue
                y = absw if col==0 else absw/w.sum()
                ax.step(energy,y,where="post",color=color,lw=1.3)
                ax.axvspan(*chosen(win),color=color,alpha=.075,zorder=0)
                if a=="nominal":
                    for x in chosen(win):
                        ax.axvline(x,color=color,ls=":",lw=.8)
        axs[row,0].text(.025,.77,f"{shape[0]} × {shape[1]}, q={'π' if q else '0'}",
                         transform=axs[row,0].transAxes,fontsize=8)
        axs[row,0].set(ylabel=r"$\sum_\alpha$ absolute weight")
        axs[row,1].set(ylabel="Fraction of full donor trace",ylim=(-.025,1.025))
    axs[0,0].set_title("Cumulative absolute")
    axs[0,1].set_title("Cumulative normalized within each momentum")
    handles = [Line2D([0],[0],color=c,label=a) for a,c in COLORS.items()]
    ref = "U-centered diagnostic" if stage=="quarter" and kind=="minus" else "Each arm’s vacuum-addition window"
    handles.append(Patch(color=".65",alpha=.25,label=ref))
    axs[0,1].legend(handles=handles,fontsize=7,loc="lower right")
    for ax in axs[-1]:
        ax.set_xlabel("Final-sector excitation energy (eV)")
    fig.suptitle(f"{stage.capitalize()} filling: pair {'addition' if kind=='plus' else 'removal'} "
                 f"at U={u:.3f} eV\nDiscrete cumulative donor traces; dotted lines: common nominal window")
    fig.savefig(out,dpi=160)
    plt.close(fig)


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("input",type=Path)
    p.add_argument("--out",required=True,type=Path)
    args = p.parse_args()
    report,menu = load(args.input)
    result = {"scope":"Exploratory window sensitivity; original scores are not modified",
              "spectra_sha256":report["spectra_sha256"],"cases":reduce(menu)}
    args.out.mkdir(parents=True,exist_ok=False)
    (args.out/"window_reduction.json").write_text(json.dumps(result,indent=2,allow_nan=False)+"\n")
    for k in ("plus","minus"):
        plot(menu,k,report["stage"],args.out/f"cumulative_{k}.png")


if __name__=="__main__":
    main()
