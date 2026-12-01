"""Registered half-filled follow-up using the sealed vacuum anchors."""

import argparse
import json
from pathlib import Path
import signal
from time import perf_counter

import numpy as np
from threadpoolctl import threadpool_limits

from ambient_cooling import run_pair_spectra_dilute as d
from ambient_cooling.reduce_pair_gram_context import equal_time


ed = d.ed
LOCK = ed.DIR/"pair_spectra_half_registration.sha256"
VAC = ed.DIR/"pair_spectra_vacuum_20261128"


def run():
    for line in LOCK.read_text().splitlines():
        digest,path = line.split("  ",1)
        ed.require(d.sha(ed.ROOT/path)==digest,f"Changed input: {path}")
    model = d.model_info()
    vac = json.loads(VAC.with_suffix(".json").read_text())
    ed.require(vac["spectra_sha256"]==d.sha(VAC.with_suffix(".npz"))
               and vac["registration_sha256"]==d.sha(d.LOCK),"Vacuum provenance")
    anchors = vac["vacuum_upper"]
    u0,w = model["U_eV"],model["W_nominal_eV"]
    output = {"scope":"Half-filled finite model spectra; no thermodynamic conclusion",
              "stage":"half","registration_sha256":d.sha(LOCK),"cases":[]}
    arrays = {}
    for shape in d.SHAPES:
        geom = f"{shape[0]}x{shape[1]}"
        for arm in d.ARMS:
            h = ed.r.from_frozen(model,shape,arm)
            for u in (0.,u0):
                started = perf_counter()
                lo,mid,hi = group = [ed.Sector(h,u,n) for n in (3,4,5)]
                ed.check_holes(h,u,group)
                for s in group:
                    s.solve()
                gl,gm,gh = map(d.ground,group)
                if u==0.:
                    levels = np.linalg.eigvalsh(h)
                    for s,g in zip(group,(gl,gm,gh),strict=True):
                        ed.require(ed.close(g[0],2*sum(levels[:s.n])),"Free Slater sector energy")
                rows,removal = [],{}
                for kind,t,g in (("plus",hi,gh),("minus",lo,gl)):
                    for q in (0,1):
                        win = {"U_relative":(u0-w/2,u0+w/2)}
                        for name,key in (("vacuum_transfer",arm),("nominal_window","nominal")):
                            a,b = anchors[f"{geom}_{key}"][str(q)]["relative_edges_eV"]
                            win[name] = (a-w/4,b+w/4)
                        row,e,m = d.get_sticks(mid,t,q,kind,gm,g,win)
                        key = f"case{len(output['cases'])}_q{q}_{kind}"
                        arrays[key+"_eV"],arrays[key+"_gram"] = e,m
                        cumulative = np.cumsum(np.trace(m,axis1=1,axis2=2))
                        arrays[key+"_cum_abs"] = cumulative
                        if cumulative[-1]>ed.TOL:
                            arrays[key+"_cum_relative"] = cumulative/cumulative[-1]
                        if kind=="minus":
                            removal[q] = m.sum(axis=0)
                        rows.append({"array_key":key,**row})
                pair = equal_time(removal)
                ed.require(ed.close(pair["trace"],gm[2],2e-9),"Equal-time pair trace")
                output["cases"].append({"shape":shape,"arm":arm,"U_eV":u,"initial_rank":gm[1],
                                        "channels":rows,"aggregate":d.availability(4,gm[2],rows),
                                        "pair_matrix":pair,"seconds":perf_counter()-started})
                print(geom,arm,u,f"{output['cases'][-1]['seconds']:.2f} s",flush=True)
    return output,arrays


def main():
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--out",required=True,type=Path)
    p = ap.parse_args().out
    jp,apath = (p.with_suffix(ext) for ext in (".json",".npz"))
    ed.require(not jp.exists() and not apath.exists(),"Provide fresh output files")

    def expired(_sig,_frame):
        raise TimeoutError("Registered 180-second local half-filling limit")

    signal.signal(signal.SIGALRM,expired)
    signal.alarm(180)
    try:
        with threadpool_limits(limits=1):
            result,arrays = run()
        with apath.open("xb") as f:
            np.savez_compressed(f,**arrays)
        result["spectra_sha256"] = d.sha(apath)
        with jp.open("x") as f:
            json.dump(result,f,indent=2,allow_nan=False)
            f.write("\n")
    finally:
        signal.alarm(0)


if __name__=="__main__":
    main()
