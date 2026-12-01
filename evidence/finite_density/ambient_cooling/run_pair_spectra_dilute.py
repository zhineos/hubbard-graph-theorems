"""Staged dilute/quarter spectral comparison, using the sealed eight-site solver."""

import argparse
from hashlib import sha256
import json
from pathlib import Path
import signal

import numpy as np
from threadpoolctl import threadpool_limits

from ambient_cooling import run_eight_donor_pair_spectra as ed


ROOT = ed.ROOT
LOCK = ed.DIR/"pair_spectra_dilute_registration.sha256"
ARMS = ("nominal","raw","matched")
SHAPES = ((2,1),(1,2))


def sha(path):
    return sha256(path.read_bytes()).hexdigest()


def model_info():
    for line in LOCK.read_text().splitlines():
        digest,path = line.split("  ",1)
        ed.require(sha(ROOT/path)==digest,f"Changed input: {path}")
    return json.loads((ROOT/"manuscript/latex/frozen_model.json").read_text())


def ground(s):
    levels = np.sort(np.concatenate([e for e,_ in s.blocks]))
    e0 = float(levels[0])
    rank = int(np.count_nonzero(levels <= e0+ed.TOL))
    ed.require(rank==len(levels) or levels[rank]-e0>1e-8,"Unresolved ground projector")
    d = sum(float(np.sum(s.doublons[:,None]*(s.E[k]@v[:,e<=e0+ed.TOL])**2))
            for k,(e,v) in enumerate(s.blocks))/rank
    return e0,rank,d


def momentum_upper(s):
    e0,_,_ = ground(s)
    out = {}
    for k,(e,v) in enumerate(s.blocks):
        top = e[-4:]
        gap = float(top[0]-e[-5])
        d = float(np.sum(s.doublons[:,None]*(s.E[k]@v[:,-4:])**2)/4)
        ed.require(gap>1e-8 and d>.5,"Vacuum upper block unqualified")
        out[str(k)] = {"relative_edges_eV":[float(top[0]-e0),float(top[-1]-e0)],
                       "gap_to_lower_eV":gap,"mean_contact":d}
    return out


def get_sticks(a,b,q,kind,ground_a,ground_b,win):
    e0,rank,_ = ground_a
    target,b_rank,target_d = ground_b
    offset = target-e0
    if kind=="plus":
        ops = [ed.pair_addition(a,b,q,i) for i in range(4)]
    else:
        ops = [ed.pair_addition(b,a,q,i).T for i in range(4)]
    data,e,g = ed.spectrum(a,b,ops,q,e0,rank,[(lo+offset,hi+offset) for lo,hi in win.values()])
    t = np.trace(g,axis1=1,axis2=2)
    delta = e-offset
    for row,name,(lo,hi) in zip(data["windows"],win,win.values(),strict=True):
        ids = (delta>=lo)&(delta<=hi)
        x = float(t[ids].sum())
        bright = ids & (t>1e-8)
        row.update({"name":name,"relative_range_eV":[lo,hi],"donor_trace":x,
                    "visible_relative_span_eV": [float(delta[bright].min()),float(delta[bright].max())]
                      if bright.any() else None,
                    "relative_centroid_eV":float(t[ids]@delta[ids]/x) if x>1e-10 else None,
                    "uniform_filtered_excess_doublons":row["filtered_doublons"]-target_d
                      if row["filtered_doublons"] is not None else None})
    data.update({"q":q,"operator":kind,"total_donor_trace":float(t.sum()),
                 "final_ground_cost_eV":offset,"final_ground_rank":b_rank,
                 "final_ground_doublons":target_d})
    return data,e,g


def availability(n, d, channels):
    probs = {"plus":(ed.M-2*n+d)/ed.M, "minus":d/ed.M}
    out = {}
    for direction,w in probs.items():
        rows = [r for r in channels if r["operator"]==direction]
        if not rows:
            ed.require(w==0,"Cannot omit nonzero removal")
            out[direction] = {"total_per_site":0.,"windows":{}}
            continue
        t = sum(r["total_donor_trace"] for r in rows)/ed.M
        ed.require(ed.close(w,t,2e-9),"Pair availability sum rule")
        scores = {}
        for name in (x["name"] for x in rows[0]["windows"]):
            weight = sum(next(x["donor_trace"] for x in r["windows"] if x["name"]==name)
                         for r in rows)/ed.M
            scores[name] = {"per_site":weight,"fraction_of_availability":weight/w if w>ed.TOL else None}
        out[direction] = {"total_per_site":t,"ground_availability":w,"windows":scores}
    return out


def run(stage,vacuum):
    model = model_info()
    u0,w = model["U_eV"],model["W_nominal_eV"]
    report = {"stage":stage,"scope":"Finite model spectra, no survival verdict",
              "registration_sha256":sha(LOCK),"cases":[]}
    arrays,anchors = {},{}
    if stage=="quarter":
        vp = vacuum.with_suffix(".json")
        va = json.loads(vp.read_text())
        ed.require(va["registration_sha256"]==sha(LOCK) and va["stage"]=="vacuum"
                   and va["spectra_sha256"]==sha(vacuum.with_suffix(".npz"))
                   and len(va["cases"])==12,"Vacuum prerequisite failed")
        anchors = va["vacuum_upper"]
        report["vacuum_summary_sha256"] = sha(vp)
    for shape in SHAPES:
        for arm in ARMS:
            tag = f"{shape[0]}x{shape[1]}_{arm}"
            h = ed.r.from_frozen(model,shape,arm)
            # Solve the interacting vacuum first, to freeze its own arm's reference
            # before any evaluation of the free window or quarter-filled cases.
            for u in (u0,0.):
                n = 0 if stage=="vacuum" else 2
                a,b = ed.Sector(h,u,n),ed.Sector(h,u,n+1)
                f = ed.Sector(h,u,n-1) if n else None
                if n:
                    ed.check_holes(h,u,[f,a,b])
                    f.solve()
                a.solve()
                b.solve()
                if not u:
                    free = np.linalg.eigvalsh(h)
                    for s in (a,b,f):
                        if s is not None:
                            ed.require(ed.close(ground(s)[0],2*sum(free[:s.n])),
                                       "Free Slater sector energy")
                if not n:
                    target = np.kron(h,np.eye(ed.M)) + np.kron(np.eye(ed.M),h)
                    target += u*np.diag(np.eye(ed.M).ravel())
                    exact = np.linalg.eigvalsh(target)
                    ed.require(ed.close(b.H.toarray(),target,1e-12) and
                               ed.close(np.sort(np.concatenate([e for e,_ in b.blocks])),exact),
                               "Independent vacuum check")
                    if u:
                        anchors[tag] = momentum_upper(b)
                ga = ground(a)
                channels = []
                dirs = (("plus",b),("minus",f)) if f is not None else (("plus",b),)
                for kind,s in dirs:
                    gs = ground(s)
                    for q in (0,1):
                        win = {"U_relative":(u0-w/2,u0+w/2)}
                        if kind=="plus":
                            low,high = anchors[tag][str(q)]["relative_edges_eV"]
                            win["vacuum_transfer"] = (low-w/4,high+w/4)
                        row,e,g = get_sticks(a,s,q,kind,ga,gs,win)
                        key = f"case{len(report['cases'])}_q{q}_{kind}"
                        arrays[key+"_eV"],arrays[key+"_gram"] = e,g
                        channels.append({"array_key":key,**row})
                report["cases"].append({"tag":tag,"shape":shape,"arm":arm,"U_eV":u,"initial_rank":ga[1],
                                        "channels":channels,"aggregate":availability(n,ga[2],channels)})
                print(stage,tag,u,flush=True)
    if stage=="vacuum":
        ed.require(len(anchors)==6,"Incomplete vacuum gate")
        report["vacuum_upper"] = anchors
    return report,arrays


def main():
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("stage",choices=["vacuum","quarter"])
    ap.add_argument("--vacuum",type=Path)
    ap.add_argument("--out",type=Path,required=True)
    a = ap.parse_args()
    if (a.stage=="quarter") != (a.vacuum is not None):
        ap.error("Provide --vacuum only in stage quarter")
    jp,apath = (a.out.with_suffix(x) for x in (".json",".npz"))
    ed.require(not jp.exists() and not apath.exists(),"Provide fresh paths")

    def expire(_sig,_frame):
        raise TimeoutError("Registered 90-second staging cap")

    signal.signal(signal.SIGALRM,expire)
    signal.alarm(90)
    try:
        with threadpool_limits(limits=1):
            result,arrays = run(a.stage,a.vacuum)
        with apath.open("xb") as f:
            np.savez_compressed(f,**arrays)
        result["spectra_sha256"] = sha(apath)
        with jp.open("x") as f:
            json.dump(result,f,indent=2,allow_nan=False)
            f.write("\n")
    finally:
        signal.alarm(0)


if __name__=="__main__":
    main()
