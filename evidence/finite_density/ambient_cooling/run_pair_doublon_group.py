"""Small atomic-connected projector benchmark, with no spectral windows."""

import argparse
import json
from pathlib import Path
import signal
from time import perf_counter

import numpy as np
from scipy.linalg import eigvalsh
from threadpoolctl import threadpool_limits

from ambient_cooling import run_pair_spectra_dilute as d


ed = d.ed
LOCK = ed.DIR/"pair_doublon_group_registration.sha256"
TOL_GAP = 1e-8


def paths_between(k,diag,u,initial,ends):
    """Return records for a guarded fixed-rank connection from atomic to dressed."""
    a,b = ends
    N = len(initial)
    edges = ([a-1,a] if a else []) + ([b-1,b] if b<N else [])
    ed.require(ed.close(k,k.T), "Kinetic block is not symmetric")
    norm = float(np.max(np.abs(k).sum(axis=1)))+1e-10
    out = {"indices":[int(a),int(b)],"kinetic_row_sum_eV":norm,"checks":[]}
    if not edges:
        return {**out,"qualified":False,"reason":"No exterior separator"}
    points = {}

    def check_gap(x):
        if x not in points:
            if x==0.:
                e = np.sort(u*diag)
            elif x==1.:
                e = initial
            else:
                H = x*k
                H[np.diag_indices_from(H)] += u*diag
                e = eigvalsh(H,subset_by_index=(edges[0],edges[-1]),check_finite=False)
                e = e[np.asarray(edges)-edges[0]]
            if x in (0.,1.):
                e = e[edges]
            gaps = np.asarray(e)[1::2]-np.asarray(e)[::2]
            g = float(np.min(gaps))
            points[x] = g
            out["checks"].append({"lambda":x,"min_gap_eV":g})
        return points[x]

    def certify(left,right,depth):
        g = min(check_gap(left),check_gap(right))
        if g<=TOL_GAP:
            return "Closed or unresolved separating gap"
        if g>norm*(right-left)+TOL_GAP:
            return None
        if depth==4:
            return "Gap remains uncertified at dyadic depth cap"
        mid = (left+right)/2
        return certify(left,mid,depth+1) or certify(mid,right,depth+1)

    failure = certify(0.,1.,0)
    return {**out,"qualified":failure is None,"reason":failure}


def target_blocks(s,u,gs):
    out,projectors = [],{}
    min_d = max(0,2*s.n-ed.M)
    for q,(e,v) in enumerate(s.blocks):
        frame = s.E[q]
        D = np.asarray(frame.multiply(frame).T@s.doublons)
        m = np.rint(D).astype(int)
        ed.require(ed.close(D,m),"Atomic doublon values in translation frame")
        a,b = int(np.count_nonzero(m==min_d)),int(np.count_nonzero(m<=min_d+1))
        if a==b:
            out.append({"q_final":q,"qualified":False,"reason":"Atomic X=1 sector empty"})
            continue
        H = (frame.T @ s.H @ frame).toarray()
        H[np.diag_indices_from(H)] -= u*m
        r = paths_between(H,m,u,e,(a,b))
        r["q_final"] = q
        out.append(r)
        if r["qualified"]:
            proj = v[:,a:b].copy()
            projectors[q] = proj
            r["energy_edges_relative_eV"] = [float(e[a]-gs[0]),float(e[b-1]-gs[0])]
            r["mean_HF_slope_vs_final_ground"] = float(np.sum(m[:,None]*proj**2)/(b-a)-gs[2])
    return out,projectors


def check_moments(fin,q,seeds,ground_energy):
    levels,vectors = fin.blocks[q]
    frame = fin.E[q]
    seeds_flat = seeds.reshape(seeds.shape[0],-1)
    overlaps = (vectors.T@seeds_flat).reshape(seeds.shape)
    relative = levels-ground_energy
    evolved = seeds_flat
    for order in range(3):
        spectral = np.einsum("i,iga,igb->ab",relative**order,overlaps,overlaps)
        direct = np.einsum("iga,igb->ab",seeds,evolved.reshape(seeds.shape))
        ed.require(ed.close(spectral,direct,2e-9),"Window-free donor Gram moments")
        if order < 2:
            evolved = frame.T@(fin.H@(frame@evolved))-ground_energy*evolved


def weight(mid,fin,gm,kind,groups,final_ground_energy):
    trace,uniform,tr_group,un_group = 0.,0.,0.,0.
    covered = []
    for q in (0,1):
        for k,(energies,v) in enumerate(mid.blocks):
            active = v[:,energies<=gm[0]+ed.TOL]
            if active.shape[1]==0:
                continue
            d_q = q^k
            mats = []
            for i in range(4):
                op = (ed.pair_addition(mid,fin,q,i) if kind=="plus"
                      else ed.pair_addition(fin,mid,q,i).T)
                mats.append((fin.E[d_q].T@op@mid.E[k]) @ active)
            seeds = np.stack(mats,axis=2)
            check_moments(fin,d_q,seeds,final_ground_energy)
            coherent = seeds.sum(axis=2)*.5
            dt = float(np.linalg.norm(seeds)**2/gm[1])
            trace += dt
            uniform += float(np.linalg.norm(coherent)**2/gm[1])
            if d_q in groups:
                proj = groups[d_q]
                tr_group += float(np.linalg.norm(proj.T@seeds.reshape(seeds.shape[0],-1))**2/gm[1])
                un_group += float(np.linalg.norm(proj.T@coherent)**2/gm[1])
            elif dt>0.:
                covered.append({"q_transfer":q,"q_final":d_q,"missing_weight":dt})
    return {"total_per_site":trace/8,"group_per_site":None if covered else tr_group/8,
            "group_fraction":None if covered or trace<=ed.TOL else tr_group/trace,
            "uniform_total_q_sum":uniform,"uniform_group_q_sum":None if covered else un_group,
            "missing_group_blocks":covered}


def run():
    for line in LOCK.read_text().splitlines():
        digest,path = line.split("  ",1)
        ed.require(d.sha(ed.ROOT/path)==digest,f"Changed input: {path}")
    model = d.model_info()
    h = ed.r.from_frozen(model,(2,1),"nominal")
    u0 = model["U_eV"]
    rows = []
    for label,n in (("quarter",2),("half",4)):
        prior = json.loads((ed.DIR/f"pair_spectra_{label}_20261128.json").read_text())
        reference = next(c for c in prior["cases"] if c["shape"]==[2,1] and
                         c["arm"]=="nominal" and c["U_eV"]==u0)
        before = {"plus":{}, "minus":{}}
        last = None
        for m in (1.,1.5,2.):
            started = perf_counter()
            u = m*u0
            lo,mid,hi = group = [ed.Sector(h,u,k) for k in (n-1,n,n+1)]
            for x in group:
                x.solve()
            g = d.ground(mid)
            row = {"filling":label,"U_eV":u,"ratio":m,"ground_rank":g[1],"channels":{}}
            for kind,fin in (("plus",hi),("minus",lo)):
                final_ground = d.ground(fin)
                diag,proj = target_blocks(fin,u,final_ground)
                t = weight(mid,fin,g,kind,proj,final_ground[0])
                expect = (ed.M-2*n+g[2] if kind=="plus" else g[2])/ed.M
                ed.require(ed.close(t["total_per_site"],expect),"Onsite availability closure")
                if m==1.:
                    ed.require(ed.close(t["total_per_site"],reference["aggregate"][kind]["total_per_site"],
                                        2e-9),"Mismatch with sealed U* results")
                for r in diag:
                    q = r["q_final"]
                    if q in proj and q in before[kind]:
                        a,b = before[kind][q],proj[q]
                        overlap = np.linalg.norm(a.T@b)**2/a.shape[1]
                        r["overlap_with_previous_U"] = float(overlap)
                        r["previous_U_eV"] = last
                row["channels"][kind] = {**t,"groups":diag}
                before[kind] = proj
            rows.append(row)
            last = u
            print(label,m,"finished",f"{perf_counter()-started:.2f}s",flush=True)
    return {"registration_sha256":d.sha(LOCK), "cases":rows}


def main():
    a = argparse.ArgumentParser(description=__doc__)
    a.add_argument("--out",required=True,type=Path)
    path = a.parse_args().out
    ed.require(not path.exists(),"Fresh path required")
    def expired(_sig,_frame):
        raise TimeoutError("Registered 240-second local limit")
    signal.signal(signal.SIGALRM,expired)
    signal.alarm(240)
    try:
        with threadpool_limits(limits=1):
            record = run()
        with path.open("x") as f:
            json.dump(record,f,indent=2,allow_nan=False)
            f.write("\n")
    finally:
        signal.alarm(0)


if __name__=="__main__":
    main()
