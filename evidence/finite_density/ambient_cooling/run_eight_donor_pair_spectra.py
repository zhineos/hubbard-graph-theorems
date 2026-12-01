"""Eight-donor, two-momentum finite-torus ED under a separate registration."""

import argparse
from hashlib import sha256
import json
from pathlib import Path
import signal
from time import perf_counter

import numpy as np
from scipy.linalg import eigh
from scipy.sparse import coo_matrix, diags, eye, kron
from threadpoolctl import threadpool_limits

from ambient_cooling import finite_density_pair_reference as r
from ambient_cooling.run_pairing_ed import basis


DIR = Path(__file__).resolve().parent
ROOT = DIR.parent
LOCK = DIR/"eight_donor_pair_spectra_execution.sha256"
TOL = 1e-10
M = 8


def require(ok, reason):
    if not ok:
        raise ValueError(reason)


def close(a,b,atol=TOL):
    return np.allclose(a,b,atol=atol,rtol=0)


def zero_sparse(a):
    data = a.tocsr().data
    return not data.size or np.max(np.abs(data)) <= 1e-12


def translation(bits):
    mask = 15
    shift, sign = 0, 1
    for i in (0,M):
        a,b = (bits >> i)&mask, (bits >> (i+4))&mask
        shift |= (b | a << 4) << i
        sign *= (-1)**((a.bit_count()*b.bit_count())%2)
    return shift,sign


class Sector:
    def __init__(self,h,u,n):
        self.bits = r.sector(M,n,n)
        self.lookup = {b:i for i,b in enumerate(self.bits)}
        self.n = n
        dim = len(self.bits)
        f = basis(M,n)
        one = f.one_body(h)
        ident = eye(len(f),format="csr")
        self.doublons = np.array([(b&(b>>M)&255).bit_count() for b in self.bits])
        self.H = (kron(one,ident,format="csr")+kron(ident,one,format="csr")
                  +diags(u*self.doublons,format="csr"))
        mapped, sign = zip(*(translation(b) for b in self.bits),strict=True)
        self.partner = np.array([self.lookup[b] for b in mapped])
        self.sign = np.array(sign)
        self.T = coo_matrix((self.sign,(self.partner,np.arange(dim))),shape=(dim,dim)).tocsr()
        require(zero_sparse(self.H-self.H.T) and zero_sparse(self.T@self.H-self.H@self.T),
                "Hermiticity or translation invariance")
        self.E = []
        for k in range(2):
            parity = (-1)**k
            row, col, data, j = [], [], [], 0
            for i,(other,s) in enumerate(zip(self.partner,self.sign,strict=True)):
                if other>i:
                    row.extend([i,other]); col.extend([j,j])
                    data.extend([1/np.sqrt(2),parity*s/np.sqrt(2)]); j+=1
                elif other==i and s==parity:
                    row.append(i); col.append(j); data.append(1.); j+=1
            e = coo_matrix((data,(row,col)),shape=(dim,j)).tocsr()
            require(zero_sparse(self.T@e-parity*e) and zero_sparse(e.T@e-eye(j)),
                    "Wrong fermionic momentum frame")
            self.E.append(e)
        require(sum(e.shape[1] for e in self.E)==dim,"Incomplete momentum frames")

    def solve(self):
        self.blocks = []
        for e in self.E:
            h = (e.T@self.H@e).toarray()
            levels,vectors = eigh(h,check_finite=True)
            if len(levels):
                rms = np.linalg.norm(h@vectors-vectors*levels,axis=0)
                require(rms.max()<TOL,"Block diagonalization residual")
            self.blocks.append((levels,vectors))


def pair_addition(a,b,q,orb):
    p = (-1)**q
    rows,cols,values = [],[],[]
    for j,s in enumerate(a.bits):
        for site,sign in ((orb,1),(orb+4,p)):
            x = r.edit(s,M+site,True)
            if x is not None:
                y = r.edit(x[0],site,True)
                if y is not None:
                    rows.append(b.lookup[y[0]]); cols.append(j); values.append(x[1]*y[1]*sign/np.sqrt(2))
    out = coo_matrix((values,(rows,cols)),shape=(len(b.bits),len(a.bits))).tocsr()
    require(zero_sparse(b.T@out-p*out@a.T),"Pair momentum sewing")
    return out


def check_holes(h,u,electrons):
    holes = [Sector(-h.T,u,M-s.n) for s in electrons]
    maps = []
    for e,b in zip(electrons,holes,strict=True):
        dim = len(e.bits)
        comp = [b.lookup[((1<<(2*M))-1)^s] for s in e.bits]
        phase = [(-1)**sum(j for j in range(2*M) if s&(1<<j)) for s in e.bits]
        ph = coo_matrix((phase,(comp,np.arange(dim))),shape=(dim,dim)).tocsr()
        bias = 2*np.trace(h)+u*(2*e.n-M)
        require(zero_sparse(ph@e.H-b.H@ph-bias*ph) and zero_sparse(ph@e.T-b.T@ph),
                "Full particle–hole sector map")
        maps.append(ph)
    for i in (0,1):
        a,b = electrons[i:i+2]
        x,y = holes[i:i+2]
        for q in range(2):
            for orb in range(4):
                require(zero_sparse(maps[i+1]@pair_addition(a,b,q,orb)
                        +pair_addition(y,x,q,orb).T@maps[i]),"Particle–hole pair probe")


def spectrum(initial,final,ops,q,e0,rank,windows):
    packed, direct = [], np.zeros((3,4,4))
    dproj = np.zeros((len(windows),2))
    for k,(levels,vectors) in enumerate(initial.blocks):
        g = vectors[:,levels <= e0+TOL]
        if not g.shape[1]:
            continue
        fin = k^q
        e,vec = final.blocks[fin]
        e = e-e0
        seed = np.stack([(final.E[fin].T@op@initial.E[k])@g for op in ops],axis=2)
        full = seed.reshape(len(e),g.shape[1]*4)
        overlap = (vec.T@full).reshape(seed.shape)
        weights = np.einsum("egi,egj->eij",overlap,overlap)/rank
        for power in range(3):
            direct[power] += np.einsum("agi,agj->ij",seed,full.reshape(seed.shape))/rank
            full = (final.E[fin].T@(final.H@(final.E[fin]@full)))-e0*full
        for j,(low,high) in enumerate(windows):
            mask = (e>=low) & (e<=high)
            coeff = overlap[mask].sum(axis=2)*.5
            filtered = final.E[fin]@(vec[:,mask]@coeff)
            dproj[j] += (np.linalg.norm(filtered)**2/rank,
                         np.sum(final.doublons[:,None]*filtered**2)/rank)
        packed.extend(zip(e,weights,strict=True))
    packed.sort(key=lambda pair:pair[0])
    groups, gram = [],[]
    min_boundary = min(abs(e-edge) for e,_ in packed for window in windows for edge in window)
    require(min_boundary>TOL,"Pole too close to a fixed window edge")
    for energy,weight in packed:
        if not groups or energy>groups[-1]+TOL:
            groups.append(energy); gram.append(weight.copy())
        else:
            gram[-1] += weight
    energy,gram = np.asarray(groups),np.asarray(gram)
    moments = np.einsum("je,eab->jab",np.array([np.ones_like(energy),energy,energy**2]),gram)
    require(close(moments,direct,2e-9),"Full spectral-matrix moments")
    uniform = gram.sum(axis=(1,2))/4
    require(uniform.min() >= -TOL,"Negative uniform weight")
    total = float(uniform.sum())
    report = {"total_weight":total,"windows":[],"poles_including_dark":len(energy)}
    for (low,high),(selected,dnumerator) in zip(windows,dproj,strict=True):
        mask = (energy>=low) & (energy<=high)
        require(close(uniform[mask].sum(),selected),"Window filter closure")
        report["windows"].append({"energy_range_eV":[low,high],"weight":float(selected),
                                  "fraction":float(selected/total) if total>TOL else None,
                                  "filtered_doublons":float(dnumerator/selected) if selected>TOL else None})
    return report,energy,gram


def run():
    lock = LOCK.read_bytes()
    for line in lock.decode().splitlines():
        digest,path = line.split("  ",1)
        require(sha256((ROOT/path).read_bytes()).hexdigest()==digest,f"Input changed: {path}")
    model = json.loads((ROOT/"manuscript/latex/frozen_model.json").read_text())
    report = {"scope":"Three-quarter-filled electron finite tori; no material inference",
              "registration_sha256":sha256(lock).hexdigest(),"cases":[]}
    arrays = {}
    for shape in ((2,1),(1,2)):
        for arm in ("nominal","raw","matched"):
            h = r.from_frozen(model,shape,arm)
            for u in (0,model["U_eV"]):
                started = perf_counter()
                lo,mid,hi = electrons = [Sector(h,u,n) for n in (5,6,7)]
                check_holes(h,u,electrons)
                for s in electrons:
                    s.solve()
                if u == 0:
                    free = np.linalg.eigvalsh(h)
                    for s in electrons:
                        require(close(min(e[0] for e,_ in s.blocks if len(e)),2*sum(free[:s.n])),
                                "Free Slater sector-energy check")
                levels = np.sort(np.concatenate([e for e,_ in mid.blocks]))
                e0 = levels[0]
                rank = int(np.count_nonzero(levels<=e0+TOL))
                require(rank==len(levels) or levels[rank]-e0>1e-8,"Unresolved initial multiplet")
                row = {"shape":shape,"arm":arm,"U_eV":u,"ground_rank":rank,"E0_eV":e0,"channels":[]}
                for q in (0,1):
                    for direction,fin in (("plus",hi),("minus",lo)):
                        ops = [(pair_addition(mid,hi,q,i) if direction=="plus"
                                else pair_addition(lo,mid,q,i).T) for i in range(4)]
                        center = model["U_eV"]*(1 if direction=="plus" else -1)
                        half = model["W_nominal_eV"]/2
                        windows = [(m*center-half,m*center+half) for m in (1,2)]
                        summary,e,w = spectrum(mid,fin,ops,q,e0,rank,windows)
                        key = f"case{len(report['cases'])}_q{q}_{direction}"
                        arrays[key+"_eV"],arrays[key+"_gram"] = e,w
                        row["channels"].append({"array_key":key,"q_index":q,"operator":direction,**summary})
                row["seconds"] = perf_counter()-started
                report["cases"].append(row)
                print(shape,arm,u,f"{row['seconds']:.2f} s",flush=True)
    return report,arrays


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--out",required=True,type=Path,help="fresh basename, without extension")
    args = p.parse_args()
    jpath,apath = (Path(str(args.out)+ext) for ext in (".json",".npz"))
    require(not jpath.exists() and not apath.exists(),"Use fresh outputs")

    def expired(_sig,_frame):
        raise TimeoutError("Registered 180-second local wall cap")

    signal.signal(signal.SIGALRM,expired)
    signal.alarm(180)
    try:
        with threadpool_limits(limits=1):
            report,arrays = run()
        with apath.open("xb") as f:
            np.savez_compressed(f,**arrays)
        report["spectra_sha256"] = sha256(apath.read_bytes()).hexdigest()
        with jpath.open("x") as f:
            json.dump(report,f,indent=2,allow_nan=False)
            f.write("\n")
    finally:
        signal.alarm(0)


if __name__=="__main__":
    main()
