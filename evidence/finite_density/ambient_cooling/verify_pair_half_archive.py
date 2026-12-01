"""Read-only verification of half-filled cumulative spectra and pair matrices."""

import argparse
from hashlib import sha256
import json
from pathlib import Path

import numpy as np


def require(test,message):
    if not test:
        raise ValueError(message)


def verify(base):
    obj = json.loads(base.with_suffix(".json").read_text())
    name = base.with_suffix(".npz")
    require(sha256(name.read_bytes()).hexdigest()==obj["spectra_sha256"],"NPZ digest")
    diff = np.eye(8)
    hadamard = np.kron(np.array([[1,1],[1,-1]])/np.sqrt(2),np.eye(4))
    expected = {(a,s,u) for a in ("nominal","raw","matched")
                for s in ((2,1),(1,2)) for u in (0,2.36119564)}
    seen,arrays,records = set(),set(),0
    with np.load(name,allow_pickle=False) as f:
        for case in obj["cases"]:
            seen.add((case["arm"],tuple(case["shape"]),case["U_eV"]))
            integ = {}
            for ch in case["channels"]:
                tag = ch["array_key"]
                k = (ch["operator"],ch["q"])
                require(k not in integ,"Duplicate q/operator")
                e,g,w,w_n = (f[tag+s] for s in ("_eV","_gram","_cum_abs","_cum_relative"))
                require(g.shape==(len(e),4,4) and np.isfinite(e).all() and np.isfinite(g).all()
                        and np.all(np.diff(e)>1e-10),"Sorted finite spectral records")
                np.testing.assert_allclose(g,g.swapaxes(1,2).conj(),atol=1e-12,rtol=0)
                require(np.linalg.eigvalsh(g).min()>=-1e-12,"Spectral matrix PSD")
                trace = np.trace(g,axis1=1,axis2=2)
                np.testing.assert_allclose(w,np.cumsum(trace),atol=1e-10,rtol=0)
                np.testing.assert_allclose(w_n,w/w[-1],atol=1e-10,rtol=0)
                for b in ch["windows"]:
                    lo,hi = b["energy_range_eV"]
                    G = g[(lo<=e)&(e<=hi)].sum(axis=0)
                    require(abs(np.trace(G)-b["donor_trace"])<1e-10 and
                            abs(G.sum()/4-b["weight"])<1e-10,"Window re-reduction")
                integ[k] = g.sum(axis=0)
                arrays.update(tag+s for s in ("_eV","_gram","_cum_abs","_cum_relative"))
                records += 1
            full = np.zeros((8,8))
            for q in (0,1):
                full[4*q:4*(q+1),4*q:4*(q+1)] = integ["minus",q]
            P = hadamard @ full @ hadamard.T
            s = np.linalg.eigvalsh(P)
            saved = case["pair_matrix"]
            np.testing.assert_allclose(P,saved["matrix_site_order_real"],atol=1e-10,rtol=0)
            np.testing.assert_allclose(s,saved["eigenvalues"],atol=1e-10,rtol=0)
            require(abs(np.trace(P)-saved["trace"])<1e-10
                    and abs(np.linalg.norm(P*(1-diff))**2-saved["offdiagonal_frobenius_squared"])<1e-10,
                    "Equal-time reductions")
            for kind in ("plus","minus"):
                total = sum(np.trace(integ[kind,q]) for q in (0,1))/8
                require(abs(total-case["aggregate"][kind]["total_per_site"])<1e-10
                        and abs(np.trace(P)/8-total)<1e-10,"Half-filled local closure")
        require(len(obj["cases"])==len(expected) and seen==expected and arrays==set(f.files),"Archive inventory")
    print(f"Verified {records} half-filled spectral records; no Hamiltonian replay.")


if __name__=="__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("base",type=Path)
    verify(p.parse_args().base)
