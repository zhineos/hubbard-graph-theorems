"""Registered four-donor ED convention run; not a material or production spectrum."""

import argparse
from hashlib import sha256
import json
from pathlib import Path
import signal

import numpy as np
from scipy.linalg import eigvalsh
from threadpoolctl import threadpool_limits

from ambient_cooling import finite_density_pair_reference as r
from ambient_cooling.run_pairing_ed import basis as product_basis


ROOT = Path(__file__).resolve().parents[1]
REG = ROOT/"ambient_cooling/finite_density_pair_conventions.sha256"
FROZEN = "manuscript/latex/frozen_model.json"
ARMS = ("nominal", "raw", "matched")
CHANNELS = {"uniform":[.5]*4, **{f"donor_{i}":row for i,row in enumerate(np.eye(4))}}


def require(condition, message):
    if not condition:
        raise RuntimeError(message)


def read_model():
    lock = REG.read_bytes()
    inputs = {}
    for line in lock.decode().splitlines():
        digest, filename = line.split("  ", 1)
        data = (ROOT/filename).read_bytes()
        require(sha256(data).hexdigest() == digest, filename)
        inputs[filename] = data
    return json.loads(inputs[FROZEN]), sha256(lock).hexdigest()


def matrix(h, u, n):
    sites = len(h)
    b = r.sector(sites,n,n)
    a = product_basis(sites,n)
    hs = a.one_body(h).toarray()
    ref = np.kron(hs,np.eye(len(a))) + np.kron(np.eye(len(a)),hs)
    ref += np.diag([u*(int(x)&int(y)).bit_count() for x in a.masks for y in a.masks])
    m = r.hamiltonian(h,np.full(sites,u),np.zeros_like(h),b)
    require(np.max(np.abs(m-ref)) <= 1e-12,"Independent sector assembly disagrees")
    return b,m


def poles(h0,h1,op):
    e,w,rho = r.lehm(h0,h1,op)
    x = h1@op-op@h0
    lhs = [float(w@(e**i)) for i in range(3)]
    rhs = [np.trace(rho@a) for a in (op.conj().T@op,op.conj().T@x,x.conj().T@x)]
    require(np.allclose(lhs,rhs,atol=1e-10,rtol=0),"Spectral moment mismatch")
    e0 = eigvalsh(h0)
    rank = int(np.count_nonzero(e0-e0[0] <= 1e-10))
    gap = float(e0[rank]-e0[0]) if rank < len(e0) else None
    require(gap is None or gap > 1e-8,"Unresolved ground manifold")
    return {"energy_final_minus_initial_eV":e.tolist(),"weights":w.tolist(),
            "moments":lhs,"ground_rank":rank,"gap_above_ground_manifold_eV":gap}


def run():
    model,digest = read_model()
    result = {"scope":"One-cell finite-torus convention checks; no material inference",
              "registration_sha256":digest,"rows":[]}
    for arm in ARMS:
        h = r.from_frozen(model,(1,1),arm)
        for u in (0.,model["U_eV"]):
            blo,lo = matrix(h,u,2)
            bmid,mid = matrix(h,u,3)
            bhi,hi = matrix(h,u,4)
            if u == 0:
                spectrum = eigvalsh(h)
                for n,mat in ((2,lo),(3,mid),(4,hi)):
                    require(abs(eigvalsh(mat)[0]-2*sum(spectrum[:n])) <= 1e-10,
                            "Free-electron sector energy mismatch")
            rows = {}
            for name,channel in CHANNELS.items():
                f = r.cell_pair((1,1),(0,0),channel)
                add = poles(mid,hi,r.addition(4,bmid,bhi,f))
                sub = poles(mid,lo,r.addition(4,blo,bmid,f).conj().T)
                rows[name] = {"addition":add,"removal":sub}
            x = sum(rows[f"donor_{i}"]["addition"]["moments"][0]
                    - rows[f"donor_{i}"]["removal"]["moments"][0] for i in range(4))
            require(abs(x+2) <= 1e-10,"Local closure/density difference mismatch")
            result["rows"].append({"arm":arm,"U_eV":u,"channels":rows})
    return result


def main():
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--out",required=True,type=Path)
    args = ap.parse_args()
    require(not args.out.exists(),"Provide a fresh output path.")
    def expired(_signum, _frame):
        raise TimeoutError("Registered 30-second wall cap")

    signal.signal(signal.SIGALRM, expired)
    signal.alarm(30)
    try:
        with threadpool_limits(limits=1):
            data = run()
    finally:
        signal.alarm(0)
    with args.out.open("x") as f:
        json.dump(data,f,indent=2,allow_nan=False)
        f.write("\n")


if __name__ == "__main__":
    main()
