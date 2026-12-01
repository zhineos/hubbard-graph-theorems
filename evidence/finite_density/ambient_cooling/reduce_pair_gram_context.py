"""Read-only donor traces, site availability and equal-time onsite pair matrices."""

import argparse
from hashlib import sha256
import json
from pathlib import Path

import numpy as np


L = 8


def check(ok, reason):
    if not ok:
        raise ValueError(reason)


def equal_time(removal):
    # B(q,a) = sum_R exp(-iqR) b(R,a)/sqrt(2) at q=0,pi.
    # All stored data are real, but the contraction uses conjugate transpose.
    if removal:
        check(set(removal)=={0,1},"Missing removal momentum")
        p0,p1 = removal[0],removal[1]
    else:
        p0=p1=np.zeros((4,4))
    p = np.block([[p0+p1,p0-p1],[p0-p1,p0+p1]])/2
    e = np.linalg.eigvalsh(p)
    t = float(np.trace(p).real)
    check(e[0] > -1e-10 and abs(t-e.sum()) < 1e-10,"Pair-matrix PSD or trace")
    off = p-np.diag(p.diagonal())
    return {"matrix_site_order_real":p.real.tolist(),"eigenvalues":e.tolist(),"trace":t,
            "lambda_max":float(e[-1]),"lambda_max_over_trace":float(e[-1]/t) if t>1e-10 else None,
            "offdiagonal_frobenius_squared":float(np.linalg.norm(off)**2)}


def reduce(base,fill):
    meta = json.loads(base.with_suffix(".json").read_text())
    file = base.with_suffix(".npz")
    digest = sha256(file.read_bytes()).hexdigest()
    check(digest==meta["spectra_sha256"],"Wrong spectral archive")
    entry = {"filling":fill,"spectra_sha256":digest,"cases":[]}
    with np.load(file,allow_pickle=False) as arrays:
        for case in meta["cases"]:
            channels = {"plus":{}, "minus":{}}
            for row in case["channels"]:
                kind,q = row["operator"],row.get("q",row.get("q_index"))
                check(q not in channels[kind] and q in (0,1),"Duplicate or invalid q")
                key = row["array_key"]
                g,e = arrays[key+"_gram"],arrays[key+"_eV"]
                t = np.trace(g,axis1=1,axis2=2)
                check(g.shape==(len(e),4,4) and np.isfinite(g).all() and np.isfinite(e).all(),
                      "Bad spectral matrices")
                check(np.max(abs(g-g.swapaxes(1,2).conj()))<1e-12,"Gram Hermiticity")
                cuts = {}
                for j,w in enumerate(row["windows"]):
                    lo,hi = w["energy_range_eV"]
                    name = w.get("name",("signed_U","signed_2U")[j])
                    mask = (lo<=e)&(e<=hi)
                    cuts[name] = {"trace":float(t[mask].sum()),"uniform":float(w["weight"])}
                channels[kind][q] = {"matrix":g.sum(axis=0),"total_trace":float(t.sum()),
                                     "total_uniform":row["total_weight"],"cuts":cuts}
            pair = equal_time({q:x["matrix"] for q,x in channels["minus"].items()})
            totals = {}
            for kind,qr in channels.items():
                dt = sum(r["total_trace"] for r in qr.values())
                ut = sum(r["total_uniform"] for r in qr.values())
                windows = {}
                if qr:
                    check(set(qr)=={0,1},"Missing momentum")
                    for k in qr[0]["cuts"]:
                        values = [r["cuts"][k] for r in qr.values()]
                        w,s = tuple(sum(p[key] for p in values) for key in ("trace","uniform"))
                        windows[k] = {"per_site":w/L,"fraction_of_availability":w/dt if dt>1e-10 else None,
                                      "uniform_absolute_q_sum":s,"uniform_fraction_of_q_sum":s/ut if ut>1e-10 else None}
                totals[kind] = {"per_site":dt/L,"windows":windows}
            check(abs(totals["plus"]["per_site"]-totals["minus"]["per_site"]-(1-2*fill))<1e-9
                  and abs(pair["trace"]/L-totals["minus"]["per_site"])<1e-9,"Local sum rule")
            entry["cases"].append({"shape":case["shape"],"arm":case["arm"],"U_eV":case["U_eV"],
                                   "pair_matrix":pair,"availability":totals})
    return entry


def main():
    p = argparse.ArgumentParser(description=__doc__)
    for k in ("vacuum","quarter","three-quarter","out"):
        p.add_argument("--"+k,type=Path,required=True)
    a = p.parse_args()
    result = {"scope":"Equal-time onsite pair observables and basis-independent donor traces",
              "stages":[reduce(b,f) for b,f in ((a.vacuum,0),(a.quarter,.25),(a.three_quarter,.75))]}
    with a.out.open("x") as stream:
        json.dump(result,stream,indent=2,allow_nan=False)
        stream.write("\n")


if __name__=="__main__":
    main()
