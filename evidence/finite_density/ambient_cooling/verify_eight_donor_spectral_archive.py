"""Read-only archive check. Requires NumPy but no model or solver imports."""

import argparse
from hashlib import sha256
import json
from pathlib import Path

import numpy as np


def check(ok, reason):
    if not ok:
        raise RuntimeError(reason)


def verify(base):
    meta = json.loads(base.with_suffix(".json").read_text())
    binary = base.with_suffix(".npz")
    check(sha256(binary.read_bytes()).hexdigest()==meta["spectra_sha256"],"NPZ digest")
    expected = {(shape,a,u) for shape in ((2,1),(1,2))
                for a in ("nominal","raw","matched") for u in (0,2.36119564)}
    check(len(meta["cases"])==len(expected),"Case count")
    seen,arrays,count = set(),set(),0
    with np.load(binary,allow_pickle=False) as data:
        for case in meta["cases"]:
            seen.add((tuple(case["shape"]),case["arm"],case["U_eV"]))
            sums = {}
            for ch in case["channels"]:
                key = ch["array_key"]
                e,g = data[key+"_eV"],data[key+"_gram"]
                arrays.update({key+"_eV",key+"_gram"})
                check(e.shape==(ch["poles_including_dark"],) and g.shape==(len(e),4,4)
                      and np.isfinite(e).all() and np.isfinite(g).all(),"Spectral shape or finiteness")
                check((np.diff(e)>1e-10).all(),"Sorted grouping")
                check(np.max(np.abs(g-g.swapaxes(1,2)))<1e-12
                      and np.linalg.eigvalsh(g).min()>-1e-12,"PSD spectral weights")
                w = g.sum(axis=(1,2))/4
                total = w.sum()
                check(abs(total-ch["total_weight"])<1e-10,"Uniform total")
                for box in ch["windows"]:
                    lo,hi = box["energy_range_eV"]
                    actual = w[(lo<=e)&(e<=hi)].sum()
                    check(abs(actual-box["weight"])<1e-10,"Uniform window")
                    if total>1e-10:
                        check(abs(actual/total-box["fraction"])<1e-8,"Uniform fraction")
                k = ch["q_index"],ch["operator"]
                check(k not in sums,"Duplicate momentum/operator")
                sums[k] = g.sum(axis=0)
                count += 1
            for q in (0,1):
                closure = sums[q,"plus"]-sums[q,"minus"]
                check(np.max(np.abs(closure-np.diag(closure.diagonal())))<1e-10
                      and abs(np.trace(closure)+2)<1e-10,"Onsite pair commutator")
        check(seen==expected and arrays==set(data.files),"Case or array inventory")
    print(f"Verified {count} stored arm/shape/U/q/operator spectral records; no rerun.")


if __name__=="__main__":
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("base",type=Path)
    verify(ap.parse_args().base)
