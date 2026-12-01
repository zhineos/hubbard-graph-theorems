#!/usr/bin/env python3
"""Three-site low-block calibration study in units of the reference hopping t."""

import argparse
from itertools import product
import json
from pathlib import Path

import numpy as np

from triangle_simulator import triangle


def low_block(u,phi,hops=(1.,1.,1.),detune=(0.,0.,0.)):
    h = np.diag(detune).astype(complex)
    for i,t in enumerate(hops):
        j = (i+1)%3
        h[j,i] = t*np.exp(1j*phi/3)
        h[i,j] = h[j,i].conj()
    H = np.kron(h,np.eye(3))+np.kron(np.eye(3),h)+u*np.diag(np.eye(3).ravel())
    e = np.linalg.eigvalsh(H)
    if e[6]-e[5] <= 1e-8:
        raise ValueError("Unseparated low block")
    return {"energies_over_t":e.tolist(),"low_gap_over_t":float(e[6]-e[5]),
            "variance_over_t2":float(np.var(e[:6]))}


def contrast(u,hops=(1.,1.,1.),detune=(0.,0.,0.),phase_errors=(0.,0.)):
    a,b = (low_block(u,phi,hops,detune) for phi in (phase_errors[0],np.pi+phase_errors[1]))
    return a["variance_over_t2"]-b["variance_over_t2"],min(a["low_gap_over_t"],b["low_gap_over_t"])


def extrema(items):
    x,g = zip(*items,strict=True)
    return {"contrast_min_over_t2":min(x),"contrast_max_over_t2":max(x),
            "min_gap_over_t":min(g),"configurations":len(x)}


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--out",required=True,type=Path)
    a = p.parse_args()
    ajs = {}
    d = .05
    hop_corners = [(1.,1.,1.),*product((1-d,1+d),repeat=3)]
    site_corners = [(0.,0.,0.),*product((-d,d),repeat=3)]
    angle = 5*np.pi/180
    phases = [(0.,0.),*product((-angle,angle),repeat=2)]
    for u in (8,16,32):
        nominal,gap = contrast(u)
        theory = triangle(u,1)["variance_over_t2"]-triangle(u,-1)["variance_over_t2"]
        np.testing.assert_allclose(nominal,theory,atol=1e-12,rtol=0)
        ajs[u] = {"nominal":nominal,"nominal_gap_over_t":gap,
                  "flux_series":[{"phi_over_pi":j/16,**low_block(u,np.pi*j/16)} for j in range(17)],
                  "matched_hopping_corners":extrema(contrast(u,hops=h) for h in hop_corners),
                  "matched_detuning_corners":extrema(contrast(u,detune=e) for e in site_corners),
                  "matched_joint_corners":extrema(contrast(u,h,e,p) for h,e,p in
                                                   product(hop_corners,site_corners,phases))}
    out = {"scope":"Corner sensitivity, not a continuum bound",
           "hopping_relative_offset":d,"onsite_offset_over_t":d,"flux_offset_degrees":5,"U_over_t":ajs}
    with a.out.open("x") as f:
        json.dump(out,f,indent=2,allow_nan=False)
        f.write("\n")


if __name__=="__main__":
    main()
