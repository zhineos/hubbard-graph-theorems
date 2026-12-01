#!/usr/bin/env python3
"""Nine-state exact diagonalization and a six-site exact trace control."""

import argparse
from itertools import combinations
import json
from pathlib import Path

import numpy as np

from triangle_traces import assembly, dag, prod, trace


def triangle(u, sign):
    h = sign*(np.ones((3,3))-np.eye(3))
    H = np.kron(h,np.eye(3))+np.kron(np.eye(3),h)+u*np.diag(np.eye(3).ravel())
    computed = np.linalg.eigvalsh(H)
    # Translation and spin-exchange symmetry: one 2x2 singlet
    # block at k=0, two at +/- 2pi/3, and three unaffected triplets.
    d = sign*np.array([2.,-1.,-1.])
    g = np.array([8.,2.,2.])
    shift = 2*g/(u-d+np.sqrt((u-d)**2+4*g))
    low = np.sort(np.r_[d-shift,-sign*2,sign,sign])
    high = np.sort(u+shift)
    np.testing.assert_allclose(computed,np.r_[low,high],atol=1e-12,rtol=0)
    assert low[-1] < high[0], "The six-state low block is not isolated"
    return {"low_levels_over_t":low.tolist(),
            "gap_to_high_over_t":float(high[0]-low[-1]),
            "variance_over_t2":float(np.var(low))}


def six_sites():
    z = np.zeros((2,6,6),dtype=np.int64)
    edges = [(0,1,1),(1,2,2),(2,0,3),(3,4,1),(4,5,1),(5,3,-2),(0,3,1)]
    for i,j,w in edges:
        z[0,i,j] = z[0,j,i] = w
    T,B = assembly(z,2,2)
    C3 = trace(prod(prod(z,z),z))
    A = trace(prod(prod(T,T),T))
    V = trace(prod(T,prod(dag(B),B)))
    assert (T.shape[1],C3,A,V)==(90,24,0,288)
    masks = [sum(1<<j for j in s) for s in combinations(range(6),2)]
    lookup = {p:i for i,p in enumerate((a,b) for a in masks for b in masks if not a&b)}
    path = [lookup[(8+(1<<j),48)] for j in (0,1,2,0)]
    amps = [int(T[0,j,i]) for i,j in zip(path[:-1],path[1:],strict=True)]
    assert np.prod(amps)==6
    return {"edges":edges,"dimension_P0":90,"C3":C3,"trace_T0_cubed":A,"trace_T0_V":V,
            "odd_cycle":{"moving_up_sites":[0,1,2,0],"spectator_up":3,"down":[4,5],
                         "hops":amps}}


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--out",type=Path,required=True)
    args = p.parse_args()
    out = {"triangle":[],"six_sites":six_sites()}
    for u in (4,6,8,12,16,24,32,48,64):
        pos,neg = triangle(u,1),triangle(u,-1)
        diff = pos["variance_over_t2"]-neg["variance_over_t2"]
        err = diff+8/u
        out["triangle"].append({"U_over_t":u,"positive":pos,"negative":neg,
                                "contrast_over_t2":diff,"leading_over_t2":-8/u,
                                "remainder_over_t2":err,"remainder_times_U3":err*u**3,
                                "relative_to_leading":abs(err*u/8)})
    with args.out.open("x") as f:
        json.dump(out,f,indent=2,allow_nan=False)
        f.write("\n")


if __name__=="__main__":
    main()
