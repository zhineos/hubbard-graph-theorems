#!/usr/bin/env python3
"""Exact real/imaginary int64 matrix multiplication, independent of path counting."""

from itertools import combinations
import json

import numpy as np


def assembly(z, up, down):
    n = len(z[0])
    masks = lambda k: [sum(1 << i for i in a) for a in combinations(range(n), k)]
    states = [(a,b) for a in masks(up) for b in masks(down)]
    assert len(states) < 5000 and np.max(np.abs(z)) <= 3
    # There are fewer than 2*n*n candidate hops per state; even cubing the
    # largest possible Gaussian-integer row 1-norm fits int64 on this grid.
    assert len(states)*(12*n*n)**3 < 2**63
    index = {bits:i for i,bits in enumerate(states)}
    result = np.zeros((2,len(states),len(states)), dtype=np.int64)
    for col, spins in enumerate(states):
        for s, mask in enumerate(spins):
            for i in range(n):
                if mask & (1 << i):
                    continue
                for j in range(n):
                    if not mask & (1 << j):
                        continue
                    lo,hi = sorted((i,j))
                    interior = ((1 << hi)-1)^((1 << (lo+1))-1)
                    sign = 1 - 2*((mask & interior).bit_count()%2)
                    k = mask ^ (1 << i) ^ (1 << j)
                    pair = (k,spins[1]) if s==0 else (spins[0],k)
                    result[:,index[pair],col] = sign*z[:,i,j]
    p = [i for i,(a,b) in enumerate(states) if not a&b]
    q = [i for i,(a,b) in enumerate(states) if (a&b).bit_count()==1]
    return result[:,p][:,:,p], result[:,q][:,:,p]


def prod(a,b):
    return np.array([a[0]@b[0]-a[1]@b[1],a[0]@b[1]+a[1]@b[0]])


def dag(a):
    return np.array([a[0].T,-a[1].T])


def trace(a):
    re,im = map(int,a.trace(axis1=1,axis2=2))
    assert im == 0
    return re


def check(z):
    n = len(z[0])
    d = n*(n-1)*(n-2)
    cubic = trace(prod(prod(z,z),z))
    assert trace(prod(prod(-z.transpose(0,2,1),-z.transpose(0,2,1)),
                      -z.transpose(0,2,1))) == -cubic
    size = misses = 0
    for up in range(n+1):
        for down in range(n-up+1):
            a,b = assembly(z,up,down)
            m, holes = up+down,n-up-down
            dim = a.shape[1]
            assert np.array_equal(dag(a),a)
            t = trace(prod(prod(a,a),a))
            v = trace(prod(a,prod(dag(b),b)))
            i = holes*(m*(holes-1)-up*(up-1)-down*(down-1))
            j = 2*up*down*holes
            assert d*t == dim*i*cubic, (n,up,down,t,i,cubic)
            assert d*v == dim*j*cubic, (n,up,down,v,j,cubic)
            size += 1
            misses += int(cubic==0)
    return size,misses


def main():
    rng = np.random.default_rng(717731)
    total = zero = 0
    c_values = []
    for n in range(3,8):
        for mode in ("dense","sparse","square","pure_phase"):
            z = rng.integers(-3,4,(2,n,n))
            z = np.triu(z,1)
            if mode == "sparse":
                z *= rng.integers(0,2,(n,n))
            elif mode == "square":
                z *= (np.arange(n)[:,None]+np.arange(n))%2
            elif mode == "pure_phase":
                z[0] = 0  # Triangles exist; each real circulation cancels its reverse.
            z += dag(z)
            count,empty = check(z)
            total += count
            zero += empty
            c_values.append({"sites":n,"mode":mode,"C3":trace(prod(prod(z,z),z))})
    print(json.dumps({"sectors":total,"with_C3_zero":zero,"graphs":c_values},indent=2))


if __name__ == "__main__":
    main()
