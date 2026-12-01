#!/usr/bin/env python3
"""Exact Gaussian-integer K2 checks and an exact third-order Riesz witness."""

import argparse
from fractions import Fraction
from itertools import combinations, product
import json
from pathlib import Path

import numpy as np


def mul(a, b):
    return np.array([a[0] @ b[0] - a[1] @ b[1], a[0] @ b[1] + a[1] @ b[0]], dtype=object)


def word(x, *ys):
    for y in ys:
        x = mul(x, y)
    return x


def zero(n, m):
    return np.zeros((2, n, m), dtype=object)


def nonzero(a):
    return bool(np.any(a))


def edit(mask, site, adding):
    if bool((mask >> site) & 1) == adding:
        return None
    return mask ^ (1 << site), 1 - 2 * ((mask & ((1 << site) - 1)).bit_count() & 1)


class Sector:
    def __init__(self, n, a, b, hops):
        self.n, self.a, self.b = n, a, b
        masks = lambda m: [sum(1 << i for i in c) for c in combinations(range(n), m)]
        self.states = [u | (d << n) for u, d in product(masks(a), masks(b))]
        self.index = {s: j for j, s in enumerate(self.states)}
        self.x = np.asarray([(s & (s >> n)).bit_count() - max(0, a + b - n)
                             for s in self.states])
        dim = len(self.states)
        self.t = zero(dim, dim)
        for col, bits in enumerate(self.states):
            for i, j, re, im in hops:
                for dst, src, hr, hi in ((i,j,re,im),(j,i,re,-im)):
                    for spin in (0, n):
                        killed = edit(bits, spin+src, False)
                        if killed is None:
                            continue
                        made = edit(killed[0], spin+dst, True)
                        if made is None:
                            continue
                        row = self.index[made[0]]
                        sign = killed[1]*made[1]
                        self.t[0,row,col] += sign*hr
                        self.t[1,row,col] += sign*hi
        assert np.array_equal(self.t[0], self.t[0].T)
        assert np.array_equal(self.t[1], -self.t[1].T)
        self.p = {}
        for j in set(self.x.tolist()):
            self.p[j] = zero(dim,dim)
            self.p[j][0] = np.diag((self.x == j).astype(int))

    def project(self, x):
        return self.p.get(x, np.zeros_like(self.t))


def probe(s, f, site, plus):
    b = zero(len(f.states),len(s.states))
    i,j = (site+s.n,site) if plus else (site,site+s.n)
    for col, bits in enumerate(s.states):
        first = edit(bits,i,plus)
        if first is None:
            continue
        last = edit(first[0],j,plus)
        if last is None:
            continue
        row = f.index[last[0]]
        assert f.x[row] == s.x[col] - 1
        b[0,row,col] = first[1]*last[1]
    return b


def quadratic_paths(s, f, b):
    s0,s1,s2 = (s.project(i) for i in range(3))
    f1 = f.project(1)
    after_first = word(s1,s.t,s0)
    left = word(f1,b,s2,s.t,after_first)
    right = word(f1,f.t,f.project(0),b,after_first)
    assert np.array_equal(left, 2*right)
    return nonzero(right)


def residue(seq, center):
    """Residue at center of the product of (z-level)^(-1) factors."""
    degree = seq.count(center) - 1
    if degree < 0:
        return Fraction(0)
    p = [Fraction(1)] + [Fraction(0)] * degree
    for x in seq:
        if x == center:
            continue
        q = [Fraction((-1)**k,(center-x)**(k+1)) for k in range(degree+1)]
        p = [sum((p[j]*q[k-j] for j in range(k+1)),Fraction(0))
             for k in range(degree+1)]
    return p[degree]


SCALE = 216


def projector_coefficients(s, center):
    """Return SCALE times the first four coefficients, exactly."""
    out = [np.zeros_like(s.t) for _ in range(4)]
    for n in range(4):
        for levels in product(s.p, repeat=n+1):
            r = residue(levels,center)*SCALE
            if not r:
                continue
            assert r.denominator==1
            m = s.p[levels[0]]
            for j in levels[1:]:
                m=word(s.p[j],s.t,m)
            out[n] += int(r)*m
    assert np.array_equal(out[0], SCALE*s.project(center))
    for k in range(4):
        assert np.array_equal(sum(mul(out[j],out[k-j]) for j in range(k+1)),SCALE*out[k])
    return out


def matrix_checks():
    rng = np.random.default_rng(843271)
    nchecks = active = 0
    for n in (2,3,4,5):
        for mode in ("dense","sparse","real"):
            hops=[]
            for i,j in combinations(range(n),2):
                r,c=map(int,rng.integers(-3,4,size=2))
                if mode=="sparse" and rng.integers(0,2)==0:
                    r=c=0
                if mode=="real":
                    c=0
                if r or c:
                    hops.append((i,j,r,c))
            for a in range(1,n):
                b=n-a
                s=Sector(n,a,b,hops)
                for plus in (False,True):
                    d=1 if plus else -1
                    f=Sector(n,a+d,b+d,hops)
                    for i in range(n):
                        active+=quadratic_paths(s,f,probe(s,f,i,plus))
                        nchecks+=1
    return {"local_operator_checks":nchecks,"nontrivial_cancellations":active}


def spin_ground_vector(s):
    """Unnormalized sublattice-triplet singlet, in grouped-spin Fock convention."""
    v = zero(len(s.states),1)
    for j,b in enumerate(s.states):
        if s.x[j] != 0:
            continue
        ups=[i for i in range(4) if b & (1<<i)]
        downs=[i for i in range(4) if b & (1<<(4+i))]
        pref = 2 if ups in ([0,2],[1,3]) else -1
        v[0,j,0] = pref * (-1)**sum(i<k for i in downs for k in ups)
    assert sum(x*x for x in v.flat)==12
    h_eff = -word(s.project(0),s.t,s.project(1),s.t,s.project(0))
    assert np.array_equal(mul(h_eff,v),-48*v)
    return v


def witness():
    # Four equal-modulus links between {0,2} and {1,3}, one weaker within {0,2}.
    hops=((0,1,2,0),(1,2,2,0),(2,3,2,0),(3,0,0,2),(0,2,1,0))
    s=Sector(4,2,2,hops)
    src=projector_coefficients(s,0)
    g=spin_ground_vector(s)
    w=[]
    for plus in (True,False):
        n=3 if plus else 1
        f=Sector(4,n,n,hops)
        dst=projector_coefficients(f,1)
        b=probe(s,f,0,plus)
        m=[sum(word(dst[j],b,src[k-j]) for j in range(k+1)) for k in range(4)]
        assert all(not nonzero(x) for x in m[:3])
        assert np.array_equal(m[3],word(f.project(1),m[3],s.project(0)))
        # All four local probes, for the coefficient of the aggregate per-site weight.
        amp2=Fraction(0)
        total2=Fraction(0)
        for k in range(4):
            op=probe(s,f,k,plus)
            m3=sum(word(dst[j],op,src[3-j]) for j in range(4))
            amp2+=Fraction(sum(int(x*x) for x in mul(m3,g).flat),12*SCALE**4*4)
            total2+=Fraction(sum(int(x*x) for x in word(op,src[1],g).flat),12*SCALE**2*4)
        amp=mul(m[3],g)
        row=next(i for i in range(len(f.states)) if nonzero(amp[:,i,0]))
        assert amp2>0 and total2>0
        w.append({"channel":"addition" if plus else "removal","probe_site":0,
                  "destination_bits":f.states[row],"spin_ground_norm_squared":12,
                  "selected_M3_times_unnormalized_ground_re_im":
                    [str(Fraction(int(a),SCALE**2)) for a in amp[:,row,0]],
                  "limit_U6_R1":str(amp2),"limit_U2_Rtotal":str(total2),
                  "limit_U4_R1_over_Rtotal":str(amp2/total2)})
    return {"hoppings_i_j_re_im":hops,"ground_effective_energy_coefficient":-48,
            "ground_nonzero_components":[[s.states[j],int(x)] for j,x in enumerate(g[0,:,0]) if x],
            "channels":w}


def main():
    ap=argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--out",required=True,type=Path)
    a=ap.parse_args()
    out={"quadratic_checks":matrix_checks(),"cubic_ground_witness":witness()}
    with a.out.open("x") as f:
        json.dump(out,f,indent=2)
        f.write("\n")


if __name__=="__main__":
    main()
