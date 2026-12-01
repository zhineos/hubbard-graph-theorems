"""Small synthetic dense reference for the two-cell momentum implementation."""

import unittest

import numpy as np
from numpy.testing import assert_allclose

from ambient_cooling import finite_density_pair_reference as r
from ambient_cooling import run_eight_donor_pair_spectra as e


class Checks(unittest.TestCase):
    def test_against_direct_fock_lehmann(self):
        rng = np.random.default_rng(72)
        a,b = rng.normal(size=(2,4,4))
        a,b = (a+a.T)/8,(b+b.T)/8
        h = np.block([[a,b],[b,a]])
        u = 1.3
        s0,s1 = [e.Sector(h,u,n) for n in (0,1)]
        for s in (s0,s1):
            assert_allclose(s.H.toarray(),r.hamiltonian(h,np.full(8,u),np.zeros((8,8)),s.bits),
                            atol=1e-12)
            s.solve()
        t = e.Sector(h,u,2)
        e.check_holes(h,u,[s0,s1,t])
        for q in (0,1):
            f = r.cell_pair((2,1),(q,0),[.5]*4)
            dense = r.addition(8,s0.bits,s1.bits,f)
            ops = [e.pair_addition(s0,s1,q,i) for i in range(4)]
            assert_allclose(sum(ops).toarray()/2,dense,atol=1e-12)
            de,dw,_ = r.lehm(s0.H.toarray(),s1.H.toarray(),dense)
            info,energy,gram = e.spectrum(s0,s1,ops,q,0.,1,[(-1.25,2.25)])
            weight = gram.sum(axis=(1,2))/4
            assert_allclose(info["total_weight"],dw.sum(),atol=1e-12)
            for value,weight_at_value in zip(energy,weight,strict=True):
                assert_allclose(weight_at_value,dw[np.abs(de-value)<1e-10].sum(),atol=1e-12)


if __name__ == "__main__":
    unittest.main()
