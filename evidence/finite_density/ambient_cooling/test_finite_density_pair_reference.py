import unittest

import numpy as np
from numpy.testing import assert_allclose
from scipy.linalg import expm

from ambient_cooling import finite_density_pair_reference as r
from ambient_cooling.run_pairing_ed import basis


class ReferenceChecks(unittest.TestCase):
    def test_spin_product_and_density_interaction(self):
        rng = np.random.default_rng(291)
        h = rng.normal(size=(4,4)) + 1j*rng.normal(size=(4,4))
        h += h.conj().T.copy()
        u = np.array([.9, .7, .4, .1])
        v = np.ones((4,4))*.12 - np.eye(4)*.12
        for p,q in [(0,0),(1,1),(1,3),(2,2),(3,3),(4,4)]:
            a,b = basis(4,p),basis(4,q)
            av, bv = np.eye(4)[a.occupied].sum(axis=1), np.eye(4)[b.occupied].sum(axis=1)
            n = av[:,None,:] + bv[None,:,:]
            diag = (av*u) @ bv.T + np.einsum("...i,ij,...j->...",n,v,n)/2
            ref = (np.kron(a.one_body(h).toarray(),np.eye(len(b)))
                   + np.kron(np.eye(len(a)),b.one_body(h).toarray())
                   + np.diag(diag.ravel()))
            assert_allclose(r.hamiltonian(h,u,v,r.sector(4,p,q)),ref,atol=1e-13,rtol=0)

    def test_atomic_energies_and_free_shift(self):
        for u in (0.,3.):
            h = np.diag([.2,.7])
            v = np.array([[0., .11],[.11, 0.]])
            a,b = r.sector(2,1,1),r.sector(2,2,2)
            hi,hf = (r.hamiltonian(h,np.full(2,u),v,s) for s in (a,b))
            empty = r.sector(2,0,0)
            for end, op, expected in ((hf,r.addition(2,a,b,[0,1]),1.4+u+.44),
                                       (np.zeros((1,1)),r.addition(2,empty,a,[1,0]).T,-.4-u)):
                # Above the crossing, the ground state holds one electron per site.
                e,w,_ = r.lehm(hi,end,op)
                if u == 0.:
                    assert_allclose(w,[1.],atol=1e-12)
                    assert_allclose(e,[expected],atol=1e-12)
                else:
                    assert_allclose(w,[0.],atol=1e-12)
            e,w,_ = r.lehm(np.zeros((1,1)),hi,r.addition(2,empty,a,[1,0]))
            assert_allclose(w@e,.4+u,atol=1e-12)

    def test_finite_density_eta_and_moments(self):
        m = 4
        h = np.zeros((m,m))
        for i in range(m):
            h[i,(i+1)%m] = h[(i+1)%m,i] = -1
        u = np.full(m, 5.)
        v = np.zeros((m,m))
        a,b = r.sector(m,1,1),r.sector(m,2,2)
        hi,hf = (r.hamiltonian(h,u,v,s) for s in (a,b))
        op = r.addition(m,a,b,[.5,-.5,.5,-.5])
        assert_allclose(hf@op-op@hi,5*op,atol=1e-12)
        e,w,rho = r.lehm(hi,hf,op)
        self.assertGreater(w.sum(), .1)
        assert_allclose(w[np.abs(e-5)>1e-10].sum(),0,atol=1e-12)
        x = hf@op-op@hi
        for values, matrix in ((w,op.conj().T@op),(w*e,op.conj().T@x),
                               (w*e**2,x.conj().T@x)):
            assert_allclose(values.sum(),np.trace(rho@matrix),atol=1e-11)

    def test_general_orbital_phase_and_number_shift(self):
        h = np.array([[.1,-.4,.2],[-.4,-.2,.3],[.2,.3,.11]])
        u,v = np.ones(3),np.zeros((3,3))
        a,b = r.sector(3,1,1),r.sector(3,2,2)
        z = np.exp(1j*np.array([.2,-.7,.9]))
        f = np.exp(1j*np.arange(3))/np.sqrt(3)
        e,w,_ = r.lehm(*(r.hamiltonian(h,u,v,s) for s in (a,b)),r.addition(3,a,b,f))
        rot = h*z[:,None]*z.conj()[None,:] + .4*np.eye(3)
        e1,w1,_ = r.lehm(*(r.hamiltonian(rot,u,v,s) for s in (a,b)),
                         r.addition(3,a,b,f*z*z))
        # Unitary rotation plus a scalar per electron changes only the energy origin.
        assert_allclose(e1,e+.8,atol=1e-12)
        assert_allclose(w1,w,atol=1e-12)
        ha,hb = (r.hamiltonian(h,u,v,s) for s in (a,b))
        op = r.addition(3,a,b,f)
        _,_,rho = r.lehm(ha,hb,op)
        time = .41
        assert_allclose(w@np.exp(-1j*e*time),
                        np.trace(rho@expm(1j*time*ha)@op.conj().T@expm(-1j*time*hb)@op),
                        atol=1e-12)

    def test_frozen_folding_and_pair_momentum(self):
        rows = [{"R":[0,d],"i":0,"j":0,"h_eV":{"nominal":.3}} for d in (-1,1)]
        h = r.from_frozen({"hoppings":rows},(1,2),"nominal")
        self.assertEqual(h[0,4], .6)  # Both distinct periodic images are retained.
        self.assertEqual(h[4,0], .6)
        assert_allclose(r.cell_pair((1,2),(0,1),[1.,0.,0.,0.])[[0,4]],
                        np.array([1,-1])/np.sqrt(2),atol=1e-12)

    def test_free_nontrivial_probes(self):
        m = 4
        rng = np.random.default_rng(932)
        vectors,_ = np.linalg.qr(rng.normal(size=(m,m))+1j*rng.normal(size=(m,m)))
        levels = np.array([-.9,-.13,.26,.71])
        h = (vectors*levels) @ vectors.conj().T
        f = np.array([1.,2.,1j,0.])/np.sqrt(6)
        mi = r.sector(m,2,2)
        hi = r.hamiltonian(h,np.zeros(m),np.zeros((m,m)),mi)
        for is_add in (True,False):
            b = r.sector(m,3 if is_add else 1,3 if is_add else 1)
            hf = r.hamiltonian(h,np.zeros(m),np.zeros((m,m)),b)
            op = r.addition(m,mi,b,f) if is_add else r.addition(m,b,mi,f).conj().T
            e,w,_ = r.lehm(hi,hf,op)
            v = vectors[:,2:].conj() if is_add else vectors[:,:2].conj()
            probe = v.T @ np.diag(f) @ v
            l = levels[2:] if is_add else -levels[:2]
            expected = l[:,None] + l[None,:]
            for value in np.unique(expected):
                assert_allclose(w[np.abs(e-value)<1e-10].sum(),
                                (np.abs(probe[expected==value])**2).sum(),atol=1e-12)
            assert_allclose(w.sum(),(np.abs(probe)**2).sum(),atol=1e-12)


if __name__ == "__main__":
    unittest.main()
