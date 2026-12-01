"""Small full-electron-sector reference for pair-addition/removal spectra."""

from itertools import combinations

import numpy as np
from scipy.linalg import eigh


def sector(m, up, down):
    if not (0 <= up <= m and 0 <= down <= m):
        raise ValueError("Sector outside the Fock space")
    masks = lambda n: [sum(1 << i for i in occ) for occ in combinations(range(m), n)]
    return tuple(a | (b << m) for a in masks(up) for b in masks(down))


def edit(bits, i, create):
    if bool(bits & (1 << i)) == create:
        return None
    return bits ^ (1 << i), (-1)**((bits & ((1 << i) - 1)).bit_count() % 2)


def hamiltonian(h, u, v, basis):
    """Use h[i,j] c†_i c_j, with a zero-diagonal symmetric V matrix."""
    m = len(h)
    if not (np.allclose(h, h.conj().T, rtol=0, atol=1e-13)
            and np.array_equal(v, v.T) and not np.any(v.diagonal())):
        raise ValueError("Invalid one-body or intersite interaction matrix")
    lookup = {b: i for i, b in enumerate(basis)}
    out = np.zeros((len(basis), len(basis)), dtype=complex)
    for col, bits in enumerate(basis):
        up = np.array([(bits >> i) & 1 for i in range(m)])
        down = np.array([(bits >> (m+i)) & 1 for i in range(m)])
        n = up + down
        out[col, col] = u @ (up * down) + (n @ v @ n)/2
        for s in (0, m):
            for i,j in zip(*np.nonzero(h), strict=True):
                first = edit(bits, int(j)+s, False)
                if first is not None:
                    second = edit(first[0], int(i)+s, True)
                    if second is not None:
                        out[lookup[second[0]], col] += h[i,j] * first[1] * second[1]
    return out


def addition(m, initial, final, coefficients):
    """Matrix of sum_i coefficients[i] c†_{i up} c†_{i down}."""
    out = np.zeros((len(final), len(initial)), dtype=complex)
    lookup = {b:i for i,b in enumerate(final)}
    for col, bits in enumerate(initial):
        for i,f in enumerate(coefficients):
            first = edit(bits, m+i, True)
            if first is not None:
                second = edit(first[0], i, True)
                if second is not None:
                    out[lookup[second[0]], col] += f * first[1] * second[1]
    return out


def lehm(h0, h1, op, tolerance=1e-10):
    """Canonical final-minus-initial energies; lowest fixed-sector projector."""
    e0, c0 = eigh(h0)
    active = e0 <= e0[0] + tolerance
    e1, c1 = eigh(h1)
    overlap = c1.conj().T @ op @ c0[:, active]
    weight = np.mean(np.abs(overlap)**2, axis=1)
    density = c0[:, active] @ c0[:, active].conj().T / int(active.sum())
    return e1-e0[0], weight, density


def from_frozen(model, shape, arm):
    """Fold directed rows without implicit sign or Hermitian duplication."""
    la, lc = shape
    h = np.zeros((4*la*lc, 4*la*lc))
    for a in range(la):
        for c in range(lc):
            for r in model["hoppings"]:
                ra, rc = r["R"]
                i = 4*(a*lc+c) + r["i"]
                j = 4*(((a+ra) % la)*lc + (c+rc) % lc) + r["j"]
                h[i,j] += r["h_eV"][arm]
    return h


def cell_pair(shape, momentum_indices, channel):
    """Cell Fourier convention: T_R B†_q T_R† = exp(-iq.R) B†_q."""
    la, lc = shape
    ia, ic = momentum_indices
    channel = np.asarray(channel)
    if channel.shape != (4,) or not np.isclose(np.linalg.norm(channel), 1):
        raise ValueError("Require a normalized vector in the four-donor basis")
    phase = np.exp(2j * np.pi * np.array([ia*a/la+ic*c/lc
                   for a in range(la) for c in range(lc)]))
    return np.kron(phase, channel)/np.sqrt(la*lc)
