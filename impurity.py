"""Four interacting sites coupled to twelve bath levels, three per plaquette momentum K. Energies in eV.

H = sum_{K,s} [ eps_d d+_Ks d_Ks + sum_l ( e_Kl b+_Kls b_Kls + V_Kl (d+_Ks b_Kls + h.c.) ) ] + U sum_i n_iu n_id,
d_Ks = (1/2) sum_i exp(-i K.r_i) d_is, sites r = (0,0), (1,0), (0,1), (1,1). Chemical potential included (mu = 0).
A state with (n_u, n_d) electrons is a matrix psi[up configuration, down configuration].
"""
import json
import os
from concurrent.futures import ThreadPoolExecutor
from itertools import combinations
from pathlib import Path

import numpy as np
from scipy import sparse as sp

kB = 8.617333262e-5
THREADS = int(os.environ.get('THREADS', 1))
POOL = ThreadPoolExecutor(THREADS)
SITES = [(0, 0), (1, 0), (0, 1), (1, 1)]
MOMENTA = {'(0,0)': (0, 0), '(pi,0)': (1, 0), '(0,pi)': (0, 1), '(pi,pi)': (1, 1)}
PHASE = {k: np.array([(-1.) ** (q[0] * x + q[1] * y) for x, y in SITES]) / 2 for k, q in MOMENTA.items()}


def load(p, keep=(0, 1, 2)):
    """Model of doping label p. keep selects the bath levels per momentum (all three by default)."""
    m = json.loads((Path(__file__).parent / 'model.json').read_text())[p]
    m['bath'] = {k: [v[i] for i in keep] for k, v in m['bath'].items()}
    return m


def one_body(m):
    levels = [(k, e, v) for k, row in m['bath'].items() for e, v in row]
    h = np.zeros((4 + len(levels),) * 2)
    h[range(4), range(4)] = m['eps_d']
    for j, (k, e, v) in enumerate(levels, 4):
        h[j, j] = e
        h[:4, j] = h[j, :4] = v * PHASE[k]
    return h


class Fock:
    """Configurations of n electrons of one spin in L orbitals, as sorted bit masks."""

    def __init__(self, L, n):
        self.L, self.n = L, n
        self.masks = np.array(sorted(sum(1 << i for i in c) for c in combinations(range(L), n)), dtype=np.int64)

    def __len__(self):
        return len(self.masks)

    def below(self, m, i):
        return np.bitwise_count(m & ((1 << i) - 1)).astype(np.int64)

    def hopping(self, h):
        """sum_ab h_ab c+_a c_b as a sparse matrix."""
        rows, cols, vals = [], [], []
        diag = sum(h[i, i] * (self.masks >> i & 1) for i in range(self.L))
        rows.append(np.arange(len(self))); cols.append(np.arange(len(self))); vals.append(diag)
        for a, b in zip(*np.nonzero(h - np.diag(np.diag(h)))):
            j = np.nonzero((self.masks >> b & 1) & ~(self.masks >> a) & 1)[0]
            m = self.masks[j]
            r = m ^ (1 << b)
            s = 1 - 2 * ((self.below(m, b) + self.below(r, a)) % 2)
            rows.append(np.searchsorted(self.masks, r | 1 << a)); cols.append(j); vals.append(h[a, b] * s)
        n = len(self)
        return sp.csr_matrix((np.concatenate(vals), (np.concatenate(rows), np.concatenate(cols))), shape=(n, n))

    def create(self, w, up):
        """sum_i w_i c+_i from this space to up = Fock(L, n+1)."""
        rows, cols, vals = [], [], []
        for i in np.nonzero(w)[0]:
            j = np.nonzero(~(self.masks >> i) & 1)[0]
            m = self.masks[j]
            rows.append(np.searchsorted(up.masks, m | 1 << i)); cols.append(j)
            vals.append(w[i] * (1 - 2 * (self.below(m, i) % 2)))
        return sp.csr_matrix((np.concatenate(vals), (np.concatenate(rows), np.concatenate(cols))), shape=(len(up), len(self)))


class Sector:
    def __init__(self, h, U, nu, nd):
        L = len(h)
        self.up, self.dn = Fock(L, nu), Fock(L, nd)
        self.hu, self.hd = self.up.hopping(h), self.dn.hopping(h)
        self.D = U * np.bitwise_count((self.up.masks[:, None] & self.dn.masks[None, :]) & 15).astype(np.float64)
        self.shape = self.D.shape

    def apply(self, x, out):
        """out = H x, in blocks of columns and rows shared among THREADS threads. hd is symmetric."""
        def up(c):
            out[:, c] = self.D[:, c] * x[:, c] + self.hu @ x[:, c]

        def down(r):
            out[r] += (self.hd @ x[r].T).T

        each(up, x.shape[1])
        each(down, x.shape[0])


def blocks(n):
    return [slice(i, i + 128) for i in range(0, n, 128)]


def each(f, n):
    list(POOL.map(f, blocks(n)))


def dot(x, y):
    return sum(POOL.map(lambda r: np.vdot(x[r], y[r]), blocks(len(x))))


def add(y, a, x):
    """y += a x, in place."""
    def f(r):
        y[r] += a * x[r]
    each(f, len(x))


def scale(y, a):
    def f(r):
        y[r] *= a
    each(f, len(y))


def lanczos(sector, v, steps, tol=1e-12, combine=None):
    """Alphas, betas and the norm of v, which is overwritten. With combine = y, the vector sum_j y_j v_j instead."""
    norm = np.sqrt(dot(v, v))
    scale(v, 1 / norm)
    old, w = np.zeros_like(v), np.empty_like(v)
    al, be = [], []
    total = None if combine is None else np.zeros_like(v)
    for j in range(steps if combine is None else len(combine)):
        if combine is not None:
            add(total, combine[j], v)
        sector.apply(v, w)
        al.append(dot(v, w))
        add(w, -al[-1], v)
        if be:
            add(w, -be[-1], old)
        b = np.sqrt(dot(w, w))
        if b < tol:
            break
        be.append(b)
        scale(w, 1 / b)
        old, v, w = v, w, old
    return (np.array(al), np.array(be[:len(al) - 1]), norm) if combine is None else total


def ground(sector, steps=220, seed=0):
    """Lowest eigenpair by two passes of Lanczos, and its residual norm."""
    def start():
        return np.random.default_rng(seed).normal(size=sector.shape)
    al, be, _ = lanczos(sector, start(), steps)
    e, y = np.linalg.eigh(np.diag(al) + np.diag(be, 1) + np.diag(be, -1))
    x = lanczos(sector, start(), steps, combine=y[:, 0])
    scale(x, 1 / np.sqrt(dot(x, x)))
    r = np.empty_like(x)
    sector.apply(x, r)
    e0 = dot(x, r)
    add(r, -e0, x)
    return e0, x, np.sqrt(dot(r, r))


def resolvent(al, be, norm, z):
    """norm^2 <v|(z - T)^-1|v> of the Lanczos matrix T."""
    e, y = np.linalg.eigh(np.diag(al) + np.diag(be, 1) + np.diag(be, -1))
    return norm ** 2 * (y[0] ** 2 / (z[:, None] - e)).sum(1)


def self_energy(m, k, z, green):
    """Sigma_K(z) = z - eps_d - sum_l V^2/(z - e) - 1/G_K(z)."""
    return z - m['eps_d'] - sum(v ** 2 / (z - e) for e, v in m['bath'][k]) - 1 / green


def matsubara(T, n=2):
    return 1j * np.pi * kB * T * (2 * np.arange(n) + 1)
