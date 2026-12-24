"""Ground state and T = 0 self-energy at K = (0,pi), sampled at the Matsubara frequencies of four temperatures.
python zero.py P N   with P a doping label of model.json and N the electron number of the ground state (20, or 18 at 0.26)."""
import sys
import time

import numpy as np
from scipy.optimize import brentq

from impurity import Fock, Sector, ground, lanczos, load, matsubara, one_body, resolvent, self_energy, PHASE

p, n = sys.argv[1], int(sys.argv[2]) // 2
m, K = load(p), '(0,pi)'
h, U = one_body(m), m['U']
t = time.time()
sec = Sector(h, U, n, n)
e0, x, res = ground(sec)
nd = (sec.up.masks[:, None] >> np.arange(4) & 1).sum(1)
print(f'p {p}  N {2 * n}  E0 {e0:.9f} eV  residual {res:.1e}  d electrons per site {2 * (x ** 2).sum(1) @ nd / 4:.6f}  {time.time() - t:.0f} s', flush=True)
w = np.r_[PHASE[K], np.zeros(len(h) - 4)]
parts = []
for dn in (1, -1):
    other = Sector(h, U, n + dn, n)
    c = sec.up.create(w, other.up) if dn == 1 else other.up.create(w, sec.up).T
    al, be, norm = lanczos(other, c @ x, 200)
    parts.append((dn, al, be, norm))
    print(f'  {n + dn}+{n}: weight {norm ** 2:.6f}, lowest level {np.linalg.eigvalsh(np.diag(al) + np.diag(be, 1) + np.diag(be, -1))[0] - e0:+.6f} eV  {time.time() - t:.0f} s', flush=True)
# G(x) = sum_i w_i / (x - e_i) on the real axis. Its zero between the last removal and the first addition level is a pole of Sigma.
e, w = [], []
for dn, al, be, norm in parts:
    lev, y = np.linalg.eigh(np.diag(al) + np.diag(be, 1) + np.diag(be, -1))
    e.append(dn * (lev - e0)); w.append((norm * y[0]) ** 2)
e, w = np.concatenate(e), np.concatenate(w)
e, w = e[w > 1e-10], w[w > 1e-10]
lo, hi = e[e < 0].max(), e[e > 0].min()
x0 = brentq(lambda x: (w / (x - e)).sum(), lo + 1e-9, hi - 1e-9, xtol=1e-14)
print(f'  pole of Sigma between the levels {lo:+.6f} and {hi:+.6f} eV: at {x0:+.6f} eV, weight {1 / (w / (x0 - e) ** 2).sum():.6f} eV^2', flush=True)
for T in (200, 155, 100, 50):
    z = matsubara(T)
    g = sum(resolvent(al, be, norm, z + e0) if dn == 1 else -resolvent(al, be, norm, e0 - z) for dn, al, be, norm in parts)
    s = -self_energy(m, K, z, g).imag
    print(f'  T {T:3d} K  -Im Sigma(iw0) {s[0]:.4f}  -Im Sigma(iw1) {s[1]:.4f} eV  ratio {s[0] / s[1]:.4f}', flush=True)
