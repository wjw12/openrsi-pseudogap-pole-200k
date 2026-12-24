"""Exact thermal values with one bath level per momentum (8 orbitals, 65,536 states). python small.py P [level]"""
import json
import sys

import numpy as np

from impurity import MOMENTA, PHASE, Sector, kB, load, matsubara, one_body, self_energy

p, level = sys.argv[1], int(sys.argv[2]) if len(sys.argv) > 2 else 1
m = load(p, (level,))
h, U, L = one_body(m), m['U'], 8
sectors, eig = {}, {}
for nu, nd in sorted(((a, b) for a in range(L + 1) for b in range(L + 1)), key=lambda x: x[0] < x[1]):
    s = sectors[nu, nd] = Sector(h, U, nu, nd)
    a, b = s.shape
    if nu >= nd:
        full = np.kron(s.hu.toarray(), np.eye(b)) + np.kron(np.eye(a), s.hd.toarray()) + np.diag(s.D.ravel())
        eig[nu, nd] = np.linalg.eigh(full)
    else:                                                 # spin reversal
        e, y = eig[nd, nu]
        eig[nu, nd] = e, y.reshape(b, a, -1).transpose(1, 0, 2).reshape(a * b, -1)
e0 = min(e[0] for e, _ in eig.values())
out = dict(p=p, level=level, E0=e0)
for T in (200, 400, 800):
    beta, z = 1 / (kB * T), matsubara(T)
    Z = sum(np.exp(-beta * (e - e0)).sum() for e, _ in eig.values())
    number = sum((nu + nd) * np.exp(-beta * (e - e0)).sum() for (nu, nd), (e, _) in eig.items()) / Z
    row = dict(N=number, Z=Z)
    for K in MOMENTA:
        w, g = np.r_[PHASE[K], np.zeros(4)], 0
        for (nu, nd), (e, y) in eig.items():
            if nu == L:
                continue
            f, x = eig[nu + 1, nd]
            c = sectors[nu, nd].up.create(w, sectors[nu + 1, nd].up)
            cy = (c @ y.reshape(len(sectors[nu, nd].up), -1)).reshape(-1, len(e))
            amp = (x.T @ cy) ** 2                          # <f|c+|e>^2
            boltz = np.exp(-beta * (f - e0))[:, None] + np.exp(-beta * (e - e0))[None, :]
            for j, zj in enumerate(z):
                g = g + np.eye(len(z))[j] * (amp * boltz / (zj + e[None, :] - f[:, None])).sum() / Z
        s = -self_energy(m, K, z, g).imag
        row[K] = [float(s[0]), float(s[1]), float(s[0] / s[1])]
    out[str(T)] = row
    print(T, json.dumps(row), flush=True)
json.dump(out, open(f'small_{p}_{level}.json', 'w'), indent=1)
