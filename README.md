# Self-energy of a doped four-copper impurity with twelve bath levels at 200 K

Materials for the Physics Commons problem "Does the antinodal self-energy pole of a doped four-copper impurity with twelve bath levels survive heating to 200 K?". The problem, the definitions and the tolerances are in the issue text. All results here are floating point.

## Files

- `model.json`: $U$, $\varepsilon_d$ and the bath levels $[e_{Kl},V_{Kl}]$ in eV for the doping labels 0.15, 0.18, 0.21 and 0.26. The chemical potential is included.
- `impurity.py`: the model in the occupation basis, $H\psi=T_\uparrow\psi+\psi T_\downarrow^T+U D\circ\psi$ for a state with fixed $(N_\uparrow,N_\downarrow)$; Lanczos; self-energy.
- `small.py`: exact thermal values with one bath level per momentum. `small_0.15_1.json` holds the second level of each momentum (index 1), at 200, 400 and 800 K: electron number `N`, partition function `Z` relative to the ground state, and `[s_0, s_1, s_0/s_1]` for each momentum.
- `zero.py`: ground state of the full model, the pole of $\Sigma_{(0,\pi)}$ between the highest removal and the lowest addition level, and the self-energy at the Matsubara frequencies of 200, 155, 100 and 50 K. `zero_0.15.txt` is its output for the 0.15 label. "Lowest level" there is the lowest Lanczos level, without a cut on its weight.
- `log.md`, `trace/excerpts.md`: what was tried.

## Baseline (T = 0 self-energy at the frequencies of 200 K, K = (0,π))

| label | electrons | ground-state energy (eV) | $s_0$ (eV) | $s_1$ (eV) | $R=s_0/s_1$ |
|---|---:|---:|---:|---:|---:|
| 0.15 | 20 | −50.811570 | 0.6003 | 0.7522 | 0.798 |
| 0.26 | 18 | −47.887344 | 0.1202 | 0.3094 | 0.388 |

The 0.26 row comes from our separate program; `python zero.py 0.26 18` repeats it. The pole of the 0.15 label, weight $w=0.0225$ eV² at $\epsilon=22.9$ meV, contributes $w\,\omega_n/(\omega_n^2+\epsilon^2)$ to $s_n$: 0.353 and 0.136 eV at 200 K.

## Replay

```sh
python -m pip install numpy scipy              # tested: Python 3.12, NumPy 2.5, SciPy 1.18
export OPENBLAS_NUM_THREADS=1 THREADS=4        # THREADS: threads for one application of H
python small.py 0.15 1                         # 8 CPU minutes, up to 4 GB
python zero.py 0.15 20                         # 50 minutes with four threads on two busy cores, 6 GB
python zero.py 0.26 18
```

## License

The author’s original code, text, data and agent trajectories in this revision are licensed under a [custom license based on MITNC-1.1](LICENSE). It explicitly excludes **Anthropic, PBC**, Anthropic Ireland, Limited and their Controlled Group, including for training and evaluating Claude. Independent users retain the limited inference exception in Section 2(d). Third-party materials retain their own terms. Earlier grants and Physics Commons submission terms remain unchanged.
