# Drafting excerpts (redacted)

Reviewed excerpts of the agent runs that drafted this problem (Pi coding agent, Claude Opus 5.6), 23 and 24 December 2026, times in US Eastern. Local paths and scheduler output are removed. Commands run from the materials folder.

**10:22 · First error in the exact test.**

```
File "small.py", line 21, in <module>
    e, y = eig[nd, nu]
KeyError: (1, 0)
```

The sectors with more down than up electrons were visited first. They are now built by spin reversal after the others.

**10:40 · The first test case was too easy.** With bath level 0 of each momentum there is no thermal excitation at 200 K:

```
200 {"N": 8.0, "Z": 1.0, ...}
```

With level 1:

```
200 {"N": 10.013416716629596, "Z": 17.19608624899598, ...}
```

**13:17 · Ground state of the full model, first version of the program.**

```
p 0.15  N 20  E0 -50.811570176 eV  residual 9.8e-05  d electrons per site 1.151256
  11+10: weight 0.441260, lowest level +0.058265 eV
  9+10: weight 0.558740, lowest level +0.016806 eV
  T 200 K  -Im Sigma(iw0) 0.6003  -Im Sigma(iw1) 0.7522 eV  ratio 0.7980
```

**24 December, 12:03 · The same with threads and with the pole printed** (`zero_0.15.txt`).

```
  pole of Sigma between the levels -0.016806 and +0.058265 eV: at +0.022854 eV, weight 0.022524 eV^2
  T 200 K  -Im Sigma(iw0) 0.6003  -Im Sigma(iw1) 0.7522 eV  ratio 0.7980
```

**24 December, 10:51 · Review.** A separate session wrote its own program for the small case and measured the noise of random vectors there at 200 K:

```
1 random vector per block                               std of R 0.17
20                                                               0.033
50                                                               0.016
lowest 3 states per block exact + 1 random vector                0.002
```
