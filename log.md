# Log

23 and 24 December 2026, times US Eastern.

- **23 December, 10:18** Question. The antinodal pole of the twelve-level ground state is the pseudogap of our solution. A planned calculation with a continuous bath runs at 200 K and reads the ratio of the first two Matsubara values. Does the twelve-level model itself keep that ratio at 200 K?
- **10:22** First version of `small.py` failed on sectors with more down than up electrons. Fixed by spin reversal of the stored vectors.
- **10:38** `small.py` with bath level 0 of each momentum: eight electrons, partition function 1.0 relative to the ground state, so no thermal excitation is tested. Level 1 has partition function 17 at 200 K and about ten electrons. It is the reference.
- **10:46** `small_0.15_1.json` written.
- **13:17** `zero.py 0.15 20` finished. It agrees with our separate ground-state program: 0.600 and 0.752 eV.
- **24 December, 10:21** The matrix-vector product and Lanczos now work in blocks with threads. One application of $H$ is unchanged to 6×10⁻¹⁴.
- **11:05** An independent review confirmed `small_0.15_1.json` with its own program and found six faults: a code test that sampling methods could not meet, an ambiguous canonical average, sector sizes that held for 20 electrons only, a small test that was not specified, a wrong parameter count, and a pole that no script printed. All are corrected. It also measured the noise of random vectors in the small model at 200 K: with 20 vectors per block the ratio scatters by 0.033, with the three lowest states of each block treated exactly and one random vector by 0.002.
- **11:12** Lanczos works in place, and `zero.py` also prints the pole of the self-energy between the highest removal and the lowest addition level. The 0.15 label was run again with this version (finished 12:03) and gives the same numbers.
- **11:32** A second review passed the text. Its own ground-state program agrees with `zero.py` in the small case, including the pole.
- **Not tried.** Any thermal calculation of the full model. Point-group symmetry. A Monte Carlo solver for the hybridization.
