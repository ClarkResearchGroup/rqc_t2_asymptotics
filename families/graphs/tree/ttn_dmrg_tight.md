# Symmetric TTN DMRG: mu_n and A1 on complete binary trees

Code `ttn_dmrg.py`, test `tests/test_tree_ttn_dmrg.py`.

mu_n = (n−1)(1−λ1). A1(v) = f1(b_v) E_pi|f1| is the prefactor of the slowest mode f1 (normalised to E_pi f1² = 1) at the query label b_v, which is non-identity only at site v. TTN = tree tensor network; chi = bond dimension.

**Method.** H = sum_e (I − D^{1/2} K_e D^{−1/2}), E1 = mu_n. The slow mode is swap-symmetric, giving one isometry per height and a symmetric (S) or root-antisymmetric (A) root tensor; both ground states are exact in every basis. Levels are updated by two-site problems on a root-to-leaf spine, with E_pi|f1| ≈ 2 E_pi[max(−f1,0)] by Monte Carlo (s.e. 0.2%).

**Validation.** At n=7,15, E1 and ln A1 match ED to 1e-13 and 3e-7. At q=2, n=31, f1(b_root) matches the reference to 1e-6. At q=3, n=31, the reference leaf value 10.589 is the S+A pair amplitude, not S-only (10.392).

**E1 (TTN-converged, chi-stable to 1e-11; q=2 n=255 to 3e-9)**

| n | q=2 | q=3 | q=4 |
|---|---|---|---|
| 15 | 0.333061087 | 0.551674128 | 0.671612712 |
| 31 | 0.337679382 | 0.552303953 | 0.671730392 |
| 63 | 0.337771989 | 0.552306982 | 0.671730726 |
| 127 | 0.337773997 | 0.552307007 | 0.671730727 |
| 255 | 0.337774046 | 0.552307008 | 0.671730727 |

E1 reaches mu(q) by n=255; q=2 increments per doubling are 1.87, 2.31 through n=31 but drop to 2.0-2.1 at n=31→63, an unconverged step that leaves the growth law open.

**The S/A near-degeneracy is real.** E_A − E_S at q=2,3,4: n=15 is 9.8e-5, 4.3e-7, 5.9e-9; n=31 is 4.7e-9, <1e-12, <1e-12; the next pair sits at 0.404, 0.649, 0.773, an unresolved gap that makes the leaf amplitude rank-2.

**ln A1** (unmarked = exact; T = TTN chi-stable; U = unconverged, spread over chi 16-32)

| q | site | n=7 | 15 | 31 | 63 |
|---|---|---|---|---|---|
| 2 | root | 0.869 | 2.736 | 5.043 T | 7.02-7.13 U |
| 2 | leaf S | 1.735 | 4.423 | 7.783 T | 10.90-11.08 U |
| 2 | leaf pair | – | 4.555 | 7.921 T | 11.07-11.25 U |
| 3 | root | 1.552 | 3.830 | 5.958 T | – |
| 3 | leaf pair | 3.110 | 6.793 | 10.589 T | – |
| 4 | root | 2.161 | 4.555 | 6.754±0.003 T | – |
| 4 | leaf S | 4.272 | 8.381 | 12.301±0.003 T | – |

ln A1 comes from exponentially small tails of psi's norm (psi(b_v)^2 is 5e-7, 5e-11, 7e-14 at n=31 for q=2,3,4, about 3e-22 at q=3,4 n=63); once a tail is small enough, ln A1 jumps by O(1-100) across chi or under a 1e-12 perturbation. Mixing isometries from rho_psi + rho_Q stabilizes f1(b_v) at chi=8 for q=3,4 n=31, but E_pi|f1| still fails there (1.35e-5 vs 2.115e-5 at q=3); at n=63 neither mixing nor a 1e-12 Lanczos tolerance helps.

**Amplitude decomposition** (`ttn_qgauge.py`). Q is read off the psi-TTN (Q = (⊗Tq)psi, with the S=∅ and S=V masses removed at the root). With phi0 = 1/(q^n+1), theta = P_tilt(Z>phi0) − pi(Z>phi0), and m_n = E_{Q⊗Q} q^{−2|S∩T|} (which reproduces N²), the exact amplitude is A1(v) = 2 phi0 (Q(v∉S) − phi0) theta / N², giving, up to phi0 corrections, ln A1(root) = ln(2 theta) + ln Q(root∉S) − ln m_n, exact to ~1e-12 by enumeration at n=7,15 (q=2,3).

| q | n | ln A1(root) | θ | m_n | p_n | Q(root∉S) |
|---|---|---|---|---|---|---|
| 2 | 7 / 15 / 31 | 0.869 / 2.736 / 5.037 | .539 / .473 / .404 | 8.62e-2 / 2.64e-3 / 4.10e-5 | 7.56e-2 / 1.37e-2 / 1.79e-3 | .166 / .0420 / .00780 |
| 3 | 7 / 15 / 31 | 1.552 / 3.830 / 5.961 | .624 / .497 / .406 | 1.97e-2 / 2.06e-4 / 2.41e-6 | 3.28e-2 / 3.50e-3 / 3.80e-4 | .0716 / .00953 / .00114 |
| 4 | 7 / 15 / 31 | 2.161 / 4.555 / 6.757 | .771 / .597 / .464 | 6.91e-3 / 4.58e-5 / 3.57e-7 | 1.77e-2 / 1.49e-3 / 1.32e-4 | .0382 / .00365 / .00033 |

The n=31 values are from chi=8 (psi-only readout there was 0.7 off); they agree with chi=16 and the trusted values within the theta Monte Carlo error (±0.007), and m_n matches `mn_exact` to 1e-4.

**n ≥ 63 fails at a precision floor, not truncation.** (⊗Tq) multiplies psi's absolute error (≥1e-12 from Lanczos) by up to sigma_max(Tq)^n (9e4 at q=2, n=63) against a Q scale in psi units of Zc ≈ 3e-7, 1e-11, 1e-14 (q=2,3,4); the marginals come out negative and theta, m_n are nonsense. The native Q-gauge DMRG (`gauge='Q'`, non-Hermitian) sidesteps this conversion but is still experimental: exact at n=7, accurate to 1e-4 at n=15 (chi=16), yet already drifting to spurious Galerkin eigenvalues (E=0.612 or 0.0055) at n=31 under both right-only and left+right density matrices. Suspected cause: S=∅ and S=V are not exactly in the upper-environment basis.

A separate native Q-gauge solver (`ttn_qsolve.py`) puts both states in the basis exactly and works to n = 31 (there, at q=2, Q(root∉S) and m_n match the exact values to 1e-4). It also fails at n = 63: E1 converges, but the readouts are wrong. They are ratios between two regions of subset space whose weights differ by about q^−n, below double precision in any single product gauge (a rescaling of Q by one factor per site).
