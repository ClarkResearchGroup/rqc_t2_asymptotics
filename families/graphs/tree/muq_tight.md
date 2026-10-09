# mu(q): semi-empirical formula for the tree's per-edge gap

mu(q) = lim_n E1_n, p = q/(q^2+1). Data: `ttn_dmrg.run_one` at real q (`muq_run.py`: no MC, tol 1e-12, chi=12) in `results/muq/e1.jsonl`; analysis `muq_forms.py`, `muq_eval.py`, `muq_final.py`; output `results/muq/summary.json`.

**Numerical control.** chi 12 vs 16 agree to 2e-11 at q=2 (n=127), 2e-13 at q=3, 1e-14 for q>=6. Successive n-doublings shrink the step by 40x at q=2 (n=63/127/255), so the n-extrapolated tail is <2e-9 for q>=2. Values at q=2,3,4 reproduce `ttn_dmrg_tight.md`. q=1.5 gives 0.173740 (tail ratio 14.5). q=1.25 runs but is not n-converged: 0.08034 (n=63), 0.08129 (n=127); its n=255 check exceeded the 600 s cap.

**Series coefficients.** mu = sum c_k p^k. Polynomial fits of (mu-1+p+2p^2)/p^3 on q in [5,128] (17 points), varying window and degree:
- c3 = 2.0000 +/- 0.0001, c4 = -3.0000 +/- 0.0002. Consistent with integers, not proven. The earlier c4 = -2.91 was a biased fit.
- c5 = 1.500 +/- 0.003, taken as 3/2.
- With c5 = 3/2 fixed: c6 = -0.085 +/- 0.005 (-1/12 fits, unproven), c7 = -4.5 +/- 0.1. Free fits give c6 = -0.08 +/- 0.05, c7 = -4.6 +/- 0.5.
- c8 is undetermined (+0.9 +/- 1). `largeq_tight.md` covers amplitudes, not mu: no cross-check.

**Recommended formula.**

mu(q) ~ 1 - p - 2p^2 + 2p^3 - 3p^4 + (3/2)p^5 - 0.085 p^6 - 4.5 p^7 - 1.6 p^8

Labels: 1, p, p^2 coefficients exact; p^3, p^4, p^5 extracted (integer and 3/2 values inferred); p^6, p^7 extracted given c5 = 3/2; p^8 coefficient (-1.63) is the only FITTED constant, calibrated at q=2 alone. Dropping it gives S7, zero fitted constants, within 1e-3 for q>=2.25.

Padé approximants from the same coefficients are worse than the plain series: at q=2 the best ([2/5]) is 1.1e-2 off, against 3.2e-3 for S7. Calibrating c8 at q=3,4 leaves 3e-3 at q=2, at q=2.5 leaves 2.4e-3, so the anchor must be near q=2. Two tail constants (c8, c9 fitted on q=2,3) give held-out error <=1.8e-4 for 2.25<=q<=5.

**Validity.** q>=2 only: errors are 5e-3 at q=1.75, 4e-2 at 1.5, 0.3 at 1.25. The series presumably has a singularity at p=1/2 (q=1), where mu may vanish linearly in q-1 (not established).

Relative error (formula - mu)/mu, held out unless marked:

| q | p | mu (n->inf) | S5 (to p^5) | S7 (0 fitted) | S7 + c8 (1 fitted) |
|---|---|---|---|---|---|
| 1.75 | 0.4308 | 0.260739 | +6.2e-2 | +1.2e-2 | +5.1e-3 |
| 2 | 0.4000 | 0.337774 | +2.6e-2 | +3.2e-3 | 0 (trained) |
| 2.25 | 0.3711 | 0.404352 | +1.2e-2 | +8.2e-4 | -6.3e-4 |
| 2.5 | 0.3448 | 0.461421 | +6.2e-3 | +1.9e-4 | -5.1e-4 |
| 2.75 | 0.3212 | 0.510305 | +3.3e-3 | +2.6e-5 | -3.3e-4 |
| 3 | 0.3000 | 0.552307 | +1.9e-3 | -1.5e-5 | -2.1e-4 |
| 3.5 | 0.2642 | 0.620061 | +6.8e-4 | -1.7e-5 | -7.9e-5 |
| 4 | 0.2353 | 0.671731 | +2.8e-4 | -8.6e-6 | -3.1e-5 |
| 5 | 0.1923 | 0.744197 | +6.3e-5 | -2.0e-6 | -6.0e-6 |
| 8 | 0.1231 | 0.849708 | +2.6e-6 | -5.0e-8 | -1.5e-7 |
| 16 | 0.0623 | 0.930430 | +2.3e-8 | -1.8e-10 | -5.7e-10 |

Over q in {2.25,...,5}: S7 max 8.2e-4, mean 1.5e-4; S7+c8 max 6.3e-4, mean 2.6e-4. S7 uses no data below q=5. S7+c8 also meets 1e-3 at q=2 but is less accurate than S7 at q in [2.5,5].

Word count: 404 (prose, tables excluded)
