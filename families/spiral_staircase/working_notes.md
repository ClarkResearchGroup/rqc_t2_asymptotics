# spiral_staircase working notes (append-only)

## 2026-11-24 -- family set up
- Built `ensemble.py`, registry cell `('star','alternating_disjoint')`, aliases `spiral_staircase`, `star_sweep`, tests in `tests/test_spiral_staircase_ensemble.py`.
- Swap absorption holds exactly for `edge_kernel` in both sectors (rows 01/10 equal, columns symmetric).
- Helix identity: relabeling is swapping state axes (0,1),(1,2),...,(t-2,t-1) mod n, applied in increasing order, to the SPIRAL state to get the HELIX state. The reverse order applied to the spiral state fails (error up to 0.36); easy to get backwards.
- Co-moving operator: `R` = `leaf_rotate(., -1)` (content of leaf axis k moves to k-1); `M_t = K^t R^{-t}`, undo with `leaf_rotate(., +t)`. Shift +1 fails.
- Both identities hold to 1e-12 for n = 4..7, t <= 2(n-1)n, both sectors.
- Surprising: nothing yet. Star's `definitions_oracle` route works unchanged for a fixed word (tested n=4 against `test_independent_kernel` twirl).

## 2026-11-24 -- S2 data and the gap
- `notions_all.py`: all nine notions, both sectors, exact dense, n = 4..12 (n = 13 over cap, skipped). A1 checked against the oracle at n = 4, 5 (agreement 4e-14). Spiral beats the random star by 10-25% in depth at n <= 12, but the ratio rises with n (relative_strong 0.61 -> 0.76, additive_strong 0.65 -> 0.91 over n = 6..12). The first n = 12 run interpolated across a p-wide bracket and gave T(add_strong, 1e-2) = 117.75; the refined value is 114.76, so unrefined n >= 11 depths are approximate.
- `spectrum.py`: same and mixed spectra identical. The no-wall-creation check FAILS in the repo's label basis (same: 00 <-> 11 flips; mixed: 00 -> 01). That is a basis effect: the repo's labels are not the permutation basis. In the I/S permutation basis the gate sends sigma-tau to w(sigma-sigma + tau-tau), which creates no walls.
- The coordinator first guessed that the 1/n term in c_n vanishes. That was wrong. The renewal equation mu^{n-2}(mu-w) = w (the sweep returns n+k-2 gates after the first of k hits) gives b = c(q-1)^2/(q^2-q+1), matching the fits at q = 3, 4. The q = 2 fit is poorly determined.
- Not done: a two-wall O(n^2)-state route in the permutation basis. It would give the gap exactly to n ~ 10^3 and settle the contact coefficient A.
