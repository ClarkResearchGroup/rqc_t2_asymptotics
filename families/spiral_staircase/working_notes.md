# spiral_staircase working notes (append-only)

## 2026-11-24 -- family set up
- Built `ensemble.py`, registry cell `('star','alternating_disjoint')`, aliases `spiral_staircase`, `star_sweep`, tests in `tests/test_spiral_staircase_ensemble.py`.
- Swap absorption holds exactly for `edge_kernel` in both sectors (rows 01/10 equal, columns symmetric).
- Helix identity: relabeling is swapping state axes (0,1),(1,2),...,(t-2,t-1) mod n, applied in increasing order, to the SPIRAL state to get the HELIX state. The reverse order applied to the spiral state fails (error up to 0.36); easy to get backwards.
- Co-moving operator: `R` = `leaf_rotate(., -1)` (content of leaf axis k moves to k-1); `M_t = K^t R^{-t}`, undo with `leaf_rotate(., +t)`. Shift +1 fails.
- Both identities hold to 1e-12 for n = 4..7, t <= 2(n-1)n, both sectors.
- Surprising: nothing yet. Star's `definitions_oracle` route works unchanged for a fixed word (tested n=4 against `test_independent_kernel` twirl).
