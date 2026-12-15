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

## 2026-11-28 -- amplitudes, large-n rows, depth forms
- First wrong guess: that A_anti is the top-mode c_1 with mu_1. At n <= 20 that fits better (amplitude within 0.1), but only because the wall pair's relative-coordinate band is resolved at small n. The large-n regime is free walls (mu_s^2), and its amplitude converges slowly, with an O(1/n) deficit.
- Column transfer matrix (column_tm.py): x(s)/rho^s -> (q-1)/(q+1). It dips first (q=2 minimum 0.293 at s=2) and then recovers. It looks exact; no proof.
- row_exact.py: helix single-row propagation. Gate passed at n=8..12 (one n=8 relative_weak case where the pair-max argmax is not row 0). n=13..30 on the group computer, about 32 min in total; n=30 needed one checkpoint.
- additive_strong: the curve oscillates with period n-1 (eps changes by a factor of about 2 within a period) and has a slow tail. Amplitude ln A ~ 0.4 n. Naive infection-front estimate: the right front rides the sweep with continue probability 4/5 (about 4 sites per sweep), giving T ~ 0.21 n^2. That is a factor of about 2 below the data, so the readout's slow object is not the infection front. Open.
- `row_exact.py --gate` passes (rerun 2026-11-28). The n=8 relative_weak eps=0.1 mismatch is annotated in place as the expected pair-max argmax case.

## 2026-11-28 -- additive_strong is a cover time
- Monte Carlo of the mixed-sector support chain: P(not covered) crosses 1e-2 at the exact additive_strong T (114 vs 114.8 at n=12, 269 vs 270.7 at n=20). So the readout is the cover time.
- My first front estimate (right advance 4 per sweep, total ~4.8) was too fast. It assumed the site under the gate on arrival is always non-identity. A two-state chain (front site non-identity or not) gives P = 3/4. That result is exact in the window MC, although the chain's own transition rates were approximate. v_R = q^2-1 and v_L = 1-q^-2 to 3e-4.
- Straight fits a n^2 + ... gave 0.36-0.53 because the CLT spread z sqrt(D/v^3) n^1.5 is as large as n^2/v at n <= 30. At n = 240 the quantile excess over n^2/v, divided by n^1.5, is 1.595 against the CLT value 1.443 (eps = 1e-2), still falling. The remainder is O(n): a mean shift of about 1.1 n plus skewness of the geometric rides.
- relative_strong: probe-row rel readout (already in row_exact_parts) equals dense relative_strong at n <= 12; T/n^2 -> ? (1.55 at n=30). Fits ln A = 2n ln 2 - 2 ln n - C; tentative.

## 2026-11-29 -- PATTERN redo (S3-S9)
- The user asked whether PATTERN was followed. It was not, systematically: S4 was skipped, S5 amplitudes were fitted, and there were no S9 ablations. This entry is the redo; pattern_walk_tight.md holds the result.
- S4(a): the helix is free-fermionic. Each gate G_b = lim exp(beta X) with X^2 = -X. Two-wall eigenvalues are products of single-wall ones with antiperiodic wrap (periodic fails at 1e-2). My earlier "contact correction" (pi^2 w/(1-w)^2 heuristic) is the antiperiodic momentum. The exact gap root is mu^(n-2)(mu-w) = -w, not +w. The +w root (mu_s) is the free-pair rate, which is the relevant one at the working order (band unresolved).
- S5 (exact left/right eigenvectors at a*): weak additive power 1 comes from the rank-1 additive formula, as on the cycle. The fitted 0.178 n slope was with the free rate; the rank-1 slope with mu_1 is 0.142 n. Strong relative base is q^2 (ln 9 at q=3 to 3 digits) with an n^-4 prefactor.
- S9: rank-1 with exact c_1/A and lambda_1 matches exact T to <0.35 gates (weak cells, n=10..20) and within 3% (strong relative). Strong relative unstarred in the summary table.
- S3 surprise (q=3): row 0 is the weak argmax only at late depth. Strong-relative row has a 9-way tie at q=3, n=14 (unexplained).
- The group computer became unreachable mid-run (stale VPN tunnel utun4 on the laptop). q=3 rows n=13..24 and contender sets n=15..20 are not done; remote state is in ~/rqc_t2/s3logs (s3_all2.sh, s3_next.sh).

## 2026-12-13 -- q = 3 checks, simplified comparison figure
- The group computer came back. The Nov 29 remote runs had all finished. Merged into results/labels_s3.json (all-label n<=16, contender sets to n=20, q=2,3) and results/row_exact_q3.json (n=13..24).
- S3: winners unchanged through n=20 at both q. Weak runner-up ratio rises to 0.88 at n=20.
  - Strong-relative ties are exact equalities among rows the sweep has not yet reached in the current period.
  - The earlier killed n=16 analysis came from the old loader; rerun peak RSS was 6.3 GB. Not memory-capped.
- S9 at q=3: rank-1 forms with exact eigenvectors are within 1.5 gates (weak cells) and 4% (strong relative). The cover-time quantile matches exact strong additive to the gate.
  - Mean cover/n^2 reaches 0.1153 at n=480 against 1/v = 0.1125.
  - At q=3 the L1/P(not covered) ratio drifts 1.29 -> 1.61 (n=13..24). Not understood; it only affects the n^1.5 term.
- The user asked for a simpler comparison figure: one panel, T/n vs n <= 100, exact points and the two forms only.

## 2026-12-13 -- permuted spiral (user's test of the "geometry, not ignorance" explanation)
- Ensemble: one uniformly random leaf order, kept for the whole circuit. The kernel is the spiral's depth-t kernel averaged over leaf relabelings. Code permuted_avg.py; exact data: dense orbit-averaged n <= 12, lumped single rows n <= 24 (group computer).
- Strong additive: T_perm / T_spiral = 0.92-0.96 at every n = 10..24, no trend. T/n^2 tracks the spiral (0.613 vs 0.645 at n = 24), not the star (0.492).
  - T_perm <= T_spiral exactly: L1 is convex and pi is relabeling-invariant.
  - Counting the sites the perturbation has reached needs no order, so T_perm >= n^2/v - O(n^1.5) (heuristic).
  - Leading term unchanged: the n^2 is dynamics (fronts), not observer ignorance.
- Weak additive: ignorance matters. The effective amplitude eps*lambda_1^-T is flat in n for the permuted spiral (ln A = -0.05 +- 0.07, n = 12..24); the spiral's grows ~ n^0.8 -> n.
  - Reading: the spiral's n comes from correlations between leaves adjacent on the hidden ring, visible only to someone who knows the order. Relabeling-invariant statistics keep only an O(1) part.
  - Tentative (n <= 24).
- Anticoncentration is identical by construction. Strong relative is 1-3% faster than the spiral.
- S3 for the permuted ensemble: weak argmax is row 0 (n >= 6). The strong argmax is the single-non-identity class at every n <= 12 and eps.

## 2026-12-13 -- spiral with a fresh random order every sweep (random-permutation scan)
- Exact via an exchangeable lumped chain (hub, marked leaf, visited/unvisited counts): sweep_permuted.py, n <= 400. Gates against the dense average over all orders at n=4..6 agree to 6e-13.
- Strong additive T(1e-2): 84 / 155 / 232 at n = 12 / 20 / 28, against star 127 / 230 / 337 and spiral 115 / 271 / 489. T/(n ln n) is 2.94 (n=8), 2.12 (100), 1.89 (400), still falling: n ln n-like, not n^2.
  - Fresh randomness per sweep destroys the ring geometry. A fixed order (known or unknown) keeps it, which is consistent with the geometry explanation.
- Faster than the star at every n >= 8 for all four readouts at matched gate count. This is NOT a censoring violation: at matched star depth the censored circuit has only ~1/H_{n-1} of the gates.
- Direct per-realization censoring check (scratch, n=6..10, 3 seeds, greedy no-repeat-until-all-touched deletion, forward-sector stand-in for strong):
  - Strong additive: never improved by censoring.
  - Weak additive (row 0): one instance improved, n=6 seed 1 depth 11, by 0.65%.
  - The user says the censoring construction is subtler; awaiting their explanation.
- S3 caveat: at n=5 the weak argmax is hub 0 / all leaves 1, not row 0. A1 fails mid-sweep (strong additive 0.058 at n=5) and holds at sweep boundaries.

## 2026-12-13 -- quenched star (one fixed random spoke sequence, known)
- graphs/star/quenched.py (exact): strong additive is 15-40% above the averaged star at n = 8..24. Relative strong and anticoncentration are about equal to it.
  - At n <= 24 the strong-additive T/n (13-17, noisy across seeds) is as high as the spiral's. I first called it n ln n-like; the exact data alone could not tell.
  - Strong uses max over {forward, reversed} x {same, mixed} kernels at n <= 11 and the forward word only above. Weak uses row 0 only above n = 11 (the weak argmax is word-dependent).
- graphs/star/quenched_cover.py (Monte Carlo cover-time proxy, worst start j, same words): exact/proxy = 0.81-0.93 at n = 12..24.
  - max_j T/(n ln n) is flat over n = 24..192 (3.7-4.5 at P = 0.1, 4.5-5.4 at P = 0.01), while T/n^2 falls 0.55 -> 0.10. So it is n ln n.
  - Knowing the sequence costs a constant factor, not the scaling. The overlap with the spiral at small n is a coincidence of constants (0.27 n^2 vs ~4-5 n ln n cross near n ~ 60).
- Summary across five ensembles: strong additive is n^2 exactly when one order is kept for the whole circuit (known or unknown). Fresh randomness per sweep or per gate gives n ln n, and so does a fixed random sequence. Observer knowledge changes constants: spiral vs permuted ~5%, quenched vs averaged star ~15-40%. For weak additive it changes the spiral's ln n term.

## 2026-12-13 -- quenched star, 20 sequences (group computer)
- Data in graphs/star/results/quenched.json (gitignored): dense n = 6..11 and forward-word rows n = 12..24, 20 sequences each; rows n = 25, 26, 10 sequences; cover proxy n = 12..384, 20 sequences, M = 2000. n = 27, 28 not run (a row at n = 26 already costs ~700 s).
- Forward-only vs the {fwd, rev} x {same, mixed} max (dense, n = 6..11, 120 cases): median T moves 0.03 gates, max 22 gates (+19%), median T/n unchanged to 0.1%.
- Strong additive T(1e-2)/n, median [IQR]: 10.9 [10.3, 11.4] at n = 8, 15.1 [14.0, 15.7] at n = 24, 14.8 [14.0, 16.3] at n = 26. Seed spread is wide (min-max 12.5-19.3 at n = 24).
- Exact/proxy (P = 0.01), pooled over 260 (n, sequence) pairs at n = 12..24: median 0.861, range 0.67-1.00, per-n medians 0.81-0.88 with no drift.
- Proxy x 0.861, median T/n: 16.0 (n = 32) -> 23.1 (n = 384). T/(n ln n) falls 4.63 -> 3.88. Over n = 32..384 the local slope of T/n in ln n is 2.9, against 1.2 for the averaged star's depth form over the same range. [P]: assumes the exact/proxy ratio holds at large n.
- Figures: figures/five_ensembles.png (pink now median + IQR band of 20), figures/quenched_star_large_n.png (log-n axis to 400 with the sweep-permuted spiral and the averaged star).

## 2026-12-14 -- fixed-sample spiral variants A (fresh order per period) and B (random start per period)
- Code: ensemble option in graphs/star/quenched.py and quenched_cover.py ('star' default unchanged, 'sweep', 'rotate', 'spiral'). Data (gitignored): results/quenched_sweep.json, quenched_rotate.json, quenched_typ.json.
- Gates: the star word is bit-identical. 'rotate' with r = 1 every period reproduces the spiral's exact values at n = 6..8 to 2e-13.
- Exact strong additive T(1e-2)/n at n = 24, median [IQR]: A 8.59 [8.55, 8.60], B 14.16 [13.81, 14.80]. References: spiral 15.4; quenched star 15.1; averaged star 11.8; averaged fresh-order spiral 8.08. n >= 12 values are forward-word only. Dropping the reversed prefix moves these words more than it moved the star's (median 0.6-0.8 gates among affected cases at n <= 11, up to +14%), so these are lower bounds.
- A answers the knowledge question: the fixed sample costs +6% over the averaged fresh-order spiral at n = 24, against +28% for the fixed star over the averaged star. So most of the fixed star's extra cost comes from uneven coverage (some leaves untouched for ~n ln n gates), not from the observer knowing the sequence.
- B, typical-start cover proxy (start on leaf 1, 200 samples, 5 words), n = 128..16384: T/(n^1.5 ln n) = 0.43-0.46 (median), flat over a factor 128 in n. T/n^2 falls 0.19 -> 0.033. So T ~ n^{3/2} ln n, as the nucleation-and-growth heuristic predicted. Heuristic constant: 1/sqrt(v) = 0.52 (v = 3.75); measured 0.43. [P] proxy.
  - Mechanism (relabelled ring picture): a random restart moves one site, the one the staircase just finished on, to a random place on the ring. If that site carries the operator, it seeds a new covered stretch that grows from both ends. Stretches seeding stretches give exponential growth at rate ~sqrt(v/n) per period.
- Same protocol, references: A T/(n ln n) = 1.87-1.90 flat; fixed star 2.4 -> 2.2 drifting down; spiral T/n^2 -> 0.250. The exact front theory gives 1/3.75 = 0.267 for the spiral, so the proxy's constants are not exact (probably because it tracks star positions rather than ring sites). Only the scalings are meant to be read from it.
- Censoring: B is the spiral with about 1/3 of its gates deleted (the skipped chunk is uniform, mean ~n/2 per period). At matched undeleted length, B's cover time is 1.07x (n = 128), 0.87x (256), 0.55x (1024) and 0.20x (16384) of the full spiral's. [P]: past n ~ 200, deleting gates speeds the spiral up, by a factor ~ sqrt(n)/ln n. At n <= 24 (exact) there is no such effect.
- Exact/proxy ratio (worst start, P = 0.01) at n = 12..24: A 0.757 (drifting down 0.78 -> 0.74), B 0.908 (drifting up 0.88 -> 0.94).
- Figure: figures/quenched_variants.png.
