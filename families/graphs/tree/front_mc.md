# Front-propagation MC on the tree (mixed sector) — results

Code: `front_mc.py` (simulator), `front_mc_analyze.py` (post-processing).
Data: `results/front_mc/q{2,8}_n{15,31,63,127}_{leaf,root}.npz` (gitignored),
16 runs, R = 2e5 (n<=31), 5e4 (n=63), 2e4 (n=127), t_max = 60 ring units,
checkpoints every ~0.25 ring units, wall time 19-131 s/run (all under cap).

## (a) Arrival time tau_w at farthest sites (distance k=2h) vs Gamma(k, a=q^2/(q^2+1))

q=8 matches the memoryless Gamma model well: mean/quantile agree to <2%, tail
log-slope agrees to 15-40% (shallower than -a, worsening with n). q=2 is
markedly non-Gamma: empirical mean and 0.999-quantile run ~30-55% above the
Gamma prediction, and the fitted tail slope (-0.25 to -0.31) is ~3x shallower
than -a=-0.8 at every n. Interpretation: the "do nothing if both endpoints
already identity" clause makes the single-hop hazard sub-Poissonian at small
q^2 (excitation must land on the *specific* forward edge, and the a-priori
excited-pair fraction w0 is smaller relative to 1-1/q^2 headroom), producing
a heavier tail than the pure-Gamma waiting-time picture assumes. This
sub-Gamma tail is consistent, not noise: it holds across all four n at fixed
q.

## (b) R_w(t) post-arrival relaxation

Amplitudes are small (|R_w| <~ 0.03 at its peak, ~t=5-10) and decay into the
per-site MC floor (a few x1e-4, set by sqrt(1/R)) within 10-20 ring units —
well before t_max. Consequently the late-time log-slope fit is unreliable at
this R: many fits are NaN (fewer than 5 usable points above 3x floor) or give
noisy/wrong-signed values, and none reproduce -mu(q) cleanly. This is a
genuine limitation of R at these n, not evidence against the -mu(q) decay
hypothesis — R_w simply needs either larger R or smaller amplitude thresholds
than this budget delivers.

## (c)/(d) S(t) = sum_w |D_w(t)|: noise floor, t*, and late slope

The stated per-site MC standard error is ~0.5/sqrt(R); summed in absolute
value over all n sites this gives a floor scaling ~ n/sqrt(R), NOT a fixed
1e-3. Measured floors (median S(t) at late t): q=2 leaf 0.0115 (n=15) up to
0.315 (n=127); q=8 leaf 0.0034 (n=15) up to 0.090 (n=127) — i.e. the floor
already exceeds 1e-3 everywhere, and exceeds 1e-2 for n>=63 at both q. So
t*(1e-3) is unresolvable at every (q,n) tested, and t*(1e-2) is resolvable
only where the floor is comfortably below 1e-2: q=2 n=15 (t*=58.7, right at
t_max, low confidence), q=8 n=15 (16.1 leaf / 11.2 root) and n=31 (21.2 leaf
/ 14.5 root). These q=8 numbers sit ~3 ring units below the exact 1e-3
T_reach/(n-1) values (19.03/23.48 leaf, 14.43/17.33 root) — the right sign
and right order of magnitude for a looser (1e-2 vs 1e-3) threshold.

S(t)'s late-slope fits (also floor-limited) range -0.16 to -0.33 at q=2
(mu(2)=0.3363, a=0.8) and -0.40 to -0.85 at q=8 (mu(8)=0.8497, a=0.985),
systematically flattening (smaller |slope|) as n grows — an artifact of the
fit window shrinking as the floor rises with n, not necessarily a real
n-dependence of the physical rate. Root-probe slopes run closer to mu(q)/a
than leaf-probe slopes at matched n.

**Bottom line**: (a) is a clean, resolvable result (q=2 tail is genuinely
non-Gamma); (b)-(d) are floor-limited at this R budget — the numbers quoted
are the best available but should not be over-read as slope measurements.
