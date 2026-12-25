# Testing "T(eps) = t_cut + [ln(1/eps)+ln C]/mu_n, one universal C"

Code: `cutoff_test.py`. eps(t), A1, mu_n=(n-1)(1-lambda1) below are **exact**
(shape_lumped propagation / route-A / Lanczos lam_ritz); "model" = walk_fpp's
Model B (r=3). t_delay := ln(A1)/mu_n. 33 exact curves: q=2 n=7,11,15,23,24,31
(all orbit reps n<=15,23; root+leaf n=24,31); q=3,4 n=7,15 (root+leaf), n=31
(root only). n=31 deepest-leaf uses the cached T_reach(1e-3)/interpolated-1e-4
instead (regenerating costs thousands of wall-seconds, over the 600s cap).

**Shape confirmed, single constant refuted.** For fixed (n,v,q), offset
t_x - t_delay - ln(1/x)/mu_n (exact) is within ~0.1-0.3 of its converged
value by x=0.1: eps(t) looks like one exponential of rate mu_n past the
plateau, confirming the cutoff-then-exponential shape. But the offset is
not a universal O(1) constant:
- **Complete trees** (n=7,15,31), root-only or leaf-only (15 cases): offset
  drifts ~1 unit per doubling (exact, e.g. q=2 root: 0.03, -0.64, -1.35 at
  x=1e-4) — the same open drift already flagged for ln A1's growth law. One
  fitted C reproduces exact T here to mean |err| 1.1% (x=1e-4) / 1.8%
  (x=1e-3), worst case 3.4%/4.2%.
- **Incomplete trees** (n=11,23,24) and interior probes: offset spans +1.0
  to -10.6 (exact), factor ~6x10^4 in C, tracking known lopsided Q̂ on
  incomplete trees (shallow-hole-adjacent probes near -10 to -15,
  deep/leaf-like probes near 0). Complete-tree C applied to all 33 cases:
  mean |err| 5.4%/6.7%, worst 23%/30% — no single C fits everywhere.
- t_delay minus model t_0.5 ranges -2.5..+15.5 overall (-2.5..+4.9 on
  complete trees, still drifting with n): Model B has no fixed offset
  either (matches walk_fpp_tight.md).

**Verdict**: exponential tail at rate mu_n confirmed; "one O(1) constant C
for all (n,v,q)" false — stable on complete trees up to a slow, known
drift, but spans orders of magnitude once shape or depth varies.

Word count: 297.

## Model-only: T_pred/(n-1) = t_x0^model + [ln(x0/eps)+ln C]/mu(q)

Complete trees, root+leaf (q=3,4 n=31 leaf uncached; q=4 n=31 root: no A1).
t_x0^model, mu(q) n->inf: **model**; T_exact, t_delay: **exact**. Best of 8
configs (x0=0.1, mu_n, ln C=0; fitting ln C barely helps, 6.8/5.7 vs 6.1/5.3%):

| q,n,site | t_delay−t0.5^mod | err%(1e-3) | err%(1e-4) |
|---|---|---|---|
|2,7,root|-2.48|7.2|5.5|
|2,7,leaf|0.06|-3.1|-2.4|
|2,15,root|-0.56|3.8|2.9|
|2,15,leaf|3.27|-5.5|-4.9|
|2,31,root|1.88|1.5|0.2|
|2,31,leaf|7.27|-7.5|-7.6|
|3,7,root|-0.86|5.3|5.2|
|3,7,leaf|1.94|-10.0|-7.4|
|3,15,root|0.59|1.1|0.6|
|3,15,leaf|4.85|-12.4|-11.4|
|3,31,root|1.55|0.1|-0.7|
|4,7,root|-0.11|2.3|3.1|
|4,7,leaf|2.97|-13.8|-10.8|
|4,15,root|1.09|-1.7|-1.5|
|4,15,leaf|5.73|-16.2|-15.0|
|4,31,root|--|--|--|

Mean|err| 6.1%/5.3%, worst 16.2%/15.0% (8 configs: 5.9-8.6% mean, 13-25%
worst). t_delay−t0.5^mod drifts negative (n=7) to +3..+7 (leaf n=31): same
n-drift as section 1. Worse than plain Model B at 1e-3 (3.4% mean,
walk_fpp_tight.md): a tail stapled onto an early quantile doesn't beat
reading eps=1e-3 off Model B directly.

Total word count: 400.
