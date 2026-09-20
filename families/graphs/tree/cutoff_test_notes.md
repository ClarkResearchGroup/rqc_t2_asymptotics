# cutoff_test running log

Task: test working_notes.md's 2026-09-20-night conjecture "ln A1 = mu x
(cutoff time)", i.e. eps(t) ~ 1 until t_cut(v,n,q), then eps(t) ~
C exp(-mu_n (t - t_cut)), C = O(1) independent of (n,v); equivalently
T(eps) = t_cut + [ln(1/eps) + ln C]/mu_n with ONE constant C.

## Setup

`cutoff_test.py` drives `shape_lumped`'s exact deviation propagation
directly (same math as `shape_lumped.curve()`, reimplemented so the full
(T, eps) trajectory can be read off for FIVE crossings x = 0.5, 0.1, 1e-2,
1e-3, 1e-4, not just shape_lumped.curve's single `T_reach_0.001`), with
npz checkpointing so an expensive case can be advanced across several
sub-600s bash calls.

Timing calibration (q=2, mixed sector, single_zero query):
- n=7..24: 0.003s-25s to reach eps=1e-4. Cheap, always single-shot.
- n=31 root: 250.7s to eps~1e-4 (dim 6.5M) -- feasible in one 600s-capped run.
- n=31 leaf: dim 29.1M; measured 1.3-2.1s/LAYER and rising over the first
  300 layers (475s wall), with eps still at 1.57 (barely below the eps0=2
  start) -- the plateau itself would need several thousand wall-seconds
  even chunked across many <600s runs. Per "regenerate if needed and
  cheap", this ONE case (q=2, n=31, deepest leaf) is NOT regenerated;
  results/q_sweep/q2_n31_mixed_leaf.json's cached T_reach(1e-3) (exact) and
  T at eps=1e-4 (walk_fpp.exact_T4_raw's exact log-interpolation) are used
  instead, and x=0.5/0.1/0.01 are left blank for that one row.
- q=3, q=4 at n=31 root: 129.6s, 97.9s (same dim as q=2 root, cheaper
  because larger mu_n reaches eps=1e-4 in fewer layers).

## Cases run (all q=2 unless noted)

- n=7: all 7 sites (orbit reps 0,1,3; sites 4-6 duplicate 3 by symmetry).
- n=15: all 15 sites (orbit reps 0,1,3,7).
- n=11: all 6 orbit reps (0,1,2,3,5,7), from allv_n11.json's site list.
- n=23: 8 orbit reps (0,1,2,3,5,7,11,15), from allv_n23.json.
- n=24: root(0), leaf(15) only (allv_n24.json only has A1 at sites 12,13,
  neither of which has a curve run here -- skipped, not needed for root/leaf).
- n=31: root (q=2,3,4); leaf q=2 only (per task scope), from cache.
- q=3, q=4: n=7, n=15, root+leaf (A1 from mn_arity's route_a_q{3,4}
  files, which also carry the exact lam1 used for mu_n -- more direct than
  a tail-slope fit).

mu_n (a property of the transfer operator, not the probe site) is taken
per (q,n) from the most exact source available: `lam_ritz` in the stored
Lanczos json (n=23,24,31, q=2; mn_arity's lanczos for q=3 n=31), else the
exact `lam1` in mn_arity's route_a_q{3,4} files (n=7,15), else this
script's own curve tail-slope (n=7,11,15, q=2 -- curves reach 1e-4, deep
enough for a clean fit). A1(v) is read from allv_n{n}.json (route A, every
orbit rep, q=2 n=11,15,23,24), route_a_q{3,4}_n{7,15}.json (root/leaf), or
reference/amplitude.json (root/leaf, q=2,3, n=7,15,23,24,31); q=4 n=31 has
no A1 anywhere (mn_arity flagged it unreliable) so that case is left blank
throughout, matching pn_q_tight.md.

## Result: offsets t_x - t_delay - ln(1/x)/mu_n

(t_delay = ln A1/mu_n; if the conjecture held with one universal C this
offset would equal -ln(C)/mu_n, a single number independent of q, n, v, x.)

Full table: see cutoff_test_tight.md and results/cutoff_test/summary.json.
Headline: the offset stabilizes FAST in x (already within ~0.1-0.3 of its
x->0 value by x=0.5-0.1 for most cases) -- so *for a fixed (n,v,q)*, eps(t)
past the initial transient genuinely looks like a single exponential with
rate mu_n, confirming the qualitative "cutoff-then-exponential" shape.

But the offset is NOT constant across (n,v,q):
- Complete trees (n=7,15,31), root-only or leaf-only: offset drifts
  monotonically with n by about one "quantum" per doubling (q=2 root:
  0.03, -0.64, -1.35 at x=1e-4; leaf: 0.25, -0.41, -1.36), same order as
  the already-open "ln A1 growth law" drift in mn_exact_tight.md/
  amplitude.json. Restricted to these 15 (q,n,site) combinations, pooled
  std of the offset is 0.44 (x=1e-4), i.e. C is constant to within a
  factor of ~e^0.44=1.6 typically, ~e^1.0=2.7 worst case.
- Incomplete trees (n=11,23,24) and interior (non-root/leaf) probes on ANY
  tree: offset ranges from +1.0 to -10.6 (x=1e-4) -- a factor of ~e^11 =
  6x10^4 in C -- tracking exactly the already-known lopsidedness of
  incomplete-tree Q̂ (mn_exact_tight.md: "holes concentrate on shallow-side
  leaves"): deep/leaf-like probes give offset near 0, shallow-hole-adjacent
  probes (root and several interior sites on n=23,24) give offset near -10
  to -15.

## Best-single-C check (task 4)

Fitting one ln C (= -mu_n x mean offset at x=1e-4) to the 15 complete-tree
root/leaf cases and checking predicted T against exact T:
- On those SAME 15 cases: mean |%err| = 1.1% (x=1e-4), 1.8% (x=1e-3), worst
  case 3.4%/4.2%.
- Applying that SAME constant to all 33 cases (incl. incomplete trees and
  interior probes): mean |%err| jumps to 5.4% (x=1e-4), 6.7% (x=1e-3),
  worst case 23%/30%.
- Fitting C from all 33 cases instead: mean |%err| 7.2%/8.8%, worst case
  20%/26% -- there is no single C that is good everywhere.

Model (walk_fpp Model B, r=3) vs exact t_delay: t_delay - t_0.5^model
ranges from -2.5 to +15.5 across all cases; restricted to complete trees
it is calmer (-2.5 to +4.9) but still drifts with n (matches
walk_fpp_tight.md's own finding that Model B's per-doubling increment is
still converging toward v* slowly, not yet a fixed additive offset).

## Files

- cutoff_test.py: driver (run/analyze subcommands).
- results/cutoff_test/curve_q{q}_n{n}_m{marked}.npz: full (T,eps) curve
  per case (checkpoint format also used mid-run).
- results/cutoff_test/summary.json: full analyze() output.
