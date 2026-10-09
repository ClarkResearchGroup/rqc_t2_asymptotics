# Where would larger n be informative? (2026-10-07)

Read-only survey of notes and cached results; nothing was run. Numbers are quoted from
the per-family notes (sources: `status/provenance.md`, family READMEs, `theory.tex`,
`working_notes.md`, `auditor_suggestions.md`). "Calc" marks arithmetic on stored numbers
done during this survey. q=2 unless stated.

## Conclusion

Larger n would change a verdict in four places, ranked by payoff per cost:

1. **Brickwork open anticoncentration** (and relative_weak): MPS cost is linear in n, so
   n=512 and 1024 are cheap. Decides whether the imported form's drift persists or saturates.
2. **Star strong rows** (additive, relative): a lumped chain to n of order 300 would test
   the K=1.00 coefficient and the relative row's rising ratio. Cost unknown until timed.
3. **Complete anticoncentration / relative_weak**: the weight-1 label's margin over its
   competitors needs n above ~400 on a block route (not run).
4. **Perfect-matching strong rows**: the limit is label identification (reach 80), not the
   value (reach 4096). Needs a run under the 600 s cap.

Larger n would not help: cycle and path (exact data stop below where competing forms
differ), tree (orbit-count wall, n≈33), the brickwork open/peri rows limited by the class
route (identification stops at 12-16), and every row marked S. The kernel commit
ad7e5cb adds about 2 to n on cycle and path only and changes no verdict (last section).

**Verdict codes.** **S** larger n uninformative, settled. **K** larger n would pin the
constant. **F** larger n needed to distinguish named competing forms. **X** larger n out
of reach, or the wrong lever (the lever is named).

**Yardstick.** The goal is a headline form C·ln(n/eps)+O(1) with constants exact at large
n and small eps. That form is the depth law only for the PM weak notions and brickwork
anticoncentration / relative_weak. The graph families have T = Theta(n log n) in
single-gate layers, and every strong relative row (and brickwork strong rows) is Theta(n)
or Theta(n^2); there the target is the leading constant plus an O(1) or O(n) remainder.

## Table

| Row | Reach (route) | Form, how established | Convergence at last n | V |
|---|---|---|---|---|
| **PM** gap | 1024 (shell chain) | 2/(q²+1)+1/(n-1); 1/n term derived | (λ1-λ∞)(n-1) = 1.193, 1.025, 1.010, 1.0045, 1.0021 at n=16..256; 1.000518 at 1024 | S |
| PM anticonc. | 1024 | ln(γn/ε)/ln(1/λ*), γ=2.159340 derived | residual (derived γn) +0.0011 at 256, -0.0043 at 1024. Local dT/dln n 0.951/0.916/0.874 (ε=1e-1/-2/-3) vs 1.0914: ε in the elbow | S (lever: smaller ε) |
| PM rel. weak | 80 (exact pair chain, memory-bound 1.89 GB) | anticonc. form with ε→ln(1+ε); derived | residual +0.017 (ε=1e-2), +0.021 (1e-3), n=36..80 | S |
| PM add./meas. weak | 1024 value; 80 identified | derived, no fitted constant | residual +0.0199 (128), +0.0060 (512), +0.0034 (1024); deep +0.0019. Upstream n=8192 has opposite sign, unreconciled | S |
| PM add./meas. strong | 4096 (marked chain); 80 identified | zero-parameter Lambert-W form | ε=1e-2: +2.5 (16), +0.41 (80), -0.112 (4096); ε=1e-20: -0.0008. Slope deficit 0.154→0.0133 (n=256..4096), local exponent 0.87–0.90 | F (X for n>4096) |
| PM rel. strong | 1024; 80 identified | 1.512942 n − ln n/g∞ + ln(1/ε)/g∞ + K₂ (K₂=2.9289 fitted) | exact/form at ε=1: 191.212/191.290 (128) … 1544.601/1544.616 (1024); local slope 1.5117 vs 1.512942 | S |
| **complete** gap | 8192 (weight chain) | n(1-λ1)=6/5-4/(5n)+c/n²; leading derived | Rayleigh residual ~4e-16; c → -2.935 | S |
| complete anticonc. / rel. weak | 256 computed (curve to 2470); ~64 identified, certificate to 192/256 | ln((1-q⁻²)n/ε)/ln(1/λ1)+O(1), derived | fitted (3/4)(n+2): -0.264 layers at 256. Dominance margin 0.199→0.023 nats over n=32..192 (~5.4/n) | F |
| complete add./meas. weak | exhaustive to 64; plateau to 128 | sqrt(2(1-q⁻²)n/π)·λ1^T, derived | B/√n 0.72706 (16) → 0.69297 (128) vs limit 0.690988; closed − exact = -0.306 layers at 128 | S |
| complete add./meas. strong | 4096 (mixed chain); 64 identified | n(K ln n + ln(1/ε)/θ1)+O(n), K=0.75(q²+1)/(q²-1) derived | doubling slope 2048→4096: 1.2537 vs K=1.25 (+0.30%); O1(ε=1e-2)=1.64, 1.64, 1.70, 1.76 (q=2..5), spread 5–10% across ε; zero-parameter line undershoots 9–14% | K for leading; X for the O(n) term (needs T0 theory) |
| complete rel. strong | 256 amplitude; wall n≈518 (float64) | 1.155245 n² + amplitude, derived | depth error 0.000% at n=32,48,64 (checked only to 64). Mixed-over-same margin follows ln(1219.5/n) | S for form; X for identification (predicted crossing n≈1220 > wall) |
| **star** gap | 1024 | n(1-λj)→j(1-q⁻²), derived | n(1-λ1)=0.75043 at 1024; Richardson 0.750003 | S |
| star anticonc. | 448 (wall n≈512, float64) | c_anti=1/√6, derived | A/n=0.409471 vs 0.408248 (0.30%); depth residual +1.69 layers at 256, flat | S |
| star rel. weak | 448 value; 60 identified | c_lead=3/√2 derived | A/n=2.1116 vs 2.1213; T₂design−T_anti = 2.1824 n vs 2n ln3 (0.67% low). Max over leaf weights full only to n=60, margin for excluded weights not recorded | K (identification n=60→448 is the cheap lever) |
| star add./meas. weak | amplitude 448; depth 6..448; label claim to n=24 | derived | depth error 0.22% at n=448 | S (label claim n≤24 is the weak point) |
| star add./meas. strong | 40 (exact crossings) | n(K ln n + ln(1/ε)/(1-q⁻²)), K=1.00; h(q)=0.7718, c(q)=0.9752 fitted on far window | form/exact 1.0115, 1.0025, 1.0002, 0.9991 at n=16,24,32,40; exponent 0.238 vs 0.250; runner-up ratio 0.425→~0.36, falling | K |
| star rel. strong | 40 | 1.848 n²+4.68 n derived vs measured 1.800 n²+25.9 | measured/predicted 0.854→0.924 over n=6..40, still rising | K |
| **cycle** gap | 24 values; closed form any n | 2[1-2c cos(π/n)]/n, derived | n(1-λ1)=0.4137 at 24 | S |
| cycle anticonc. / rel. weak | 18 (single row) | ln(a n²/ε)/ln(1/λ1), a=4s²/π² derived | A/n² 0.04388…0.04480 (n=8..18) vs 0.04503; rank-1 handover Θ(n⁴) vs reach Θ(n log n), crossover n≈12–13, plateau spread 1.1% at 18; rel. weak = anticonc. checked n=7..10 only | X (lever: smaller ε, or collapse in jπ/n) |
| cycle add./meas. weak | 14 exact; moments to 256 | A=(2s/π)κ n, κ=0.6743340 derived limit law | full asymptotic form leaves -4.4 layers at n=14 (q=2); n(E−κ) between 0.3 and 1.3; argmax 0^n verified n=6..10 only | K |
| cycle add./meas. strong | 16 exact; rank-8 (approximate) 18, 20, 22 | ln(A_mix/ε)/ln(1/λ1); A_mix has no closed form | A_mix n³/q^n = 16.6…23.9 (n=6..16), then 21.9 (32), 10.7 (512): peak at n=16. Rank-8 T/n² 1.758→1.710→1.668 (calc), already below 1.733 | F (n^{7/2}(ln n)^{3/2} vs n^p, 3<p≤3.5 with a log); X: needs mixed-sector u1 |
| cycle rel. strong | 16 exact (reach to 18) | 3.46574 n², derived leading | T/n² (ε=1e-3) 3.137, 3.196, 3.216, 3.223, 3.226 (n=8..16) vs 3.466; derived-form residual 1.1–10 layers | X (2^n wall, no lumped route) |
| **path** gap | 10 verified; closed form any n | (1-0.8cos(π/n))/(n-1), derived | n(1-λ1)=0.2158 at 24 | S |
| path anticonc. / rel. weak | 10 exact; amplitudes to 512 (transfer matrix gate 1.4e-14, n=4..199) | closed-form amplitudes | n²(A/A_lead−1)=57.5736 vs 57.5727, flat n=32..512. Rank-1 amplitude ceiling costs 2.9% of depth at n=128, falling 1/ln n (F85 open) | S |
| path add./meas. weak | 10 exact; forms to 512 | A=0.414739 √n | amplitude exact/asymptotic 1.7528/1.2525 (n=8), 1.9101/1.7151 (n=16): 40%→11%. Crossing "n~32" extrapolated from 3 points, not to be quoted (F111) | K (exact data stop below the form's verified box n≥32) |
| path add./meas. strong | 14 exact (chart says 10) | A=4π²q^n/((q-1)²n³), rank-2 | model − exact relative -2.2e-7 … -9.5e-3 (n=4..14), growing monotonically (6.8 layers at 14). T_reach local exponent 2.410, 2.056, 1.910, 1.853, 1.836, 1.864, 1.913, 1.959, 1.992 (n=4→6 … 48→64), non-monotone | F (is the drift O(n⁻¹ ln(n/ε))?) |
| path rel. strong | 8 (chart); 10 amplitude | 6.93147 n² = 2× additive | amplitude ratio to additive measured to 6e-15 (q=2..11, n=4..64), not derived | S for constant; X for larger exact n |
| **brick/open** gap | 256 (decay rate); eigensolve 12 | Deneris Thm 1 closed form | matches 2e-16 | S |
| open anticonc. | 256 (MPS, single label; bond 37, cost linear in n, 8 s at 256) | T=4.4814 ln(0.30396 n/ε), imported | residual [-0.14,+0.79] layers; drift +0.32 per ln n at every ε, unexplained. dT/dln n (ε=1e-2) 4.89 (64→128), 4.69 (128→256) vs 4.4814 (calc) | F (drift persists vs saturates); cheap |
| open rel. weak | 256 value; 16 identified (class route; cache stops at 14) | paper form f, imported | residual +1.022→+0.724 across ε at n=256; d(resid)/d ln n peaks +0.40 at n≈96, +0.23 at 256; extrapolations ~1.2 (a+b/√n) vs ~2.1 (a+b/ln n) | F; identification beyond 16 is X (needs proof, not n) |
| open add./meas. weak | 14 (exact classes) | R·√n=k(q)+O(1/n) claimed | k(q) 1.25→1.60 over n=6..24, not plateaued; slope 5.8/ln n at n=12→14 | X (MPS cannot read max_a or sum\|·\|; χ² bound unbuilt) |
| open rel. strong | 10 (crossing at ε=1e-2) | linear 6.36 layers/site, 3-point fit | increments 6.50, 6.22, 6.05, 5.95, 5.91 (n=6..16), still falling; candidate 6.2126 removed as unverified, n=16 sits below it | F; X (class route stops at 16) |
| open add./meas. strong | 14 | linear in n, shape only | increments 3.17, 2.79, 2.58, 2.45 (n=6..14), falling, no limit | F; X |
| **brick/peri** gap | 40 (decay rate) | open², Deneris Cor. 1 | to 1e-3 (8e-5 at q=3) | S |
| peri anticonc. / rel. weak | 40 (MPS; bond 16, 63, 187, 239 at n=12, 20, 32, 40, not saturating) | ring band sum; λk derived, Ck verified not derived | residual ≤0.0009 layers (band sum), ≤0.094 (leading), n=6..40, q=2,3; rel. weak identified to 12 only | S for form; identification X |
| peri add./meas. weak | 14 | none | R = 0.962, 0.608, 0.425, 0.369 (n=6..12); R√n 1.72, 1.34, 1.28 not flat | F; X |
| peri rel. strong | 12 | linear 2.94 layers/site (n=6..12) | increments 3.02, 2.93, 2.89 falling; ln(A_rel/A_add) slope ~0.65/site vs ln2=0.693 | F; X |
| peri add./meas. strong | 14 | linear, ~0.70 n gates/site | gates/site/n 0.77→0.70; increments 1.51, 1.32, 1.23, 1.20; amplitude exponent 0.53→0.63 | F; X |
| **tree** gap | 31 lumped; 255 TTN-DMRG | 0.33777/(n-1); no closed form | μ(2)=0.337679, 0.337772, 0.337774, 0.337774 at n=31, 63, 127, 255 | S |
| tree anticonc. / rel. weak | 31 (Aut-lumped, all-zero row) | 2.96(n-1)[ln(1/ε)+ln(0.146n+1.35)]; amplitude fitted n=11..31 | T/(n-1) 20.43, 24.43, 25.48 (n=7,15,31); A_eff 1.40, 3.76, 5.73 | F (A_eff linear in n vs slower) ; X |
| tree add./meas. weak | 31 (all-zero row; 10 identified) | 2.96(n-1)[ln(1/ε)+0.42] | T/(n-1) 19.62, 21.94, 21.57; rank-1 amplitude 1.05, 1.37, 1.64, 1.65, 1.52, 1.53, 1.38 (n=7..31); ln A_eff mean 0.436 vs 0.42 | K; X |
| tree add./meas. strong | 31 exact, orbit route (n=32,33 float32 lower bounds) | R2 (derived heuristic), R1 conditional; ln A1 growth law parked | T/(n-1) leaf 24.60, 33.46, 41.52; per-doubling 8.85, 8.07 falling (two increments only). ln A1 root 0.869, 2.736, 5.044. Held-out n=63 prediction: ln A1(63)=7.23±0.41 | F (s·log₂n with s∈[1.88,2.50] vs v*·log₂n); X |
| tree rel. strong | 24 (lumped mixed orbit-max) | n ln q lower bound derived; fitted slope ≈1.05 n; offset measured | T/(n-1) 36.9, 62.5, 103.1 (n=7,15,24, calc) | K; X |

## Notes on the ranked items and the less obvious verdicts

**Brickwork open anticoncentration.** MPS bond saturates at 37, cost 8 s at 256, error
bar 8.8e-6. The imported form's residual drifts +0.32 per ln n at every ε. If it persists,
the imported constant is wrong at O(ln n) and the headline form fails; if it saturates,
the O(1) is pinned. The local slope is still falling toward 4.4814 from above. The same
data separate the relative_weak extrapolations (1.2 vs 2.1 layers). Larger n cannot fix
identification: relative_weak is a lower bound above n=16 until the diagonal collapse
(proved at odd depth only) and the dominant label are established.

**Star strong rows.** Exact crossings stop at n=40, while the lumped chain (2n states) and
the amplitude reach 448 (float64 wall n=384 for the mixed reference). The 1.00 coefficient
rests on four points and two constants fitted in a far window, with no flatness test across
doublings. The notes do not say why crossings stop at 40 or give a cost.

**Complete: dominance, not depth.** The depth forms are checked and derived. The open
quantity is the shrinking margin between the weight-1 label and its competitors. Auditor
F110 notes three fitted laws crossing zero at n≈474, n≈2.2e4, or never; only n above ~400
decides. The relative_strong crossing lies beyond the float64 wall, so it is out of reach.

**Perfect matching strong rows: identification, not value.** The dominant-label search and
cross-sector check reach 80 (100 for the all-h search under the old 120 s cap: 70.5 s at
n=100); scaling under the 600 s cap is not recorded. Larger n of the value does not shrink
the residual at fixed ε: it plateaus at the dropped-origin B/τ1 term (-0.31 at ε=1e-1,
-0.027 at 1e-9, -0.009 at 1e-30 as n→∞), closing only as 1/ln(1/ε), so ε is the lever.
Above 4096 the additive floor is 2.4e-12 and needs a better-conditioned cross_pair_law.

**Cycle and path.** Cycle A_mix n³/q^n peaks at n=16, so any fit on the exact range
extrapolates wrongly (2.2× at n=512); competing forms differ only beyond the peak. Path
forms are verified from n=32 and exact data stop at 14: the 11% amplitude residual at n=16
is the join between them, and the model-vs-exact drift grows with n.

**Tree: the ceiling is the orbit count.** Full-Aut orbit counts A(h) = 2, 6, 42, 1806,
3263442; n=31 already needs 3.3M (root) to 29.1M (deepest leaf) states, n=32 about 260M,
n=63 about 1e13. No exact T or ln A1 exists beyond n≈33. TTN-DMRG gives μ to n=255 but its
amplitude fails at n≥63 (precision floor); a Q-gauge solver is the lever
(`prediction_tight.md` holds the frozen n≥63 prediction). Even a perfect A1(63) would not
give T at fixed ε: `crossover_tight.md` finds T/(n-1) ≈ v*·log₂n + O(1) at fixed ε, with s
governing only ε ≲ n^(-κ'). Small ε is the headline regime, so s(q) is still the needed
quantity.

## Kernel commit ad7e5cb

Per `OPTIMIZATIONS.md`: 4.5–7.7× per layer single-vector, 3.2–5.2× batched at n=16–20,
for `graphs/*` edge_averaged only. That is about +2 in n on the dense and rank-8 routes
(requester's estimate: exact n=18, rank-8 n=22; cycle's rank-8 points already reach 22, so
24).

- **cycle**: exact 16→18 (rel. strong, add. strong); rank-8 22→24 (approximate; in the
  tree analogue rank-8 mixed values were 0.7–8.4% low). Still short of the A_mix peak's far
  side (n≳32), so F/X stands.
- **path**: exact 14→16 for add./meas. strong and weak. One more point on the drift and
  amplitude-residual series; a check on F111, not decisive.
- **tree, complete, star, PM, brickwork**: no effect (lumped, chain, or MPS routes).

The routes that would change verdicts are the MPS at n=512/1024, the star lumped chain at
n≈300, the complete block route at n>400, and the PM stab-chain under the 600 s cap.

## Stale or inconsistent inputs found while surveying

`status.json` shows cycle add. strong 16 (rank-8 exists to 22) and path add. strong 10
(exact to 14). Brick/open relative_weak and brick/peri anticoncentration / relative_weak
are green on a single-label lower bound; relative_weak `identified_to` is 16 / 12.
Complete has no `identified_to` entry. Details in `status/provenance.md`, 2026-10-07
section.

Word count: 2597 (table included).
