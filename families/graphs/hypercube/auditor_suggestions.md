# Auditor suggestions — Hypercube graphs

*Written by the auditors, worked by the Implementer. Per
`Planning/agent-team-layout.md`.*

Entry format:

> ### [correctness] <short title> — OPEN | APPLIED | REJECTED
> **Where:** file and line.
> **Finding:** what is wrong, and the concrete case that shows it.
> **Suggested fix:** or "unclear — needs discussion".

---

# Review 2026-10-21 (round 1), Adam Auditor

*Scope: `argmax_orbits.py` + `results/{argmax_orbits,collapse_check}.json`,
`results/exact_dense/*_n{4,8,16}.json`, `spectrum.py` + `results/spectrum.json`,
the coordinator's diff to `families/graphs/cycle/exact_dense.py`, and
`cluster/tasks_graphs/hypercube_dense.txt`. Interpreter
`/opt/miniconda3/envs/rqc-t2/bin/python`. All my scripts are in the session
scratchpad `audit/` (not in the repo). I edited no code. The n=32 jobs were not
touched.*

**Verdict: the Implementers' numbers are right.** I reproduced every one of
them with code that shares nothing with theirs except the definition of the
moment operator and the label projectors. Two of the coordinator's quoted
"known facts" are pre-asymptotic values, not late-time values (F-hc-1). The
rest of the findings are about provenance and labelling.

## Gates run (CONVENTIONS §11)

| gate | what I ran | result |
|---|---|---|
| (3) ORACLE | Weingarten twirl on {I, SWAP}, D=4, applied to the **full two-replica operator** at n=4 (256×256), K(b,a)=Tr[Π_a Φ(Π_b)]/TrΠ_b, both sectors. Compared against all 5 production routes: `apply_layer` (spectrum.dense_kernel, argmax_orbits.kernel_matrix), `apply_layer_numba` (the exact_dense route), `build_lumped_chain` with the trivial group, and `kernel_from_edge_table` | ≤5.6e-16 everywhere. Depth-2 Markov check ‖K₂−K₁²‖ = 1.4e-15 / 7.8e-16. **n=8 is factorised:** my 4×4 edge kernel from the n=2 oracle, assembled by my own bit code. It matches production to 2.8e-16 |
| (4) CORRUPTION | production with one edge dropped; production with edge (0,1)→(0,3), a non-edge; oracle with one edge dropped; oracle with the Weingarten weights swapped | rejected at 0.225/0.167, 0.225/0.200, 0.225/0.167 and 1.0/0.75 (same/mixed) |
| (5) ERGODIC CLASS | oracle **global** 4-qubit twirl as K_Haar | rank 2, ‖K_H²−K_H‖ ≤ 5.6e-16, ‖KK_H−K_H‖ and ‖K_HK−K_H‖ ≤ 1e-15, ‖K⁴⁰⁰−K_H‖ ≤ 5.4e-14. The mixed all-ones row is exactly δ (0.0). At n=8, lim K^T has rank 2 and equals `K.haar_kernel` to 4.9e-14. The routes' per-row π (`pi_for`) equals the oracle Haar rows to 8.9e-16. The argmax excludes the all-ones row, which is harmless: that row contributes exactly 0 |
| (6) ROUTE OVERLAP | my own dense propagator (numba, oracle edge kernel, own edges and Haar rows) against the 6 `exact_dense` JSONs, every T, L1/rel/diag | ≤9.4e-14 relative on every point. `exact_addstrong.json` n=16 mixed 205.04449263570748 vs 205.0444926357071. My own Stab(vertex) (3984 orbits) and Aut (402 orbits) lumped chains reproduce T_reach and the long tails |
| (7) FLOOR/PLATEAU/LIVENESS | all 6 dense curves | non-increasing; the local rate never collapses toward 0 at the tail; the final E sits far below the raw-gauge floor (deviation gauge) and is reproduced by independent code to 1e-14, so it is not a floor artefact. The near-zero r_loc on mixed n=16 L1 is an early-T plateau (L1≈2 while the row spreads), not a tail plateau |
| orbit counts | my own 384-element Aut(Q₄), checked edge-preserving, and Burnside | 6/22/402 (Aut) and 12/80/3984 (vertex stabiliser), matching every count in the JSONs |
| exact_dense diff | ran `git show HEAD:` version vs the edited one, default flags: path n=10 end/mixed, path n=10 zero/same, cycle n=9 probe/mixed | every JSON key except wall/mem is identical and the curves are bit-identical. `--also-rel` stops at the first T with both conditions (hypercube n=8: T=156) |

## Headline claims I tried to refute (all survived)

- **Certified argmax over all labels.** I enumerated all orbits independently
  at n=4, 8 and **16**, both sectors, and ran every orbit representative
  (803 at n=16) with my own propagator. Per-orbit T_reach agrees for all
  readouts and all 4 eps to ≤2.6e-14 relative. All 36 summary cells per (n,
  sector) agree on argmax orbit, tie count, runner-up and gap.
- **Eps independence beyond the grid,** for the pairs that decide the
  margins. The n=16 same-odd gap (single-one minus single-zero) shrinks
  1.61 → 0.55 → 0.23 over eps 1e-1 → 1e-6. Extended with the exact lumped
  tail, it converges to **+0.217** (L1, rel) and **+0.433** (diag) by eps =
  1e-20, so the order never flips. The even class (b=0 minus all-ones)
  converges to 11.057 / 11.057 / 22.113.
- **λ₁ and its visibility.** My eigsh on my own operator at n=16:
  - even block: 0.9384799196, then 0.9232736755 (×4)
  - odd block: 0.9372807753, then 0.9238785807 (×4)
  - mixed: the union of the two, top 8 levels
  
  My Aut-lumped b=0 chain gives a next visible level of 0.9083295839, so D(1)
  = 0.514 is confirmed. At n=8 the full-sector same vs mixed multisets agree
  to 7.9e-15.
- **Mixed n=16 single-zero tail.** These come from my own S₄ chain:
  - L1 is flat to 1e-3 from T=2456 (log₁₀E = −64.3) and to 1e-2 from T=933.
  - rel/diag are flat to 1e-3 from T=2365 (−57.7) and to 1e-2 from T=399.
  - The per-step L1 ratio is 0.940067 at T=510→511, 0.939589 at T=643 and
    0.9384805 at T=6000.
  - A_L1 = 2828.99 / 3096.51, late-sign s = +2828.99 / −3093.06, κ_C = 22.4261.
  
  All match the reports.
- **Staggered mode 1−2/n is a theorem.** It is more than a numerical
  coincidence; see F-hc-6.

---

### [correctness] F-hc-1 — two of the coordinator's n=16 mixed "late" numbers are pre-asymptotic: λ=0.940075 and rel/L1=3.79e4 — OPEN (hc_p32 bullet revised in round 2, see F-hc-10)

**Where:** the coordinator's known-facts brief for this audit (mixed
single-zero row, b=(1<<n)−2, n=16). `grep` finds neither number in any repo
file other than the Implementers' corrections, so nothing published is wrong
yet. Owner: coordinator.

**Finding.**

- **The λ.** The asymptotic rate is λ₁ = 0.9384799196, which is exact. It was
  found four ways: my eigsh, my S₄-lumped chain, the Implementers' lumped
  chain, and their eigsh. No row in the class can decay more slowly than that
  asymptotically. 0.940075 is a per-step ratio near T≈510. The dense curve
  ends at T=643 with a ratio of 0.939589, still moving. The local rate is
  flat to 1e-3 only from T=2456, at E≈1e-64. (The Implementers found this too.)
- **The rel/L1 ratio** (not flagged by the Implementers). It is not
  converged either. It is 3.44e4 at the dense end (T=643), 2.27e4 at T=1000,
  1.44e4 at T=2000, and 1.214e4 from T≈8000. So the late value is **2.8×
  below the dense-end value and 3.1× below the quoted 3.79e4**. The n=4 and
  n=8 values (5.742, 74.30) are converged.
- **Mechanism.** Two modes are visible at the label with opposite-sign L1
  coefficients (+2829 / −3093; κ_C = 22.4; D = 0.020):
  - the even-block top 0.9384799 and the odd-block top 0.9372808
    (prop:mixedparity);
  - the even/odd splitting falls from 0.083 to 0.039 to 0.0012 over n = 4,
    8, 16.

**Suggested fix.**

- In any status or summary row, replace the n=16 mixed λ with 0.9384799196,
  labelled "[exact, lumped Stab(b) chain + class eigsh]". Relabel 0.940075 as
  "per-step L1 ratio at T≈510, pre-asymptotic".
- Replace late rel/L1 with 1.214e4, labelled "[exact lumped, T=8000]", or
  quote "3.44e4 at T=643, not converged".
- Do not fit an exponential to the dense mixed n=16 tail.
- For hc_p32: the run stops at L1<1e-4 and rel<1e-4, and the even/odd
  splitting will be smaller still at n=32. No late λ or rel/L1 ratio may be
  quoted from it. T_reach values from it are fine.

### [correctness] F-hc-2 — `exact_dense.py` JSONs do not record their stop flags, and `peak_mem_MB` is in KB on macOS — OPEN

**Where:** `families/graphs/cycle/exact_dense.py:216-235` (`rec`) and
`:223-224`. Owner: coordinator.

**Finding.**

- **Stop flags.** The hypercube n=4, 8, 16 JSONs ran to T_final =
  115/279/481 (same) and 136/336/643 (mixed), with E down to 1e-13 and
  1e-15. The default `--stop-l1 1e-4` would have stopped mixed n=16 near
  T=245. So non-default stops were used, and the file cannot say which. The
  new `--also-rel` is not recorded either. Only `reached_stop` is.
- **Memory units.** `ru_maxrss/1024` is KB on macOS, where `ru_maxrss` is in
  bytes. Every laptop-produced JSON shows ~1.2e5 "MB", including n=4. My
  re-runs show the same. It is correct on Linux and the cluster.

**Suggested fix.** Add `stop_l1=a.stop_l1, stop_rel=a.stop_rel,
also_rel=a.also_rel, tmax=a.tmax` to `rec`. Use `ru_maxrss/(1048576.0 if
sys.platform == 'darwin' else 1024.0)`. **Apply only after the running path
n=32 chain finishes:** both changes alter the JSON bytes, though not the
curves.

### [correctness] F-hc-3 — hc_z32's stated purpose ("deep tail to rel<1e-5 for lambda_1") is not guaranteed by its stop rule — WITHDRAWN in round 2 (the D trend reverses at n=32; see F-hc-8)

**Where:** `cluster/tasks_graphs/hypercube_dense_submit.sh:3`, line 1 of
`hypercube_dense.txt`. Owner: coordinator.

**Finding.**

- At b=0 the next visible level is the second k=0 level, because the k≥1
  shells are invisible by Aut symmetry.
- D(1) falls 5.24 → 1.38 → 0.51 over n = 4, 8, 16.
- At n=16 the second mode carries almost the same L1 amplitude as the top:
  A_L1 = 2.97 vs 3.15.
- At n=16 the b=0 local rate first became flat to 1e-3 at E≈10^-4.1 (L1 at
  T=166, rel at T=194).
- If D keeps falling, the n=32 tail at rel=1e-5 may still be pre-asymptotic.
  That is the F-hc-1 failure mode in the same sector.
- The mixed n=16 L1 has a 21-point self-flat window (T 622–642) at 0.06228,
  1.9% off the true rate. A self-consistency window is therefore not a
  flatness test.

**Suggested fix.**

- Quote a λ₁ from hc_z32 only if `flat_from(r_loc, r_ref, 1e-3)` (as in
  `argmax_orbits.py:480`) holds against a reference rate that does **not**
  come from the same curve.
- Absent an independent n=32 eigenvalue, report the tail rate as "local rate
  at T_final, flatness not certified". Also report the drift of r_loc over
  the last 100 layers.

### [correctness] F-hc-4 — collapse-report prose: the n=8 same-even diagonal argmax at T=4–6 is a 2-zero orbit, not a "6-zero orbit" — OPEN

**Where:** the Implementer's Task 3 table, row "n=8 same even". Owner:
argmax.

**Finding.** `collapse_check.json` (n8_same, parity 0, T=4–6) lists
`01111110, 10111101, 11011011, 11100111`. Those are **two** zeros at an
antipodal vertex pair (Hamming distance 3), with 4 labels and dmax 63.03 /
29.75 / 15.38. I reproduced the same sequence (all-ones T≤3, antipodal zero
pair T=4–6, checkerboard T=7–16, b=0 from T=17 with dmax 0.611) from my own
K₈. The JSON is right; the sentence is not.

**Suggested fix.** Change "6-zero orbit (4–6)" to "antipodal zero-pair orbit
(2 zeros, 4 labels) (4–6)" in any notes the summary is pasted into.

### [correctness] F-hc-5 — reductions do not cite their assumptions by label, and a derived identity is labelled "conditional" — OPEN

**Where:** `argmax_orbits.py:333-337` (`meta.assumptions`), `:652`
(`collapse_check.json['what']`), `spectrum.py:905` and `:1027`. Owner:
argmax (first two), spectrum (last two).

**Finding.**

- **Orbit reduction.** It is `lem:equivariance` and needs [A3, A5, A7 plus
  Aut(Q_m)-invariance of the edge-uniform layer measure]. The JSON says
  "validated" in prose but names no labels.
- **Collapse.** It is `lem:gramcollapse` and needs [A3, A5, A7, A1'' at
  depth T]. A1'' holds at every T here because each layer is a convex mix of
  PSD projectors and the word is i.i.d.; the measured λ_min is ≥ −1.7e-16.
  Given that, "max_(b,a) = max_b diag" and "rel T = diag T at the argmax" are
  **forced**. They are a [GUARD] (regression check), not [VERIFIED] evidence.
- **Mixed spectrum.** The n=16 mixed spectrum is tagged "conditional on
  prop:mixedparity". That proposition is [DERIVED]: it follows from
  `prop:sectorsim`, a site-wise similarity, plus parity blocks. My eigsh
  confirms the top 8 levels at n=16.

**Suggested fix.**

- Put the labels in `meta.assumptions` and in `collapse_check.json['what']`.
- Tag the collapse ratio as `[GUARD]`.
- Relabel the n=16 mixed spectrum "exact via prop:mixedparity [DERIVED];
  checked: n=4,8 full multiset, n=16 top levels".

### [correctness] F-hc-6 — "top of the t=1^m block = 1−2/n exactly" is a theorem; record its proof. Also state η for the handover depth — OPEN

**Where:** `spectrum.py:895-898` (`staggered_mode_t_all_ones`), and the
spectrum report's "s≈3670". Owner: spectrum.

**Finding.**

- **The eigenvector.** Let f(a) = Σ_v (−1)^{|v|} 1[a_v = 1] (column function).
  Take any gate on an edge (v, w). The edge kernel has identical 01 and 10
  rows and is site-swap symmetric, so the gate annihilates the
  edge-antisymmetric part g(a_v) − g(a_w). Summing over edges gives
  K f = (1 − d/|E|) f = (1 − 2/n) f. This holds for any bipartite d-regular
  graph under an edge-uniform layer, in both sectors.
- **Measured.** At n=8, ‖Kf − (1−2/n)f‖ = 8.9e-16 (same) and 6.7e-16
  (mixed).
- **What stays numerical.** That 1−2/n is the *top* level of the block
  remains numerical.
- **The handover depth.** s≈3670 uses η = 0.01 and R = 1.095
  (`spectrum.py:335`), but the report quotes s alone.

**Suggested fix.**

- Add the proof sketch to `theory_working_notes.tex`. Label the eigenvalue
  [DERIVED] and its top-of-block status [VERIFIED n=4,8,16].
- Quote "s = 3672 at η = 0.01 (R = 1.095)".

### [correctness] F-hc-7 — record the asymptotic argmax margins next to the 4-point eps claim — OPEN

**Where:** `argmax_orbits.json['argmax'][*]['summary']`. Owner: argmax.

**Finding.**

- The claim "same argmax at eps ∈ {1e-1, 1e-2, 1e-3, 1e-6}" is correctly
  scoped to that grid.
- In the n=16 same-odd cells the margin shrinks monotonically, so the grid
  alone could not rule out a flip below 1e-6. The exact lumped tail shows the
  margin stays positive and converges to 0.217 / 0.217 / 0.433 layers
  (L1/rel/diag).
- The margin is about 0.2% of T. The odd argmax there is a near-tie, not a
  robust winner.
- Only the leading pair was extended. Other odd orbits were not followed
  below 1e-6.

**Suggested fix.**

- Add `margin_eps_to_0` per cell, computed from the Stab-lumped tails
  (`lumped_log_curves` already exists), for the argmax and the runner-up.
- Add the runner-up/leader T ratio beside the tie count.

## What I could not check, and why

- **n=32.** The jobs are running and the brief said not to touch them.
- **The non-factorised oracle beyond n=4.** The two-replica operator is
  2^16 × 2^16 at n=8. The n=8 check shares the factorisation.
- **The Fourier momentum-block construction.** I did not rebuild it. I
  checked its outputs only at the top (n=16, top 8 per block, by my eigsh)
  and through the Implementers' own n=4, 8 dense gate. The deep-spectrum
  multiplicities at n=16 rest on their route.
- **ARPACK stage, free-fermion ansatz test, "no linear band".** Not re-run.
- **Collapse at n=16.** Not run. It is implied by the theorem given PSD
  layers.
- **Other orbits below eps = 1e-6.** Not followed; see F-hc-7.
- **q ≠ 2.** Not tested. The family is q=2 throughout.

---

# Review 2026-10-21 (round 2), Adam Auditor

*Scope as in round 1. The code and results under review have not changed
since round 1. Their mtimes are 21:13–21:39 and my round-1 checks ran
21:50–22:01, so the round-1 gates still apply. One thing is new: the
coordinator edited `cluster/tasks_graphs/hypercube_dense.txt` line 1 and the
submit-script comment at 22:07, setting hc_z32 to `--stop-rel 1e-10`. This
round fills the round-1 "could not check" gaps. Scripts are in the scratchpad
`audit/`: `momentum.py`, `mom_compare.py`, `aut32.py`, `aut32_tail.py`,
`pencil.py`. I edited no code and did not touch the cluster jobs.*

**Verdict: the Implementers' numbers survive again, now including the full
n=16 spectrum. The new result is an exact n=32 b=0 reference. It reverses a
trend that both the spectrum report and my own round-1 F-hc-3 relied on.**

## Gates and new checks

| check | route | result |
|---|---|---|
| (3) ORACLE | round 1 stands (code unchanged). Also: my oracle edge kernel fed into an independent momentum-block code reproduces the routes' full n=16 spectrum (below) | pass |
| (4) CORRUPTION, new route | my n=16 Aut-lumped chain with one flip target redirected | detailed-balance asymmetry goes from 2.8e-17 to 9.4e-3, so the corruption is caught |
| (5) ERGODIC | momentum blocks: exactly one unit eigenvalue in each of same0, same1 and mixed-complement; the all-ones label is closed (mixed edge row for 11 is δ, and no pair reaches 11) | pass |
| (6) OVERLAP, new route | my `aut32.py` at n=16: 222 even orbits (= Burnside); λ₁ 0.9384799196, next 0.9083295839, D=0.51429; T_L1(1e-3) 126.7375, T_rel = T_diag 153.8775. All equal the dense values | pass |
| (7) FLOOR/LIVENESS, n=32 lumped curve | all three readouts non-increasing to E≈1e-36. The rel/diag local rate is ≥ r₁ at every T. T=1 matches closed forms: diag(1) = 4478.7325388265 and L1(1) = 1.99602654849464 | pass |
| **full n=16 spectrum** [exact, my own Z₂⁴ momentum blocks, all 16 momenta, no S_m reduction] | | distinct levels 6427 / 6568, which equal `n_distinct_levels`. All of `full_levels_top40` match: values ≤5.6e-15, multiplicities and per-shell decomposition exact. The S_m-equivalence holds for **every** eigenvalue (≤1.2e-14). Tr K and Tr K² from the sparse rows match the eigenvalue sums |
| **mixed = even ⊎ odd, n=16, full multiset** | same code, mixed sector, 65535 live labels plus all-ones | max difference 1.1e-14. prop:mixedparity is now verified on the full multiset at n=16, not only on the top 12 levels |
| **n=32 b=0** [exact, Aut(Q₅)-lumped, my own 3840-element group] | 616126 even orbits (= Burnside, sizes sum to 2³¹); detailed-balance asymmetry 9e-17; eigsh residuals ≤7.5e-15 | see F-hc-8 and F-hc-9 |
| **n=32 odd Aut-trivial top** | 612032 odd orbits (= Burnside) | 0.9669177355175324; see F-hc-10 |

---

### [correctness] F-hc-8 — the b=0 D trend reverses at n=32: D(1) = 0.814, not ≈0.2. The hc_z32 stop change rests on a false premise — OPEN

**Where:** `cluster/tasks_graphs/hypercube_dense.txt:1` (`--stop-rel 1e-10`);
`hypercube_dense_submit.sh:3` (the comment "D at b=0 falls 5.2,1.4,0.5 … a
short tail would not isolate lambda_1"); the spectrum report's Task 5 bullet
"if the trend continues, a one-mode truncation at b=0 fails near n=32"; my own
F-hc-3. Owner: coordinator (cluster files), spectrum (report wording).

**Finding.** These values come from the exact Aut(Q₅)-lumped chain at n=32,
b=0, same sector:

- λ₁ = 0.966917811228085 and n(1−λ₁) = 1.0586.
- The next visible level is 0.940802861, so D(1) = **0.814**. The sequence
  over n = 4, 8, 16, 32 is 5.24, 1.38, 0.514, 0.814, so the trend is not
  monotone.
- The diag weights at b are c₁ = 0.0062 and c₂ = 0.0718. The top mode's
  weight at b=0 is 12× smaller than the next mode's (at n=16 the ratio was
  1.1).
- The local rate is flat to 1e-3 from T=231 for L1 (E≈10^-2.7) and from
  T=336 for rel/diag (E≈10^-3.4).
- At the **old** stop (rel<1e-5, T=444) r_loc is already within 3e-6 (L1)
  and 5e-5 (rel) of r₁.
- The new stop (rel<1e-10) runs to T≈787. That is 343 more layers, +77% at
  n=32, with no gain for λ₁.

My round-1 F-hc-3 extrapolated three points of D. That is the
trend-extrapolation shape my notes warn about, and the fourth point refutes
it.

**Suggested fix.**

- Coordinator: correct the submit-script comment. If hc_z32 has not passed
  T≈444, consider restoring `--stop-rel 1e-5`.
- The chain re-reads the task line on every resubmission
  (`cc_chain.sbatch:16`), and the output JSON does not record its stop
  (F-hc-2). So when the JSON lands, read `curve.rel[-1]` to see which stop
  applied, and record it in provenance. If the run had already finished at
  1e-5 before the edit, the edit is a silent no-op, because a re-run prints
  "exists; nothing to do" (`exact_dense.py:124-126`).
- Spectrum: replace the "fails near n=32" bullet with the n=32 value
  "D(1)=0.814 [exact Aut-lumped]".

### [correctness] F-hc-9 — acceptance gate for hc_z32: exact lumped n=32 values to compare against when it lands — OPEN

**Where:** future `families/graphs/hypercube/results/exact_dense/hypercube_zero_same_n32.json`.
Owner: coordinator.

**Finding.** All values are exact (Aut(Q₅)-lumped deviation gauge, float64),
with eps in the units used by `exact_dense`:

| readout | T(1e-1) | T(1e-2) | T(1e-3) | T(1e-5) | T(1e-10) |
|---|---|---|---|---|---|
| L1 | 111.3605 | 180.6618 | 249.2273 | 386.1364 | 728.3579 |
| rel = diag | 173.5772 | 239.1540 | 307.1548 | 443.9666 | 786.1858 |

- Late λ₁ = 0.966917811228085.
- rel/L1 tends to 6.996669 and is already 6.99712 at T=444.
- diag(T=1) = 4478.7325388265.

**Suggested fix.** Before quoting hc_z32, require agreement with these to
≤1e-8 relative. A larger disagreement is a defect in one of the two routes.
Label the values "exact dense 2^n (cluster); matches exact Aut-lumped to X".

### [correctness] F-hc-10 — the even/odd top splitting at n=32 is 7.6e-8, so the n=16 two-mode mechanism (F-hc-1) does not carry to hc_p32 the way round 1 said — OPEN

**Where:** F-hc-1's hc_p32 bullet (round 1); the spectrum report's Task 5
"Even/odd splitting collapses with n". Owner: coordinator (F-hc-1 use),
spectrum (record the point).

**Finding.**

- The Aut-trivial tops at n=32 are 0.966917811228085 (even) and
  0.966917735517532 (odd). The split is 7.57e-8, which gives D = 2.3e-6.
- The splitting sequence over n = 4, 8, 16, 32 is 0.083, 0.039, 0.0012,
  7.6e-8. It falls faster than exponentially per doubling.
- For any accessible T (T ≪ 1/7.8e-8 ≈ 1.3e7 layers) the pair therefore
  decays as **one** mode at λ₁ ± 1e-7. n=16 is the bad case, because there
  the separation happens inside the accessible window.
- Round 1 reasoned "smaller splitting means worse at n=32". That is right
  for the T→∞ amplitude, which at n=32 is unreachable (it needs eps ~
  10^-190000). It is wrong for the rate.
- What remains unknown is the next visible level at the mixed single-zero
  label. That label sees the k≥1 shells, and I did not compute them at n=32.

**Suggested fix.** Revise the F-hc-1 hc_p32 bullet as follows:

- A late rate from hc_p32 may be quoted only if it is flat against
  0.966917811228085.
- That reference is conditional: it assumes the mixed top lies in the
  Aut-trivial sector, which is true at n=4, 8, 16 and unverified at n=32.
- Any late rel/L1 from hc_p32 is the quasi-degenerate pair's combined ratio.
  Label it so, never as "the asymptote".
- T_reach values remain fine.

### [correctness] F-hc-11 — Task-5 prose: unsigned shell splittings hide a sign flip, so "the odd block is slower than the even block nowhere" is too broad — OPEN

**Where:** the spectrum report, Task 5, bullets "Where the slowest mode
lives", "Even/odd splitting" and "No linear band". Owner: spectrum.

**Finding.** These come from my independent n=16 momentum blocks.

- The shell tops, even minus odd, are +1.20e-3, **−6.05e-4**, +3.9e-5,
  +2.9e-6 and 0 for k = 0..4. So in the k=1 shell the odd block is on top:
  0.9238786 against 0.9232737.
- Ranked by eigenvalue, the odd block's 2nd–5th eigenvalues exceed the even
  block's.
- The statement is true only for the block tops.
- The "no linear band" differences quoted (0.0148, 0.0161, 0.0174) omit
  k=0→1 (0.0152). With it the sequence is non-monotone. The conclusion "not
  linear" still holds.

**Suggested fix.** Write "the even-block top exceeds the odd-block top at
n=4,8,16 (and at n=32 in the Aut-trivial sector); within shells the signed
splitting is +, −, +, +, 0". Quote all four differences.

### Method note for any λ₁ read off a curve without an exact reference

The diag readout (and rel wherever it equals diag) is a non-negative sum of
λᵢ^T. A matrix-pencil fit with r=3–4 modes on the last 120 layers recovers λ₁
far better than r_loc does:

| case | depth | pencil error (r=4) | r_loc error |
|---|---|---|---|
| n=16 b=0 | E=1e-4 | 1.4e-8 | 1.1e-3 |
| n=16 b=0 | E=1e-5 | 1.7e-10 | 3.5e-4 |
| n=16 mixed single-zero (D=0.02) | E=1e-5 | 1.3e-4 | 8.3e-3 |

L1 is **not** suitable: pencil errors there are 1e-3 to 2e-1, because L1 is
not linear in the modes until its sign pattern freezes. Report the r=3 vs r=4
spread as the error and label the result "approximate (fit on exact data)".

## Still not checked (round 2)

- **The n=32 dense jobs themselves.** They are not landed and I did not
  touch them.
- **Whether the cluster copy of the task file was edited.** It is not
  visible from here.
- **The n=32 global even-block top outside the Aut-trivial sector.** This
  matters for hc_p32, not for b=0.
- **The k≥1 shells at n=32.**
- **q≠2.**

---

# Review 2026-10-21 (round 3), Adam Auditor

*Scope: the production port `lumped_aut.py`, `tests/test_hypercube_lumped_aut.py`,
`results/lumped_aut_n{16,32}.json` and `results/lumped_aut/*.npz`, checked
against my round-2 scratch `aut32.py`. New scripts are in the scratchpad at
`audit/r3/`. I edited no code. I wrote nothing into `results/`: every re-run
used `--no-json` or `json_path=None`.*

**Verdict: the port is correct, and every n=32 number in the record
reproduces. One group of fields is wrong: the odd class's `visible`,
`lam_next_visible`, `D1_PATTERN15` and `c_at_query`. The odd query label is
not fixed by Aut (F-hc-12). The rest is labelling.**

| check | evidence | result |
|---|---|---|
| (1) code independence | The port takes its group from `ensemble.automorphism_generators` + `close_group`, its kernel from `shared.kernels.edge_kernel`, its Haar row from the closed form of `stationary`, and its interpolation from `depth_to_reach`. The scratch uses none of these: its own itertools group, its own n=2 Weingarten kernel, its own 3^(n−w) row and its own interpolation. Shared by design: the Aut-lumped factorisation, the byte-table min-image canonicaliser, the Burnside formula, and eigsh with the same deflation | pass. It is one route in two implementations (F-hc-14) |
| (2a) tests | 19/19 pass in 1.1 s warm, with and without `NUMBA_NUM_THREADS` preset. The n=32 pin runs and is not skipped | pass |
| (2b) n=32 enum and chain | the rep and stabiliser arrays equal the scratch arrays, both parities. CSR chains have identical sparsity (46393784 / 46400140 nnz) and entries within 1.1e-16 | pass [exact] |
| (2c) n=32 spec re-run | 17.2 s and 16.5 s, 1.15 and 1.18 GB. Top 10 within 7.0e-15 of the JSON and 4.7e-15 of the scratch; residuals ≤9.7e-15; even D1 = 0.81387 | pass [exact up to residual] |
| (2d) n=32 curve re-run | 38.7 s, 1.31 GB. Bit-identical to the JSON over T=1..924 and all 15 T_reach. Within 6.9e-15 of the scratch, and T_reach within 1.1e-13 | pass [exact] |
| (2e) λ₁ without Lanczos | Power iteration. Even: the scratch curve's diag ratio at T=1500–2400 is within 1.6e-15 of λ₁. Odd: 1800 steps of the production odd chain from the weight-1 orbit give a ratio within 1.6e-15 of 0.9669177355175309 from T=1200 on | pass. The 7.57e-8 even/odd split [Aut-invariant sectors] is now confirmed by two methods |
| (3) no 2^n array | Static: `1 << n` appears only as a scalar bound and a sample range, and the 2^n loop in `_count_pass` allocates nothing. RSS: enum 156 MB (from the JSON), spec 1.15 GB and curve 1.31 GB (my runs). That matches the CSR, which is 557 MB per copy, held as M and Mᵀ. A 2^31-entry array is ≥2 GB even as uint8 | pass. I did not re-measure enum/chain RSS |
| (4) provenance | F-hc-12..15 | partial |

### [correctness] F-hc-12 — the odd class's visibility, λ_next, D1 and c are computed in the Aut-invariant sector, but query label 1 is fixed only by Stab(v): D1 is 3.7× too large at n=16 — OPEN

**Severity:** medium. An `exact: true` record carries a wrong D1. Nothing
consumes it yet (I grepped).
**Where:** `lumped_aut.py:64-67` (docstring), `:671-677` (`query_orbit`),
`:717-722` (`c_at_b`, `vis`, `nxt`, `D1`); `spec.odd.{c_at_query, visible,
lam_next_visible, D1_PATTERN15}` in both JSONs. Owner: lumped_aut Implementer.

**Finding.**
- PATTERN 15 says that a mode not fixed by the stabiliser of the label has
  no amplitude there. Label 1 has orbit size n, and its stabiliser has order
  |G|/n: 24 at n=16, 120 at n=32. Modes fixed by Stab(v) but not by Aut
  therefore have amplitude at label 1. `run_spec` sees only the Aut-fixed
  modes. `run_curve` asserts `stab[b] == ng`; `run_spec` has no such assert.
- **n=16 [exact].** I propagated the label-1 row dense over 2^16 labels with
  `shared.solvers.layer_matvec`. I subtracted the exact Aut-invariant part,
  built from all 180 lumped eigenpairs. The remainder decays at 0.9238785 by
  T=699. That is the odd k=1 momentum-shell top, 0.9238785807 (round 2).
  - The recorded `lam_next_visible` is 0.8886476.
  - D1 at label 1 is therefore **0.2224**, against the recorded 0.8226.
  - The k=2 shell top, 0.9084543, also lies above 0.8886.
  - λ₁ is right: the dense ratio tends to 0.9372808.
- `c_at_query = V[O]²` is the weight in the orbit-summed row. The weight at a
  single label is V[O]²/|O|. For the top mode at n=16 these are 0.5306 and
  0.0332. This is class 1 of the C1 note (class multiplicities). The even
  class is not affected, because b=0 is a singleton.
- **n=32:** the odd D1 = 0.8155 and λ_next = 0.94075 are unverified. Presume
  they are wrong in the same direction.
- All even-class fields are exact, because b=0 is fixed by all of Aut.
- This originates in my scratch `aut32.py`. For PAR=1 it computed D1 at
  argmax Π, which is not Aut-fixed either. I quoted only λ from it, but the
  field was carried into the port.

**Suggested fix.** In `run_spec`, for parity 1, do one of the following:
- drop `c_at_query`, `visible`, `lam_next_visible` and `D1_PATTERN15`;
- or rename them `*_aut_symmetrised_row`, labelled: "uniform average over the
  n weight-1 labels; a single label also sees non-Aut-invariant modes (n=16:
  0.9238786 > 0.8886)". Divide c by |O| wherever a per-label weight is meant.

Either way:
- Fix the docstring lines 64-67 and `EXACT_LABEL` to match.
- Add `assert stab[b] == ng` before any per-label visibility is computed.
- Add an n=16 test: the dense label-1 diag curve minus the Aut-invariant
  prediction should decay at 0.92388.
- A real D1 at label 1 needs the Stab(v)-lumped chain. At n=32 that is about
  2^31/120 ≈ 1.8e7 orbits, which is group-computer size.

### [correctness] F-hc-13 — "odd-class top eigenvalue at n=32" is a class-wide claim. The JSON disclaims it but records no status — OPEN

**Severity:** low. **Where:** the Implementer report ("Odd-class top
eigenvalue at n=32 … 0.9669177355175309"); `spec.{even,odd}.lam1` and
`n_times_gap`; `ROUTE_ENTRY`. Owner: Implementer (JSON); coordinator (any
README/STATUS line).

**Finding.** The `exact_label` says "not the class-wide top eigenvalues",
which is honest. The keys `lam1` and `n_times_gap` say nothing, though, and
the report calls 0.9669177355175309 the odd-class top. The status is as
follows:
- At n=4, 8, 16 it equals the class top [verified by class eigsh (README) and
  my round-2 momentum blocks].
- At n=32 it is conditional on the class top being Aut-invariant
  [unverified].
- For the b=0 row, λ₁ = 0.9669178112280832 is unconditional, because it is
  the top mode visible there.
- The 7.57e-8 split compares two Aut-invariant sectors.

**Suggested fix.** Add `class_top_status` to each spec record with the
wording above. Quote the value as "Aut-invariant odd top" and as "class top,
conditional".

### [correctness] F-hc-14 — the `gates` block: one route compared with itself is labelled as an overlap; the block is hand-written and its reference is ephemeral — OPEN

**Severity:** low. **Where:** `lumped_aut_n32.json` `gates`;
`lumped_aut_n16.json` `gates`. Owner: Implementer.

**Finding.**
- `lumped_aut.py` never writes `gates`. `merge_write` keeps the block on every
  re-run, so the block would outlive a code change, and `generated_by` does
  not cover it.
- The n=32 reference path is in my session scratchpad under `/private/tmp`,
  which will not survive the session. The durable copies are `REF32` in the
  test and F-hc-9.
- "[V] verified numerically" does not say that the n=32 gate compares two
  implementations of one Aut-lumped route. The CONVENTIONS §11
  reduced-vs-generic overlap is n=4, 8, 16. At n=32 it waits on hc_z32
  (F-hc-9). The gate certifies the port, not the lumping. I expect hc_z32 to
  agree, since lumpability is `lem:equivariance` and the edge_averaged layer
  is Aut-invariant, but that is a prediction.
- The n=16 entry says T=1..7 for the rational check, but the test checks
  T≤4. It also names `shared.kernels.apply_layer`, while the test uses
  `shared.solvers.layer_matvec`.
- Neither record says what T counts. Under edge_averaged one layer is one
  gate, so `n_times_gap` is per gate. The exact_dense schema has the same gap.

**Suggested fix.**
- Relabel the n=32 gate: "[V] port vs an independent implementation of the
  same route; generic-route overlap at n=32 pending hc_z32 (F-hc-9)".
- Add `recorded_by` and a date to the block.
- Replace the `/private/tmp` path with a pointer to `REF32` and F-hc-9.
- Align the T ranges with the test.
- Add `depth_unit: 'gates (edge_averaged: 1 layer = 1 gate)'`.

### [correctness] F-hc-15 — `test_wrong_group_changes_the_orbit_count` credits Burnside with certifying the group. It cannot, because both sides use the same G — OPEN

**Severity:** low. No number is at risk.
**Where:** `tests/test_hypercube_lumped_aut.py:275-285`. Owner: Implementer.

**Finding.**
- If the group were a subgroup G', the enumeration and Burnside would both
  use G' and would agree on the wrong count. Burnside checks the
  canonicaliser, not the group.
- The test asserts only that translation-only orbits outnumber full-group
  orbits. No code change can make that false.
- The group is in fact certified by `group()`: order 2^m m! plus edge
  preservation. That is sufficient, since a subgroup of Aut(Q_m) of full
  order is the whole group.

**Suggested fix.** Reword the docstring: the group is certified by order and
edge preservation, and Burnside checks the enumeration. Optionally add a
negative control that monkeypatches `LA.group` to return Z_2^m only and
asserts that the n=16 even count is no longer 222.

## Not checked (round 3)

- The class-wide tops at n=32, i.e. the non-trivial Aut isotypic sectors.
  This is unchanged from round 2.
- The true odd-row D1 at n=32. It needs the Stab(v) chain.
- Enum/chain peak RSS at n=32. These are from the JSON, not re-measured, but
  the outputs were compared entry by entry.
- The hc_z32 overlap.
- The Implementer's `NUMBA_NUM_THREADS` note on `spectrum.py`. That is a
  crash risk, not a numbers risk.
- q≠2.

---

# Review 2026-10-22 (round 4: spectral-gap theory), Adam Auditor

*Scope: the brief's claims (a)-(e) about the gap. **No theory text was
available.** The Theorist report reached me as `null`, `theory.tex` has not
changed since 2026-10-21 and its boxes are empty, and I found no new gap
document in the repo. So I checked the claims as the brief names them, by
independent derivation. The Theorist's own formulas, proof and overlap numbers
remain unchecked (see the end). Scripts: session scratchpad `audit/gap/`
(`a_small_graphs.py`, `a2_closed.py`, `b_trial.py`, `c_largem.py`). Both
sectors were built from the 4x4 kernel. Gates: my K_n equals
`complete/chains.py`'s weight chain at n=6..10. My lumped Dirichlet path equals
the full-space one at n=16 to every printed digit. λ₁ reproduces all eight
known class tops.*

### [correctness] F-hc-16 — "n(1-λ₁) ≤ 6/5" is a theorem for the even class and the mixed sector only. Class-wise it is false — OPEN
**Where:** any statement of the "general variational bound" (brief item (a);
`pattern_walk_tight.md` item 18 GUARD).
**Finding.** Take f = |a| in parity class P, using the exact parity-conditioned
π ∝ 3^(n-|a|). This trial gives, exactly [D, and checked against brute force at
n ≤ 10 to 1e-12]:
- **Even, n ≥ 3:** n·R₁ ≤ 6/5, with equality only at n=3 (checked in exact
  rationals for n=3..399). The deficit is ≈ (6/5)(3n-8)2^-n.
- **Odd:** n·R₁ > 6/5 at every n=3..399, with excess ≈ (6/5)(3n-8)2^-n.
  Values: 2.8, 2.0, 1.28, 1.2007 at n=3, 4, 8, 16.
- **Mixed:** n·R₁ = (6/5)(4^n-1)/(4^n-1-3n), which is > 6/5 for every n.
  Conditioning on a nonempty (non-identity) string *raises* the quotient.
  The mixed bound therefore holds only through prop:mixedparity:
  gap_mixed = min(gap_even, gap_odd) ≤ R₁,even.

The odd-class bound is false, not just unproven [V, dense, own operator]:
- K_n odd class, n=3..8: n(1-λ₁) = 1.600, 1.509, 1.492, 1.424, 1.304, 1.231.
- Every n=2 graph has n(1-λ₁) = 2.0 in every class.
- Hypercube odd at n=4 gives exactly 1.200 (λ₁=0.7 to 1e-13), i.e. saturated.
  The saturating mode has zero overlap with every Aut-invariant function, so no
  symmetric trial can certify it.

**Table check** (`summary_table/table_data.json`):
- The edge_averaged rows are all below 6/5: complete 6/5 (the limit, reached
  from below as 6/5 − 4/(5n)), cycle 0.4, path 0.2, star 0.75, tree 0.338.
- **perfect_matching r = 2 ln(5/2) = 1.833 > 6/5.** This is not a
  counterexample. The unit-correct statement for a π-self-adjoint layer of g
  commuting gates is 1-λ_layer ≤ g·6/(5n) (+O(n2^-n)). PM saturates it:
  1-0.4 = 0.6 = (n/2)(6/5)/n. But "r ≤ 6/5", with r a log-rate per n gates, is
  false there.
- Brickwork (0.446, 0.893) is not covered at all, because its period operator
  is not self-adjoint.

**Suggested fix:**
- State the theorem as: "for edge_averaged layers, n ≥ 3, the even same-sign
  class and hence (prop:mixedparity) the mixed sector and the slowest class:
  n(1-λ₁) ≤ 6/5 [D]".
- Odd class: write ≤ (6/5)(1+(3n-8)2^-n+O(n²4^-n)) [D], and cite the K_n
  counterexample.
- Write the multi-gate form per layer, in linear-gap units, and never compare it
  with r.

### [correctness] F-hc-17 — product-measure closed forms for the degree-2 bound undershoot the exact gap at m ≤ 3, so there they are not bounds — OPEN
**Where:** any closed form for the degree-≤2 Aut-invariant trial bound (brief
item (b)).
**Finding.** I wrote the product-measure (unconditioned) closed form for the
trial space {k, S_1..S_m}, where S_d is the sum of x_ix_j over pairs at cube
distance d. Its per-edge constants are 0.225, 3/8, 9/640 and 9/160. It matches
my parity-exact brute force to 6e-8 at m=5 and 1.5e-3 at m=4. At small m it
fails as a bound:

| m | product V2a / V2 | exact n(1-λ₁) even / odd |
|---|---|---|
| 2 | 0.800 / 0.765 | 0.869 / 1.200 |
| 3 | 0.975 / 0.956 | 0.789 / **1.104** |

Below the exact gap means it is no longer an upper bound. The parity-exact
brute-force bounds are all ≥ the exact class tops [V, m=2..5; n=32 through
`lumped_aut` chains, λ₁ residual < 1e-14]. In each cell, the first figure is
n·μ for the even class and the second for the odd class:

| m | V1 = {k} | V2a = {k,S_1} | V2 = {k,S_1..S_m} | V3 (+triples) | Vw (any f(k)) | exact |
|---|---|---|---|---|---|---|
| 2 | 1.0303 / 2.0 | 0.8686 / 2.0 | 0.8686 / 2.0 | 0.8686 / 2.0 | 0.9851 / 2.0 | 0.8686 / 1.2000 |
| 3 | 1.1308 / 1.2819 | 0.8770 / 1.1141 | 0.8517 / 1.1106 | 0.7937 / 1.1038 | 0.9405 / 1.2314 | 0.7890 / 1.1038 |
| 4 | 1.1993 / 1.2007 | 1.0441 / 1.0471 | 1.0323 / 1.0363 | 1.0005 / 1.0095 | 1.1271 / 1.1386 | 0.9843 / 1.0035 |
| 5 | 1.2000 / 1.2000 | 1.0827 / 1.0827 | 1.0755 / 1.0755 | 1.0610 / 1.0610 | 1.1716 / 1.1716 | 1.0586 / 1.0586 |

Vw is graph-independent, and it equals `complete`'s λ₁ (e.g. 1.17162 at n=32),
because π given |a| is uniform.

**Suggested fix:** quote product-measure forms with "m ≥ 4,
error O(n2^-n)". At m ≤ 3, quote the parity-exact values.

### [correctness] F-hc-18 — the deficit 6/5 − n(1-λ₁) is Ω(1/m), not O(1/n) or O(1/m²): the degree-2 trial forces at least (12/25)/m — OPEN
**Where:** brief item (c); `pattern_walk_tight.md` item 18 ("Next: derive the
1/m correction").
**Finding** [D, hand expansion; V, closed form to m=60]. Optimise over the
coefficient of S_1 with β = b/m. The optimum is b → −8/5, giving
n·μ_V2a = 6/5 − (12/25)/m + O(m⁻²):
- m·deficit(V2a) = 0.586, 0.530, 0.504, 0.488 at m=5, 10, 20, 60, tending to
  0.48 as about 0.48 + 0.47/m.
- V2 adds O(m⁻²).

An upper bound on the gap is a lower bound on the deficit. So the exact deficit
is ≥ 0.48/m + O(m⁻²), i.e. ≥ 0.024 even at n = 2^20. The exact m·deficit is
1.233, 0.863, 0.707 at m=3, 4, 5 [exact], consistent with c/m and c ≥ 0.48.
Whether c = 12/25, i.e. whether degree ≥ 3 enters only at O(m⁻²), is open: at
m=5, adding triples (V3) already raises the m·deficit bound from 0.622 to 0.695. The convergence
n(1-λ₁) → 6/5 itself is not implied by any upper bound and stays [GUARD].
**Suggested fix:**
- Record "deficit ≥ (12/25)/m (1+O(1/m)) [D]".
- Any claimed order faster than 1/m is refuted.
- A conjectured c = 12/25 must be tagged as a conjecture.

### [correctness] F-hc-19 — the "class top = Aut-invariant top at n ≤ 16" status is false at n=4 odd — OPEN
**Where:** `lumped_aut.py` `class_top_status` (n ≤ 16 branch);
`pattern_walk_tight.md` items 18 and 19 ("as at n<=16, the top is
Aut-symmetric", "It is Aut-symmetric").
**Finding** [V]. `lumped_aut.py --n 4 --parity 1 --stage spec` returns
lam1 = 0.5 (n·gap = 2.0) and asserts it equals the class top. The class top is
0.7, and that mode is orthogonal to every Aut-invariant function. At n=4 even,
and at n=8 and n=16 in both classes, the lumped top equals the class top.
**Suggested fix:** in the status string, write "verified at n=4 even, and at
n=8 and 16 both classes; at n=4 odd the class top 0.7 is NOT Aut-invariant
(Aut-invariant top 0.5)". The n=4 odd exception also weakens the
"Aut-symmetric at n ≤ 16" induction that n=32 leans on. Say so.

### Eigenvector overlaps (brief item (e)) — for comparison when the Theorist's numbers exist
These are the squared overlaps of the exact top eigenvector u₁ with each
space's optimal trial vector [V; dense at n ≤ 16, lumped at n=32]. Even / odd:
- V1: 0.929 / 0, 0.704 / 0.891, 0.767 / 0.825, 0.888 / 0.888 at m=2..5.
- V2: 1 / 0, 0.956 / 0.998, 0.927 / 0.970, 0.987 / 0.987.
- V3: 1 / 0, 0.998 / 1.000, 0.977 / 0.996, 0.9986 / 0.9986.

The trend is non-monotone in m, so it is not a trend. The V2 optimum's own
degree-2 weight is about 0.24/m, but u₁ has 0.112 outside degree 1 at m=5, so
degree ≥ 3 carries real weight.

Also checked: 1−2/n is an exact eigenvalue on any regular bipartite graph,
in both sectors (F-hc-6). Take f = Σ χ(i)x_i with χ the bipartition sign.
Every K_e output is symmetric under swapping the edge's two sites, so
K_e kills x_i − x_j and Lf = f − (m/|E|)f. No measure enters.

**Not checked:**
- (d) any lower bound or theorem proof: none was available.
- The Theorist's closed forms and overlap values: none were available.
- Degree-3 large-m expansion.
- q ≠ 2.

---

# Review 2026-10-22 (round 4b: the Stab(vertex)-lumped route `lumped_stab.py`), Adam Auditor

*A second round-4 entry. A parallel instance filed "round 4: spectral-gap
theory" above as F-hc-16..19, so this entry starts at **F-hc-20** to avoid a
label collision. Scope: `families/graphs/hypercube/lumped_stab.py` (untracked,
mtime 2026-10-22 19:05). The Implementer report reached me as `null`, so I
audited the code and re-derived every number myself. Scratch:
`audit/r4/` in the session scratchpad (`drive_impl.py` runs the module under
test into my own workdir with `json_path=None`; `indep.py`, `complete.py`,
`n32.py`, `chunk32.py`, `mvbench.py` are mine). I edited no code and wrote
nothing into `results/`.*

**Verdict: no blocking finding. Every number the route produces at n = 4, 8
and 16 is right, by routes that share nothing with it except the definition of
the moment operator. At n = 32 the orbit counts and 3603 sampled chain rows are
exact. The memory design holds, with no 2^n array anywhere. I could not see any
remote launch: both hosts were unreachable, and the repo holds no launch
artefact. Eight findings, one major (F-hc-23): at n = 32 the D fields are not
tied to Lanczos convergence or to a calibrated visibility floor.**

## Gates and checks run

| check | what I ran | result |
|---|---|---|
| orbit counts | My own S_m (coordinate permutations), 2^n min-image orbits (n ≤ 16). At n=32: my own Burnside over S_5's cycle types, plus the module's `run_enum` run on the laptop | n=4: 11/6/6 (mixed live / odd / even). n=8: 79/40/40. n=16: 3983/1992/1992. Representatives and orbit sizes are identical. **n=32: 37333247 mixed live (37333248 with all-ones) and 18666624 odd [exact; Burnside mine = enumeration theirs]**. Σ\|O\| = 2^32−1 and 2^31 |
| exact weights | My integer chain: the oracle 4×4 kernel (Weingarten, round 1) times its own minimal denominator, my own targets and my own canonicaliser. Compared integer by integer with the stored CSR numerators plus the diagonal | **identical at n=4, 8, 16 in all 3 cases** (max \|Δ\| = 0). Den 5 (mixed) and 10 (same); D = den·\|E\|. Every row sums to D exactly. Columns are sorted and unique, with no zero and no diagonal entry in the off-diagonal part. Detailed balance holds **in exact integers** (Π_i n_ij = Π_j n_ji with Π_O = \|O\|·3^(n−w)). Max off-diagonal numerator: 72 (mixed), 108 (same) at n=16 |
| exact weights, n=32 | `chunk32.py`: the module's `_build_chunk` (same setup as `run_chain`) on 6 blocks × 20000 rows per case, including the query block. 300 rows per block checked against my own row constructor | **1801 mixed + 1802 odd rows exactly equal**, query rows included. Misses 0, row sums = D (400 / 800). Max numerator seen 90 / 108, so uint8 is safe for mixed. My canonicaliser agrees that every sampled rep is canonical |
| route overlap (CONVENTIONS §11) | My own dense 2^n propagator (`audit/myprop.py`: oracle kernel, own edges, own Haar rows), over the module's **full** curve length | max rel diff, L1/rel/diag. n=16 mixed T=1..623: 2.2e-13 / 1.0e-14 / 1.0e-14. **n=16 odd T=1..507: 6.4e-13 / 3.0e-14 / 3.0e-14.** n=16 even T=1..526: 6.4e-13 / 5.2e-14. n=4, 8 ≤ 2.8e-14 |
| label-completeness | n=8: dense eigh of the **full-class** symmetrised kernel, then the spectral measure of e_b. n=16: Lanczos (260 steps, full reorthogonalisation) from e_b **in the full 2^16 space**, no lumping | n=8: 61 (mixed) and 40 (odd) visible eigenvalues, the same set as the lumped chain, weights within 1.1e-13. n=16: every converged Ritz value and Ritz weight equals a lumped visible pair (Δλ ≤ 9e-16, Δc ≤ 7e-16). None is missed above 0.8924 (odd) / 0.9085 (mixed) |
| **odd D at n=16** | three routes: the module (dense eigh), my own integer chain (eigh), full-space Lanczos | **D1(label 1) = 0.2223514 [exact; 3 routes]**, against round 3's 0.2224. λ₁ = 0.9372807753, λ_next = 0.9238785807 (the k=1 shell). Mixed single-zero D1 = 0.0201369 |
| all-ones label | my dense kernel, one layer, full 2^n space (n=8, 16) | The all-ones row is δ (self 1.0, every other entry 0.0). Mass flowing into all-ones from the uniform live vector is 0.0 exactly. The live chain has eigenvalue 1 with multiplicity 1, so it is irreducible on the 2^n−1 live labels |
| no 2^n array | static grep for `1 << n`; measured RSS | `1 << n` is used only as a scalar bound. The 2^n allocations are in `dense_curve` and `shared_orbits_chain_gate`, which are gate-only (n ≤ 16). **n=32 enum measured: mixed 0.96 GB in 136 s, odd 0.51 GB in 67 s** (4 laptop threads) |
| n=32 size | Monte-Carlo over uniform labels: nnz = \|class\|·E[rowlen/\|O\|] (4000 labels, my canonicaliser) | **mixed nnz = 2.580e9 ± 0.004e9, so the CSR is 13.3 GB. Odd nnz = 1.448e9, CSR 8.9 GB** [approximate, MC]. Projected peaks: spec (ARPACK ncv=28, 12 vectors kept) ≈ 28 / 16 GB; check ≈ 15 / 9.5 GB; curve ≈ 14.5 / 9.5 GB; chain ≈ 1 GB, about 320 s / 65 s on 4 threads. nnz exceeds 2^31, but `indptr` is int64 and nothing indexes nnz with int32 |
| matvec cost | my own numba CSR matvec on a 1/8 row slice with random columns (pessimistic) | about 15.6 s per full mixed matvec on 4 laptop threads [approximate] |

## Claims I tried to refute (all survived)
- *"Label-complete at b"* is right, and it is now verified without any lumping
  (n=8 full spectral measure, n=16 full-space Krylov). The n=4 odd class top
  0.7 is not Aut-invariant (F-hc-19). This route sees it, with λ₁ = 0.7 at
  label 1.
- *"Integer numerators, no rounded weight"*: exact at n ≤ 16 and on 3603 n=32
  rows. The one float rounding is the `acc / D` division in the matvec.
- *Density-gauge recursion e_{t+1} = M e_t*: valid because Π-detailed balance
  holds, which is checked (exactly, by me) and not assumed. The deep tail
  agrees with my dense mass-gauge run to 6e-13 relative.
- *"mixed = even ⊎ odd"* at the single-zero row, n=8 and 16: the lumped mixed
  spectrum's top 8 interleave the same-sector Stab tops exactly.

### [correctness] F-hc-20 — chunk resume reuses any existing `chunk_*.npz` without a fingerprint; your own scratch already did it — OPEN
**Severity:** minor. It was harmless this time, but at n=32 it is the
crash-recovery path. **Where:** `lumped_stab.py:752-759` (`run_chain`,
`resume=True`); `Chain.__init__:813-847`.
**Finding.**
- `run_chain` skips any chunk file that exists. It checks nothing: not the
  reps, the kernel, `chunk_rows`, the edges, or the code version.
- `chain_meta.json` is then rewritten from the reused chunks, so `Chain`'s
  `nnz == meta['nnz']` assert is self-consistent by construction (the ninth
  shape).
- Evidence: in the session scratchpad, `wd/n16_mixed/chunk_00000.npz` is dated
  01:52. Its `reps.npz` and `chain_meta.json` are dated 19:00, so a re-run
  reused a 17-hour-old chunk. I checked that chunk: it is identical to a fresh
  build, so no number is affected.
- A code fix between a crashed n=32 chain run and its resume would not
  rebuild the old chunks. `run_check` catches only corruptions that break
  detailed balance.

**Suggested fix.**
- Write a fingerprint into every chunk and into `chain_meta.json`: N,
  sha1(reps), nk, den, Ne, sha1(mi‖mj), CH, lo/hi, and a `CODE_VERSION`
  constant.
- On resume, rebuild any chunk whose fingerprint differs.
- `Chain.__init__` asserts that every chunk's fingerprint matches the
  current reps and kernel.

### [correctness] F-hc-21 — `curve` and `spec` do not require the detailed-balance check that their gauge depends on — OPEN
**Severity:** minor. **Where:** `propagate:1114`, `run_spec:993`, and `Chain`.
**Finding.**
- The recursion e_{t+1} = M e_t in the density gauge (docstring line 27) needs
  Π_O M[O,O'] = Π_O' M[O',O]. Without that, the correct recursion uses the
  time reversal M*, and the readouts are wrong while still decaying smoothly.
- At n=32 the stages are separate processes. `--stage curve` will run on a
  chain that `check` never saw.
- With `--stage all` (n ≤ 16) the order is right.

**Suggested fix.** In `run_curve`/`run_spec` at n ≥ 32, refuse to start unless
the JSON has a `check` record with matching `rows`/`nnz` and
`detailed_balance_rel_resid < 1e-12`. Alternatively, run `_db_residual` in
`Chain.__init__`: it is one pass over the CSR, cheap next to a single
eigensolve.

### [correctness] F-hc-22 — the n=16 odd gate compares against the generic route only up to T=150; the tail that sets λ₁ and D at label 1 is ungated in the harness — OPEN
**Severity:** minor. I closed the gap independently (table above), so no
number is at risk. **Where:** `GATE_DENSE_DEPTHS = {8: 336, 16: 150}` (line
1217); `DENSE_JSON` covers mixed only.
**Finding.**
- At T=150 the odd L1 is about 2e-2, so the gate stops inside the elbow.
- There is no exact-dense JSON for the b=1 row, so `vs_exact_dense_json` is
  "not applicable".
- The odd deep tail (T=150..507), which carries the D1 = 0.222 mode
  structure, is compared against nothing generic by `run_gates`.

**Suggested fix.** At n=16, run `dense_curve` to the lumped curve's stop
(about 5 s; my dense run to T=507 took 4.8 s). Assert ≤ 1e-12 over the whole
range for every case.

### [correctness] F-hc-23 — at n=32 the D fields are computed from whatever Lanczos returns, with an absolute visibility floor of 1e-20 and no tie to convergence — OPEN
**Severity:** major. Nothing is wrong yet, but this is the path to a
plausibly wrong D, which is the route's main deliverable. It is the F-hc-12
mechanism again, D too large, arrived at differently.
**Where:** `VISIBLE_C = 1e-20` (line 143); `label_visibility:962-990`;
`run_spec:1058-1075` (`ArpackNoConvergence` → "the converged subset is used").
**Finding.**
1. **Non-convergence.**
   - With `maxiter=80` at n=32, ARPACK may return only some of the k Ritz
     pairs.
   - `lam_next_visible` is "the largest visible eigenvalue below λ₁" *among
     the returned ones*. If the true next mode is the one that failed to
     converge, D comes out too large.
   - At n=16 that next mode is the k=1 shell top (0.92388, a 4-fold multiplet
     in the full space). A dense cluster near the top is exactly where Lanczos
     is slowest.
   - `status` records the non-convergence, but `D1_PATTERN15` and
     `D_top_pair_as_cluster` are written without any caveat.
2. **Visibility floor.**
   - c = V[b,i]² > 1e-20 is calibrated to dense `eigh`. At n=16 the invisible
     modes come out at c ≈ 1e-25..1e-33.
   - With `tol = 1e-7` the eigenvector error is about resid/gap. The noise
     floor in c is then about (1e-7/1e-3)² = 1e-8, so a mode that is
     invisible by symmetry would read as visible.
   - At n=16 the top 12 modes at both query labels all have c ≥ 3.7e-4
     (dense), so this did not happen there. n=32 is unverified.
   - This is "a tolerance is calibrated against a SOLVER" (C23).

**Suggested fix.**
- If `status != 'converged'`, write `D1_PATTERN15`, `lam_next_visible*` and
  `D_top_pair_as_cluster` as `null`, plus a `D_status` string. Never use a
  D from a partial set.
- Record `c_floor_i = (resid_i / gap_i)²` per mode, where gap_i is the
  distance to the nearest other returned eigenvalue. Mark a mode visible only
  if c_i > 100·c_floor_i. Otherwise mark it `undetermined`.
- Cross-check λ₁ and λ_next with the curve, which costs nothing extra.
  `diag(T) = Σ c_i λ_i^T` has only positive terms, and a 3-4 mode matrix
  pencil on its last ~150 points recovers λ₁ to 1e-8 (round-2 method). If the
  pencil's second root lies above the spec's `lam_next`, a mode was missed.

### [correctness] F-hc-24 — the odd row records no cluster D, but the odd D is not Θ(1) at every n: 0.943, 0.0067, 0.222 at n = 4, 8, 16 — OPEN
**Severity:** minor. **Where:** `label_visibility(..., pair=mixed)`
(`run_spec:1075`); docstring lines 966-970 ("For the same-sign cases the second
eigenvalue is NOT a partner of the first, so no pair fields are written").
**Finding.**
- At n=8 the odd label sees λ₁ = 0.8620304 (the Aut-invariant top) and
  0.8611724, the k=1 momentum-shell top [V, round-2 momentum blocks]. These
  are split by 8.6e-4, so D1 = 0.0067 [exact; module and mine agree], and
  PATTERN 15 forbids r = 1 there.
- The docstring's reason is structural: there is no prop:mixedparity partner.
  But r-legality depends on the gap, not on where the partner comes from.
- The sequence 0.943 → 0.0067 → 0.222 is non-monotone, so n=32 cannot be
  guessed. Round 2 already showed that three points of a D trend are not a
  trend.

**Suggested fix.** For `same_odd`, also write `D_top_two_as_cluster` and
`lam_next_below_top_two`. Label them "generic r=2 cluster (no structural
partner; k=1 shell)". State that D1 < 0.05 means r=1 is illegal (PATTERN 15).

### [correctness] F-hc-25 — range and licence labels: "certified" argmax with no range; `exact: True, valid_n ∋ 32` before any n=32 output; lem:equivariance cited without its hypotheses; a late ratio unlabelled — OPEN
**Severity:** minor. These are provenance items, and they recur from
F-hc-1/F-hc-5. **Where:** `CASES['mixed']` docstring line 40 ("the strong rows'
argmax; certified, README"); `ROUTE_ENTRY:171-177`; `EXACT_LABEL:158-165`;
`run_curve` field `rel_over_L1_final` (line 1205).
**Finding and fix, item by item.**
- The argmax certification (`argmax_orbits`) covers n=4, 8, 16. At n=32 the
  single-zero row is the *assumed* argmax. Write "certified n ≤ 16; n=32
  conditional".
- `ROUTE_ENTRY` says `exact: True` for `valid_n` (4, 8, 16, 32), but nothing
  beyond enum has run at n=32. Write "n=32: enum verified (Burnside);
  chain/spec/curve pending", and update it when they land.
- `lem:equivariance` needs A3, A5 and A7, plus a G-invariant layer measure.
  edge_averaged with a uniform edge is Aut(Q_m)-invariant. Cite these by label
  in `EXACT_LABEL`, and cite the Π-reversibility that the gauge uses
  (F-hc-21). This is F-hc-5 again.
- `rel_over_L1_final` is the ratio at the stop depth. Round 1 showed such a
  ratio can sit 3× off its asymptote while the rate looks converged (D small).
  Label it "at T_final, pre-asymptotic". Put the spec's asymptotic
  `cluster_A_rel / cluster_A_L1` next to it.

### [correctness] F-hc-26 — dead cost-projection code: `_row_stats` cannot compile (`_canon_stab` is not bound in this module); three samplers are unused — OPEN
**Severity:** minor. No number is at risk. **Where:** `_count_blocks:429`,
`_canon_many:445`, `_row_stats:453` (calls `_canon_stab` at line 490),
`_fill_random_csr:495`. The module binds only `_parity`, `_is_canon` and
`_canon` (lines 132-134).
**Finding.** Calling `LS._row_stats` raises numba `TypingError` (verified). No
stage calls any of the four. Any n=32 cost or memory projection the
Implementer quotes therefore did not come from this file version. My
independent projection is in the table above.
**Suggested fix.** Delete the four functions, or bind
`_canon_stab = LA._canon_stab`, restore the projection stage, and add a test
that calls it at n=8.

### [correctness] F-hc-27 — launch traps in the code and scripts (checked against the scripts, not against an actual launch) — OPEN
**Severity:** minor as filed. It becomes blocking if a launch hit one of these.
**Where:** module header lines 106-112 and `set_threads:186`;
`cluster/gc_run.sh` (exports `NUMBA_NUM_THREADS=1`); `cluster/cc_*.sbatch`
(`--time=04:00:00`); `run_spec`, which has no checkpoint.
**Finding.**
- (a) `set_threads(req)` caps at `numba.config.NUMBA_NUM_THREADS`.
  `gc_run.sh` exports `NUMBA_NUM_THREADS=1` before the command, so
  `--threads 12` silently runs on 1 thread. The run is not wrong, but it is
  about 12× slower.
- (b) Mixed n=32 `spec` peaks at about 28 GB [approximate, "n=32 size" row of the table above]. The
  laptop has 24 GB, so it must not run there.
- (c) `spec` has no checkpoint. At about 1300 matvecs (80 restarts × ~16)
  × 5-15 s, it can exceed the campus 4 h limit on few cores, and an
  exit-3 resubmit cannot rescue it.
- (d) Mixed and odd running together at 12 threads each exceed the group
  computer's ≤12-thread budget. Memory (≈ 28 + 16 GB) fits under 75 GB.

**Suggested fix.**
- Every launch line sets `NUMBA_NUM_THREADS=<k>` inline, and the
  coordinator checks `threads == k` in the first stage record.
- Run n=32 `spec` on the group computer, or on campus with ≥ 12 cores.
- Run the two cases sequentially, or at 6 + 6 threads.

## Not checked (round 4b)
- **The remote launch.** `cluster/gc_ssh.sh` timed out
  (128.174.248.255:22, VPN off). `GC_VIA=campuscluster` and
  `cluster/cc_ssh.sh` were refused ("Permission denied
  (keyboard-interactive)"), because no ControlMaster is open. The repo has no
  lumped_stab task file, submit script or log, and `results/lumped_stab/`
  holds only `n8_mixed`. So I cannot say whether a launch happened, or with
  which flags. Re-check F-hc-27 against the real launch line.
- **Every n=32 eigenvalue, D, curve and wall time.** The chain is 13.3 GB and
  a full curve is hours of matvecs, beyond the 600 s laptop cap and the
  laptop's 24 GB. Gate these against F-hc-9's values when they land: the
  even/odd Aut-invariant tops must appear as the mixed top pair, unless a
  non-Aut-invariant Stab-fixed mode lies above them. That would be a real
  finding, not a bug.
- `run_check`, `run_spec` and `run_curve` at n=32 never ran (no chain). The
  chain *builder* was checked on 3603 rows.
- q ≠ 2. The 3^(n−w) closed forms and `Q = 2` are hard-wired, and declared.

---

# Review 2026-10-22 (round 5: re-audit of the gap theory text), Adam Auditor

*Scope:
- `theory/gap_upper_bound.tex` (new);
- the `sec:gap` pointer paragraph in `theory/convergence_reductions.tex` and the new `theory/README.md` row (git diff);
- `theory_working_notes.tex` `sec:hcgap` through `sec:hcdeficit` (`prop:hcbounds`, `sec:hctrials`, `sec:hcprod`);
- `gap_theory.py` and `results/gap_theory.json` (mtime 20:16).

Round 4 had no text to audit; this is the re-audit it asked for. Scratch is in the session scratchpad, `audit/gap2/`:
- `ops.py` is my own sparse operator from the 4x4 kernel (site i = bit n-1-i);
- `r1_exact.py` to `r10_wc_scan.py` are the checks;
- the independent references are round 4's outputs in `audit/gap/`.

I edited nothing except this file. Both .tex files compile clean (tectonic, no undefined references).*

**Verdict: no blocking finding.** Every closed form, every proof step and every
number I could recompute is right. The defects are in scope statements. Three are major:
- **F-hc-28.** The odd-class failure of n(1-λ₁) ≤ 6/5 is confined to n = 3..8.
  For n ≥ 9, the document's own `thm:gbweight` proves the bound for every
  single-edge layer. I checked n = 9..3000, 4096 and 8192. The range-less "fails class-wise" claim came from **my own F-hc-16**.
- **F-hc-29.** "Every graph, every μ" is false under the repo's definition of λ₁ when the support of μ is disconnected. That is exactly where the cited A7 fails.
- **F-hc-30 (coordinator).** The summary table prints complete's two-term fit
  18/(5(3n+2)) as if it were exact. This round's brief took it as exact, and read that way it
  appears to violate a proven bound at n = 1024.

Six minor findings (F-hc-31..36). Status of round 4's findings in the text:
- F-hc-17 and F-hc-18 are applied correctly; I verified both.
- F-hc-16 is applied, but its range was mine and was wrong; see F-hc-28.

## Gates and checks run

| claim | what I ran | result |
|---|---|---|
| `eq:gbdeg1`, the ρ_odd−1 form, denominator ≥ 3/16 | exact rationals against my round-4 nR (built from moments, not from the ν/ν̃ identity) | identical for n = 3..400 in both classes. The minimum odd denominator is 3/16, at n=3. Odd: 2.8, 2.0, 1.281867, 1.200733 at n = 3, 4, 8, 16. Even: 1.0303, 1.1308, 1.19927, 1.19999998 at n = 4..32 [exact] |
| (iii), mixed | round-4 `closed_mixed` (operator-gated at n ≤ 10) against (6/5)(4^n−1)/(4^n−1−3n) | ≤ 8.9e-16 for n = 2..25 |
| Fact 1 at all q; the q≠2 constant | `gate_weights` against `stationary`; product-measure rationals | (q+1)²:(q−1)² = π(00):π(11). nR = 2(q²−1)/(q²+1) exactly at q = 2, 3, 5, 7 |
| trial tables and overlaps (`sec:hctrials`) | JSON against my round-4 `b_trial` (dense for n ≤ 16, my own lumped chain at n=32) | 5 spaces × 2 classes × m = 2..5, all overlaps including the new V2a and Vw columns: ≤ 3e-13 |
| `sec:hcprod` closed forms | JSON against my round-4 `c_largem` (different per-edge constants) | V2a and V2 agree to ≤ 4.4e-16 for m = 2..60. The m·deficit and m²Δ rows are reproduced |
| `eq:gbdeg2`, including the triangle term | brute-force product-measure quotient over the full 2^n space, 5 β each | K_8 (t̄=6), K_6, C_8, Q_3, circulant C_10(1,2) (t̄=1.5): ≤ 4.4e-15 |
| c(τ), β* | 2×2 pencil at d = 1e2, 1e4, 1e6 | d·deficit → 0.48000, 0.60000, 0.80000 at τ = 0, 0.5, 1. At τ=0.3, β*·d = −1.81820 against −8/(5−2τ) = −1.81818 |
| `thm:gbweight` against exact tops | My own operator, both classes: K n=3..10, P 3..12, C 4..12, star 4..12, tree (the family's BFS binary rule) 4..12, Q 4 and 8. The weight chain is my own birth–death, gated against a K_n pencil on weight indicators at n = 3..10 | **no violation.** Max gap/wc: K 1.000, Q 0.896, C 0.882, star 0.770, P 0.750, tree 0.588. The repo's tops at larger n are all far below wc: path's exact form, cycle's exact form, star 3/(4n), tree 0.33777/(n−1), Q_5 1.0586. Path's exact (1−(4/5)cos(π/n))/(n−1) equals my operator at n = 3..12 |
| K_n odd top S_n-invariant | same | Not at n = 3, 4, 5 (class/wc 1.600/2.8, 1.509/2.0, 1.492/1.627). It is at n = 6..10. Matches the text |
| `prop:bipartite` | my own operator; even, odd and mixed | Q_2, Q_3, C_6, C_8, C_10, and a **non-vertex-transitive** cubic bipartite graph on 10 sites (\|Aut\| = 48, 2 vertex orbits): residual ≤ 2.7e-15 in every class and the mixed sector. Q_4 even/odd: 3.6e-15 (mixed not run). The controls fail as they should: P_6 (non-regular) 0.27, C_7 (odd cycle) 0.29 |
| `prop:gbcommuting` | my own PM layer (all matchings, product of my own edge operators), n = 4, 6, 8 | 1−λ₁ = 0.4533, 0.4160, 0.4264 (even) and 0.6667, 0.6720, 0.5829 (odd). The bounds are as printed. Disjoint gates commute exactly. The mixed top equals the even top |
| K_n at large n | my own tridiagonal weight chain to n = 8192; the parity-exact degree-2 trial on the weight chain to n = 128 | F-hc-30 table |
| odd weight chain against 6/5 | my own tridiagonal, n = 3..3000, 4096, 8192 (5 s) | F-hc-28 |

## Claims I tried to refute (all survived)
- `thm:gbdeg1`, line by line: the ν̃ identity, π_P(a_i=a_j), Var_P\|a\|, the
  reduction to 8t² ≤ (3n−8)t, and the odd-class sign.
- `cor:gbcover`'s mixed and worst-sector route through prop:mixedparity (+A4). The
  direct mixed trial does sit above 6/5.
- The commuting-projection inequality in `prop:gbcommuting`. The exchangeability proof of
  `thm:gbweight`.
- `prop:gbdeg2`:
  - the two conditional variances and Var_ν f;
  - the 1/d expansion, and c(τ) = 12/(25−10τ);
  - **at τ → 1, c(1) = 4/5 is exactly the 1/n coefficient of complete's
    6/5 − 4/(5n)**;
  - the n=1024 sentence: V2a (product) = 1.19921748 lies between the exact weight chain 1.19921594
    and the two-term form 1.19921875, as printed.
- `sec:hcprod`'s E and Var forms, re-derived by hand. The k₁=0 / k₁=1 split gives
  2·C(m−1,w) pairs (β_w, β_{w+1}). The sizes and signs of product minus exact at m = 4 and 5 also check.
- That V2 and V3 contain every Aut-invariant polynomial of their degree (distance
  multisets label the orbits on 3-sets). There are 10 triple types at m=5.
- Tags. No conjecture carries [D] or [V]. The limit and c = 12/25 are [GUARD], and
  1.5·n·m·2^−n is [F, two points]. The one overreach sits in an untagged inference
  sentence (F-hc-28).
- `prop:gbcommuting` against r. They are different units, and rem:gbfail and the README row say so. F-hc-33 covers where that is said and the exact conversion.

### [correctness] F-hc-28 — the odd-class "n(1-λ₁) ≤ 6/5 fails class-wise" holds only at n = 3..8. For n ≥ 9 the same document's thm:gbweight proves it for every single-edge layer — OPEN
**Where:**
- `theory/gap_upper_bound.tex`: rem:gbfail bullet 1 ("So … never about each
  class"), and cor:gbcover's framing.
- `theory/convergence_reductions.tex`: the sec:gap pointer ("fails class-wise for the
  odd class").
- `theory/README.md`: the gap row ("false class-wise for the odd class").
- `theory_working_notes.tex`: prop:hcbounds(b) ("for all large m by (d)").
- **Origin: my F-hc-16 title, "Class-wise it is false."** That was a statement
  about n ≤ 8, written with no range (the tenth shape), and the text copied it.

**Finding** [D + V]. thm:gbweight gives 1−λ_{1,P}(G,μ) ≤ wc_P(n)/n in every
class P, where wc_P(n) = n(1−λ^sym) is K_n's weight-chain value. My own
tridiagonal weight chain at every n = 3..3000, plus 4096 and 8192, gives:
- **Odd class: wc_odd(n) > 6/5 only at n = 3..8** (2.8 … 1.2314).
  - At n=9 it is 1.18696. It dips to 1.13736 at n=12, and its largest value over 9..3000 is 1.199733, at n = 3000.
  - n(6/5 − wc_odd) = 0.80295, 0.80098, 0.80036 at n = 1000, 3000, 8192. That is complete's 4/5; the two chains coincide there.
- Even class: never above 6/5 (equal at n=3).
- So, for every graph, every μ (given A7, F-hc-29) and every checked n ≥ 9,
  **n(1−λ₁) < 6/5 in both classes**.
- The odd-class failure is a small-n effect. K_n is its extreme case, by
  F-hc-32's convexity argument.
- On Q_m this proves the odd-class bound at m = 4..13 through V_w, which already
  equals the weight chain in the table (1.1386 and 1.1716 at m = 4, 5). Item (b)
  claims this only "for all large m by (d)", whose constant is not explicit.
- No number is wrong, and the K_n counterexamples stand. The defect is a negative
  claim with no range, and it is false in the regime that matters.

**Suggested fix:**
- rem:gbfail bullet 1: "**At n = 3..8** the odd-class bound is false (K_n
  odd 1.600 … 1.231). For n ≥ 9, thm:gbweight gives n(1−λ_odd) ≤ wc_odd(n) <
  6/5 for every single-edge layer [D; wc_odd < 6/5 verified for n = 9..3000,
  4096, 8192]. So the class-wise bound holds at every checked n ≥ 9. At n ≤ 8 only
  the even class and the slowest class are covered."
- Put the same range into cor:gbcover, the reductions pointer and the README row.
- prop:hcbounds(b): "below 6/5 at m=3 (exact top) and at m = 4..13 (V_w = the weight
  chain, thm:gbweight) [D+V]; for all large m by (d)."
- `gap_theory.py` `stage_asym`: record the scan (5 s), so the range has a generator.
- Theorist, open: prove wc_odd(n) < 6/5 for all n ≥ 9. A parity-exact degree-2
  trial on the odd weight chain is a rational function of n and 2^−n. It should
  settle everything past an explicit n₀, and the scan covers the rest.

### [correctness] F-hc-29 — "every graph G, every edge distribution μ" is false under the repo's λ₁ when supp μ is disconnected, which is exactly where the cited A7 fails — OPEN
**Where:** `gap_upper_bound.tex`: Fact 2, thm:gbdeg1, cor:gbcover, thm:gbweight
and prop:gbcommuting all quantify over "every G, μ".

**Finding** [V, own operator]. sec:gap(b) defines λ₁ as "the largest non-unit
eigenvalue". Take n = 4 with μ uniform on the matching {01, 23}:
- Each class splits into two closed sub-classes, so the eigenvalue 1 is double.
- Even class: n·R(\|a\|) = 1.0303, but n(1 − largest non-unit eigenvalue) =
  **2.000**. Fact 2 and thm:gbdeg1(i) fail as written.
- The Rayleigh principle bounds the second eigenvalue counted with multiplicity. Here that is 1, a gap of 0.
- That eigenvalue equals "the largest non-unit one" only under A7, i.e. when supp μ is a
  connected spanning graph. Fact 1 cites A7, so the licence is present, and the
  headline quantifier contradicts it.
- No family in the repo is affected.

**Suggested fix:**
- In all five places, replace "every graph G, every edge distribution μ" with "every μ whose
  support is a connected spanning graph (A7)". Alternatively, define λ₁ there as the second eigenvalue counted with
  multiplicity.
- Optional: `class_spectrum` deflates one unit mode without checking. An
  `assert ev[0] < 1 - 1e-9` would make the precondition live.

### [correctness] F-hc-30 — summary_table prints complete's two-term fit 1−λ₁ = 18/(5(3n+2)) as exact. This round's brief took it as exact, and read that way a proven bound looks violated — OPEN (owner: coordinator; not my file)
**Where:** `summary_table/table_data.json` → `graphs/complete` →
`spectral_gap_native`. Its source is `families/graphs/complete/theory_working_notes.tex`,
prop "The gap". That proposition is tagged **[V, fitted 2 terms]**, carries "+O(n⁻³)", and records a measured
1/n² coefficient of n(1−λ₁) of about −2.935, where the form implies +8/15.

**Finding** [exact_float, own weight chain]:

| n | exact weight chain | degree-2 trial (product) | 6/5 − 4/(5n) | 18n/(5(3n+2)) |
|---|---|---|---|---|
| 32 | 1.171620 | 1.173639 | 1.175000 | 1.175510 |
| 128 | 1.1935642 | 1.1936677 | 1.1937500 | 1.1937824 |
| 1024 | 1.19921594 | 1.19921748 | 1.19921875 | **1.19921926** |
| 8192 | 1.199902300 | 1.199902324 | 1.199902344 | 1.199902352 |

- The degree-2 trial on K_n is a weight function, so it is an upper bound up to
  O(n·2^−n). At n = 128 its parity-exact value is identical to 9 digits.
- 18n/(5(3n+2)) lies above the trial at every n shown. Read as exact, it makes a [D]
  bound look violated, by 1.8e-6 at n = 1024.
- `gap_upper_bound.tex` itself is right: it uses the weight chain as exact and calls
  6/5 − 4/(5n) the two-term form.
- The same column prints other limit forms as if they were exact:
  - cycle "2(1−2c)/n": the exact form carries cos(π/n). At n = 12 it gives 0.4545, not 0.4.
  - path "1/(5(n−1))": the exact form carries (4/5)cos(π/n). At n = 12 it gives 0.2479, not 0.218.
  - star: the +O(n⁻²) term is dropped.
  - tree: the +o(1/n) term is dropped.

**Suggested fix:**
- Print each entry with its remainder and status, e.g. "18/(5(3n+2)) + O(n⁻³)
  [V, fitted 2 terms]".
- Give cycle and path their exact forms, or label those entries "n → ∞".
- No change is needed to gap_upper_bound.tex.

### [correctness] F-hc-31 — "Without A6 there is no such bound" is wrong for brickwork, the very example it names: the period operator has the spectrum of a self-adjoint palindrome — OPEN
**Where:** `gap_upper_bound.tex`: the last sentence of Fact 2, and rem:gbfail's bullet "Brickwork /
alternating layers".

**Finding** [D + V].
- A brickwork layer is a product of commuting π-orthogonal projections, so it is itself
  one (prop:gbcommuting's own proof).
- For layers A and B, the products AB and BAB have the same non-zero spectrum (XY against YX).
- BAB is the depth-3 palindrome. It is π-self-adjoint, which is where sec:a6 says A6 holds. So Fact 2
  applies to BAB.

Own operators, q = 2, open and periodic, n = 6, 8, 10, both classes:
- λ₁(AB) = λ₁(BAB) to 10 digits.
- asym(BAB) ≤ 6e-17, against asym(AB) = 0.08–0.16.
- R_BAB(\|a\|) ≥ 1−λ₁ in all 12 cases.

theory/README's negative-claim rule asks that a claim that an inference is unavailable cite a ground that
supports it. Non-self-adjointness of AB does not support "no such bound".

**Suggested fix:** replace the sentence with: "A Rayleigh quotient of a non-self-adjoint operator is not a bound
(brickwork AB at even depth). For alternating layers of commuting gates,
λ₁(AB) = λ₁(BAB), and Fact 2 applies to the palindrome BAB. Not pursued here."

### [correctness] F-hc-32 — the section title "every graph is bounded by K_n" is true class by class, but thm:gbweight proves only the weaker weight-chain bound. A three-line convexity argument proves the title — OPEN
**Where:** `gap_upper_bound.tex` sec:gbweight.

**Finding** [D + V].
- λ_{1,P}(μ) = max_{f⊥1} ⟨f, L_μ f⟩_{π_P}/‖f‖². It is a maximum of functions linear in μ
  (Fact 1; π_P does not depend on μ), so it is convex in μ.
- A site permutation σ conjugates L_μ into L_{σμ} by a π_P-unitary, so λ₁ is
  S_n-invariant.
- By Jensen, λ₁(μ) ≥ λ₁(avg_σ σμ) = λ₁(K_n uniform).

So **every single-edge layer's class gap is ≤ K_n's class gap**, in every class, at every n and q, and in the mixed sector as well (A7 as in F-hc-29).
- It is sharper than thm:gbweight in the odd class at n = 3..5. At n = 4 it gives 1.509, where the
  weight chain gives 2.0.
- It also covers small graphs such as C_4 odd (1.2) and star_4 odd (0.861).
- Random μ (Dirichlet draws: 300, 300 and 80 at n = 4, 5, 6, both classes) never exceeded K_n
  uniform. The closest was 1.337, against 1.509, at n = 4 odd.

**Suggested fix:** add this as a corollary of thm:gbweight. Keep the weight-chain form, because
it is the computable one.

### [correctness] F-hc-33 — prop:gbcommuting: the mixed and worst-sector clause cites no licence, and the r caveat is in a remark above the proposition rather than in it. The exact conversion exists, and PM saturates it — OPEN
**Where:** `gap_upper_bound.tex` prop:gbcommuting and its "Verified" paragraph.

**Finding:**
- (a) Licence. The mixed and worst-sector parts need prop:mixedparity for this layer, plus A4.
  The licence exists, since prop:sectorsim explicitly covers convex mixtures of
  disjoint-edge sets. But the proposition cites neither, which breaks the citation rule.
  cor:gbcover cites them for single-edge layers only. My PM check confirms the mixed top equals the even
  top at n = 4, 6, 8.
- (b) Units. The caveat that this bound is not comparable with r lives only in rem:gbfail bullet 3 and in the README row.
  The two units are related exactly by r = −(n/g)·ln λ_layer, so the bound reads
  **r ≤ −(n/g)·ln(1 − 6gρ/(5n))**.
  - PM (g = n/2): this is −2 ln(1 − 3ρ/5) → 2 ln(5/2) = 1.8326, which is PM's table r. PM
    saturates the converted bound exactly.
  - g = 1: it gives r ≤ 6/5 + 18/(25n) + …. So even for edge_averaged layers, "r ≤ 6/5" is not implied at finite n.

**Suggested fix:**
- Add "(mixed and worst sector through prop:sectorsim + prop:mixedparity,
  given A4)" to the statement.
- Add one sentence inside the proposition: "in the table's unit this reads
  r ≤ −(n/g) ln(1 − 6gρ/(5n)); compare against r only through this conversion."

### [correctness] F-hc-34 — `[GUARD]` has two meanings: conjecture in these two documents, regression check in theory/README and CONVENTIONS — OPEN (owner: coordinator)
**Where:**
- the "Status tags" paragraph of `gap_upper_bound.tex` ("[GUARD] recorded, not established");
- the header of `theory_working_notes.tex` ("[GUARD] = conjecture");
- the uses for the 6/5 limit and for c = 12/25.

**Finding:**
- `theory/README.md` ("A check can certify a line of code") and `CONVENTIONS.md` §0.8
  define [GUARD] as a check that cannot fail, i.e. a regression guard on code.
- theory/README's own lightcone row uses it in the conjecture sense, so one file holds both meanings.
- Either reading keeps the item out of an evidence column, so no number goes wrong.
- But a reader who takes the CONVENTIONS sense will look for a test that does not exist.

**Suggested fix:**
- Coordinator: pick one meaning, or add a separate conjecture tag.
- Until then, write "conjecture [GUARD]" at each use.

### [correctness] F-hc-35 — prop:gbdeg2's "routine perturbation" omits the one line that makes it a derivation, and prop:hcbounds(d) [D] rests on that line — OPEN
**Where:** `gap_upper_bound.tex`, the "Status: an approximation" paragraph; used in
`theory_working_notes.tex` prop:hcbounds(d).

**Finding:**
- The sketch says every pencil entry is (ν(g) + tν̃(g))/(1+t), with g a degree-≤4
  polynomial with poly(n) coefficients. That is not enough on its own: ν̃ has total
  variation 2^n, so it gives only |tν̃(g)| ≤ max|g|.
- The missing line: write g multilinear in y (y_i² = y_i/2 + 3/16). Then ν̃(y_S) =
  (−3/4)^{|S|}, so |ν̃(g)| ≤ Σ|coefficients| = poly(n). For V2a with β = b/d there are
  O(n²) monomials of bounded coefficient. The mean-shift term in Var_P is π_P(f)² = O(n²4^−n).
- With these lines the perturbation is O(poly(n)·2^−n), and (d)'s [D] stands. I checked this by hand.

**Suggested fix:** add those two sentences to the paragraph.

### [correctness] F-hc-36 — wording and provenance (bundle) — OPEN
- "the max over classes" appears in rem:gbfail bullet 1 and in the reductions pointer.
  - It means the max of λ₁ over classes, i.e. the slowest class.
  - Read as the max of n(1−λ₁) over classes, it is false (K_n odd gives 1.6).
  - Write "the slowest class (max of λ₁ over classes)".
- `gap_theory.json` carries status and route per stage, but no `code_version`,
  `generated_by` or git hash (CONVENTIONS record fields). A stale JSON is therefore
  undetectable.
- `stage_asym` reads `dense` and `n32` out of the JSON. If either is missing, it silently omits
  the `product_vs_parity_exact` rows (`if 'dense' in d0`), so run order matters and is not recorded.
  - Either assert that both are present, or copy their `updated` stamps into `asym`.
- prop:bipartite's "Verified … in every class": the code skips the mixed sector at
  n > 10, so Q_4's mixed sector was not run. Write "mixed for n ≤ 10".

## Not checked (round 5)
- wc_odd(n) < 6/5 beyond n = 3000, apart from 4096 and 8192. It is neither proved nor
  scanned.
- q ≠ 2 parity-exact forms. The text does not derive them, and the only q-general claim (the
  product constant) checks.
- The m = 5 tops remain Aut-invariant tops, i.e. conditional (F-hc-13), unchanged.
- PM's λ_* → 0.4 is imported. I checked n = 4, 6, 8 and the reference value
  0.41603 at n = 64. I did not check that its shell-chain λ_* is the class top
  at every n.
- I did not re-run `gap_theory.py`, because it writes into `results/`. I compared its JSON with
  independent numbers instead.
- Degree ≥ 3 trials at large m. Any lower bound (none is claimed).

---

# Review 2026-10-22 (round 5b: the amplitude derivation and the table draft), Adam Auditor

*Scope:
- `theory_working_notes.tex` `sec:hcamp` (now lines 309–578, after the 21:07 edit to `sec:hcgap` shifted it by 25 lines);
- `amplitude_theory.py`, `results/amplitude_theory.json` (20:52);
- `reference/table_entry_draft.json` (20:56).

Scratch: session scratchpad `audit/amp/`. `s1_qsmall.py` is my own full-space Q_m operator (from `audit/gap2/ops.py`). `s2_kn.py` holds my own K_n chains, gated against a full-space K_n operator. `s3_n32.py` uses my own round-2 Aut(Q_5) chains (`audit/aut_n32{,_p1}`). `s5`–`s8` are the checks. No repo route was used for any number except `shared.kernels.edge_kernel` (q = 3, 4 only). I did not run `amplitude_theory.py`, because it writes into `results/`. I edited nothing except this file. The .tex compiles clean from a scratch copy.*

**Verdict: no blocking finding.** I reproduced every exact number in the draft and in `sec:hcamp` independently, mostly to ≤1e-12. The coefficient arithmetic is right. All seven non-gap cells come out starred. Two findings are major:
- **F-hc-37.** The evidence cited for the strong-additive cell (1.25 ln n) does not test it. The one n=32 handle on that cell, the pair splitting, moves against the transport.
- **F-hc-38 (coordinator).** `generate_table.py` silently drops the draft's `spectral_gap` UNSURE reason, so r = 1.20 would print unstarred. This is F-hc-30's shape.

Seven minor findings (F-hc-39..45). I nearly filed an eighth, a false one; see the general-q row below.

## Gates and checks run

| claim | what I ran | result |
|---|---|---|
| c₁(0), A_L1, max\|f₁\|, n = 4, 8, 16 | own operator, full 2^n space, eigh/eigsh (residual ≤ 9e-15) | 0.647603, 3.563637, 17.378350; A_L1 0.771409, 1.447577, 3.146866. Equal to the draft to ≤ 2e-13 relative [exact]. argmax\|f₁\| is unique at weight 0 for n = 8, 16 and has weight 2 (tie 2) at n = 4 |
| the same at n = 32 | own round-2 Aut chain, own eigsh (resid ≤ 6.3e-15) | c₁(0) = 30.656354437763, A_L1 = 4.381563920937 (draft agrees to 1e-13). argmax\|f₁\| is unique at weight 0: 5.537 against a runner-up of 3.705. Odd class at weight 1: c = 18.675, A_L1 = 3.415, so b = 0 wins both readouts [exact lumped; the class top only conditionally, F-hc-13] |
| K_n analogues | own weight and (a_v, k) chains, gated against the full-space K_n operator over 5 gates at n = 6, 8 (≤ 1e-14) | c₁/(n+2) → 0.75015 and A_L1/√n → 0.69188 (n = 256). θ_K = 0.888, 0.925, 0.974 (n = 8, 16, 32). n(1−θ_K) = 0.897, 1.199, 0.845, 0.745, 0.703, 0.685. Every ratio in both tables reproduces [exact] |
| θ(n), pair weight | own full mixed chain (2^n − 1 labels) at n = 8, 16; prop:hcsim on my own Aut tops at n = 32 | 0.7899153, 0.7961306 [exact]; 0.8878421, pair sum 1.70602e17 [conditional, F-hc-13] |
| prop:hcsim | re-derived by hand: M row and column at b, ν(p), π_b, vertex transitivity. The per-gate similarity is M = [[1,−1],[3,1]] (residual 1.1e-16). I then compared against my mixed chain | every complete multiplet matches: 5 levels at n = 8, 4 at n = 16, ≤ 1.5e-11. The Aut form of θ equals the mixed θ to 1e-13 |
| general-q clause, "[D, not checked numerically]" | q = 3, 4 on Q_2, Q_3, C_6, full space; M = [[1,−1],[q+1,q−1]] (found by search, residual ≤ 1.1e-16) | **true** on every level, ≤ 4.2e-11, *given* ν(p) = ½(1±q^−n) and same-sector ν(a_i=1) = (q−1)/(2q) (F-hc-44). My first run used the mixed-sector measure (q²−1)^(n−w) for the same sector, got a 100% mismatch, and would have filed a false finding. Re-deriving the M row is what caught it |
| T_reach, every exact cell | own curves: probability-gauge deviation, plus a sum-of-squares diag in the symmetric gauge (the two gauges agree to ≤ 5.8e-14). n = 32 from my round-2 curve | identical to the draft to ≤ 1e-12 in all 24 cells. The new n = 32 1e-6 values are 454.58098 (L1) and 512.40926 (diag = rel) |
| rank-r and cluster, mixed n = 16 | own eigenpairs | rank 1: 233.967. Pair with one rate: 198.347. Pair with members' eigenvalues: 204.998 [exact spectral] |
| n = 32 predictions | own | strong relative: 1384.762 / 1590.095 (one rate), 1384.761 / 1590.093 (two rates). K_n curve on Q's rate: 424.485 / 646.596 [conditional] |
| attribution identity | own K_n modes on Q's weight marginal (marginals equal to 1e-15) | f₁(0) = 5.536818 = 4.9032 + 0.7716 − 0.1881 + 0.0537 − 0.0038, closing to 2e-10 [exact identity]. α₁² = 0.9254, ‖P_w f₁‖² = 0.9273, u₂ᴷ/u₁ᴷ = 3.513, α₂√n = 0.244 |
| prop:hcthetalb at n = 32 | own g₁, g₂ (Aut), nμ = V₁ | floor 0.8308 (even), 0.8312 (odd) |
| table arithmetic and schema | `generate_table.py` copied to scratch, `_ROOT`/`HERE` re-pointed, the draft loaded through its own constructors | 0.833333, 0.416667, 0.416667, 0.833333, 1.25, 1.25, 1.155245 n; every non-gap cell starred; `run_checks()` passes once `check` is nsimplified (F-hc-39) |

## Claims I tried to refute (all survived)
- prop:hcposlb, both steps. Positivity needs A6 + A1''. The second step uses the even-class bound, and the mixed bound goes through prop:mixedparity. The bound does **not** need F-hc-13, since each term is a lower bound on its own (see F-hc-43 for what it omits). Checked on every exact cell: 153.76 ≤ 153.88, 307.08 ≤ 307.15, and 382.08 ≤ 390.14 using c₁ alone.
- prop:hcsim's proof, line by line (above). One corollary is worth stating: θ ≤ 1 *exactly*, because Σ_p ν(p)Var_p\|a\| ≤ Var_ν\|a\| = 3n/16 (law of total variance) and ρ² ≤ 1. So the pair never carries more than one unit of mass on the n single-zero labels [D].
- "The affine mode gives n/3, K_n gives 3n/4, and Ψ(0) = 3/2": correct. c₁/c_aff = 0.98, 1.47, 3.26, 2.87 reproduce.
- Order of limits (n first) and the ε-first exponential amplitude, 2829 at n = 16. Also `rel = diag` at b = 0 for n = 8, 16, 32 and at the single-zero label for n = 8, 16, from exact curves at 1e-3 and 1e-6.
- The `+p·c·ln2/r²` arithmetic for poly rows. It is right; F-hc-40 covers the row it omits.
- A suspected PATTERN 16 violation ("rank 12 gives 205.04"). My full-space rank 12 cuts inside a 5-fold multiplet (205.012). The draft's rank 12 is in Stab-lumped coordinates, where each visible level appears once, so its cut is clean. **Withdrawn before filing.**

### [correctness] F-hc-37 — strong additive 1.25 ln n: the n ≤ 16 agreement is in K_n's pre-asymptotic regime, and the pair splitting, which b(n) is made of, departs from K_n by 1.08, 1.67, 2.43× (n = 8, 16, 32) — OPEN
**Where:**
- `theory_working_notes.tex` l.496–508 ("That is K_n's b(n)(T−T₀) shape, and K_n has the same splitting scale"; "within 1.5%");
- `table_entry_draft.json` `UNSURE.strong_additive` / `strong_measurable` and `DATA.strong_additive.remark`;
- the n = 32 prediction 424.5 / 646.6.

**Finding.** The cell is correctly labelled conditional on the transported shape. But the evidence it cites does not test the transport, and the one n = 32 datum argues against it. Four points.
1. **K_n is not yet in its own tunnelling regime at n ≤ 16.** I read the local slope b(T*) = d(ε/λ₁^T)/dT at the 1e-3 crossing of my exact K_n mixed curve. Divided by √n it is 0.0115, 0.584, 0.960, 1.103 at n = 8, 16, 32, 64, against the limit c₂ = 1.24378 (complete README item 6) [exact curve; limit D]. So Q ≈ K at n = 8, 16 compares two pre-asymptotic curves. It says nothing about b_Q ~ √n, which is where the 1/2 in 3/2 comes from.
2. **"Within 1.5%" is a T error, and T suppresses amplitude errors.** The rescaled K_n curve's T error, converted to amplitude, gives Q/K at the crossing of 0.864 (n = 8) and 1.206 (n = 16) at 1e-3, and 0.862, 1.240 at 1e-6 [exact]. That is a sign change and ×1.4 per doubling, not agreement.
3. **The splitting is not "the same scale".** The pair splitting δ = λ_even − λ_odd is:
   - Q: 3.9345e-2, 1.1991e-3, 7.5711e-8;
   - K_n: 3.6362e-2, 7.1993e-4, 3.1145e-8 (n = 8, 16, 32);
   - so Q/K = 1.082, 1.666, 2.431 [exact; Q at n = 32 is the Aut tops, conditional F-hc-13].

   The two-level formula b = δ·A_member/λ (A_member = |f_j(b)|·E|f_j|, the member's L¹ amplitude) is general. On K_n at n = 32 it gives 5.436 against the measured local b of 5.433. So b_Q/b_K ≈ (δ_Q/δ_K)·(A_member ratio). The member ratio is 0.85–0.90 at n = 16 and ≈ 0.95 by √(θ_Q/θ_K) at n = 32.

   K_n's δ·2^n has local exponent 1.503 from 16 to 32. Its derived form is n^{3/2}, and that n^{3/2} is exactly what makes b ~ √n. Q's local exponent is 2.05 (78.59 → 325.17).
4. **Consequences** [approximate, conditional]:
   - If Q's exponent persisted, b_Q ~ n^{1.05} and the coefficient would be about (3/2 + 0.55)/r ≈ 1.71. That is one doubling. It is not a fit and not a claim, but it is the only n = 32 information on this cell.
   - More concretely, b_Q/b_K(32) ≈ 2.1–2.3. So **I expect hc_p32's exact T(1e-3) above 424.5, by roughly +20–25 gates.**
   - The 1/m deficit also adds +0.51 gates/site at p_eff = 3/2 (F-hc-40).

**Suggested fix:**
- Rewrite the UNSURE reason, the remark and l.503. Say "untested at any n where K_n's shape holds", give the δ_Q/δ_K row, and delete "same splitting scale".
- Quote the n = 8, 16 comparison as amplitude ratios (0.86, 1.21), not T percentages.
- Record the expected direction against the 424.5 prediction. If hc_p32 lands ≳ 15 gates above it, downgrade the cell to `partial`.
- Add δ_Q/δ_K to the open list (iv). On this cell, b is a pointwise extremal-label quantity, the kind PATTERN 18 says no L² bound certifies.

### [correctness] F-hc-38 — generate_table drops the draft's `spectral_gap` UNSURE: r = 1.20 prints unstarred and the reason reaches neither table.tex nor table_data.json — OPEN (owner: coordinator)
**Where:** `summary_table/generate_table.py` `render_gap_cell` (ignores UNSURE) and `build_data_json` (`if m == 'spectral_gap': continue`). The draft flags this in its own `UNSURE.spectral_gap` text.

**Finding.** I merged the draft into a scratch copy. The gap cell renders `$1.20$` with no star. That is a conjecture [GUARD] whose only [D] content is the one-sided bound 1−λ₁ < 6/(5n), printed exactly as complete's derived 6/5 is printed. It is F-hc-30's shape, a non-exact r shown as exact, and it arrives with the first family whose r is a conjecture.

**Suggested fix:** before merging, star the gap cell when `(f, 'spectral_gap') in UNSURE` and carry the reason into `table_data.json`. Until then, do not merge the hypercube column.

### [correctness] F-hc-39 — the strong-additive `given` + `check` pair is a tautology on this family, and the JSON's `check` strings crash `run_checks` — OPEN
**Where:** `table_entry_draft.json` `DATA.strong_additive` (`"value": "1.25"`, `"check": ["poly", "3/2"]`).

**Finding:**
- `given` means "taken from an authoritative source … not re-derived here", and `check` recomputes p/r. On complete, the 1.25 is the JSON depth law, independently confirmed by a measured doubling slope to n = 4096, so the check there compares two routes. Here, 1.25 was computed as 1.5/1.2, so the check recomputes the same expression. It is a regression guard on the arithmetic ([GUARD] in the theory/README sense), not evidence.
- Mechanically, `given()` nsimplifies `value` but not `check`, and `run_checks` does `float('3/2')`. That raises ValueError. I reproduced it on the scratch copy.

**Suggested fix:**
- Either encode the row as `poly("3/2")`, with the remark "effective power 3/2 = 1/2 (b ~ √n, transported) + 1 (ln T)", or keep `given` and state that its check is not evidence.
- Either way, write `check` as already-simplified data, or have the merger nsimplify it.

### [correctness] F-hc-40 — "Subleading, not o(1)" covers only the poly rows. For strong relative, the same 1/m deficit gives +(ln4·c/r²)·n/log₂n, which is the second-largest term — OPEN
**Where:** `theory_working_notes.tex` l.567–569.

**Finding:**
- With n ln(1/λ₁) = r − c/m, an expo row gets T/n = (ln4/r)·n·(1 + c/(rm) + …). The correction is (ln4·c/r²)·n/m.
- That is o(n) but larger than every ln n term. At n = 32 with c = 0.707 it is 4.4 gates/site, against the leading 37.0 (12%) [arithmetic; c measured at m = 5].
- Since the deficit is ≥ (12/25)/m (F-hc-18), the term is at least 0.46·n/log₂n given r = 6/5.
- The paragraph's "+p c ln2/r²" is written without a row qualifier, so a reader applies it to all rows.

**Suggested fix:** add the expo-row line and say which rows each formula covers. Also note p_eff = 3/2 for strong additive (+0.51 at c = 0.71).

### [correctness] F-hc-41 — the accuracy-table caption quotes the linear-gap ratio as the rate share of the error, and "mostly the rate" is false for strong additive — OPEN
**Where:** `theory_working_notes.tex` l.539–540; the report's "Most of the table formula's error is the rate".

**Finding:**
- The table formula replaces ln(1/λ₁) by 6/(5n), so the T ratio due to the rate is 1.2/(n ln(1/λ₁)) = 1.1812 (n = 16) and 1.1147 (n = 32). The caption's 1.22, 1.13 are 1.2/n(1−λ₁), the linear gap: the unit trap of round 4.
- With the log-rate, T_table × 1.1812 reproduces T_Kn_closed exactly (147.93 at n = 16), so the decomposition becomes exact.
- For strong additive at n = 16, the rate explains ln 1.181 / ln(205.04/147.56) ≈ 50% of the error. The rest is the omitted O1. At n = 8 the rate correction overshoots (×1.44 → 96.6 against 91.7).

**Suggested fix:**
- Quote 1.18 and 1.11.
- Restrict "mostly the rate" to anticoncentration, weak additive and strong relative.
- For strong additive, give the residual after the rate: +17.6% at n = 16.

### [correctness] F-hc-42 — `GAP_NATIVE.measured_n_times_gap["4"]["odd"] = 2.0` is the Aut-invariant top, filed under "exact class tops n ≤ 16". The class top gives 1.2 (F-hc-19 again, through a new consumer) — OPEN
**Where:**
- `table_entry_draft.json` l.19ff;
- `amplitude_theory.py` l.725 (`gaps` read from `O['same'][n]['odd']['n_gap']`);
- `results/amplitude_theory.json` `same/4/odd`, route string "class top only conditionally at n=32".

**Finding:**
- My full-space eigh at n = 4 odd gives λ = 0.7 (×2, not Aut-invariant) above the Aut-invariant 0.5, so n(1−λ₁) = 1.2 [exact].
- `pattern_walk_tight.md` item 18 already records 1.200. The route string implies the class top at n ≤ 16, which is false at (4, odd). The value does not feed any cell.

**Suggested fix:** take the n = 4 odd entry from the class-top route (1.2), or label it "Aut-invariant top". Fix the route string to name (4, odd).

### [correctness] F-hc-43 — prop:hcposlb: its row list omits weak relative; its L¹ negative claim is stronger than its ground; "equality" needs more than r — OPEN
**Where:** `theory_working_notes.tex` l.347–350.

**Finding:**
- **(a)** rel_b ≥ diag_b gives weak relative the same bound, so there are three rows, not "the two diagonal rows".
- **(b)** The ground for "For L¹ rows there is no such bound" is the readout not being single-signed. That is a negative inference claim (theory/README rule), and a weaker bound does exist. ⟨w_T, f₁⟩ = λ₁^T f₁(b) is exact, so L¹_b(T) ≥ λ₁^T·|f₁(b)|/max|f₁|. That gives the ln(1/ε)/r term but no amplitude growth.
- **(c)** Equality with p·5/6 needs r = 6/5, the power exactly p, and rank-1 tightness (D = Θ(1)).

**Suggested fix:**
- Name three rows.
- Replace the sentence with "no amplitude-growth bound; the test-function bound gives only ln(1/ε)/r".
- List the three equality conditions.

### [correctness] F-hc-44 — prop:hcsim scope: the general-q clause is true but incomplete; "every family" should be "every A6 family"; periodic brickwork needs its own licence — OPEN
**Where:** `theory_working_notes.tex` l.401–409.

**Finding:**
- **General q.** At q = 3, 4 the clause holds on every level, ≤ 4.2e-11 (Q_2, Q_3, C_6) [V], but only with:
  - ν(p) = ½(1 ± q^−n), not the q = 2 value ½(1 ± 2^−n) the text keeps;
  - the same-sector product measure ν(a_i = 1) = (q−1)/(2q), which is the measure the row of M = [[1,−1],[q+1,q−1]] is proportional to.

  The constants in θ also change: Var|a| = n(q²−1)/(4q²).
- **Scope.** The proof uses A6, so the theorem covers A6 families, not every family. Periodic brickwork's period operator is not self-adjoint in L²(π) (F-hc-31 is about exactly this). Its modes are not orthonormal, so c_j = (·)² becomes a right×left product.

**Suggested fix:**
- State ν(p) and the same-sector measure for general q, and tag the clause [V], q = 3, 4, n ≤ 8.
- Write "every A6 family at q = 2".
- For periodic brickwork, cite its licence by label or drop it from the list.
- Carry all of this into the proposed move to `convergence_reductions.tex`.

### [correctness] F-hc-45 — labels and wording (bundle) — OPEN
- **"p = 1 (measured trend n ≤ 32)"**, in the anticoncentration UNSURE text and the tex table row.
  - c₁/n *falls* from 1.086 to 0.958 over the last doubling, and c₁'s local exponent from 16 to 32 is 0.82 (K_n's own is also 0.82, from the +2).
  - The support for p = 1 is the ratio to K_n staying flat over one doubling (1.184 → 1.180), after a jump from 0.942.
  - Say that. Do the same for p = 1/2 (1.082 → 1.100).
- **Tex table, strong relative: "form [D] (Prop. hcsim)".** The [D] covers the amplitude identity. The *form* n needs θ = e^{−o(n)} [measured, three points, n = 32 conditional]. The JSON already says this correctly.
- **JSON `amplitudes_exact` and `theta_strong_relative`.** The n = 32 entries are conditional on F-hc-13, but they sit under a key named "exact" with no per-entry status. Add `route` and `status` per entry.
- **D_pair caveat (l.505–508), which depends on the row.**
  - Strong relative: discarded modes are suppressed by ≈ 4^{−D_pair·n} at the row's depth, which is harmless unless D_pair = O(1/n).
  - Strong additive: suppression is only n^{−1.5·D_pair}, so D_pair → 0 matters there.
  - Also record that at n = 16 the next two quadruplets (0.923879, 0.923274) carry 2.9e8 at b, against the pair's 7.1e7. That is 4× the pair, suppressed at depth.
- **Report's "pair as one cluster … to 0.05 gates".** That holds for strong additive. For strong relative at 1e-3, rank 2 is 0.155 gates off (389.99 against 390.14). The tex is right; the report summary overstates.

## Not checked (round 5b)
- Nothing in the n = 32 mixed sector beyond prop:hcsim on the Aut tops. There is no chain (46 GB), and the host is unreachable. D_pair, b_Q(32) and the 424.5 prediction remain unchecked; F-hc-37's +20–25 gates is an estimate, not a check.
- Class-top status at n = 32 (F-hc-13) is unchanged. The n = 32 argmax over all labels is checked only at rank 1, over Aut orbits.
- The general-q clause beyond q = 3, 4 and n ≤ 8.
- The theorist's two dead ends in `_agents/theorist/log.md`.
- The proposed move itself. Approving it is not mine to do.
