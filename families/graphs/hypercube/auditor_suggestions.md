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
