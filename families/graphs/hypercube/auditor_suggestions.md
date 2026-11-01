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

---

# Review 2026-10-23 (round 6: the n=32 Stab-lumped spectra and curves, and the coordinator's ladder lead), Adam Auditor

*Scope:
- `results/lumped_stab_n32_{mixed,same_odd}.json` (fetched from the group computer; the 13 GB chains were not rebuilt);
- `results/exact_dense/hypercube_probe_mixed_n32.json` (hc_p32);
- the n=8, 16 `lumped_stab` records;
- the coordinator's lead: mean-field Walsh density waves, and its claimed consequence for strong additive.

Scratch: session scratchpad `audit/r6/`. Independent routes, all my own code except where marked:
- `s1`, `s4`: shells from my round-2 Z₂^m momentum-block spectra (`audit/momentum.py`, all 2^m momenta, own oracle kernel);
- `aut_mixed.py`, `curve32.py`: my own Aut(Q_m)-lumped MIXED chain at n=8, 16, 32 (own group, canonicaliser, integer kernel, Haar weights; 1228157 orbits at n=32, Burnside-checked);
- `s8`: my round-2 Aut odd chains;
- `s3`, `s10`: the listed spectrum against the exact diag curve.
I ran one repo function, `lumped_stab.crosscheck_spec_curve`, which is pure and writes nothing. I edited nothing except this file.*

**Verdict: the n=32 numbers are right. One guard and one theory direction are wrong.**
- **Numbers.** Both spectra and both curves survive every independent check I could run. The dense/lumped agreement is as quoted.
- **The guard (F-hc-46, major).** The pencil cross-check, which is the stated licence for quoting an n=32 D, cannot see a missed mode in the mixed case. A planted deletion of the k=1 rung passes, with D_pair 2× too large. The D values are confirmed instead by a rank-free check (below), which should replace it.
- **The ladder (F-hc-47, major).** The ladder is real:
  - it is the Walsh shells (exact at n=8, 16);
  - the mean-field levels are an exact degree-1 Rayleigh bound;
  - the binomial weights are exact.
  But its claimed consequence for strong additive is refuted at n ≤ 32. L1 sees the k ≥ 1 shells only at second order, by an identity. Measured, they move T_L1(1e-3) by 0.000, +0.014 and +0.050 gates (n=8, 16, 32). The whole +20.8-gate K_n-transport miss sits in shell 0, the Aut-averaged row.
- **Minor.** Two minor findings (F-hc-48, 49) cover ladder wording and record labels.

## Gates and checks run

| claim | what I ran | result |
|---|---|---|
| (1) spec records converged, residuals honest | read every field; recomputed D, D_pair, the pencil windows | status converged (274 / 248 matvecs). Residuals ≤ 6.7e-14 on the top 8 mixed and top 9 odd. The k=4 mixed pair has 7.7e-8 / 4.8e-9 at split 2.4e-11, so it is correctly one cluster. D_pair = ln(0.9669178112/0.9614300320)/ln(1/0.9669178112) = 0.16919. Odd D = 0.16918. Windows 268/417/595 = ceil({9,14,20}/0.033642) [exact arithmetic] |
| (1) listed spectrum is label-complete above the k=1 rung | `s3`: diag(T) − Σ over the 12 listed modes of c_diag λ^T, against the exact diag curve | mixed: residual/diag 9.8e-9 (T=600), 2.2e-11 (800), then a floor ≤ 2.0e-12 (T ≥ 900). Residual rate 0.9373, below λ_last = 0.94075, tending to 1−2/n = 0.9375. Odd: rate 0.9195 < 0.92404, floor 1.6e-12. So a missed mode anywhere in (0.9614, λ₁) carries less than ~1e-8 of the total weight just above the k=1 rung, and less than ~1e-11 near λ₁ [exact curve × listed spectrum; independent of eigsh's residuals and of the pencil] |
| (1) k=0 levels | mixed and odd n=32 tops against my round-2 Aut chains (`aut_n32`, `aut_n32_p1`) | eigenvalues agree to ≤ 4e-15 (0.966917811228, 0.966917735518, 0.940802861255, 0.940749516132, 0.925277885513). Odd c_return × 32 = my Aut orbit weight: 0.040021, 0.200822, 0.074231 [exact, two codes]. Mixed cluster c_diag 1.706020e17 = my round-5b prop:hcsim value |
| (2) shells at n=8, 16 | `s1`/`s4`: every visible level matched to the momentum blocks of my full spectra, tolerance 1e-9; parity from the same0/same1 blocks | every top-of-shell level has a unique shell and parity. Ladder order is monotone in k at both n. Details in F-hc-48 [exact] |
| (2) shells at n=32 | Aut-invariant = shell 0; the rest from weights | levels 0, 1, 10, 11 are shell 0 (equal to my Aut tops). Rungs 2–9 are not shell 0, and their c_return ratios to the top pair are 5.015, 10.120, 10.311, 5.331, i.e. C(5,k) for k=1..4. k=2 vs 3 is fixed by eigenvalue order, as at n=8, 16 [conditional on that order] |
| (2) mean-field formula | derived; checked against the exact shell tops | see F-hc-47 [D]; every shell top, both parities, lies at or below it at n=8, 16, and at n=32 for k ≤ 4 [exact] |
| (3) dense vs lumped, n=32 mixed | `s2`: elementwise over T=1..1454, both JSONs | L1: max \|Δ\| 2.0e-11 at T=24 (L1 ≈ 2, the dense sum over 2^32 labels), max relative 1.0e-11, median 3.5e-13. rel = diag: max relative 2.8e-14. T_reach agree to ≤ 3.2e-11 gates. rel == diag bit-for-bit at every T in BOTH routes. The dense rel is a max over all 2^32 labels, so for this row the strong-relative argmax is b itself at every T ≤ 1454 [exact] |
| (4) odd n=32 curve | `s8`: L1 of the Aut-averaged weight-1 row on my own Aut odd chain. By Jensen it is a lower bound on L1_b at every T | holds at all 700 depths (min ratio 1.000034). T(1e-3): bound 241.817 ≤ 242.053; T(1e-6): 447.169 ≤ 447.189. At n=16: 115.257 ≤ 115.604 [exact, own chain]. The odd chain has no generic-route overlap at n=32; this and the k=0 match are the partial independent checks |
| shell-0 L1 at n=32 | `aut_mixed.py` + `curve32.py`, validated at n=8, 16 against the shell-0 projection of the Stab eigendecomposition (T_reach agree to 1e-3 gates) | T_L1(1e-3) = 445.2122 against exact 445.2619 (+0.0497). T_L1(1e-6) = 668.9299 against 668.9338 (+0.0039). Jensen L1_b ≥ L1₀ holds at all 700 depths. At T=445, L1 exact/shell-0 = 1.0015, while diag exact/shell-0 = 1.4615, the ladder factor (1.079)^5 in a linear readout. Chain: 81855910 off-diagonal + 1228157 diagonal = 83084067 entries, rowsum 4e-16, detailed balance 2e-16. The curve equals the parallel `ladder_theory.py` shell-0 curve to 4.1e-13: two codes sharing only the definition [exact] |

## Claims I tried to refute (all survived)
- "Mixed spectrum converged, pencil-crosschecked." Converged: yes. Pencil-crosschecked: the check passed, but in the mixed case it could not have failed (F-hc-46). The spectrum is confirmed by the residual test above.
- "Matches hc_p32 to 1e-11 (L1), 3e-14 (rel)." Yes. The 1e-11 is the dense route's summation error at L1 ≈ 2. It is not a lumping error.
- "Same-odd label-complete D = 0.169, T_L1(1e-3) = 242.05." Yes: residual test; Jensen bound from an independent chain; k=0 eigenpairs from an independent chain.
- "Visible top levels come in even/odd pairs." At n=16, 32: yes. At n=8: no (F-hc-48).
- "Deficits shrink with k and vanish at k=m." Yes at n=16, 32. In n(1−λ) units at n=32: 0.141, 0.126, 0.106, 0.080, 0.045, 0. The last is the [D] staggered mode.
- "Shell k's weight at the single-zero label ~ C(m,k) × per-mode weight." Yes, and better than "~":
  - the total weight of shell k at b is exactly C(m,k)/n, because e_b has norm² 1/n in each momentum block and π is translation invariant [D];
  - the top-of-shell pair carries 0.02774, 0.02783, 0.02808, 0.02861, 0.02958 per momentum, out of 1/n = 0.03125 [exact].

### [correctness] F-hc-46 — the pencil cross-check is blind to a missed mode in the mixed case: a planted deletion of the k=1 rung passes as "consistent", with D_pair 2× too large — OPEN
**Where:** `lumped_stab.py` `crosscheck_spec_curve` (l.1454ff), rank matching `exc = rho[j] - lam[j]`. Records: `lumped_stab_n32_mixed.json` `crosscheck`.

**Finding.**
- **The mechanism.** The pencil cannot resolve an even/odd pair. Splits are 7.6e-8 to 2.4e-11, while the windows resolve about 1/W ≈ 2e-3. So it returns one node per rung. The spec list counts both members, so pencil node j is compared with a spec eigenvalue one rung higher. In the record, excess_j for j ≥ 2 is −0.0055, −0.0056, −0.0115. Those are rung spacings, not agreement. "Missed mode" fires only if a node lies above the eigenvalue one rung up, so below the top pair the test cannot fire. This is the F-hc-23 failure (D too large) behind the guard written to catch it.
- **Witness** (`s7`; the module's own function, real n=32 diag curve):

  | planted deletion from the spec list | crosscheck status | quotable_D | D the record would carry |
  |---|---|---|---|
  | mixed, k=1 pair (0.96143003, 0.96143000) | consistent | True | 0.344 (true 0.169) |
  | mixed, k=2 pair | consistent | True | (D_pair unchanged; λ_next list wrong) |
  | same_odd, k=1 level | FAILED, "A MODE WAS MISSED" | False | — |
  | same_odd, k=2 level | FAILED | False | — |

- **The recorded numbers are not affected.** The rank-free residual test in the table above confirms the n=32 lists.

**Suggested fix:**
- Make the primary completeness check the residual test.
  - Compute diag(T) − Σ_listed c_diag,i λ_i^T on the exact diag curve.
  - Fire if its tail rate exceeds min(listed λ) + tol, measured over the last ~200 gates where residual/diag > 1e-10. Otherwise it sits at the float floor.
  - It is rank-free and uses the c_diag the spec already stores. It can see a missing single pair member, which the pencil never can.
  - Validated in `s10`. Control: passes on both real records (rates 0.93732 vs λ_last 0.94075; 0.91945 vs 0.92404). Witness: fires on all 7 planted deletions (k=1, 2, 4 pairs; one top-pair member; odd k=1, k=2, and the 0.94075 level). The fired rates equal the deleted eigenvalues to ≤ 8e-5.
- Keep the pencil only for λ₁.
- If the pencil's rank test stays, merge spec eigenvalues closer than 1/W before rank matching.
- Correct the docstring's claim that this check certifies the D fields in the mixed case.

### [correctness] F-hc-47 — the Walsh ladder is real, but it does not change the strong-additive amplitude power: L1 sees shells k ≥ 1 only at second order, and they move T_L1(1e-3) by 0.000, +0.014, +0.050 gates (n=8, 16, 32) — OPEN
**Where:**
- the coordinator's lead (this round's brief);
- `pattern_walk_tight.md` item 15 ("So the top tends to a continuum: escalate (PATTERN 15)") and Next actions 2 ("its sum gives the curve shape the K_n transport missed").

**Finding.** What survives, then what does not.

1. **The mean-field formula is the exact degree-1 Walsh Rayleigh quotient [D].**
   - Take f_S(a) = Σ_w χ_S(w) x_w, where x_w = 1 if site w is non-identity, under the product measure Bernoulli(3/4).
   - One gate on edge (u,v) resamples a non-identity pair from ν = (10: 1/5, 01: 1/5, 11: 3/5), independently of the old pair. So its Dirichlet form is (15/16)Var_ν(c_u x_u + c_v x_v) = (3/80)(4c_u² + 4c_v² − 2c_u c_v).
   - Average over edges, with c_u c_v = −1 on the fraction k/m of edges whose direction lies in S. Divide by Var f_S = 3n/16. This gives n·R_k = 6/5 + 4k/(5m) exactly, the coordinator's levels.
   - So, up to the O(n·4^{−n}) all-identity conditioning, each value is a rigorous upper bound on n(1−λ) at the top of shell k in the mixed sector. Per parity it is measured only: every shell top in both parities lies at or below it at n=8, 16, and at n=32 for k ≤ 4 [exact].
   - At k=m, c_u + c_v = 0 on every edge, so K f_S = (1−2/n) f_S exactly. That is F-hc-6's staggered mode, and the reason the deficit vanishes there.
2. **The binomial weight is exact [D].** See the claims list.
3. **The (1 + e^{−4T/(5mn)})^m factor is right for a LINEAR readout at a single-site label (the return probability, diag), and wrong for L1.**
   - Write the deviation row as f = f₀ + f_>, where f₀ is the shell-0 part (the translation average, i.e. the row started uniformly on the n single-zero labels) and f_> the shells k ≥ 1.
   - f₀ and sign(f₀) are constant on translation orbits, and f_> sums to zero on every translation orbit. So Σ_a sign(f₀(a)) f_>(a) = 0 identically, and
     L1(f) − L1(f₀) = Σ_a (|f₀ + f_>| − |f₀| − sign(f₀) f_>) ≥ 0.
   - The excess is nonzero only where |f_>| > |f₀| with opposite sign. The k ≥ 1 shells enter L1 at second order, and L1(f₀) is a lower bound at every T [D].
4. **Measured shift in T_L1 from shells k ≥ 1** [exact]:

   | n | T_L1(1e-3), all shells | shell 0 only | shift | route |
   |---|---|---|---|---|
   | 8 | 91.695 | 91.695 | 0.000 | Stab eigendecomposition with shell tags; own Aut-mixed chain |
   | 16 | 205.044 | 205.030 | +0.014 | same |
   | 32 | 445.262 | 445.212 | +0.050 | hc_p32 / lumped_stab; own Aut-mixed chain (1228157 orbits) |

   - At 1e-6 the shift is 0.000, 0.000, +0.004. At 1e-1 it is +0.050, +0.129, +0.287 (n=8, 16, 32).
   - At n=16 the top pair alone gives 204.998. Everything beyond the k=0 pair adds 0.046 gates.
   - For comparison: at the n=32 1e-3 crossing the k=1 rung is suppressed only by (λ_{k=1}/λ₁)^T = 0.079 relative to the pair. A linear readout would see a factor of about (1.079)^5 ≈ 1.46. It does: at T=445 the exact diag at b is 1.4615 × its shell-0 part. L1 is 1.0015 × its shell-0 part at the same depth.
5. **The diag readout does carry the full ladder, but the only single-site diag row is strong relative, at T ~ n².**
   - At n=32 the top pair alone gives T_diag(1e-3) = 1384.761; all 12 listed modes give 1384.817, which is exact [exact spectral, from the JSON].
   - So the ladder is worth +0.056 gates there, suppressed like e^{−Θ(n/log n)}.
   - Weak rows read b=0, which is Aut-fixed, so the ladder is invisible there.

**Consequences:**
- **The +20.8-gate K_n-transport miss (F-hc-37) is entirely in shell 0.** That is the Aut-averaged single-zero row, whose spectrum is the Aut-invariant one.
- **For the L1 rows the operative truncation D is the shell-0 D_pair.** Next shell-0 level after the top pair: D = 1.38, 0.514, 0.814 at n=8, 16, 32. That is Θ(1) at n ≤ 32 and equal to b=0's D(1) [exact].
- **The all-shell D_pair = 0.44, 0.25, 0.169 → 0 is a property of the diag spectral measure at b.** Its escalation is needed for neither strong row at n ≤ 32:
  - strong relative: depth beats the 1/m gap;
  - strong additive: the readout is blind to shells k ≥ 1 at first order.

**Range.** The shift grows 0, 0.014, 0.050 at 1e-3, and 0.05, 0.13, 0.29 at 1e-1, over three sizes. That is not a trend and I do not extrapolate it. The only all-n statement is the second-order identity, which bounds the effect by the L1 mass on the sign-flip set. That set's size at large n is unmeasured.

**Suggested fix:**
- Replace Next actions 2 with: "Strong additive: theory of the shell-0 (Aut-averaged) single-zero row. Its top pair's tunnelling (b_Q, F-hc-37) carries the transport miss. Shells k ≥ 1 enter L1 only at second order: +0.014, +0.050 gates at n=16, 32."
- In item 15:
  - keep the ladder and D_pair → 0 as statements about the diag measure;
  - add the shell-0 D for L1 rows;
  - say "escalate" applies to linear readouts at single-site labels, and that strong relative is exempt by depth (+0.056 gates).
- Tag the mean-field levels [D] as the degree-1 Walsh Rayleigh bound per shell, with the k=m equality as F-hc-6. Do not call them "linearised mean field" without that.
- Record the Jensen bound L1_b ≥ L1(Aut-averaged row) as [D]. It is a free, rigorous lower bound for every strong-additive cell, at any n where the Aut chain fits.

### [correctness] F-hc-48 — ladder wording: n=8 is not a pair ladder; D_pair(n=8) is a different object; the spacings are a range, not a number — OPEN
**Where:** `pattern_walk_tight.md` item 15; the coordinator's lead ("D_pair = 0.169 (0.44, 0.25 at n=8, 16)", "ladder spacing at n=8, 16, 32 ~ 0.35, 0.25, 0.18").

**Finding.** Shell-identified visible levels at the single-zero label, in n(1−λ) units [exact; momentum blocks at n=8, 16].

**n=8 (m=3).**
- Order: k0 even 0.789, k0 odd 1.104, k1 odd 1.111, k1 even 1.333, k2 even 1.570, k2 odd 1.579, then k=3 at 2.000 in both parities.
- The k=0 and k=1 "pairs" are split by 0.315 and 0.223, which is the size of the spacing. The odd k=0 and odd k=1 levels are 0.007 apart, so the rungs interleave.
- D_pair = 0.44 is a cut 8.6e-4 (in λ) below the pair's lower member. The discarded k=1 odd level carries c_return 0.117, more than either kept member (0.047, 0.051). So it is not the n=16, 32 quantity.

**n=16 (m=4).**
- Pairs at 0.984/1.004, 1.218/1.228, 1.464/1.465, 1.722/1.722, then 2.000 (k=4, both parities).
- Pair splits are 0.019, 0.0097, 6e-4 and 4.7e-5, against a spacing of about 0.24.
- Four off-ladder levels are also visible, with c_return 4e-3 to 1.5e-2:
  - k=0 second modes: 1.4667 (even), 1.7816 (odd);
  - k=1 second modes: 1.6785 (odd), 1.9276 (even).

**Pair-midpoint spacings.** They grow with k at every n:
- n=8: 0.28, 0.35, 0.43;
- n=16: 0.23, 0.24, 0.26, 0.28;
- n=32: 0.176, 0.180, 0.186, 0.194, then 0.206 to the k=m level 2.
- m × spacing lies in [0.83, 1.28], [0.92, 1.11] and [0.88, 1.03] respectively. The degree-1 bound's spacing is exactly 4/(5m).

**Pair ordering.** Within a pair the even member is higher at every k < m except k=1, where the odd member is higher, at n=8, 16 and 32. At k=m the two are equal. A signed split is needed wherever a pair's members are combined (F-hc-11's shape).

**Suggested fix:**
- State "even/odd pairs on a near-even ladder" for n=16, 32 only.
- Mark the n=8 D_pair as "not an isolated pair".
- Quote the spacing as the per-k range above, with "growing with k", not as one number per n.

### [correctness] F-hc-49 — record labels in the n=32 JSONs: a note contradicting its flag, a docstring refuted by its own run, and an L1 "late ratio" that is not a rate — OPEN
**Where:** `lumped_stab.py` `run_spec` (docstring and `top_pair_note`, l.1177ff, 1298) and `propagate` (`late_per_step_ratio`, l.1409). Records: `lumped_stab_n32_mixed.json`.

**Finding:**
- **The note contradicts its flag.** `top_pair_note` begins "top_pair_resolved False: … per-mode fields … are basis-dependent; use the cluster_* totals". It is written unconditionally, and here it sits next to `top_pair_resolved: true`. The pair was resolved to residual 2.5e-15, so the per-mode fields are valid. A reader of the note would discard them.
- **The docstring is refuted by its own run.** It predicts that at n=32 the pair "stays an unresolved 2-d invariant subspace … a tolerance below that does not terminate". The n=32 run resolved it in 274 matvecs.
- **The L1 late ratio is not a rate.** `late_per_step_ratio.L1_last50` = 0.967696, against λ₁ = 0.966918: 8.0e-4 relative above it, with "spread" 3.1e-5. The mixed L1 tail is λ₁^T(a + bT), the pair tunnelling, so its local ratio sits about 1/(T − T₀) above λ₁ until T ≫ 1/δ ≈ 1.3e7. A self-flat window is not a rate (round-1 lesson). No consumer reads the field today.
- **The single-mode D at n=32 is not listed.** `pattern_walk_tight.md` item 15 lists the single-mode D only to n=16. The n=32 value is 2.33e-6, determined.

**Suggested fix:**
- Emit `top_pair_note` only when `top_pair_resolved` is False.
- Rewrite the docstring sentence as an observation: resolved at n=32, tol 1e-7, residual 2.5e-15.
- Label `late_per_step_ratio` "not a rate estimate on mixed rows (pair tunnelling)", or drop the L1 half.
- Add D(r=1) = 2.3e-6 at n=32 to item 15.

## Not checked (round 6)
- Anything needing the n=32 Stab chains themselves (13 GB, group computer): the k ≥ 1 part of the n=32 L1 is known only as total minus shell 0. I did not decompose it by shell at n=32.
- The k=2 vs k=3 assignment at n=32 rests on eigenvalue order (equal binomial weights). The parallel `ladder_theory.py` uses degree-2 bounds for this; I did not audit that file (untracked, in progress).
- The growth of the second-order L1 excess beyond n=32.
- Per-parity validity of the degree-1 shell bound beyond the measured n=8, 16, 32.
- The odd n=32 chain has no generic-route overlap. My checks there are partial (k=0 eigenpairs, the Jensen bound, the residual test).

---

# Review 2026-10-23 (round 6b: the ladder theory — `ladder_theory.py`, `sec:hcladder`, `sec:gblaplace`), Adam Auditor

*Scope:
- `ladder_theory.py` (untracked; read in full, not run, because it writes into `results/`);
- `results/ladder_theory.json` (14:34);
- `theory_working_notes.tex` `sec:hcladder` (l.661–1001);
- `theory/gap_upper_bound.tex` `sec:gblaplace` (l.457–512);
- the Theorist's report.

Scratch: session scratchpad `audit/ladder/`. All code is my own except where marked.
- `s1_mom.py`: Z₂^m momentum blocks with eigenvectors, on the full label space, with my own oracle kernel, Haar rows and translation group. No Stab lumping, no H operator. It gives each block eigenvector's weight at b, and rebuilds member L¹ rows over the C(m,k) momentum copies by coordinate permutation.
- `s2_bounds.py`, `s8_k0_m5.py`: the per-shell trials as explicit vectors on my own full-space class operator (`audit/gap2/ops.py`), m = 2..4, and the product-measure closed form at m = 5.
- `s3_full.py`: full 2^n mixed propagation at n = 8, 16, with shell 0 taken as the translation average.
- `s4_n32_shell0.py`: the Theorist's n = 32 shell-0 curve against the round-6 instance's Aut-mixed chain (`audit/r6/autmix_n32`; own group, canonicaliser and kernel).
- `s5_general.py`: prop:gblaplace and rem:gbtrap on graphs with no vertex transitivity.
- `s6`, `s7`: the n = 32 spectral sums from the JSON, the RSS inversion, the q arithmetic, and the proposed form solved inside its own model.

I edited nothing except this file.*

**Verdict: every number reproduces. One tag is blocking, and the large-n reasoning claims more than it derives.**
- **Numbers.** All of the following reproduce by independent routes (table below):
  - shells, parities, θ_k and δ_k at n = 8, 16;
  - every trial bound at m = 2..4, and the nn column at m = 5;
  - all 12 strong-row depths (exact and shell 0) at n = 8, 16, 32;
  - the second-order scan, the RSS column and the linear-ladder column;
  - T_rel(1e-6, n=32) = 1590.110.

  prop:gblaplace and rem:gbtrap also hold on a graph with trivial automorphism group.
- **F-hc-50 (blocking, tag only).** The proposed strong-additive form is tagged "[D] in structure". It is not derived:
  - its shell-0 factor λ₀^T b(n)(T−T₀) is fitted on Q_m;
  - on the path that defines q (n first, ε fixed), its ln ln n and ln(1/ε) coefficients are 1/(r + (4/5)(1−2^{−2q})), not 1/r.
- **F-hc-51 (major).** Nothing derived bounds the ladder's large-n effect on L¹ from above.
  - The linear channel is "excluded" by citing a lower bound.
  - The top end of q ∈ [0, 0.14] is an assumption.
  - "Probably 1.26" assumes p_b = ½, which this document's own n = 16→32 data do not support.
- **Minor.** F-hc-52 (the n = 32 identification argument), F-hc-53 (code), F-hc-54 (wording and tags).

## Gates and checks run

| claim | what I ran | result |
|---|---|---|
| shells, parity, θ_k, δ_k (n = 8, 16) | `s1`: one S per shell (S_m-equivalence checked on a second S, 1.3e-13); parity by eigenvalue match to the same0/same1 blocks of the same S | Every level, parity, c_ret, θ_k and δ_k in the tex table reproduces [exact]: θ = 0.78992, 0.74423, 0.79061, 1 (n=8) and 0.79613, 0.80579, 0.83992, 0.90262, 1 (n=16); δ(16) = 1.199e-3, 6.05e-4, 3.90e-5, 2.94e-6. Every visible level has exactly one parity. Shell totals × n/C(m,k) = 1, and 1 − nπ_b at k = 0 [an identity in this route] |
| member L¹ and b_k (n=16) | `s1`: basis-free projector row over the C(m,k) copies | b_k = 3.7857, 3.6693, 0.3485, 0.0231; b₁/b₀ = 0.969, b₂/b₀ = 0.092 [exact]. Equal to the JSON |
| per-shell bounds, m = 2..4 | `s2`: deg-1, nn and all-pairs trials as vectors; generalised Rayleigh quotient on π_P | All 24 rows equal the JSON `bounds` to ≤ 9e-14. Every bound is ≥ my own block top in both classes at every k: 0 violations [exact]. The product closed form nR_ν(β) equals my numeric quotient to ≤ 8e-15 at m = 2, 3, 4 for every k including k = 0, at 2–3 values of β |
| nn bounds, m = 5 | `s8`: the verified closed form, minimised | 1.0827315, 1.2551433, 1.4306525, 1.6107632, 1.7983362. These match the JSON's parity-exact values to ≤ 6e-8, which is the parity term [independent route] |
| deficit asymptotics | `s6`: closed-form minimum at m = 1e3, 1e5, 1e7 | m·deficit → 0.48000, 0.41739, 0.34286, 0.25263, 0.14118, i.e. (12/25)(1−κ)/(1−2κ/5) [arithmetic] |
| exact and shell-0 depths (n = 8, 16) | `s3`: full 2^n propagation | L¹ (exact / shell 0): 91.695253 / 91.695253; 158.423921 / 158.423921; 205.044493 / 205.030359; 322.490779 / 322.490779. diag: 133.479338 / 133.424956; 199.929098 / 199.926499; 390.143628 / 389.989208; 497.989368 / 497.960223 [exact]. rel = diag and rel₀ = diag₀ at every T. L¹ ≥ L¹₀ and diag ≥ diag₀ at every T |
| second-order scan | `s3` at T = 205 (n=16) and T = 92 (n=8) | n=16: 0, 1.13e-4, 8.06e-4, 3.42e-3, 1.07e-2 at s = ¼..4; L¹(w_h)/L¹(w₀) = 0.0398. n=8: ≤ 2e-16 at every s; ratio 0.0198. Σ sign(w₀)·w_h = 5e-21, against L¹(w_h) = 4e-5 [exact] |
| linear and RSS ladders (n = 8, 16) | `s3`: the tex's formulas on my shell-0 curve and my pair data | linear 92.3693, 158.4731, 207.8572, 322.9581; RSS 91.6990, 205.0455. Equal to the JSON |
| shell 0 at n = 32 | `s4`: the Theorist's curve against the round-6 chain. Its nnz is 81 855 910 off-diagonal + 1 228 157 diagonal, which equals the Theorist's 83 084 067 | Relative difference ≤ 4.1e-13 (L¹) and ≤ 1.0e-12 (diag) over T = 1..700. T_L1 = 445.212208 (1e-3) and 668.929883 (1e-6) in both [exact, two codes] |
| n = 32 weights not fitted | read `lumped_stab.label_visibility` | c_return = V[b,i]² of the eigsh Ritz vectors, with no fit. The pair ratios to the k = 0 pair are 5.015, 10.120, 10.311, 5.331 |
| T_rel(1e-6, n=32) = 1590.110 | `s6`: Σ c_diag λ^T over the 12 JSON modes, plus (1/n)/π_b·(1−2/n)^T | 1590.110439. T(1e-3) = 1384.816810 equals the exact curve. The sum matches the curve to 1.0e-12 at T = 1000 [exact spectral] |
| strong-relative ΔT_lad | re-derived; evaluated at n = 32 | It predicts +0.0175 (1e-6) and +0.0563 (1e-3). Exact shifts: +0.0175, +0.0563 |
| RSS inversion (n = 32) | `s6` | (b₁/b₀)² = 0.4721, giving β² = 0.0944 (0.0943 if geometric k ≥ 2 is included) [F, one number]. At 1e-6 it gives 668.93357 against an exact 668.93376 |
| q and K_SA arithmetic | `s6`: fixed-point iteration | q = 0.0165 / 0.0389 / 0.1429 for β² = 0.094 / 0.23 / 1, so K_SA = 1.2638 / 1.2825 / 1.3691. Linear channel: q = 0.4451, ΔK = 0.371 [arithmetic] |
| prop:gblaplace, rem:gbtrap without transitivity | `s5`: the Frucht graph (12 vertices, cubic, trivial automorphism group) and random 4- and 3-regular graphs on 10 vertices. Every Laplacian eigenspace (random vector inside degenerate ones), both classes | Closed form ≤ 2.9e-15; trap spectrum ≤ 1.7e-15 [V]. Re-derived by hand: π_P(a_i=a_j) = (5/8)(1+4t)/(1+t), Var_P f = (3/16)(1−4t)/(1+t)‖φ‖², and per-edge conditional variances 9/100 and 1/4 |
| the proposed form in its own model | `s7`: solve ln ε = −rτ + p_b ln n + ln(nτ) + (m/2) ln(1+β²e^{−8τ/(5m)}) at m = 20..160 | see F-hc-50 |

## Claims I tried to refute (all survived)
- **prop:hcshellweight and θ_m = 1**, including the route through prop:hcsim: X_j ∝ ⟨Y_S, f_j⟩ follows from E[a_u f_j] = χ_S(u⊕v)·E[a_v f_j].
- **prop:hcshelldeg1 extended to the top *visible* level.** For k ≥ 1, Y_S has zero mean and lies in the span of the modes with X_j ≠ 0. This holds for degree one only (F-hc-52).
- **Per-parity validity of the degree-1 shell bound.** Round 6 left this open. It is now closed: the parity-exact closed form is a Rayleigh quotient, so it is a bound at every n [D], and it equals my full-space quotients to 6e-14.
- **prop:hcsymlb (i) and (ii)**, and the strong-relative claim. It needs g₁ − g₀ ≥ c/m [GUARD], which the text states.
- **The RSS + geometric model's power, q = ½log₂(1+β²2^{−8K/5}).** The power is right. It is also robust to the k-dependent deficits: c(0) − c(κ) = O(κ) moves the saddle term by an O(1) factor, not by a power.
- **"Deficit O(1/m) ⇒ spacing → 4/(5m)".** This holds at fixed k, and at every κ if c(κ) is smooth.

### [correctness] F-hc-50 — "Proposed form … [D] in structure" is a conjecture tagged derived. Its shell-0 factor is fitted on Q_m, and on the path that defines q its ln ln n and ln(1/ε) coefficients are not 1/r — OPEN (blocking, for the tag only)
**Where:** `theory_working_notes.tex` l.970–981 ("Proposed form … **Evidence class:** form [D] in structure; p_b and q conjectural"), and the report's "Proposed strong-additive form".

**Finding.**
1. **The shell-0 factor λ₀^T b(n)(T−T₀) is not derived on Q_m.**
   - b_Q = 12.14 and T₀ = 181.7 are two constants fitted at n = 32.
   - The rank-2 cut inside shell 0 is legal only while D₀ stays bounded, and l.952 says that is unknown.
   - The b·T form also needs δ₀T ≪ 1.
   - On K_n this factor is [D]. On Q_m it is transported, and §hcamp records that the transport failed at n = 32. The "1" in 1 + p_b + q comes from this factor's T, so the structure itself depends on it.
2. **The form mixes two orders of limits.**
   - q lives on the path n → ∞ at fixed ε, with T = Kn ln n. On that path the model's ladder factor (1+β²e^{−8T/(5mn)})^{m/2} still varies with T.
   - So d ln(1/ε)/d(T/n) = r + h, with h = (4/5)β²x/(1+β²x) = (4/5)(1−2^{−2q}).
   - Expanding τ = mσ₀ + σ₁ gives T/n = K ln n + [ln ln n + ln(1/ε) + O(1)]/(r + h). K is unchanged.
   - The form's "/r" on ln ln n and on ln(1/ε) is the ε-first coefficient. On the ε-first path, at fixed n, the ladder decays away and q never appears.
   - `s7` checks this inside the model [model arithmetic]. At m = 160, d(T/n)/d ln(1/ε) = 0.8270 for β² = 0.094 and 0.7565 for β = 1. The expected values are 1/(r+h) = 0.8221 and 0.7499; 1/r would be 0.8333. That is 1.3% off at the favoured q and 10% off at the bracket's top.
   - T/(n ln n) at m = 160 is 1.352 and 1.450, against limits of 1.264 and 1.369. So the limit is approached very slowly.
3. **The regime where q exists is outside every data point.**
   - It needs ln n ≫ ln(1/ε), and m ≫ 1/(β²x) ≈ 43 (β² = 0.094, x = 2^{−8K/5} = 0.247).
   - At n = 32, T(1e-3)/(n ln n) = 4.0, not 1.26. That is why the measured ladder is suppressed by (λ₁/λ₀)^{2T} = 0.006 rather than by x = 0.25.
   - Below m ≈ 43 the model's factor is 1 + ½mβ²x ≈ 1 + 0.012 log₂ n. That is a ln ln n-type correction, not a power of n.

**Suggested fix:**
- Split the evidence-class line into two:
  - **[D]:** ε = L¹₀(1+Δ), Δ ≥ 0, where L¹₀ is the exact Aut-lumped shell-0 row (Prop. hcsymlb).
  - **[GUARD]:** the T/n form, conditional on D₀ = Θ(1), δ₀T ≪ 1, and the tunnelling form of L¹₀ on Q_m.
- Name the path on the T/n line ("n → ∞ at fixed ε"). Write its subleading terms as [ln ln n + ln(1/ε) + O(1)]/(r + (4/5)(1−2^{−2q})), and state that on the ε-first path q = 0 and the coefficient is 1/r.
- Add the regime condition: m ≫ 1/(β²x) and ln n ≫ ln(1/ε).
- The fix is three lines. Nothing downstream moves, because the cell is already `partial`. It is blocking only in the sense that the form must not be quoted with the [D] tag.

### [correctness] F-hc-51 — nothing derived bounds the ladder's large-n effect on L¹ from above: the linear channel is "excluded" by a lower bound, the q bracket's top is assumed, and "probably 1.26" sits on p_b = ½ — OPEN (major)
**Where:**
- l.979–981 ("excluded by Prop. hcsymlb(i) and by the table");
- l.976–978 ("q ∈ [0,0.14] [GUARD], likely near 0.02 … If p_b = ½, then K_SA ∈ [1.25,1.37], probably 1.26");
- l.835–837 ("above it quadratically");
- the report's headline, "The ladder does not change the strong-additive answer".

**Finding.**
1. **The citation is wrong. The conclusion is right at n ≤ 32 for a different reason.**
   - Prop. hcsymlb(i) gives L¹(w) ≥ L¹(P₀w). That is a lower bound. The linear channel predicts a *larger* L¹, so (i) can exclude it only where (i) is an equality, i.e. with no sign mixing, as at n = 8.
   - What kills the first-order term is the identity Σ_a sign(w₀)·w_h = 0. The text states it in prose below the proposition. I checked it: 5e-21 against L¹(w_h) = 4e-5 at n = 16.
   - The identity makes the excess second order only while w_h is small against w₀ on most of the L¹ mass.
   - The n = 16 scan already drifts toward linear: local exponents 2.84, 2.09, 1.65 over s = ½→1→2→4 [exact, `s3`].
   - The quantity that controls this is L¹(w_h)/L¹(w₀): 0.020 at n = 8 and 0.040 at n = 16 [exact]. It is not recorded at n = 32. RSS puts it at ≈ 0.055 there [approximate; RSS is 4% high at n = 16].
   - So the linear channel is excluded at n ≤ 32 by the table [exact]. At large n it is excluded only while that ratio stays small, which is not derived.
2. **The bracket.**
   - q ≥ 0 is [D], from Δ ≥ 0.
   - The top end, q = 0.14 at β = 1, assumes two things nobody argues: that the per-momentum slope ratio is geometric in k, and that β ≤ 1. β ≈ (δ_k/δ₀) × the per-momentum A ratio, and no ordering theorem bounds it. "No decay in k" is not the worst case.
   - No derived upper bound on Δ exists. Cauchy–Schwarz gives L¹(w_h) ≤ diag_h(2T)^{1/2} ~ 2^n/√n, which is useless.
3. **"Likely near 0.02" freezes β at its last value, and the data lean the other way.**
   - β² falls from 0.23 (n = 16) to 0.094 (n = 32). The n = 32 value is inferred through the RSS law, which is 7% high on the n = 16 shift and +0.004 against 0 at n = 8.
   - At n = 16 the k = 2 per-momentum ratio, 0.0921²/6 = 1.4e-3, is 39× below the geometric β⁴ = 0.055.
   - Both favour q → 0, i.e. K_SA = (1+p_b)/r. Two points fix neither reading.
4. **"Probably 1.26" assumes p_b = ½.**
   - The same document's §hcamp table has b_Q/√n going from 0.746 to 2.15 between n = 16 and 32. That is a local p_b ≈ 2.0 (conditional, F-hc-13).
   - p_b is the larger unknown by a wide margin. A "probable" K_SA set next to it will be read as an estimate.

**Suggested fix:**
- Replace "excluded by Prop. hcsymlb(i)" with:

  > excluded at n ≤ 32 (table, exact). The first-order term vanishes identically (Σ sign(w₀)·w_h = 0), so the channel can return at large n only if L¹(w_h)/L¹(w₀) becomes O(1). That ratio is 0.020 and 0.040 at n = 8, 16, and unrecorded at n = 32.

- Move the identity into the proposition as (iii). Qualify "above it quadratically" with "for L¹(w_h) ≪ L¹(w₀)", and give the measured exponents.
- Write the bracket as "q ≥ 0 [D]; q ≤ 0.14 [GUARD: geometric decay with β ≤ 1]". Drop "likely near 0.02", or give both readings: frozen β gives 0.017, falling β gives q → 0.
- Delete "probably 1.26", or write "if p_b = ½ (K_n's value; Q_m's local n = 16→32 exponent is ≈ 2)".
- In the report, change the headline to: "at n ≤ 32 the ladder moves strong additive by ≤ 0.05 gate [exact]; at large n its effect is a q ≥ 0 that nothing derived bounds from above".
- When an n = 32 Stab chain is next on the group computer, record L¹(w_h)/L¹(w₀) and the s-scan. That one ratio decides whether the ladder stays second order.

### [correctness] F-hc-52 — the n = 32 shell identification argues from degree-2 bounds, which bound block tops, not visible levels. Degree-1 bounds do the job, and the remaining assumption should be named — OPEN (minor)
**Where:** l.705–714 ("For k ≥ 1, the parity-exact degree-two bound of shell k′ lies below the level … so the level is not the top of any lower shell"), and `stage_n32` (`allowed[0]`).

**Finding.**
- **The degree-2 step is a gap in the stated reasoning, not a wrong result.**
  - Nobody shows that Y_S + βZ_S lies in the span of the visible modes. So its quotient bounds the block top, which may be invisible at b, rather than the top visible level.
  - "Not the top of a lower shell" also leaves two cases open: a non-top level of a lower shell, and a level from a higher shell.
  - The code assigns the lowest shell not excluded, which builds in the ladder-order assumption.
  - At n ≤ 16 every block top is visible: my block tops equal the visible tops for every (k, p). So nothing goes wrong there, but this is unproven at n = 32.
- **A cleaner route uses only [D] pieces and one exact check.**
  - prop:hcshelldeg1 *does* apply to the top visible level, because its own argument places Y_S in the visible span. So shell k's top visible level has n(1−λ) ≤ 6/5 + 4k/25 at m = 5.
  - The recorded list is label-complete down to λ = 0.9408 (round 6's residual test against the exact curve).
  - Shell 0 is exactly the Aut-invariant list.
  - Hence shell 1's top visible level must be L1 (1.2342 ≤ 1.36), and shell 2's must be L2 (1.4143 ≤ 1.52, with L1 taken). L3 and L4 follow the same way.
  - The margins over the next lower shell's degree-1 value are 0.034, 0.054, 0.080 and 0.115.
- **What remains assumed:** the two members of each pair belong to the same shell, i.e. no near-degeneracy across shells. The pair weight ratios 5.015, 10.120, 10.311, 5.331 ≈ C(5,k)θ_k/θ₀ support this [exact numbers; the reading is V].
- This also settles round 6's open point that "k = 2 vs k = 3 rests on eigenvalue order".

**Suggested fix:**
- State the identification through the degree-1 argument, and name the same-shell-pair assumption.
- Keep "[V]-matched" for the weights.
- Keep the m = 5 bound-vs-exact rows marked as not independent, as they are now.

### [correctness] F-hc-53 — `ladder_theory.py`: code defects (bundle) — OPEN (minor)
- **`stage_n32` drops the last recorded mode.**
  - `while j < len(lam) - 1` exits before it appends an unpaired final mode. So mode 12 (0.940749516, c_ret 9.21e-4), the odd member of the shell-0 second level, is missing from `levels` and from the diag model.
  - T_reach is unaffected to 1e-9 gate. `rel_err_T300` is 1.83e-5; with the mode it is 1.44e-5.
  - The tex footnote says "the 12 recorded modes", but the code sums 11.
  - Fix: loop `while j < len(lam)`, and guard `j+1`.
- **`R = {(r['m'], r['k']): max(r['deg2_nn'], r['deg2_nn']) …}`** takes the max of one value, and the dict keeps whichever parity comes last. If a max over parities was meant, key by k and take the max over p. Harmless at m = 5 (1e-7).
- **`stage_aut_curve --resume` reloads `x, L1, dg, T` with no chain fingerprint.**
  - This is F-hc-20's shape: a part rebuilt between segments would be silently mixed in.
  - The current n = 32 output is fine. My independent chain matches it to 4e-13 for T ≤ 700. Beyond that, diag₀ matches the pair-only spectral value (1590.0929 vs 1590.093).
  - Fix: store N, nnz and the part-file sizes in the checkpoint, and assert them on resume.
- **`stage_shells` does not check pair parity.** It takes the top two visible modes of shell k as the "pair" without checking that their parities differ. At n = 4 the k = 0 "pair" is (even, both-at-2.0). n = 4 is not quoted. Fix: select one mode per parity, or assert.
- **Wall time.** `shells` at n = 16 took 237 s under memory pressure, over the project's 120 s cap (README "Standing constraints"). The docstring records it.
- **Not a defect, for the record.** At 1e-6 the n = 16 `shells` route gives exact L¹ = 322.4907758, *below* shell 0 at 322.4907768. Taken literally, that violates hcsymlb(i). It is reconstruction round-off: the full-space value is 322.4907789 for both. Quote n = 16 1e-6 depths to 5 digits, as the tex already does.

### [correctness] F-hc-54 — wording and tags (bundle) — OPEN (minor)
- **"36 rows" (l.810; the report says "All 36 rows at m=2..4").** m = 2..4 has 24 rows. The other 12 are the m = 5 rows, which the same sentence calls not independent. Write "24 independent rows (m = 2..4)".
- **Table, l.794, m = 4 nn odd:** 1.0472 → **1.0471**. The JSON has 1.047148, and l.147 already prints 1.0471.
- **l.955–957, "[V] The tunnelling form of L¹₀ is the one already fitted".** b_Q and T₀ are two constants fitted at one n, so the tag is [F].
- **l.735–736, "shell-0 second level (1.8943, θ=0.029) equals the Aut-invariant second tops".** There are two members: 1.8943 (even, θ 0.0292) and 1.8960 (odd, θ 0.0295), summing to θ = 0.0587. The odd member is the one F-hc-53 drops.
- **Scope of prop:hcsymlb ("any automorphism group …, any family").**
  - (i) is unconditional.
  - (ii) needs A6 + A1″, as the proposition itself says, so write "every A6 + A1″ family" for (ii). This is F-hc-44's shape.
  - Carry this into the proposed move to `convergence_reductions.tex`.
- **The [VERIFIED] list for prop:gblaplace and rem:gbtrap.** All four graphs (C₈, K₆, Q₃, Petersen) are vertex-transitive, but the note's point is that transitivity is not used. Add:
  - the Frucht graph (trivial automorphism group): closed form ≤ 2.9e-15, trap spectrum ≤ 1.7e-15 (`s5`);
  - two random regular graphs on 10 vertices.
- **Report: "splittings … 2.4e-11 at n=32".** The k = 4 pair has residual 7.7e-8, so Bauer–Fike certifies each Ritz value only to within 7.7e-8. The tex marks it "u"; the report should as well.
- **Upgrade, not an error (prop:hcshelldeg1 and the deficit).** For k ≥ 1, the product-measure quotient is already a rigorous bound on the *higher* of the two class tops, because a momentum-S trial is orthogonal to both class indicators. The "parity-conditioning caveat" is therefore needed only per class.

## Not checked (round 6b)
- **Anything that needs the n = 32 Stab chains** (13 GB, group computer): L¹(w_h)/L¹(w₀) and the s-scan at n = 32, and the per-shell δ_k and A_mem,k for k ≥ 1. So the n = 32 RSS inversion, (b₁/b₀)² = 0.47, is reproduced as arithmetic, not checked as physics.
- Whether every shell's block top is visible at n = 32. It is at n ≤ 16.
- The m = 5 all-pairs column. I checked only m ≤ 4 and the m = 5 nn column.
- `stage_aut_build` as code. I checked its output against an independent chain, not its lines.
- Running `ladder_theory.py` itself: it writes into `results/`, so I did not run it.
- q ≠ 2.
- The proposed moves into `convergence_reductions.tex`. Approving them is not mine to do.

---

# Review 2026-10-31 (round 7: is the limit really 6/5? `theory/gap_lower_bound.tex`, `sec:hclower`, `gap_lower.py`, `degree_scan.py`), Adam Auditor

*Scope:
- `theory/gap_lower_bound.tex` (all of it, line by line);
- `theory_working_notes.tex` `sec:hclower` (l.1103–1277);
- `gap_lower.py` (read in full, not run, because it writes into `results/`);
- `results/gap_lower.json`;
- `degree_scan.py` (catalogue and solver) and `results/degree_scan.json`;
- the Theorist's and the degree-scan reports.

Scratch: session scratchpad `audit/limit/`. All code is my own, with one exception: `s5b` takes its edge lists from `degree_scan.catalogue`. I edited nothing except this file. Per the brief I did not touch `notes.md` or `TASKS.md`, so **nobody is notified by this entry; the Manager must file the follow-up.***

**Verdict: r = 6/5 survives. I treated it as a hypothesis to refute and could not refute it.**
- **The limit is proved.** lim R_m = 6/5 with coefficient exactly 12/25 [D]. I checked every step of `lem:glwalsh`, `prop:gltri`, `thm:glperron`, `prop:glcw`, `thm:gliso`, `prop:gljinf`, `prop:gltrunc`, `thm:gluniv`, `lem:glident`, `thm:glupper`, `thm:glsharp` and `prop:hclimit` by hand, and I found no gap. The mirror and the bulk are handled correctly (see below).
- **The user's premise is half right.** 6/5 is not special to K_n; every regular family with d → ∞ and hypothesis (E) has it. The hypercube differs at the next order, and the correction is 1/log₂n.
- **New, independent of the Walsh route.** A Rayleigh–Ritz calculation in the φ_S basis gives a rigorous *upper* bound on R_m that is tighter than every upper bound in the document. It also lands inside every certified bracket (F-hc-58).

| m | n | R_m certified lower | R_m ≤ (φ-Ritz, this audit) | m × deficit ≥ | document's upper |
|---|---|---|---|---|---|
| 5 | 32 | 1.05863 (exact) | 1.058678 | 0.7066 | 1.06040 |
| 6 | 64 | 1.09080 | 1.091319 | 0.6521 | 1.09259 |
| 7 | 128 | 1.11070 | 1.111546 | 0.6192 | 1.11464 |
| 8 | 256 | 1.12382 | 1.125378 | 0.5970 | 1.13334 |
| 9 | 512 | 1.13418 | 1.135451 | 0.5809 | 1.14305 |
| 10 | 1024 | 1.14205 | 1.143121 | 0.5688 | 1.15047 |
| 16 | 65536 | 1.15648 (J) | 1.166773 | 0.5316 | 1.16844 |
| 24 | 1.7e7 | 1.17197 (J) | 1.178618 | 0.5132 | 1.17931 |
| 32 | 4.3e9 | not computed (`iso` stops at 24) | 1.184237 | 0.5044 | not in table |

The Ritz column is certified up to float round-off, the same standard as the document's. The lower column is `gap_lower.json`. At m = 5 the Ritz value is 4.8e-5 above the exact value; k = 4 → 5 moves it by 6e-5 at m = 6 and 2e-7 at m = 16. So these are also near-exact estimates [approximate].

**One finding is blocking, for one sentence only.** F-hc-55: the stated reason K_n-by-K_{n-1} fails uses a wrong constant. No theorem depends on it. Another finding is major: c is not a function of τ, and the "no reachable graph" claim is false (F-hc-56). The rest are minor or bookkeeping.

## Gates and checks run

| claim | what I ran | result |
|---|---|---|
| `lem:glwalsh`, `prop:gltri`, `thm:glperron`, `thm:gliso`, `cor:glmincut` | `s1`: own K_e from the pair rule; 7 graphs including two irregular; uniform and Dirichlet μ; q = 2, 3, 5 (42 cases) | Walsh identity ≤ 1.1e-16; spec(W_T) = non-unit spec(K) ≤ 6.8e-15 (n ≤ 7); ρ = even top ≤ 1e-10; odd ≤ even; λ₁ ≤ ρ(J); both min-cut sides: 42/42 [exact float] |
| `prop:gleq` closed forms, path degeneracy | `s1`: C_n, P_n, n = 5..9, q = 2, 3, 7, against dense class tops | Forms ≤ 2.4e-15. Path even − odd ≤ 4.2e-15, and also with random μ [exact float] |
| `lem:glident`, `thm:glupper` | Expanded by hand. `s6`: Frucht graph (no symmetry) at 4000 random (A, c, γ); all 4094 subsets | Identity 2.4e-14. I₀ equals the closed form. max S = 0 ≤ 0 [exact float] |
| `thm:glsharp`, `prop:hclimit`(c) | By hand, every inequality: τ ≥ 1.1ε, I₀ ≥ −0.96γ, the θ split, C_A + C_O ≤ t·C(w,2), the assembly with δ = 1.6Xn c^{n/2}, ε = 7.6/m², B ≥ 0.072m³ | All hold. 1.1·0.3·7.6 = 2.508 ≥ 2.496, so ε = 7.6/m² is tight at m = 16 |
| Collatz–Wielandt direction, thm:gluniv and thm:glsharp shapes | `s6`: exhaustive on Q₄, all 65534 subsets, c = 0.51..0.9 and four (ε, γ) | min Uh/h ≤ X_true = 1.96864 every time. A flipped inequality would have fired |
| Lead A: cover identity | `s2`: (m−1)H = Σ_l H_{−l} on a random vector, m = 3, 4, both classes | ≤ 1.1e-13 |
| Lead A: kernel, rank | `s2`: eigsh of H_{−l}, class-restricted | dim ker = 2 in each class, so rank 1 beyond the global kernel. ‖H_{−l} r‖ ≤ 1.5e-15. ‖Π_l u‖² = ⟨r,u⟩² exactly |
| Lead A: closed forms b, Var | `s2`: r centred and normalised in the class, against the Fraction forms | m = 3 even: 2.41882353, 0.95614671; m = 4 even: 4.80014649, 1.91997070; both equal [exact]. Naive 3n/10, 3n/25 differ only by the conditioning |
| Lead A: the leak | `s2` | Σ_l‖Π_l u‖² = 0.77267 (m=3 even), 0.04582 (m=4 even), 0 to 1e-26 (odd). Bound 1.880, 0.958. Σ_l‖E′_l u‖² = 1.6197, 2.5296 (even), 1.9613, 2.4841 (odd). K_n analogue Σ_v‖E′_v u‖² = 6.587, 11.753, 20.146 at n = 6, 8, 10 [exact float] |
| Lead A: ε_m and r | `s2`: own class-exact ε, product to m = 61 | ε₅..₇ = 0.08815, 0.03156, 0.01313; nε₁₀ = 1.387 → 4/3. r ≥ 0.848067 (m=4), 1.000267 (m=5). The recursion alone also gives existence of the limit: R_m/∏(1−ε_j) is non-decreasing and bounded |
| Cluster brackets | `s4`: own numba canonicaliser, BFS, U, tail. (m,W) = (4,4–6), (5,5–7), (6,5–6), (7,5), (8,5), (9,5) | Orbit counts equal. R_upper equal to 8 digits. R_lower equal to ≤ 1e-8 for m ≥ 5. m = 4 differs, see F-hc-61 |
| Hybrid certificate on every set | `s4b`: own h, including mirror and tail, m = 4, W = 4, 5, 6, all 65534 subsets; m = 5, 6 on 9000 random, growth, subcube, ball sets at every level | min Uh/h = certificate X to 8 digits, no violation. It is attained in the bulk (|A| = 8, 9; |A| = 32 at m = 6), as the J tail predicts |
| φ-Ritz route | `s3`: orbit-lumped φ_S basis, |S| ≤ k, own canonicaliser | Reproduces `prop:glphi`(c) at Q₃: 1.2, 0.95602, 0.88040, 0.82227, 0.74658. Orbit counts equal the cluster's (m=4: 30, 57; m=5: 63, 194; m=6: 623) |
| c₁, c₂ | `s3b`: φ-Ritz at m = 256..8192; Richardson in 1/m, not a fit. Also by hand: U₁, U₀ on w, i, Ch, C_O | k=2: c₂ = 0.6144. k=3,4,5: **0.742400** (464/625 = 0.7424). m×deficit → 0.48. By hand: x = 1.856, y = 1.28, z = 0.48, Λ₁ = −232/625 [formal + V] |
| c₃ (not computed upstream) | `s3b`, `s3c` | c₃ ≈ +1.19 in the deficit [approximate, k=4,5 agree to 4 digits]. It gives the document's "negative m⁻³ term". Residual vs m implies c₄ ≈ 2.2–3.3 |
| J chain | `s6`: own Dirichlet tridiagonal, Harper brute-forced at m = 4 | R_J = 1.014645, 1.057962, 1.125614, 1.156477, 1.171966 at m = 5, 6, 10, 16, 24, equal to JSON |
| K_n, star, forest | `s6`, `s5` | 1.06342, 1.12707, 1.14080, 1.17162, 1.199216 at n = 12, 16, 18, 32, 1024. Star n=10: 0.6427 (J), 0.7510 (exact). Forest: 0.8678, 0.9842, 1.0738, 1.1441 |
| Degree scan, independent route | `s5`, `s5b`: Perron root of W_T by own numba matvec, against label kernel + `shared.solvers`. Own Clebsch, Shrikhande, K₈,₈, K₂□K₈, circ(1,2), K₁₆; K₈,₈ also by the exact (x,y) chain | R = 1.0447483023, 1.0473670220, 1.1013001777, 0.9954037766, 0.7868511150, 1.1270660993: ≤ 1.1e-12, except K₂□K₈ at 8.2e-11. All 143 by catalogue: 140 agree to 1e-8; 3 differ, see F-hc-59 |

## Claims I tried to refute (all survived)
- **The mirror.** h(A) = g(|A|) + g(n−|A|) needs h(V) = 0 and h(∅) = 0 at true values. Both directions were checked: thm:gluniv and thm:glsharp benefit from the true values ("only increases"). thm:glupper pays for them on singletons and co-singletons, and 1.6·g(V) ≤ 3n2⁻ⁿ holds because γd ≤ 1.7 at d ≥ 2.
- **The bulk.** thm:gluniv's w ≥ w_K branch needs b ≥ Kd up to n/2. On Q_m, b ≥ w(m − log₂w) is concave, so its minimum is at an endpoint, and (E) holds with w_K = 2K for m ≥ 2 log₂(2K). In the hybrid certificate the half-cube level has the reflecting t, and it is the tightest level at m = 6.
- **thm:gluniv's w < w_K branch.** b ≥ dw − w(w−1) needs nothing else, and the mirror part is smaller by n c^{n−2w_K}. n → ∞ follows from d → ∞.
- **ρ < 1 and the eigenvector.** K(Σ y_A Z_A) has equal coefficients on 1 and Z only because y is complement-symmetric. That is why the argument gives the even class and says nothing about the odd one. The caveat in `rem:glcaveats` is right.
- **Reducibility.** Perron–Frobenius without irreducibility gives ρ and a non-negative left vector, which is all that is used. Prefix and suffix on the path are closed classes, so their indicators give left eigenvectors of both complement parities. That proves even = odd exactly.
- **Orbit completeness and lumping.** BFS adds every vertex to every rep, and the canonical form is complete: row perms within equal keys, column complement, column sort. U is row-lumped, so no multiplicity enters (C1 class 1 cannot occur).
- **The hybrid's float path.** `tail_ratio`'s rescale can underflow t near n/2 to 0. Only the last two values and z are used, so this is harmless.
- **Lead A end to end, including r orthonormalised against {1, Z}.** On the half-cube the mean is 2^{1−n/2} and the code does centre. The defect is on K_n, not here (F-hc-55).
- **Odd class in `prop:hclimit`(e).** thm:gbw2 gives R_odd < 6/5 for n ≥ 9, and thm:glperron gives R_odd ≥ R_even. Both are needed and both are cited.

### [correctness] F-hc-55 — the stated reason K_n-by-K_{n-1} fails is wrong: the extra kernel has energy (4/5)(n−1), not (3/5)(n−1). The denominator does not vanish, and the leak IS bounded a priori — OPEN (blocking: a wrong constant in a stated reason; no theorem depends on it)
**Where:** `theory/gap_lower_bound.tex` l.499–503; the same claim in the Theorist's report ("the extra kernel has the same energy as μ"); the pointer at notes l.1234.

**Finding.** This is the project's signature failure: the conclusion is right and the reason is wrong.
- The vector r must be centred. Z_v has mean ½, so r = (Z_v − ½)/(√3/2) = φ_v. Then ⟨r,Hr⟩ = (4/5)(n−1). The value (3/5)(n−1) is the *uncentred* ⟨Z_v,HZ_v⟩ with ‖Z_v‖ = 1, which is off by the factor 1/(3/4).
- The half-cube never shows this, because its mean is exponentially small. The code centres correctly for the half-cube, and the K_n sentence was not produced by that code.
- `s2`, even class [exact float]:

| n | μ | (3/5)(n−1) | ⟨Z_v,HZ_v⟩ uncentred | (4/5)(n−1) | ⟨r,Hr⟩ | Var | n·Var/(⟨r,Hr⟩−μ)² | exact Σ |
|---|---|---|---|---|---|---|---|---|
| 6 | 2.25399 | 3.0 | 2.9077 | 4.0 | 4.00293 | 0.94134 | 1.85 | 1.11525 |
| 8 | 3.29175 | 4.2 | 4.1673 | 5.6 | 5.60026 | 1.19768 | 1.80 | 0.88514 |
| 10 | 4.52327 | 5.4 | 5.3895 | 7.2 | 7.20002 | 1.47364 | 2.06 | 0.81102 |

- So β − μ ≥ (1/5)(n−1) > 0, and Var → (4/25)(n−1). Chebyshev gives Σ ≲ 4n/(n−1) at μ ≤ (3/5)(n−1), up to exponentially small class corrections. "Nothing bounds it a priori" is false.
- **The real reason.** In this cover ν = n−2 and M = n, so R_n ≥ R_{n−1}(n−Σ)/(n−1). A non-decaying recursion needs Σ_n (Σ(n)−1)/n < ∞, roughly Σ(n) ≤ 1. The Chebyshev bound of about 4 gives R_n ≥ R_{n−1}(1 − 3/(n−1)), whose product decays like n⁻³. The exact Σ < 1 at n = 8, 10 would be enough. So the route fails because the bound is a constant factor too weak, not because of a resonance.

**Suggested fix.** Replace l.499–503 with:

> **It does not close for $K_n$ by $K_{n-1}$.** There the extra kernel is $\{1,Z_v\}$, and after centring it has energy $\frac45(n-1)$, not $\mu\le\frac35(n-1)$. So $\sum_C\|\Pi_Cu\|^2\lesssim4$, while the cover gives $R_n\ge R_{n-1}(n-\sum_C\|\Pi_Cu\|^2)/(n-1)$. That needs $\sum_C\|\Pi_Cu\|^2\lesssim1$. The bound is too weak by a constant factor, and the product decays as $n^{-3}$. \textbf{[VERIFIED]} $\sum_C\|\Pi_Cu\|^2=1.115,0.885,0.811$ at $n=6,8,10$.

Change the report line to match.

### [correctness] F-hc-56 — c is not a function of τ. `rem:glfirst`'s "no reachable graph tests it" and "agreeing only at the endpoints" are false as read, and a spectral form fits all five families — OPEN (major)
**Where:** `theory/gap_lower_bound.tex` l.460–471; `theory/README.md` new row; the report's "Conjectured or formal" bullet; the `c(τ)` column in the degree-scan table.

**Finding.**
- **τ = 1/2, H(2,k) = K_k□K_k.** φ-Ritz with k = 2, 3, 4 is stable (`s7`). d·deficit = 0.60206, 0.60051, 0.60013, 0.60003 at k = 256..16384 [Ritz, so a rigorous lower bound on the deficit; near-exact]. The limit is 0.600 = 12/(25−10τ), and the quasi-random formula would give 0.640. So `prop:gbdeg2`'s value is attained at an interior τ.
- **τ = 0, K_{d,d}, t = d.** Exact (x,y) chain: d·deficit = 0.58695, 0.57906, 0.57522, 0.57331, 0.57237 at d = 64..1024. One Richardson step gives 0.57142, and order-by-order by hand gives Λ₀ = −2/7, so c = **4/7**, not 12/25. So τ = 0 alone does not give 12/25. This is what the hypothesis t = o(d) is for, and it upgrades the report's (D)(iii) from "expected" to a number.
- **τ = 1/2, Paley parameters.** The degree-≤2 all-pairs trial gives 0.64000 (3×3 block at p = 1e8 scale). So 0.64 is reachable and is a floor on a real family; it needs the non-adjacent pair orbit that `prop:gbdeg2`'s trial omits.
- **Why.** Solving the pair amplitudes at leading order in 1/d, from d g − (1/5)(A g + g A) = (2√3/5)A, gives

  c(G) = (12/25) · (1/n) Σ_s a_s² / (d − (2/5) a_s), with a_s the adjacency eigenvalues. **[D, formal]** (derived here, no remainder).

  It returns 12/25 on Q_m (0.49448, 0.48361 at m = 16, 64), 4/5 on K_n, 4/7 on K_{d,d}, 0.600 on H(2,k) and (12/25)(1+1/3) = 0.64 on quasi-random τ = ½.
- It expands as (12/25)[1 + (2/5)tr A³/(nd²) + (4/25) tr A⁴/(nd³) + …], so the first correction is τ and the second is the 4-cycle count. That is exactly why t = o(d) is the condition, and why triangles alone cannot fix c.
- The quasi-random line is the special case with only a₁ = d outside the bulk.

**Suggested fix.**
- Keep (12/25)(1+2τ/3), but say it is the quasi-random case. Replace "agreeing only at the endpoints" with "a floor; attained on H(2,k) at τ = ½ [V], and by c(G) on H(D,k) at τ = 1/D [formal]".
- Delete "no reachable graph tests it".
- Add c(G), tagged [D, formal], with the five families as [V]. K_{d,d} is the cleanest case because it has an exact chain.
- In the degree-scan table, do not read the `c(τ)` column as a prediction: it is a floor.

### [correctness] F-hc-57 — "the constant improves to 3.45 as m → ∞": nothing in the proof or the code produces 3.45 — OPEN (minor)
**Where:** notes l.1134.

**Finding.** The proof's condition at large m is (1−θ) m² τ ≥ 2.496, with τ → 1.2ε and θ → 0. So κ → 2.08 and (8/5)κ → **3.33** [exact arithmetic; `s6`: 3.3808, 3.3325, 3.3282 at m = 1024, 16384, 2²⁰]. With the theorem's stated τ ≥ 1.1ε it is 3.63. 3.45 is a true bound for large m, because it is above 3.33, so nothing wrong follows. The value is simply unsourced.

**Suggested fix:** write 10/3, or delete the sentence.

### [correctness] F-hc-58 — upgrade: a tighter rigorous upper column. "Inside the bracket at m = 8, 9, 10" is an artefact of the bracket's width, and "(d) is better at every m" is too strong — OPEN (minor)
**Where:** notes l.1190–1221 and l.1232–1233; `gap_lower_bound.tex` l.503–505.

**Finding.**
1. **Rigorous route.** The φ_S orbit sums with |S| ≤ k span a subspace orthogonal to 1. Its overlap with the centred Z satisfies δ² = Σ_{j≤k} C(n,j)3^j/(4ⁿ−1), which is 2.8e-12 at m = 5 and 5.6e-30 at m = 6. So μ_true ≤ X_V/(1−δ²), by Rayleigh on the vector with Z removed. That makes the "Pauli truncation is not a bound" of `prop:glphi`(c) precise: it fails only through δ, which matters at m = 3 and is negligible from m = 5. The table at the top of this entry is k = 5 with depth 7 (m ≥ 7 is depth-limited; still a subspace). It is near-exact: 482 orbits suffice at any m.
2. **The series.** The 2-term series exceeds this rigorous upper bound at *every* m = 5..32 (1.1284 > 1.12538 at m = 8; 1.14458 > 1.14312 at m = 10; 1.18428 > 1.18424 at m = 32). So "falls inside at m = 8, 9, 10" means only that the bracket was wide. With c₃ ≈ 1.19 the remainder is 2.5e-3, 2.7e-4, 2e-6 at m = 6, 10, 32 [approximate].
3. **"(d) is better at every m" / "superseded on every family".** True for the recursion seeded at m = 4 or 5. Seeded from a certified row it beats J from m = 8: R₇ ≥ 1.110696 gives R₈ ≥ 1.10411, against J's 1.10249; also 1.12067 vs 1.11562 at m = 9 and 1.13264 vs 1.12561 at m = 10 [arithmetic on certified inputs]. The cluster certificate beats both. "On every family" is unsupported: J needs a profile, and Hamming graphs were not compared.

**Suggested fix.**
- Add the Ritz column (port `s3_phi_series.py`; 480 orbits, seconds) to `--stage cluster` as the upper side, keeping the W_T value as well. Then m·deficit gets a monotone column toward 0.48.
- Reword the series paragraph: "above R_m at every m tested; negative m⁻³ term, c₃ ≈ 1.19 [approximate]".
- Change (d) to "better than the seeded recursion at every m", and "superseded on every family" to "superseded on the cube".

### [correctness] F-hc-59 — `degree_scan.py` does not regenerate `degree_scan.json`: 6 of 143 records came from an earlier sampler, and no record stores its edges — OPEN (minor, provenance)
**Where:** `degree_scan.py` `g_random_bipartite_regular` (the `comp` branch); `gap_lower.py` `stage_scan` (rebuilds edges from the catalogue and pairs them with the stored R).

**Finding.**
- `params.seed_used` differs from a fresh `catalogue` call on: n12/bip_rr_d4_s101, n12/bip_rr_d4_s102, n12/bip_rr_d5_s101, n12/bip_rr_d5_s102, n16/bip_rr_d5_s101, n16/bip_rr_d5_s102 (e.g. 116102 stored vs 2102 now).
- The direct path (no `comp`) at the stored seed reproduces every stored R to ≤ 3e-12 [V, Walsh route], so **the stored numbers are right, for graphs the current code no longer builds.**
- The current code gives different graphs: R = 0.93398 vs 0.93745 (n12 s102), 1.03604 vs 1.03648, 1.03694 vs 1.03728 (n16). That is a shift of up to 3.5e-3.
- `stage_scan` therefore pairs a stored R with a possibly different graph. Effect: none measured. I rebuilt J on the true six graphs and the R_J and ratios equal the stored ones (0.8977, 0.8977, 0.9560, 0.9560, 0.9261, 0.9254). So "ratio 0.707–1.0" and "0 violations" stand.
- The n = 16 "0.78–0.84 at d = 5" range is unaffected.
- No code version is stamped, so the JSON cannot say which sampler produced a record (C24's "edited to agree" shape).

**Suggested fix:** store the edge list or a hash in each record, assert `seed_used` equality in `stage_scan`, and re-run those six keys so that the JSON and the code agree.

### [correctness] F-hc-60 — overtaken statements still read as live, and `sec:glopen`'s list is incomplete — OPEN (major until swept; do after F-hc-55, 56)
**Where and what.** `sec:glopen` lists most of these as "not edited here". Those already listed:
- `gap_upper_bound.tex` l.41, the first two bullets of its §Open, and the `prop:gbdeg2` status paragraph;
- notes l.74–81 (`prop:hcbounds`(d)), l.85–86 ("No lower bound … [GUARD]"), the Conjecture in `sec:hcdeficit`;
- `theory/README.md` l.24 "No lower bound on any gap".

**Missing from the list:**
- notes l.111 ("class tops only conditionally"; for the even top this is now unconditional);
- notes l.282 ("c and the limit are tagged [GUARD]");
- notes l.648 ("Open. (i) A lower bound on the gap, and the limit r");
- `pattern_walk_tight.md` l.138 ("r = 6/5 is the load-bearing conjecture");
- the `summary_table` hypercube gap cell, which must carry the 1/log₂n correction: r = 1.20 is a limit, and R₅ = 1.0586, R₁₀ ≤ 1.1431.

**Stays conditional, do not sweep:** the odd member at n = 32. Notes l.445, 488, 536–538, 562, 613 and 1060 use δ_Q(32) and pair quantities, which need the odd class top. That is pinned only to 7.6e-8 (`prop:hclimit`(a)). Sweep the even member only.

**Finding.** A file that says "[D]" at l.1120 and "[GUARD]" at l.85 is the first recorded incident's shape, and a reader who stops at §1 gets the wrong status. This matters more here because `sec:hcgap` is the first section.

**Suggested fix:** after F-hc-55 and 56 land, sweep in one commit and add the five missing items to `sec:glopen`'s list. `pattern_walk_tight.md` and `summary_table` belong to the coordinator.

### [correctness] F-hc-61 — wording and tags (bundle) — OPEN (minor)
- **"Forest profile … a bound for sets small against the girth" (l.354–355).** State the direction. It is an upper bound on R_J, not a bound on R: Q₄ has exact 0.98432 above the d = 4 forest value 0.98416. Its `[VERIFIED]` certifies arithmetic only.
- **Exponents.** The report says residuals "scale as 1/m and 1/m² (measured exponents 1.9986 and 3.9984)". Those are log₂ of the fall over a factor 4 in m, so the exponents are 0.9993 and 1.9992. The tex (l.1182) is right. `stage_series`' final print says "expect … −1, −2": it should say 2, 4.
- **`hybrid`'s fixed point.** Six iterations do not converge at m = 4: JSON R_lower = 0.78808, 0.93460, 0.95163 at W = 4, 5, 6, against converged 0.92094, 0.94008, 0.95172 (`s4`, brute-force verified). Valid but loose, and not quoted. For m ≥ 5 the JSON equals the converged value to ≤ 1e-8. Add a convergence assert.
- **`degree_scan` label.** "weight chain … conditional on a symmetric top" for K_n at n > 18 is now unconditional in the even class, by `cor:glconseq`(c). Relabel.
- **Report.** "21 cases … plus Petersen and brickwork": Petersen is among the 21.
- **Table rounding.** Lower bounds are rounded up in the last digit (1.110696 → 1.11070, 1.142045 → 1.14205). Round lower bounds down and upper bounds up (1.114642 → 1.11464 and 1.133342 → 1.13334 go the wrong way).

## Not checked (round 7)
- **The largest cluster rows.** I did not rebuild (6,7), (6,8), (7,6), (7,7), (8,6), (9,6), (10,5), (10,6): my Python BFS hit the 600 s cap at (6,7). So the table's actual lower values at m = 6..10 are reproduced only in the sense that the same code path matched at smaller (m,W), and that each lower value lies below my Ritz upper. Their code was not re-run, because `merge` writes into `results/`.
- **Float round-off in "certified".** Neither they nor I used interval arithmetic.
- **`thm:glsharp` numerically at m ≥ 16.** Hand-checked only. I did not re-run the adversary, and the theorem does not need it.
- **Product and brickwork layers (`prop:gltri`, `cor:glconseq` last line).** Algebra read; not re-run numerically.
- **Harper's theorem.** [I], brute-forced only at m = 4.
- **c(G) of F-hc-56.** No remainder bound. H(2,k) and K_{d,d} are numerics. Paley is at degree ≤ 2 from its parameters, with no degree-3 check and no actual Paley graph.
- **c₃ and c₄** are numerical estimates, not derived.
- **`rem:glfirst`'s general-q formula.** Re-derived by hand; not run.
- **`rem:planetaxonomy`'s reflection-parity reading of the path.** I confirmed only that the even and odd tops coincide.
- **The odd class top at n = 32.** Pinned to 7.6e-8 by the two values, and no closer.

# Review 2026-10-31 (round 8: the items written after round 7: `prop:glspec`, the revised K_n cover, the F-hc-60 sweep, hypothesis (E)), Adam Auditor

*Scope:
- `theory/gap_lower_bound.tex`: `prop:glspec`, `rem:glcg` and its table, `prop:glcover`, `sec:glcoverage`, `sec:glopen`;
- `theory/gap_upper_bound.tex` and `theory/README.md`, for the sweep;
- `theory_working_notes.tex`, `sec:hcgap`, `sec:hclower` and every status line;
- `results/gap_lower.json`, read only.

Scratch: session scratchpad `audit/r8/`, scripts `s1`–`s10`. All code is mine, with one exception: `s10` imports `gap_lower.phi_ritz` and `rook_moves`, to compare against them. No stage was run and nothing was merged. I edited nothing except this file. Per the brief I did not touch `notes.md` or `TASKS.md`, so **nobody is notified by this entry; the Manager must file the follow-up.***

**Verdict: `prop:glspec`, its Jensen floor and every constant of `prop:hclimit` are correct. The formal equality next to them is not, and that error is mine.**
- **Item 1.** `prop:glspec` is correct: I rederived every constant, and the bound and floor hold on 59 real graphs by an independent route. **But the equality R = 6/5 − c(G)/d + o(1/d), tagged [DERIVED, formal] with "(E)" as its stated need, is false on non-vertex-transitive graphs that satisfy (E)** (F-hc-62, blocking). I introduced it in F-hc-56 and missed the same assumption. It is true on every vertex-transitive family tested, including three new exact ones. No theorem depends on it, and nothing about Q_m changes.
- **Item 2. The Theorist is right and I was wrong.** The K_n cover closes through Bessel (F-hc-63). I withdraw the "route fails" half of F-hc-55.
- **Item 3.** The sweep is nearly clean. Two stale lines remain in the notes and one overclaim remains in `gap_lower_bound.tex` (F-hc-65, 67). `r` is still listed under "Conjectured" at notes l.1091. The odd class stays conditional everywhere it should.
- **Item 4.** (E) is verified for Q_m. `thm:glsharp`'s m ≥ 16 constants hold. Among the repo's families, only `complete` and `hypercube` meet the hypotheses of `thm:gluniv`.

## Gates and checks run

| claim | what I ran | result |
|---|---|---|
| `eq:glquot` | By hand, from the block rules of `prop:glphi`(a), which I re-derived from ν = (3/4, 1/4) | Identity holds with no approximation |
| `prop:glspec` bound | By hand, line by line: D, tr g², Φ ∈ [5/7, 5/3], 8n/75d, 56/75 = 16/75 + 40/75, δ² ≤ (9/2)n²/(4ⁿ−1), 12/5 · δ² ≤ 11n²4⁻ⁿ (needs n ≥ 3; δ² ≤ ½ needs n ≥ 4) | All hold [D] |
| Jensen floor; expansion; "exactly when" | By hand. w_s sums to 1 because tr A² = nd. tr A⁴ ≤ nd²(1+t). c → 12/25 ⟺ tr A⁴ = o(nd³) both ways, using τ ≥ 0 | All hold [D] |
| Five limit values | By hand from the spectra; H(D,k) from multiplicities: c = 0.553846 (D=3), 0.533333 (D=4) at k = 2²⁰, equal to the floor | 12/25, 4/7, 3/5, 16/25, 4/5 [exact] |
| Bound and floor on real graphs | `s2`: Perron root of W_T from `eq:glU`, own numba matvec on all 2ⁿ subsets, against my own eigvalsh. 59 graphs, n ≤ 18 (K_n, K_{s,s}, K_{s,s,s}, K_{4×4}, H(2,3..4), Paley 5–17, Q₂₋₄, C_n, Petersen, Clebsch, Shrikhande, Frucht, 22 random regular) | 59/59, residual ≤ 8e-12. Smallest margin 0.0243 (K₁₆). K₈,₈, Clebsch, Shrikhande equal the round-7 values to 10 digits [exact float] |
| Is c(G) the coefficient? New exact spectra | `s3`, `s5`: Walsh chain on cell occupancies, no Ritz. Gated on K₈,₈ and K₄,₄,₄, K₅,₅,₅ from `s2` | See F-hc-64 |
| H(2,k) by a second route | `s9`, `s10`: Walsh U on orbits of subsets, |A| ≤ W, own canonicaliser, against `phi_ritz` | See F-hc-64 |
| Trial energy on the heterogeneous graph | `s4`: closed form against brute force in L²(ν), own pair rule, real 17-site graph, t = 1, 2 | 4.4e-16. t = 0 reproduces `phi_ritz` k = 2 at H(2,16): 0.61913 |
| Localisation | `s6`: unconstrained weight ≤ 2 Ritz on actual graphs, n = 320, 1088, 1280, own matvec | See F-hc-62 |
| K_n cover | `s1`: own dense even-class H, n = 3..12; ker H_{−v} diagonalised directly | See F-hc-63 |
| (E) on Q_m | `s7`: exact Harper profile, K ≤ 32, at the smallest allowed m and the next | min b_min/(Km) ≥ 1.000, equality at K = 1, 2, 8, 16, 32 |
| `prop:hclimit`(c) | By hand, every step of `thm:glsharp`; `s7` at m = 16..4096 | See below |
| `thm:glsharp` on sets at m = 16, 24, 32 | `s7`: direct edge-by-edge F(A), not the Lemma's formula; subcubes to dim 11, balls of radius 1, 2 (radius 2 at m ≤ 24), initial segments w ≤ 400, then a grid to 3000 | S ≥ 0. Min S/(w+γi) = 0.467, 0.331, 0.254, at a pair. This closes round 7's "not re-run" item, on these sets only |
| The compile | Tectonic on a scratch copy | No undefined references |

**Item 4 in detail.**
- **(E) on Q_m.** The proof says only "(E) from the same Harper bound". That is right. Filled in: b ≥ w(m − log₂w) is concave, so its minimum on [w_K, n/2] is at an end. With w_K = 2K: 2K(m − log₂2K) ≥ Km when m ≥ 2 log₂(2K), and n/2 ≥ Km for large m.
- **`thm:glsharp` at m ≥ 16.** θ ≤ 0.7. 1.1 · 0.3 · 7.6 = 2.508 ≥ 2.496. B ≥ 0.072m³ (the exact Harper minimum over w > m² is 2062 at m = 16, against the formula's 2048). (8/5) · 7.6 · (1 + 3/(5m)) ≤ 12.616 ≤ 13. 2δ/d ≤ 1.92n c^{n/2} ≤ 2n2^{−n/3}, since c ≤ 0.53 < 2^{−2/3}. The c^{n−2w} step needs W ≤ n/4, and that is in the hypothesis. All hold [D].
- **Repo families against `thm:gluniv`** (regular, d → ∞, μ uniform, (E)):

| family | status |
|---|---|
| `complete` | Satisfies it. w(n−w) ≥ wn/2, so w_K = 2K |
| `hypercube` | Satisfies it, as above. A spectral argument does not work here (d − a₂ = 2), so Harper is needed |
| `cycle`, `prism`, `lps`, `cayley`, `random_regular` | d fixed along the family, so the theorem does not apply |
| `star`, `path`, `tree`, `clique_path` | Not regular (`clique_path` has degrees 2k−1 and 3k−1) |
| `perfect_matching`, `brickwork` | Not single-edge layers |

The test graphs K_{d,d}, H(2,k), Paley and K_{s×t} are not repo families. They satisfy (E) through b ≥ (d − a₂)w/2, with d − a₂ a fixed fraction of d. `sec:glcoverage` is consistent with this table.

## Claims I tried to refute (all survived)
- **`prop:glspec` at the edges of its range.** d = 2 (cycles), d = n−1 (K_n), bipartite a = −d. M ≥ 3d/5 > 0 throughout, and g has zero diagonal by construction. The two uses of "A has zero diagonal" are the only places D could leak, and both are clean.
- **The parity step.** Removing the Z component leaves Hu unchanged, and the denominator costs 1 − δ². Q ≤ 6/5 is what turns this into 12/5 · δ², and Q ≤ 6/5 is established first (the excess is negative because Φ ≥ 5/7).
- **`thm:glsharp`'s assembly.** δc^w ≥ 1.6Xn c^{n−w} needs exactly w ≤ n/4. The case W < w ≤ n/2 uses F ≥ X(·) on both A and A^c.
- **`rem:glfirst`'s t = o(d).** With H1 for all pairs, tr A⁴ ≤ nd²(1+t), so c_i → 12/25 uniformly. F-hc-62 cannot occur under (H1) with t = o(d).
- **`sec:glcover` arithmetic.** R ≥ R′(M−Σ)d′/(νd), both instances, and the Q_m "1/m" and K_n "n⁻³" products.
- **The doc's numbers against `gap_lower.json`.** Margin 0.016, ratio 1.28–4.77, all five Richardson limits, the K_{d,d} chain row, and `s3`'s own K_{d,d} chain to d = 2048 (Richardson 0.57143).

### [correctness] F-hc-62 — `rem:glcg`'s equality R = 6/5 − c(G)/d + o(1/d) is false on non-transitive graphs satisfying (E). The upper bound `prop:glspec` stands — OPEN (blocking: a [DERIVED, formal] statement is wrong in its stated generality; no theorem or Q_m result depends on it)
**Where:** `theory/gap_lower_bound.tex` l.526–535 (first bullet); also l.56–58 (intro item 4), l.469 (the title "the coefficient is spectral"), l.682 (coverage row), l.703–704 (open item v). `theory/README.md` `gap_lower_bound.tex` row. `gap_upper_bound.tex` l.407–408. Notes l.1257–1259.

**Finding.** The derivation fixes the weight-one amplitude to be uniform and solves only for g. On a vertex-transitive graph `thm:glperron` forces that. On any other graph it is an assumption, and it fails. This is my own error: F-hc-56 proposed c(G) as "[D, formal]" and I did not state the assumption. All five test spectra are vertex-transitive, so none of them could have shown it (C5's "what wrong inputs does this also accept").

**Mechanism.** Let c_i = (12/25)(A²M⁻¹)_ii, so c(G) is their mean. If c_i differs between two regions, the amplitude moves to the region with the larger c_i. The Laplacian charges (1/5)αᵀLα for that. If the regions are joined by few edges relative to their size, the charge is small. So the coefficient is then the larger c_i, not the mean.

**Counterexample.** Y = H(2,k), d = 2(k−1); X = Q_d. Remove t disjoint edges from each and join their ends, 2t edges in all, to get G_k, which is connected and d-regular on n = 2^d + k² sites.
- **(E) holds when t/d → ∞ and t = o(k²)** [D, by hand]. Each boundary changes by at most t, so b_G(A) ≥ max(b_Y(A∩Y), b_X(A∩X)) − t. Use b_Y(S) ≥ k·min(|S|, n_Y−|S|)/2 and Harper on X. If either part of A is far from trivial, the boundary is ≥ t. Otherwise A is small (then b ≥ |A|d/2), or nearly Y (then ≥ 2t − o(t) switched edges cross), or a complement of one of those.
- **c(G) = c(Q_d) → 12/25** [D]. Interlacing gives |c(G) − (n_X c(Q_d) + n_Y c(Y))/n| ≤ 0.48 · 4t · 2.38d/n, and n_Y/n → 0.
- **Trial on Y only.** u = αΣ_Yφ_y + g₁Σ_{adjacent}φφ + g₂Σ_{non-adjacent}φφ. Edges inside X contribute 0, a removed edge removes one edge energy, and a cut edge (y,x) contributes (4/5)Σ_{S∋y}f_S². Minimised exactly over (α, g₁, g₂). A Rayleigh quotient, so a rigorous upper bound on R(G_k), with δ² negligible. Validated against brute force to 4.4e-16.

With t = ⌈d log₂log₂d⌉ [exact arithmetic on a rigorous bound; float, not interval]:

| k | d | t | t/n_Y | R(G_k) ≤ | d·deficit ≥ | c(G) |
|---|---|---|---|---|---|---|
| 64 | 126 | 354 | 0.086 | 1.19576384 | 0.53376 | 0.48183 |
| 256 | 510 | 1617 | 0.025 | 1.19886025 | 0.58127 | 0.48045 |
| 1024 | 2046 | 7078 | 0.0067 | 1.19970925 | 0.59487 | 0.48011 |
| 4096 | 8190 | 30307 | 0.0018 | 1.19992691 | 0.59862 | 0.48003 |
| 2²⁰ | 2097150 | 9.2e6 | 8e-6 | 1.19999971 | 0.59999 | 0.48000 |

So the deficit coefficient of G_k is ≥ 3/5 while c(G) → 12/25. The formal equality fails by at least 0.12/d, and the upper bound of `prop:glspec` is not sharp there. (I bounded R(G_k) from above only. The true coefficient could be larger still.)

**Independent confirmation, unconstrained.** Weight ≤ 2 Ritz on actual graphs, Y = H(2,k), X a random bipartite circulant [rigorous upper bound on R; not asymptotic]:

| d | n (Y, X) | t | c_i on Y / X | uniform trial d·deficit | unconstrained d·deficit | α² mass on Y | Y's share of sites |
|---|---|---|---|---|---|---|---|
| 14 | 1088 (64, 1024) | 14 | 0.589 / 0.494 | 0.5278 | 0.5376 | 0.276 | 0.059 |
| 30 | 1280 (256, 1024) | 30 | 0.597 / 0.489 | 0.5251 | 0.5547 | 0.739 | 0.200 |
| 30 | 1280 (256, 1024) | 60 | 0.595 / 0.489 | 0.5245 | 0.5366 | 0.436 | 0.200 |

**Where the formula survives.** A heterogeneous c_i alone does not break it; it needs a small Laplacian gap as well.
- On a non-transitive family with growing gap, the formula holds. Cells: clique s, independent s+1, clique s, complete between neighbouring cells; d = 2s, n = 3s+1, d − a₂ = s+1. Local c_i = 0.715 and 0.666 at s = 128. The exact chain to d = 8192 gives d·deficit → 0.7000 by Richardson, against c(G) → 0.70 [exact chain; truncation W = 28].
- With d − a₂ ≫ 1 the amplitude cannot move. With d − a₂ = O(1) and non-constant c_i, it can.
- `rem:glcg`'s (E) does not separate these. `thm:glsharp` is unaffected: t = o(d) makes c_i uniform.

**Suggested fix.** Replace the first bullet's displayed claim with:

> **Equality is formal, and it needs more than (E).** One side, deficit $\ge c(G)/d-O(1/d^2)$, is Prop.~\ref{prop:glspec}, on every regular graph. For the other, on a \emph{vertex-transitive} $G$, Thm.~\ref{thm:glperron} forces a uniform weight-one amplitude; solving the weight-two amplitudes at leading order then gives $g_*$, and weight three feeds back only at relative order $1/d$. So, given (E), $R=\frac65-\frac{c(G)}d+o(1/d)$ \textbf{[DERIVED, formal; vertex-transitive]}. On a non-transitive graph the uniform amplitude is an assumption. With $c_i=\frac{12}{25}(A^2M^{-1})_{ii}$, the formula survives if $d-a_2\to\infty$ \textbf{[VERIFIED on one family]} and fails if $c_i$ varies between regions joined by few edges: $Q_d$ joined to $H(2,k)$ by $t$ switches, $d\ll t\ll k^2$, satisfies (E) and has $c(G)\to\frac{12}{25}$, with deficit coefficient $\ge\frac35$ \textbf{[DERIVED]}.

Also:
- Title of `prop:glspec`: "a spectral bound on the coefficient".
- Intro item 4: "through its adjacency spectrum on vertex-transitive graphs".
- Coverage row: "equality formal on vertex-transitive graphs; false in general".
- Open item (v): add "and for non-transitive graphs, the right coefficient".
- `theory/README.md`: "Equality is formal, on vertex-transitive graphs, needs (E)".
- `gap_upper_bound.tex` l.408: "on vertex-transitive graphs the coefficient is spectral". The floor claim stays, because it is on every regular graph.
- Notes l.1258–1259: same restriction. The scan's random graphs are not transitive, so there c(G) is a bound, not the coefficient.
- "Walk-regular" is a natural weakening, because it makes c_i constant. I did not test it and do not recommend stating it.

### [correctness] F-hc-63 — K_n by K_{n−1}: the Theorist is right, the cover closes through Bessel. I withdraw F-hc-55's "the route fails" — CLOSED in the Theorist's favour (minor; no text change needed)
**Where:** `gap_lower_bound.tex` l.609–628; notes l.1238–1240, l.1275–1277.

**Finding.** F-hc-55 was right about the energy, (4/5)(n−1), and wrong about the conclusion. I compared only Chebyshev to the "Σ ≲ 1" requirement and never tried the Gram matrix. The r_v share a kernel direction by only ρ_n, and the exact value is ρ_n = 3ε/(1−4ε²), ε = 2⁻ⁿ [D, by hand, from the class moments]. So Σ ≤ 1 + (n−1)ρ_n, and R_n ≥ R_{n−1}(1−ρ_n).

`s1`, own dense even-class H, sharing no code with `--stage cover` [exact float]:

| n | R_n | Σ, exact | Bessel 1+(n−1)ρ_n | Gram top | R_n/R_{n−1} | 1−ρ_n |
|---|---|---|---|---|---|---|
| 3 | 1.200000 | 1.8 | 1.8 | 1.8 | 0.6 (R₂ = 2) | 0.6 |
| 4 | 0.985083 | 1.54508 | 1.57143 | 1.57143 | 0.82090 | 0.80952 |
| 5 | 0.915114 | 1.30640 | 1.37647 | 1.37647 | 0.92897 | 0.90588 |
| 6 | 0.901597 | 1.11525 | 1.23460 | 1.23460 | 0.98523 | 0.95308 |
| 7 | 0.914527 | 0.97667 | 1.14066 | 1.14066 | 1.01434 | 0.97656 |
| 8 | 0.940499 | 0.88514 | 1.08204 | 1.08204 | 1.02840 | 0.98828 |
| 9 | 0.972236 | 0.83260 | 1.04688 | 1.04688 | 1.03374 | 0.99414 |
| 10 | 1.005172 | 0.81102 | 1.02637 | 1.02637 | 1.03388 | 0.99707 |
| 11 | 1.036224 | 0.81244 | 1.01465 | 1.01465 | 1.03089 | 0.99854 |
| 12 | 1.063422 | 0.82865 | 1.00806 | 1.00806 | 1.02625 | 0.99927 |

Also checked at every n:
- ker H_{−v} in the even class has dimension exactly 2, so rank one beyond {1}, as the Bessel clause requires.
- The directly computed projection on that kernel equals the sum over r_v.
- G′_min from H_{−v} equals R_{n−1}(n−2)/2 to 1e-15, so the "both classes" reading is right.
- At n = 3 the recursion holds with equality: Σ = Gram, R₃ = R₂(1−ρ₃) = 1.2.

The document's stated values are all reproduced. Its "Chebyshev 1.85, 1.80, 2.06, 2.44" matches my 1.846, 1.798, 2.057, 2.443.

One reading note, no change needed: "monotone up to a summable correction" is a statement about the bound. R_n itself falls by 25% from n = 3 to n = 6 and rises from n = 7.

### [correctness] F-hc-64 — the table's "measured d·deficit" is one-sided on H(2,k) and Paley, the same side as the proposition. Three new exact spectra and a second route are available — OPEN (minor, upgrade)
**Where:** `gap_lower_bound.tex` l.550–574 (table and caption), l.704 "tested on five spectra".

**Finding.**
1. **What the column can test.** φ-Ritz is an upper bound on R, so a lower bound on the deficit, which is the side `prop:glspec` already proves. Only K_n, K_{d,d} (exact chains) and Q_m (`thm:glsharp`) have a lower side. For H(2,k) and Paley, agreement with c(G) is k-stability, not a test from the other side. The caption says "lower bound on the deficit" and then "these test the formal equality on five spectra". The second clause overstates what two of the rows do.
2. **Rigorous bracket for H(2,k).** `thm:gliso`'s J on Lindsey's exact profile [I] gives d·deficit ≤ 0.8829, 0.8369, 0.8175, 0.8085, 0.8042 at k = 16..256. So the rigorous coefficient bracket there is [0.60, 0.80], not 0.60.
3. **Second route for H(2,k), same side but no shared code.** Walsh U on orbits, truncated at |A| ≤ W [rigorous upper bound on R; approximate as an estimate of R]:

| k | φ-Ritz k=2, 3, 4 | W = 10 | W = 11 | W = 12 |
|---|---|---|---|---|
| 16 | 1.17936228, 1.17877353, 1.17875788 | 1.17883726 | 1.17878204 | 1.17876489 |
| 32 | 1.19017313, 1.19004314, 1.19004156 | 1.19011287 | 1.19006330 | not finished (cap) |
| 64 | 1.19520189, 1.19517130, 1.19517112 | 1.19523916 | 1.19519179 | not finished (cap) |

At k = 16 the Walsh sequence falls by ratios of about 3.2 and extrapolates to about 1.178757 [approximate, geometric extrapolation], against Ritz k = 4's 1.178758. So the plateau in k is real at that size. This is evidence, not a lower bound.

4. **New exact chains on vertex-transitive spectra, no Ritz.** Each cell of twins lumps exactly, so these test c(G) from both sides [exact chain, truncation W stated; d·deficit, then one Richardson step]:

| family | τ | c(G) | W | largest d | d·deficit | Richardson |
|---|---|---|---|---|---|---|
| K_{s,s,s} | ½ | 2/3 | 40 | 4096 | 0.66703 | 0.66667 |
| K_{s×4} | ⅔ | 12/17 = 0.70588 | 28 | 3072 | 0.70645 | 0.70588 |
| C₅[s] (blow-up) | 0 | 16/29 = 0.55172 | 16 | 2048 | 0.55206 | 0.5516–0.5517 |

C₅[s]'s last Richardson steps drift by 1e-4 from truncation error, which grows with d at W = 16. K_{s,s,s} is the one that matters: at τ = ½ it gives 2/3, where H(2,k) gives 3/5 and Paley gives 16/25. So τ = ½ alone now has three values, one of them from an exact chain. Likewise τ = 0 has 12/25, 16/29 and 4/7.

**Suggested fix.**
- In the caption, replace "these test the formal equality on five spectra" with "exact from both sides on K_n and K_{d,d} and rigorous on Q_m; on H(2,k) and Paley they are one-sided and test only stability in k".
- Add K_{s,s,s}, K_{s×4}, C₅[s] as exact rows and port `s3_chains.py`.
- Add the Lindsey bracket for H(2,k).

### [correctness] F-hc-65 — the sweep missed two lines: `r` is still under "Conjectured", and "no gap lower bound exists for any shell" — OPEN (minor; finishes F-hc-60)
**Where:** notes l.1091, l.827–828; `gap_lower_bound.tex` l.719–723.

**Finding.** Everything `sec:glopen` lists as swept was swept, and I checked each line. `gap_upper_bound.tex` and `theory/README.md` are consistent with what is proved, apart from the F-hc-62 clause. Remaining:
- **Notes l.1091:** "Conjectured: spacing → 4/(5m) (needs a gap lower bound), the RSS law beyond n = 16, ρ_h and β at large n, p_b, r." The last item is r. This is the first recorded incident's shape: l.1115 says [D], and this line says conjectured.
- **Notes l.828:** "no gap lower bound exists for any shell". Shell 0 now has one. The [GUARD] on the spacing stands, for the reason `sec:glopen`(i) gives.
- **`sec:glopen`'s coordinator list is short.** It names one cell of `summary_table`. `summary_table/table_data.json` carries `r = 6/5 [GUARD]` in at least 11 hypercube fields (the `spectral_gap_unsure` field and the `remark` or `unsure` fields of the anticoncentration, weak_additive, weak_measurable, weak_relative and strong_relative cells). `pattern_walk_tight.md` l.123 also says it, next to the listed l.138.

**Suggested fix.**
- l.1091: delete ", $r$" and change "(needs a gap lower bound)" to "(needs a certificate on non-zero momentum blocks)".
- l.828: "no gap lower bound exists for any shell with $k\ge1$".
- `sec:glopen`: add the two coordinator items.

### [correctness] F-hc-66 — `prop:hcbounds`(d) is tagged [D] in both classes, but the explicit constant it cites is even-only — OPEN (minor)
**Where:** notes l.71–78, l.1273–1274 (F-hc-17 "discharged by (b)").

**Finding.** (d) says "in both classes" and that the parity constant "is made explicit, 3n2⁻ⁿ, in Prop. `hclimit`(b)". `thm:glupper` and `prop:glspec` bound ρ, or "the smallest non-zero eigenvalue over both classes", which is the even top. Neither says anything about the odd top. `prop:hclimit`(e) is fine, because R_m is the slowest class and its odd clause is only the limit. The statement is almost certainly true: the two classes differ by ~2.4e-6 in R at m = 5 and exponentially less beyond. But the odd member has no proof in the text.

**Suggested fix.** Add one line. For P₋ = (1−Z)/2, the class-restricted quotient of the `prop:glspec` trial is (⟨u,Hu⟩ − ⟨u,ZHu⟩)/(‖u‖² − ⟨u,Zu⟩). Since E_ν[Zφ_S] = 2⁻ⁿ3^{|S|/2} and u, Hu have degree ≤ 3, both cross terms are poly(n)·2⁻ⁿ·‖u‖². Then say "(even: 3n2⁻ⁿ; odd: poly(n)2⁻ⁿ, not made explicit)". Change l.1273 likewise.

### [correctness] F-hc-67 — wording, licences, and the state of the round-7 items (bundle) — OPEN (minor)
- **`gap_lower_bound.tex` l.309–310.** "The complete graph plays no part. Only the fact that a small set's boundary is ≃ d|A| does." Forty lines later: "(E) is not decoration". Two cliques joined by few edges have that small-set boundary and R → 0. Write "Given (E), only the fact…".
- **`gap_lower_bound.tex` l.567.** "a rigorous upper bound on R up to δ²": add "and float round-off", matching the notes' footnote.
- **`prop:glspec` licences.** A7 appears only inside the proof and A6 not at all. Add "(**A6**, **A7**)" to the statement, as `prop:glcover` does.
- **`prop:hclimit` proof.** Spell out (E) in one line: w_K = 2K, m ≥ 2 log₂(2K), n/2 ≥ Km, concavity.
- **Round-7 items still open, checked against the current text:**
  - F-hc-57: "improves to 3.45" (l.1138).
  - F-hc-58: "falls inside at m = 8, 9, 10" (l.1222); "(d) is better at every m" (l.1237); no Ritz column in the notes' table, although `sec:glopen` quotes R₁₀ ≤ 1.14313.
  - F-hc-59: code unchanged; `--stage cg` works around it by excluding the six records.
  - F-hc-61: the forest sentence (l.354–356); `hybrid` still has `range(6)` with no convergence assert; `stage_series`' print still says −1, −2.
- **Rounding, from F-hc-61, stated exactly because the footnote says "rigorous".** Every certified lower bound at m = 6..10 is printed rounded UP: 1.0907980 → 1.09080, 1.1106965 → 1.11070, 1.1238181 → 1.12382, 1.1341784 → 1.13418, 1.1420450 → 1.14205. Three upper bounds are rounded DOWN: 1.1146420 → 1.11464, 1.1333416 → 1.13334, 1.1430508 → 1.14305. So the printed bracket is not a bracket at 1e-5, a far larger error than float round-off. Round outward.

## Not checked (round 8)
- **The lower side of R at large d on Paley and H(2,k).** None exists. On H(2,k) the rigorous bracket is [0.60, 0.80] (F-hc-64). On Paley I have no independent large-d route: exact only at p ≤ 17, and I did not re-run the Paley Ritz.
- **The true R(G_k).** I have an upper bound only. The coefficient on G_k could exceed 3/5.
- **(E) on G_k.** Argued by hand. It cannot be enumerated on 2^d sites.
- **The hypothesis d − a₂ → ∞.** Tested on one family. No proof.
- **Walk-regular non-transitive graphs.** Not tested.
- **W = 12 on H(2,k) at k = 32, 64.** Stopped by the 600 s cap.
- **K₁₈'s margin 0.016.** My list stops at K₁₆ (0.0243). The hand value 0.0158 agrees.
- **`gap_lower.py` stages.** Not run, because `merge` writes into `results/`. I read `cg`, `cover` and `cluster` from the JSON and imported only `phi_ritz` and `rook_moves`.
- **Round-off.** Neither they nor I used interval arithmetic. "Rigorous" throughout this entry means rigorous up to float.
- **The largest cluster rows.** Still not rebuilt (round 7's item).
- **`thm:glsharp` on every set at m ≥ 16.** Hand proof plus the adversary families above. No exhaustive check exists at that size.

# Review 2026-10-31 (round 9: the b=0 amplitudes from the Perron vector: `sec:glamp`, `sec:hcperron`, `amplitude_perron.py`), Adam Auditor

*Scope:
- `theory/gap_lower_bound.tex` `sec:glamp` (l.831–1073), read line by line against the rest of that file;
- `theory_working_notes.tex` `sec:hcperron` (l.1319–1453), and `sec:hcamp`, `sec:hcladder` where it corrects them;
- `amplitude_perron.py` and `results/amplitude_perron.json`.

Scratch: `/private/tmp/claude-501/-Users-danielbelkin-vibecoding-rqc-t2-asymptotics/02a934f1-3d4c-4d8d-b219-2033ed843cbb/scratchpad/audit/amp/`. All code there is mine. It reads the stored Aut-lumped chains in `results/lumped_aut/` and the JSONs. No stage was run and nothing was merged. I edited nothing except this file. Per the brief I did not touch `notes.md` or `TASKS.md`, so **nobody is notified by this entry; the Manager must file the follow-up.***

**Verdict: the theorems stand; the row statuses built on them do not, as written.**
- **Correct, proof read step by step and numbers reproduced:** `thm:glamp` (i)–(iv), `lem:glduality`, `prop:glsigned`, `prop:glmirror`, `cor:glwilson`, `prop:glsuper`, `cor:glstrongrel`. So c₁(0)/n → 3/4, A_L1/√n → 0.691, θ → 1 and the two-sided strong-relative row are right, [D]. The 1/m coefficients are right, [D, formal]. I found no error in any of them.
- **Blocking (F-hc-68).** The weak rows' upper side is stated as conditional on (RL_b) "on all labels". That hypothesis is false, by a one-line argument at T = 0. The report's "one unproved assumption" is two different assumptions for the weak rows.
- **Blocking by the brief's rule, one clause (F-hc-69).** "T_diag/n ≤ 2.4 ln n at m ≤ 14, rigorously" is false at m ≤ 10 for the bound, and false for the exact value at m = 4, 5.
- **Major (F-hc-70).** "Q_m's 2.05 is no evidence for p_b ≠ 1/2" does not follow. The correction of K_n's exponent is right; the inference from it is wrong.
- **Major, upstream (F-hc-71).** The Theorist's residual formula is right and `eq:truncexp` in `approximations.tex` is not. The two have never been read together.

## Gates and checks run

All [exact] unless marked. Full-space means 2^n labels, K_e built as the ν-conditional expectation, sharing no code with `shared/` or the family.

| check | result |
|---|---|
| Full-space Lanczos, n = 4, 8, 16: λ_even, λ_odd | 0.782843, 0.700; 0.901375, 0.862030; 0.9384799196, 0.9372807753 |
| y = Walsh transform of f on the even class | y ≥ 0 on 𝒯 to 3e-16 relative, y_A = y_{A^c} to 0 at n = 4, 8, 16 |
| Left, not right: yᵀW_𝒯 = λ₁yᵀ; h(A) = E_ν[Z_A f] right vector, h(∅) = h(V) = 0 | residuals ≤ 3.5e-14, ≤ 4.5e-15, 1e-16 |
| Gram E_ν[Z_A Z_B] = q^−\|AΔB\| | 2e-16 at q = 2, 3. It is a ν identity. Under π the mirror term gives the 0.674, 0.983 at n = 8, 16 |
| f(0) = Σ y_A(1 − m_A) | 15 digits; the lead's Σ y_A is 5.43 against 4.17 at n = 16 |
| Same at q = 3, n = 4, 8 | all residuals ≤ 2e-15 |
| c₁/n, A_L1/√n, Corr² | 0.16190, 0.44545, 1.08615, 0.95801; 0.38570, 0.51180, 0.78672, 0.77456; even 0.70428, 0.76701, 0.88784 |
| θ(n) | 0.7899, 0.7961 (n = 8, 16, full-space), 0.8878 (n = 32, own Lanczos on the stored chain, class tops 0.96691781, 0.96691774) |
| argmax over all labels, n = 4, 8, 16 | n = 4: labels 6, 9 (checkerboard), f = −2.07 f(0). n = 8, 16: b = 0. Signed max at b = 0 at all three. n = 16: runner-up 𝟏, −0.4956 |
| n = 32, all 616126 orbits | argmax\|f\| = b = 0; next 0.669 (adjacent pair), −0.6526 (𝟏), −0.6053 (checkerboard) |
| c₂/c₁², D at n = 16, 32 | 0.0640, 0.5143; 0.3802, 0.8139 |
| Wilson | C = 134.02, 90.73; T ≥ 38.24, 86.36 |
| Formal coefficients (sympy, exact) | I₀, 𝒫₁ solve their ODEs identically; 0.7331, 1.3183, 6/25, N, Q, P₁ all confirmed. E hand-derived from the pair count |
| K_n, mpmath, n to 512 | δ2ⁿ = 47.18, 133.77, 306.33, 651.77, 1342.9, 2725.2; local exponents 1.50, 1.20, 1.09, 1.04, 1.02; δ2ⁿ/n → 5.4 |
| K_n limits, q = 2, 3, 5, n = 512 | c₁/n = 0.75297, 0.89108, 0.96142 (limits 0.75, 0.88889, 0.96); A/√n = 0.69142, 0.75348, 0.78321 (limits 0.69099, 0.75225, 0.78176) |
| K_{d,d} q = 2, 3; K_{s,s,s} q = 2 (new family) | 0.7509 (d = 1024), 0.8920 (d = 256); 0.7520 (n = 768) [approximate at cut w ≤ 24, 18, 14] |
| `prop:glsuper` identity, every T ≤ 120 | Q₃, K₆, K₈, q = 2, 3, to round-off. Equality on K₆, K₈ at every T, which is stronger than the two crossings in the code |
| Harper J chain, m = 2..14, own code | T_J/n = 11.44, 11.47, 12.08, 14.18, 16.81, 19.80, 23.06 at the quoted m. Increments 1.46, 1.53, 1.60, 1.66 |

## Findings

### [correctness] F-hc-68 — (RL_b) "on all labels" is false, so the weak rows are conditional on a false statement; they need (RL₀) plus a separate label assumption — OPEN (blocking)

**Where:** `gap_lower_bound.tex` l.1062 (definition), l.1069; notes l.1422–1423 (the upper-side cells), l.1453 "the one thing between the b=0 rows and [D]"; report table and headline ("one unproved assumption").

**Finding.** (RL_b) says diag_b(T) ≤ C c₁(b) λ₁^T whenever c₁(b) λ₁^T ≤ ε₀, with C, ε₀ independent of n. It is sensible at b = 0, where c₁ ~ n forces T ~ n ln n. It fails at bulk labels.
- **Proof, any large n.** f/‖f‖ → standardised |a| in L²(π) (`thm:glamp`), so a positive π-fraction of labels has c₁(b) ≤ ε₀. For those the premise already holds at T = 0, and diag_b(0) = 1/π(b) − 1 is exponentially large.
- **Exact, n = 16, even class, ε₀ = 0.1.** 24.8% of the π-mass has c₁(b) ≤ 0.1.

| label | c₁(b) | T* | diag_b(T*) | c₁λ₁^T* | ratio |
|---|---|---|---|---|---|
| smallest c₁ (b = 525) | 2.06e-4 | 0 | 4040 | 2.06e-4 | 2.0e7 |
| π-10% quantile | 0.0368 | 0 | 4040 | 0.0368 | 1.1e5 |
| π-median (b = 288) | 0.439 | 24 | 6.66 | 0.0957 | 69.6 |
| b = 0 | 17.38 | 82 | 0.1026 | 0.0953 | 1.08 |

- **At odd labels the statement is not defined.** The even top vanishes there, so c₁(b) = 0, and the odd top is not identified. `gap_lower_bound.tex` l.1069 notes the second point, but the table and l.1453 do not carry it.
- The anticoncentration row and "weak additive at b = 0 alone" are unaffected: they use (RL₀) only.

**Suggested fix.** Keep (RL) at b = 0 only and add a label assumption:
- **(ARG)** there are C′, ε₀ independent of n with max_b diag_b(T) ≤ C′ diag₀(T) once c₁(0) λ₁^T ≤ ε₀, the max over both classes.
- (RL₀) + (ARG) give max_b diag_b(T) ≤ C C′ c₁(0) λ₁^T. Then rel = max diag (`lem:gramcollapse`, A1″) and L¹ ≤ √diag_b(2T) give T/n = (p/r) ln n + O(1) on the weak rows.
- Rewrite l.1069, the two table cells, l.1453 and the report's headline: anticoncentration needs one assumption, the weak rows two. `max|f| ≤ 3f(0)` does not imply (ARG): it is rank 1 and even class only.
- Evidence to quote with it: n = 8, all labels, dense: max_b diag/(c₁(0)λ₁^T) = 1.0004, 1.00006, 1.00001, 1.000002 at a = 0.3..0.01, attained at b = 0. n = 16: b = 0 is the argmax at ε = 1e-1..1e-6 in `argmax_orbits.json`. n = 32: three labels only, F-hc-72.

### [correctness] F-hc-69 — "at m ≤ 14, T_diag/n ≤ 2.4 ln n rigorously" is false on most of its range — OPEN (blocking by the brief's rule; one clause, and nothing depends on it)

**Where:** notes l.1437, report "Other new results".

**Finding.** The same sentence refutes it. T_J/(n ln n) at ε = 1e-3 [exact, own code]:

| m | 4 | 5 | 6 | 8 | 10 | 11 | 12 | 13 | 14 |
|---|---|---|---|---|---|---|---|---|---|
| ratio | 4.13 | 3.31 | 2.90 | 2.56 | 2.43 | 2.40 | 2.38 | 2.375 | 2.377 |

The bound is below 2.4 only at m = 11..14. The exact value also violates it: T_diag/n = 9.62, 9.60 at m = 4, 5 against 2.4 ln n = 6.65, 8.32. The ratio also carries the (5/6) ln(1/ε) offset, so it is not a coefficient, and it has turned upward at m = 14.

**Suggested fix.** "At m = 11..14 and ε = 1e-3, T_diag/n ≤ T_J/n ≤ 2.40 ln n." Same change in the report.

### [correctness] F-hc-70 — "So Q_m's 2.05 is no evidence for p_b ≠ 1/2" does not follow, and the 1.70 is not built on the wrong exponent — OPEN (major)

**Where:** notes l.1444, l.1451 ("the 1.70 built on it (wrong exponent, above)"), report correction 4.

**Finding.** The correction itself is right: K_n's δ2ⁿ exponent is 1, and 1.50 at n = 16→32 is a finite-size value. I reproduced this to n = 512. The inference is not right. K_n's overshoot explains Q_m's 2.05 only if Q_m carries the same overshoot and no more, and the evidence was always the difference at the same n:

| n | 8→16 | 16→32 |
|---|---|---|
| K_n local exponent of δ2ⁿ | 2.34 | 1.50 |
| Q_m | 2.96 | 2.05 (c) |
| difference = local exponent of δ_Q/δ_K | 0.62 | 0.55 |

- K_n's exponent fell by 0.84 over those two doublings. The difference barely moved. Changing K_n's limit from 3/2 to 1 does not touch it.
- If the difference persisted, the limiting exponent would be about 1.55 and p_b about 1.05. That is the old reading, with the same weakness: two doublings, one of them conditional.
- The 1.70 is (3/2 + 0.55)/(6/5). There 3/2 is K_n's shape exponent, 1 + p_b, which is correct, and 0.55 is the same-n difference. So the arithmetic does not rest on the wrong "derived 3/2". Its defect is that it extrapolates one difference. An absolute reading of 2.05 would give 2.1, not 1.70.
- The [GUARD] paragraph needs δ_Q/δ_K → const. The data so far are 1.08, 1.67, 2.43, still rising.

**Suggested fix.** Replace the last clause of l.1444 by: "K_n's local exponent at these n is 0.5 above its limit, so 2.05 is not a limit either. But the excess over K_n at the same n is 0.62, 0.55 and unexplained. p_b on Q_m is undecided by these data." In l.1451 keep the deletion of "the derived 3/2", and give the 1.70 its real defect: one doubling, not a claim.

### [correctness] F-hc-71 — `eq:truncexp` drops c₁^−D. The Theorist's form is right, and it contradicts `lem:truncexp` and PATTERN 15 without saying so — OPEN (major, upstream; not this Theorist's text)

**Where:** `theory/approximations.tex` l.2241–2246, l.2259; `PATTERN.md` item 15; against `gap_lower_bound.tex` l.1065–1066, notes l.1439.

**Finding.**
- `lem:truncexp` reads the residual at c₁λ₁^T = ε and states (c_next/c₁) ε^D. Its proof substitutes T_reach = ln(c₁/ε)/ln(1/λ₁), which gives (c_next/c₁)(ε/c₁)^D. The stated form holds only for c₁ = 1.
- Exact at n = 32, b = 0, ε = 1e-3: direct evaluation gives 0.00260, as does (ε/c₁)^D. `eq:truncexp` gives 0.0422, 16.2× too large (c₁^D = 16.2).
- `sec:glamp` uses the correct form and concludes "D of order one is not the legal test here". PATTERN 15 and the "operative reading" at l.2259 say r is legal iff D = Θ(1). The Theorist's section does not cite either. Two statements about one label that have never met is the collision the notes warn about.
- The Theorist's reasoning is right. When c_next grows like c₁², D = Θ(1) is not sufficient: below 1 the second mode sets the depth coefficient, 2/(1 + D) in place of 1.

**Suggested fix.** In `approximations.tex`, correct `eq:truncexp` to (c_next/c₁)(ε/c₁)^D. Re-check `rem:truncnumerator`'s "[V], three parameter sets", which can only have passed with c₁ = 1. Add to the operative reading and to PATTERN 15: "D = Θ(1) assumes c_next/c₁ bounded in n; when amplitudes grow with n, use (c_next/c₁)(ε/c₁)^D directly". In `sec:glamp`, add the back-link. Owner: the coordinator; PATTERN is not this Theorist's file.

### [correctness] F-hc-72 — upgrade: the n = 32 argmax, stated at the level the coordinator's item needs, and the tightest competitor is the odd weight-1 label — OPEN (minor, upgrade)

**Where:** notes l.1408–1411, `pattern_walk_tight.md` Next action 2.

**Finding.** "Closing … at that level" is rank 1, even class. Exact data take it further, and show which competitor is tightest.

| label, n = 32 | diag T(1e-3) | L¹ T(1e-3) | rel T(1e-3) | diag, L¹ T(1e-6) | route |
|---|---|---|---|---|---|
| b = 0 | 307.15 | 249.23 | 307.15 | 512.41, 454.58 | own propagation, stored Aut chain |
| 𝟏 | 281.77 | 236.58 | 294.32 | 487.03, 441.89 | same (Aut-fixed row) |
| odd weight-1 | 294.06 | 242.05 | 294.06 | 498.13, 447.19 | `lumped_stab_n32_same_odd.json`, read |

- b = 0 wins at every ε in 1e-1..1e-6 against both. The checkerboard has only rank 1: f/f(0) = −0.4929, −0.6053 at n = 16, 32. Its leading-order limit is −0.7405 [D, formal, mine: the two-type version of the 𝒫 equation, solved along characteristics]. Among bipartite product labels 𝟏 is the minimum on a 41×41 grid [formal]. So the checkerboard does not overtake. This supports "0 wins", and the n = 4 reversal does not persist.
- **Rank 1 does not cross classes at small n.** At n = 8, an odd label of weight 5 has c/c₁(0) = 1.21. b = 0 stays the exact argmax only because λ_odd/λ_even = 0.956 there.
- **The tightest margin is not 1.318/m.** c_odd(e_v)/c₁(0) = 0.2856, 0.6092 at n = 16, 32. The mirror trial predicts (1 − 2w̄/(nN))² = 0.271, 0.6093, with w̄ = E_p|A|. So the ratio tends to 1 − 12/n [formal], and the lead over this label is about 2w̄/(NR) → 5 gates in L¹ at every large n (7.2 exact at n = 32). Against 𝟏 the lead grows like n/m. "Worst competitor" should name the odd weight-1 label for the same-sector max.

**Suggested fix.** Add this table to l.1410. Say that Next action 2 is certified at finite depth for {0, 𝟏, odd weight-1}, and at rank 1 for the even class and the checkerboard. Replace "For the odd class there is no statement" with the numbers above, marked exact at n = 32 (odd top Aut-invariant, conditional on F-hc-13) and formal beyond.

### [correctness] F-hc-73 — upgrade: `prop:glsigned` holds at every depth, with no mode statement — OPEN (minor, upgrade)

**Where:** after `prop:glsigned`; the proof of `prop:glsuper` already has the vector.

**Finding.** y^(T) = α 𝟏ᵀW_𝒯^T is non-negative and complement-symmetric at every T. So F_T(a) := K^T(0,a)/π(a) − 1 = Σ y^(T)_B (Z_B(a) − m_B), and the argument of `prop:glsigned` applies at each depth:
- F_T(0) = max_a F_T(a) over the even class, on any graph;
- min_a F_T ≥ −[(1 + m̄_T)/(1 − m̄_T)] F_T(0), so rel₀(T) ≤ 3(1 + o(1)) diag₀(T) at q = 2 with no rank-1 assumption.

[exact] At every T to F₀ = 1e-11, n = 4, 8, 16: max_a F_T(a)/F_T(0) = 1 exactly, and max(−min F_T)/F_T(0) = 2.07, 0.60, 0.50. It does not give (ARG), since it fixes the row b = 0.

**Suggested fix.** State it as a one-line corollary; it replaces the rank-1 argument for b = 0's own row.

### [correctness] F-hc-74 — evidence wording, table labels, small repairs (bundle) — OPEN (minor)

- **(RL₀) evidence, notes l.1436.** n = 32 is available exactly, not as a five-mode lower bound: the full Aut curve gives S(0.1) = 1.134 and S(0.3) = 1.377 (n = 16: 1.079, 1.139). The K_n comparator should be at the same n, not 1 + a/2: S_K(0.1) = 1.095, 1.091, 1.065, 1.058, 1.055 and S_K(0.3) = 1.19, 1.28, 1.20, 1.18, 1.175 at n = 16..256. K_n also rises from 16 to 32 and then falls. So the rise on Q_m is not alarming, and two points are not evidence of a bound. Say "no contrary sign at n ≤ 32".
- **"c₂ ~ c₁²/2", `sec:glamp`, l.1436.** This is a K_n fact (0.148, 0.475, 0.479, 0.489, 0.4925 at n = 16..256). At n = 32 on Q_m, mode 2 carries 0.484 of He₂ and mode 4 carries 0.205. c₄/c₁² = 1.29 exceeds c₂/c₁² = 0.38, and Σ_{j=2..14} c_j/c₁² = 4.2. So 0.380 against 1/2 compares one member of an unresolved band with a level total. Keep the premise, marked formal; drop the comparison.
- **The notes' table, E column, m = 3, 4.** It is 1/Corr² − 1, not E as defined. From Ψ(S) directly (superset transform on the exact p) E = 0.2724 at n = 16, against the table's 0.3038. Change the caption. They agree at n = 32 to the parity term.
- **Notes l.1437, "the lower bound 11.87 at m = 11".** This is `lower_rank1_56` = (5/6) ln(0.75 n/ε). It uses the limit c₁/n = 3/4, and FV has 0.81 there. Not a bound at finite m: call it the rank-1 estimate.
- **`prop:glsigned`, "on K₆".** q = 2 only: `--stage walsh` has argmax 0 on K₆ at q = 3, and the section is "all q unless stated".
- **`thm:glamp`, pairs step.** Φ₁ ≤ E_p|A|/n needs s ≤ 1, and the allowed interval goes above 1 at q ≥ 4. Add "and s ≤ 1". No effect on the result.
- **Report table, θ → 1 [D].** It is the window sum of `prop:glmirror`, not a pair statement: say so. Worth adding: the even top alone gives θ ≥ ½(1 − o(1)), which is all the n-coefficient of the row needs. So the row's form does not depend on `prop:glmirror`, only its O(1) does.
- **Sweep list, notes l.1451.** Add the weak-measurable and strong-measurable rows, which inherit (`prop:meas`).

## Claims I tried to refute (all survived)

- **Left against right, even against odd.** c₁(0) reads the left vector, even class. `lem:glduality` (a)–(d) proved and checked.
- **Tail, weight law, pairs, excess.** Every inequality re-derived, including the kink at n/2, the case split in Ug, the Θ > 2ηs condition (it is exactly s < (q²+3)/(4q)), the generating bound (qt−1)^−k and the crossover in k. Y_w > 0 needs the recursion, which the proof has.
- **Non-simple ρ.** W_𝒯 is reducible on bipartite graphs. Two non-negative invariant left vectors would both have Corr → 1, so they cannot be orthogonal. The proof does not need simplicity at large k.
- **Parity.** The cut at n/4 and the O(q^−n/2) covariance difference both hold.
- **Mirror.** e-term vanishes because ZG = −G. c⁻ contributes O(q^−n/2), below t^−n/2.
- **Wilson.** The Lipschitz constant, the variance recursion, the coupling step and the factor 2 between L¹ and TV. Limit C = 45 confirmed by hand.
- **Strong relative.** The block sum gives 4ⁿ/(3n) = 1/(nπ_b). The upper side also follows by Cauchy–Schwarz without `lem:gramcollapse`.
- **`prop:glsuper`.** Lm̂ = 1 − 2η, (I − LD) ≥ 0, and the induction.
- **Scope list.** (E) from d − a₂ ≥ cd checked on each named family. K_{s,s,s} added as a third family, numerically.
- **K_n exponent 1.** Confirmed. δ·3ⁿ/n = 15.6, 19.1, 20.9, 21.8 at q = 3 (n = 16..128) also tends to a constant, which is consistent with `prop:glmirror` at q = 3.
- **n = 4 and K₆.** The absolute argmax is not b = 0 and the signed one is, as stated.

## Not checked (round 9)

- **(RL₀) and (ARG) themselves.** Open. I have no route to diag₀(T) beyond n = 32, and no exhaustive label check at n = 32.
- **FV.** Not re-run independently. I read the kernel, including the translation sum for E. Its m = 5 gate is E = 0.12627 against exact 0.12633. I checked the formal limits analytically, so the FV column matters only for the transient. Numbers above m = 5 are the Theorist's.
- **`--stage ritz2`, `--stage trunc`.** Read from the JSON, not re-run. The Ritz sense (upper bound on R₂) checked by reasoning only.
- **The first-order formula on vertex-transitive graphs that are not edge-transitive.** E = (6/25)/d uses equal Ψ on all edges, which the cube has. "Not cube-specific" is not verified for that case.
- **The [GUARD] on the mean chain.** Numbers read (1.045, 1.139, 1.356 confirmed from the JSON); not re-derived.
- **Round-off.** No interval arithmetic. "Exact" means float64 on the exact chain, or mpmath where stated.
- **`lumped_stab_n32_same_odd.json`.** Read, not re-run. Its top matches my Aut odd top and c(e_v) = 18.675 to all printed digits.

# Review 2026-11-01 (round 10: the shell-0 pair and the strong-additive shape: `sec:glsweep`, `sec:hctunnel`, `tunnelling.py`), Adam Auditor

*Scope:
- `theory/gap_lower_bound.tex` `sec:glsweep` (l.1132–1235), read line by line;
- `theory_working_notes.tex` `sec:hctunnel` (l.1470–1587);
- `tunnelling.py` (all stages read), `results/tunnelling.json`.

Scratch: `/private/tmp/claude-501/-Users-danielbelkin-vibecoding-rqc-t2-asymptotics/02a934f1-3d4c-4d8d-b219-2033ed843cbb/scratchpad/audit/tun/`. All code there is mine. Where it calls `tunnelling.py` kernels it does so read-only: nothing was merged into the JSON. Every run was under 120 s, ≤ 4 processes. I edited nothing except this file. Per the brief I did not touch `notes.md` or `TASKS.md`, so **nobody is notified by this entry; the Manager must file the follow-up.***

**Verdict: every exact statement holds. I found no wrong theorem, power or constant. The evidence around them is weaker than stated in four places, and in one direction it is stronger than the Theorist knew.**
- **Reproduced by independent code, all subsets, no project code:** `lem:glbiased`, `prop:glsecular` (a), (b), (c) at both tops, `prop:glknpair` with each intermediate constant of its proof, `prop:glwalker`'s depths with my own mixed chain, C = 0.48075, the Wronskian, the duality (by hand), the first-moment constants.
- **The lead's embedded walk is right, and exact.** Up/down/lost is η, η, 1 − 2η for every A in 𝒯 on every graph. At |A| = 1 and n − 1 the "down" (or "up") step lands on an absorbing state, so under W_𝒯 the survival per event there is η, not 2η. `lem:glbiased` handles this correctly, because it speaks only of paths inside 𝒯, and ℚ keeps ∅ and V absorbing.
- **Blocking by the brief's rule, one table cell and one sentence (F-hc-75).** On Q_m the walker form is tagged [D formal]. There it is the definition of g₀ plus a K_n function. T₀ from the form is 10% low [exact, n = 32] and the "constant" C is −0.14, not +0.48.
- **Major (F-hc-76).** The table's 𝔖 row at n = 8, 16 is not a verification. Exact 𝔖 at the Monte Carlo's X is 50.57 and 314.8, against 34.4 ± 1.7 and 345 ± 12. The n = 8 "agreement" with 32.5 is an accident, and at n = 8 the proposition's hypothesis fails at the odd top.
- **Major (F-hc-77).** The Monte Carlo weights have infinite variance: X_𝓘/X = 1.19, 1.24, 1.42 at n = 8, 16, 32, and 1.64 on K_n. At n = 32 the estimator is 1.1% low at 3.4σ.
- **Major (F-hc-78).** "At m ≥ 16 the measured exponent matches the mean field" is not like-for-like, and it is not evidence for 0.0307. Direct local exponents at m ≤ 26 sit below the limit at q = 2 and at q = ∞. The accounting of the 0.55 also omits a prefactor that carries 19–49% of it.
- **Upgrade (F-hc-79).** The lower side of ν₂ needs neither the front for β > 0 nor mean-field closure: five lines, verified exactly at n = 8, 16. So "Q_m is not K_n with a 1/m drift" is provable for the mean deficit, and F-hc-78's low local exponents are transients by theorem, not evidence against 0.0307.

## Gates and checks run

All [exact] unless marked. Exact Q_m checks are all 2ⁿ subsets, W built from `lem:glwalsh` in my own code.

| check | result |
|---|---|
| Tops from W_𝒯, left and right, complement-projected, n = 8, 16 | 0.9013752194, 0.8620303781; 0.9384799196, 0.9372807753. Same as Aut-lumped, so n = 16's odd top is the class top |
| `glsecular`(b), direct sum over paths | residual 9e-14 (n = 8, even), 2e-14, 2e-13 (n = 16, even, odd) |
| `glsecular`(a) | ≤ 3e-13 even, ≤ 5e-13 odd off the middle layer, n = 16 |
| X_𝓘 = \|E\|(1 − ρ(W_𝓘)) | 1.5262, 2.4634, 3.7476 at n = 8, 16, 32. n = 32 from Π K Π on the Aut even block, Π removing layers 0, 1, n−1, n; same value as all-subsets at n = 16 |
| \|F′\|⁻¹ at n = 32, own resolvent solve on the Aut chain | even-sector secular residual 1e-12. 1.97823 against code Γ 1.97826 and dP₁/(qQ(1+E)) 1.97827. So 𝔖 = 2054.70, conditional on F-hc-13 |
| K_n, own shooting, n to 1024, q = 2 | n × (δ2ⁿ/[(27/5)(n − 22/3)] − 1) = 0.0041 at n = 1024, so the remainder is O(1/n²) relative. a = 3/5 − 1/n − 1.07/n². C, Σ, B₂, B₅ of the proof at n = 1024: ratio to the stated forms 1 + 6e-6, 1 + 1.5e-5, 1 + 3.5e-6, 1 + 2e-5 |
| K_n, q = 3, 4, 5, 7 | n(1 − ratio to the first form) = 5.24, 4.66, 4.41, 4.20 at n = 512, flat. First form confirmed; q = 5, 7 are new |
| K_n mixed chain, own rule (chain on \|S\| from the support rule), L¹ at weight 1 | T = 378.25, 817.01, 3728.83, 7907.95 (ε = 1e-3), 579.43, 1217.73, 5327.58, 11103.59 (1e-6) at n = 32, 64, 256, 512. Matches the JSON and the quoted depths. The form's 𝔖 was read from the JSON, and `kn_sweep` itself is checked only through S/n² → 3/4 |
| 𝒲 tail | (𝒲/(√(2/π) g)) − ln(1/g) = 0.4808127, 0.4807507, 0.4807501 at g = 1e-4, 1e-6, 1e-8 |
| Path constraint on t_f(ξ) | Along the optimal lineage to shell ξ, ξ = 0.3..1, expected count in the pattern class stays ≥ 1 and per-vertex first moment stays ≤ 1, for all s. No barrier active (first-moment front not refuted) |
| Own kernel: mean sweep time, q = ∞ (Richardson), m to 26 | table in F-hc-78 [approximate: statistics] |
| Hole bound of F-hc-79, all T, n = 8, 16 | (D + 2e)/LB ≥ 1.094, 1.036. u ≤ U at every T, n = 8 |
| Both `.tex` files | compile, no undefined references |

## Findings

### [correctness] F-hc-75 — on Q_m the walker form is tagged [D formal]; it is a definition plus a transported function, and T₀ is 10% off — OPEN (blocking by the brief's rule; one cell, one sentence, no number moves)

**Where:** notes l.1575 (cell row "form"), l.1585 ("Formal: … the walker form on Q_m"), l.1559 ("two-parameter form with one parameter removed"), report task 5 ("no fit" bullets sit beside the Q_m line).

**Finding.** `prop:glwalker` is K_n. `rem:glsweepscope` l.1233 says its Gaussian bulk, Yule start and single ramp are not general, and l.1559 says "Not derived on Q_m". The cell still tags the form [D formal, V]. On Q_m, g₀ is *defined* from b, b is read off the same exact curve at the same ε (`stage_slope`, `bs`), and the check returns T. T depends on T₀ only logarithmically, so this is a weak test.

| n = 32, exact shell-0 curve to T = 1612 [exact, c] | value |
|---|---|
| b at T = 445, 669, 1000, 1600 | 12.169, 12.266, 12.281, 12.285 |
| T₀ at the same depths | 182.5, 185.2, 185.9, 186.2 |
| T₀ from the form | 167.5–167.8 |
| C implied by T₀(∞), against 0.4808 | −0.14 |
| K_n at the same n: local T₀ / form | 131.7 / 128.6 |

- An 18-gate error in T₀ moves T by 2 gates, which is the "0.4%". The shape parameter is off by 6 times K_n's error at the same n.
- ".4%" is also exceeded in the table itself: n = 16, ε = 1e-6 is 0.56%.
- `stage_slope` pairs the full-curve b (12.14, Stab route) with shell-0 depths. The shell-0 b at T* is 12.17. Effect 0.07 gate, but the label says shell 0.

**Suggested fix.** Cell row: "[D formal] on K_n; on Q_m [F, one parameter b, K_n's function transported], tested at n = 16, 32 to 0.6% in T, T₀ low by 10% at n = 32." Move "the walker form on Q_m" from Formal to a new "Transported" line at l.1585. At l.1559 replace "one parameter removed" by the T₀ row above, with C_Q(32) = −0.14. The headline form still has the right *leading* n-dependence, because that sits in b and not in C.

### [correctness] F-hc-76 — the table's "𝔖 implied / 𝔖 Monte Carlo" at n = 8, 16 is not a check; three different numbers are being compared and the n = 8 agreement is an accident — OPEN (major)

**Where:** notes l.1485–1486, caption l.1492; report task 2; `gap_lower_bound.tex` l.1232.

**Finding.** Direct exact sums, no splitting, no two-level step (n = 8 also by sparse solve, 50.569):

| n | X₊ | X₀ | X_mid | X₋ | X_𝓘 | 𝔖(X₊) | 𝔖(X₀) | 𝔖(X_mid) | "implied" | table MC |
|---|---|---|---|---|---|---|---|---|---|---|
| 8 | 1.1835 | 1.2846 | 1.4196 | **1.6556** | 1.5262 | 11.42 | 18.51 | 50.57 | 32.5 | 34.4 ± 1.7 |
| 16 | 1.9686 | 1.9862 | 1.9878 | 2.0070 | 2.4634 | 283.97 | 312.10 | 314.83 | 333.2 | 345 ± 12 |

- **n = 8.** X₋ > X_𝓘, so the hypothesis of `prop:glsecular` fails at the odd top and the series diverges (my sum overflows). The pair is not a two-level problem: the first-order formula with exact 𝔖(X₀) and F′ gives 0.54 δ. 𝔖 at the Monte Carlo's own X is 50.57. The Monte Carlo reads 34.4, and my reruns of the same kernel read 35.9 (N = 4e5, s.e. 1.7%) and 40.4 (N = 4e4). So it is 30% low with an error bar that does not cover it. 32.5 ≈ 34.4 is a coincidence of two wrong numbers.
- **n = 16.** "Implied" uses the even mode's B₁h₁/⟨y,h⟩_L = 1.1795, which is exactly 1/|F₊′| (F₊ includes the +T(X) term: my resolvent gives 1.17941), not 1/|F′| = 1.2449. The two differ by T′, 5.5% here. At n = 32 they agree to 1e-5. The first-order formula with exact 𝔖(X₀) and F′ gives 0.989 δ. My reruns: 308 ± 5 and 309 ± 6 against exact 314.8.
- The sentence at l.1232 can now be replaced by numbers. K_n satisfies X₋ < X_𝓘 at n = 8..512 (powers of 2, exact); Q_3 does not; Q_4, Q_5 do.

**Suggested fix.** Replace the two columns for n ≤ 16 by the exact row above. Drop n = 8 from any statement about the pair, or mark it "hypothesis fails". Keep n = 32: `implied` is right there (F-hc-77). In `gap_lower_bound.tex` l.1174 add the all-subset residuals. They are stronger than the Monte Carlo ratio 1.001–1.008 quoted for (a).

### [correctness] F-hc-77 — the Monte Carlo weights have infinite variance, the n = 32 estimate is 1.1% low at 3.4σ, and the quoted errors carry statistics only — OPEN (major for the wording; the table's trends survive)

**Where:** notes l.1499 ("the estimator is unbiased … error bars are empirical"), l.1487, table l.1510–1517; `stage_sweep`, `local_exp_se`.

**Finding.** The tail of Πφ = e^{Xt} has index X_𝓘/X, because the time spent near small sets has an exponential tail at rate X_𝓘. Second moment needs index > 2. Index [exact]: 1.19, 1.24, 1.42 at n = 8, 16, 32. On K_n it rises to 1.64 and stays there (n = 512: 1.635). So the variance is infinite at every n this project reaches, on both graphs. Resampling confines the effect to the lowest levels of each end, but it does not remove it.

| n = 32, X_mid | value |
|---|---|
| Exact 𝔖 (δ exact, F′ by resolvent) | 2054.7, c |
| Same kernel, N = 4e4, 150 replicas [approximate] | 2031.4 ± 6.9, 1.1% low, 3.4σ. Quantiles 10/90%: 1938, 2136. Max 2370 |
| Table | 2086 ± 29, one 8-replica draw |

"Unbiased" is right in expectation. What a finite run returns is a skewed draw, typically low. Reasoning, not measured: the deficit sits in the first few levels, so it should be nearly common to all m and cancel in local exponents. The checks that do exist are good. Kernel overlap at m = 7: three-stage 10.878(13) against full 10.852(13). m = 12: ls = 32, 18.110(7); ls = 128, 18.103(11); table 18.103(11). So the estimator break between m = 12 and 16 is not an artefact.

The error bars omit FV. At m = 5, R_fv is 1.4e-4 high, which moves ln 𝔖 by 8e-4; P₁/(Q(1+E)) is good to about 0.1%. Both are negligible, but the table does not say so.

**Suggested fix.** At l.1499 add: "The weight has tail index X_𝓘/X < 2 (1.42 at n = 32), so its variance is infinite and the empirical errors are not error bars. At n = 32 the estimator is 1.1% low at N = 4e4." In the n = 32 row quote 2031 ± 7 (150 replicas). State a floor of 1–2% on δ at m ≥ 6. The T predictions at l.1561 are insensitive (0.6 gate).

### [correctness] F-hc-78 — "the measured exponent matches the mean field" is not like-for-like and is not evidence; and the 0.55 is not all scale-by-scale correlation — OPEN (major)

**Where:** notes l.1526 (accounting), l.1475 ("2.05 is finite-size", "clean negative"), table l.1515–1517 and caption, l.1576, l.1580; report task 3.

**Finding 1: what the three columns contain.** The "measured" column is δ2ⁿ, which includes the drift of P₁/(Q(1+E)). The "mean field" column is (3/5) m t_fill, which uses neither that drift nor the X actually in 𝔖. Like-for-like, on ln 𝔖 alone:

| m | local exp. ln 𝔖 | mean field with actual X | (3/5)m t_fill | difference from the X column |
|---|---|---|---|---|
| 12→16 | 2.0119(59) | 2.0322 | 2.0205 | −3.5σ |
| 16→20 | 2.0187(75) | 2.0264 | 2.0179 | −1.0σ |
| 20→24 | 2.0072(125) | 2.0262 | 2.0229 | −1.5σ |
| 12→24 | 2.0126(39) | 2.0283 | 2.0204 | −4.0σ |

The two mean-field columns differ by 0.008, which is an O(1/m²) ambiguity of the comparison itself. So agreement at this level has no content. The measured 𝔖 exponent over m = 12..24 is 2.0126(39), 4.6σ below 2.0307.

**Finding 2: a sharper test at the largest effect.** At q = ∞ the first moment gives 2.0701, the effect is 2.3 times larger, and there is no tilt. Own kernel, mean edge time to one hole [approximate: statistics]:

| m | 16 | 18 | 20 | 22 | 24 | 26 |
|---|---|---|---|---|---|---|
| m t̄ | 24.295(2) | 27.139(4) | 29.970(3) | 32.790(8) | 35.626(18) | 38.399(37) |
| local exp. | 2.0550(15) | 2.0513(30) | 2.0421(27) | 2.0345(60) | 2.046(14) | 2.00(3) |
| ODE at the same m | 2.0607 | 2.0600 | 2.0515 | 2.0605 | 2.0614 | ≈2.06 |

Over m = 20→26 it is 2.027(9), against ODE ≈ 2.062. So direct local exponents are moving *away* from the limit at the largest m reachable. m t̄ minus the ODE value is 1.032, 1.020, 1.007, 0.971, 0.949, 0.861, and a constant + a/m fitted at m = 16, 20 misses m = 22, 24, 26 by 3.4σ, 2.3σ, 3.3σ. This does **not** refute 0.0701: F-hc-79 shows the limit cannot be below it. It shows that transients of 0.03–0.04 persist to m = 26, so local exponents at reachable m say nothing about ν₂ − 2 either way.

**Finding 3: the constant is not "still being built" at m ≥ 16.** D(m) = ln 𝔖 − X t_fill(m) is 1.36, 1.48, 1.61, 1.65, 1.66, 1.60, 1.58, 1.53 at m = 5, 6, 8, 10, 12, 16, 20, 24: a peak near m = 12, then a fall. It splits into two slow opposite transients. The bulk delay X(t_sim − t_mf) rises 1.27, 1.37, 1.40 at m = 16, 20, 24. The ends fall 0.32, 0.19, 0.12. The same drift is in "the constant": ln g₀ − 1.5307 ln n is 1.63–1.69 at m = 12, 1.60–1.66, 1.57–1.64, 1.52–1.58 at m = 16, 20, 24 (Z spread), not 1.55–1.63.

**Finding 4: a share of the 0.55 is not in 𝔖.** Local exponent of [P₁/(Q(1+E))]_Q / [same]_K, out of the ratio exponent [approximate above m = 5]:

| step | 16→32 | 32→64 | 64→128 | 128→256 | 256→1024 | 1024→4096 | 4096→2¹⁶ | 2¹⁶→2²⁰ | 2²⁰→2²⁴ |
|---|---|---|---|---|---|---|---|---|---|
| prefactor part | 0.236 | 0.079 | 0.051 | 0.037 | 0.028 | 0.017 | 0.011 | 0.005 | 0.004 |
| of ratio exponent | 0.545 | 0.350 | 0.232 | 0.192 | 0.109 | 0.058 | 0.022 | 0.024 | 0.011 |

So 19–49% is P₁ → ½, Q → 4/9, E → 0. That is a law on small sets. It is a 1/m effect but it is not "accumulated scale by scale". The conclusion "finite-size" stands; this part of the reason does not. Right conclusion, partly wrong reasoning.

**Suggested fix.** Replace the last two sentences of l.1526 by: "At m ≤ 26 local exponents are not converged: they sit below the limit at q = 2 and q = ∞ by 0.02–0.04 (F-hc-79 fixes the sign of the gap). The MF column is a guide, not a check." Name the prefactor share. Quote the constant as drifting. At l.1576 keep [formal] and drop any suggestion that 0.51–0.52 supports 0.5307: it is 4.6σ below it, for a known reason.

### [correctness] F-hc-79 — upgrade: the lower side of ν₂ is elementary; no front for β > 0, no mean-field closure — OPEN (upgrade, recommended)

**Where:** notes l.1539 ("three steps unproved"), l.1585 Open (i), (iv); `gap_lower_bound.tex` l.1226.

**Statement (proposed, [D], any q, Q_m; the argument is general for vertex-transitive G).** Edges ring at rate 1, A₀ one site, s₀ = α − β, U_x(t) the first moment, h = n − |A|. Put D(t) = (1 − q⁻²)n − E|A_t| up to the exponentially small fixation correction. For every ξ ≥ ½ and t ≥ t_f(ξ),

D(t) ≥ (1 − o(1)) (1 − q⁻²) C(m, ⌈ξm⌉) exp(−s₀ m (t − t_f(ξ))).

Hence D(t) ≥ exp(s₀ m (t_fill − t) − o(m)) for t ≥ t_f(ξ*), with **the same t_fill** as the formal calculation.

*Proof.*
1. u̇_x = αΣ_y u_y − βm u_x − s₀ Σ_y P(x, y ∈ A), and the last term is ≤ 0 because α > β. The linear part has non-negative off-diagonals, so u ≤ U entrywise. So shells beyond ξ are empty at t_f(ξ) − o(1).
2. d/dt E|A_t| = s₀ E[b], exact, and b ≤ m min(|A|, h).
3. D = E[h; fix] − e(t), e(t) = E[|A_t|; extinct later] ≤ max_w w q^{−2w} · P(A_t ∈ 𝒯, small). So Ḋ ≥ −s₀ m (D + 2e). P(A_t ∈ 𝒯, small) decays at rate X_𝓘, so e(t) stays far below D until well past t_fill.
4. Integrate from t_f(ξ), where D ≥ (1 − q⁻² − o(1)) × the shells beyond ξ. Maximise over ξ. ∎

The gate version is the same with (1 − s₀m/|E|) per gate and (I + L/|E|)ᵀ. [exact] Over all T, (D + 2e)/LB ≥ 1.094, 1.036 at n = 8, 16, and u ≤ U at every T at n = 8.

**What it buys.**
- By `lem:gldual`, D(t) is exactly the mean deficit of |S_T|. So at rescaled depth t the mean deficit on Q_m exceeds the K_n law exp(s₀m(2.31049 − t)) by a factor n^{0.0307−o(1)}. The Theorist's "clean negative" is then **proved** at the level of the mean deficit, not only formal.
- Only the *upper* side of ν₂ stays formal. The q = ∞ data push the same way: t̄ falls fast enough that a pure a/m would land at 1.405, below the bound 1.4349, so the bound must bite and the exponent must come back up. That is why F-hc-78's low exponents are transient.
- Open (iv): if Var|S_T| = O(n), Chebyshev gives K_SA ≥ t₀/(2 ln 2) = 1.2756, so K_SA > 5/4 rigorously. An L¹ bound needs this variance step: the bare bound L¹ ≥ 2D/n gives only K ≥ 0.86.
- To reach 𝔖 and δ: D(T) = λᵀ δ a (T − T_m)/λ + faster modes. Controlling those at T ≫ t_fill |E| gives δ2ⁿ ≥ n^{ν₂−1−o(1)}. I have not written that step, so it is a route, not a claim.

**Suggested fix.** Add it after `lem:gldual`, or in `sec:hctunnel` for the cube. At l.1539 change "three steps unproved" to "lower side [D]; upper side needs (1) closure, (2) tilt, (3) the front". At l.1226 the same bound gives the "ν₂ ≥ 2" sentence a provable form on any regular graph: `b ≤ d·min(|A|, h)`.

### [correctness] F-hc-80 — provenance, ranges, small repairs (bundle) — OPEN (minor)

- **`prop:glknpair`, "all q".** The proof at l.1191 is q = 2. The first form at other q is [V]. It holds: q = 3, 4, 5, 7 all flat. Say "[D formal] q = 2, [V] q = 3, 4, 5, 7", or give the general q shift.
- **The n = 32 Z.** `stage_slope` back-solves A_mem from b, so `Z = 0.94` is a restatement of the measured curve, not an input, and the relation b = δA_mem/λ is untested at n = 32. Using b(∞) = 12.285, Z = 0.952 [exact, c]. Late-time, b(∞) = δA_mem/λ is an identity, so that is the right definition of A_mem from the curve. The T band at l.1561 moves by < 0.5 gate.
- **The b relation at n = 16 fails.** δA_mem/λ = 3.61, 3.96 against measured 2.98 (`amplitude_theory.json`, `tunnel`), because δT = 0.25 is not small. So the `b/√n` column changes meaning between m = 5 and m = 6: curve slope at the crossing, then the relation. Footnote it. Item (iii)'s "local exponent 1.5 of n = 16..32" inherits a low n = 16 point; through the relation it is about 1.2.
- **Retraction, l.1541.** Right as stated, and the data say more. b_sim/b_mf at w = n/64, n/2, 7n/8 give (1 − ratio)m = 2.15, 1.70, 0.93 (m = 16) and 2.2, 1.68, 0.92 (m = 20). So the *correlation* part is (m − c′) with c′ bounded, and stable. What grows is the mean-field part. That is direct support for "the 1/m correlation gives the constant". Add it.
- **"+1.1 gates/site over K_n", l.1580.** That compares with fixed R. With the coefficient fixed at 1/θ₁, R_m = 6/5 − (12/25)/m adds (2/5)(5/6)(1.5307 ln 2) = +0.35 gates/site. Say which form is meant.
- **"+50 gates", l.1559.** The form gives T₀^Q − T₀^K = 41. The other 9 is F-hc-75's C. Say "+41 of the +50".
- **"The same number by the Walsh route and the walker route", l.1563.** These are one algebraic identity: t_fill − (5/6) ln 2 = 2 ln 2 (ν₂ − ½)/(6/5). Not two checks.
- **Order of limits (PATTERN 2).** The cell has none. "n → ∞ at fixed ε, T ≪ 1/δ" should head the row. Step (ii) of l.1565 is about the other order.
- **Last-hole mean, l.1539.** Not an error, and it supports the picture. The hole Hamilton–Jacobi flow at zero momentum is ξ̇ = β(1 − 2ξ), so the saddle relaxes from 0.5656 at t_f to ξ = 0.5416 at t_fill. The data 0.533 at m = 16 are compared with that, not with 0.5656. A reader will compare them with 0.5656.

## Claims I tried to refute (all survived)

- **Up/down/lost at |A| = 1 and at absorbing states.** Lemma states paths inside 𝒯; ℚ absorbs at ∅ and V; both directions of (a) re-derived. "X < min b" is needed for (c) and holds: X < d.
- **`prop:glsecular`.** (a), (b), (c) re-derived by hand. The source mass, ηB₁ on uniform edges, is right, including the 2 incidences per edge. `𝔖 = αV_{n−2}` right. The sign of σ in the shift right.
- **Normalisation of (c).** A factor 2 in my first resolvent was mine: the source is Σ Z_i + Σ Z_{i^c} = 2E on even labels. After that the residual is 1e-12.
- **Duality.** All four cases of `lem:gldual` by hand. The mean identity's transitivity step is the double sum, which needs no regular subgroup. Stationary density and fixation probability agree.
- **K_n.** Every intermediate of the proof, numerically. The 22/3 is right.
- **Walker.** The logistic gives V_T = 𝔖 e^{−rT}/W at q = 2 with 𝔖 = (3/4)n²; b = c_q √n is an exact identity; the erf mixture and C are right; `T₀/T → 1` follows.
- **Path constraint on the front (the time-inhomogeneous BRW trap).** Not active. The first-moment front stands, and the bound in F-hc-79 uses only its easy side.
- **Rare-event dominance of the tilt.** Stalling costs more than it pays above the first levels, and the tail index is what it is at the ends. Bulk tilt is small: ln mean e^Λ − X t̄ = 0.017, 0.015, 0.010 at m = 16, 20, 24. With 4–32 runs that cannot see a rare event, so this is an argument, not a measurement.
- **`levels`, `bulk_run`.** b updates, boundary-edge sampling, weight indexing at level joins, the Dirichlet ends, resampling. All right. The kill at Lmax is negligible.
- **Closed forms.** t_half, t_fill, ξ*, K₀, K_SA, q. `max_ξ` is right, not only an ansatz: the min of h-relative action moves at exactly s₀, so t_fill ≥ the max always, and slopes below ξ* give equality at mean-field level.
- **β = 0 antipode.** ln(1 + √2) re-derived from the formula.

## Not checked (round 10)

- **The upper side of ν₂.** Open. No route tried beyond the q = ∞ data. The Richardson literature citations are from memory, mine and the Theorist's.
- **An own ODE integrator.** I read `mf_run` and ran it at q = 2, 5, ∞. The closed forms I did recompute. So the ODE columns are the Theorist's integrator on my inputs.
- **A_mem(32) from the eigenvector, independently of δ.** Only the late-time identity. Would need the Aut mixed eigenvector resolved to δ.
- **The RSS law, K_SA, q, and "the coefficient stays 1/r".** Arithmetic and code read; the reasoning is not validated, and q cannot be observed at reachable size.
- **FV.** Not re-run. Numbers above m = 5 are the Theorist's; the sensitivity is estimated.
- **Stages `dual`, `hole`, `profile`, `qscan`, `knshape_O1`.** Read from the JSON, not re-run; `dual` proved by hand instead.
- **X_𝓘 above n = 32.** Not computed. "Index < 2 at all m" is K_n's value plus the three exact points, not a theorem.
- **Monte Carlo at m ≥ 16.** Not rerun: cost. m = 12 and overlap m = 7 were.
- **F-hc-79 at n = 32.** Exact D(T) there needs a mean series I did not extract.
- **Round-off.** No interval arithmetic. "Exact" means float64 on the exact chain, mpmath where stated.
