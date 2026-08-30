# Archivist log

Append-only. Raw findings, dead ends, questions. Conclusions get promoted to
`SOURCE_INVENTORY.md`; this file keeps the narrative.

---

## 2026-08-29 ~13:00 — Task A1, first survey pass of `graph_t2_simplified`

### Method
Read-only. `find`, `git log`, `grep`, `sed -n`, `wc`. No script from that repo
was executed, no file there written. Two `Explore` subagents dispatched with
explicit read-only instructions for the noisy sweeps (`tools/` + `tests/`;
`pm_ensemble/` + `fable_review/` + root scripts + artifact dirs), so their
file-dump output stayed out of this session.

### Baseline
- HEAD `67ab9b8` "eight-notions plan: correct the cross-sector eps_a vs eps_r
  magnitude", 2026-08-29 12:09:35 -0400.
- 6 modified tracked files, 9 untracked. 15 total, matching the brief.
- Whole repo is **22 commits deep, first commit 2026-08-22**. One week old.
  This matters: nothing here is legacy in the usual sense. What looks stale is
  a week-old dead end, not accumulated history.

### Surprise worth recording
Expectation going in (from our brief and my own role definition) was "messy
repo". Half true, and the half that is false matters more. `README.md` there
is a genuine repo map with a per-module table; `strong_designs_code/README.md`
is a per-file table with phase numbers; `ideas/eight_notions_plan.md` is a
1039-line document with proofs, a verification table naming the script that
proves each proposition, and an explicit phase status line. Module docstrings
carry the mathematics deliberately ("the module docstrings are the real
documentation").
The mess is **structural, not documentary** — see the anti-patterns section of
`SOURCE_INVENTORY.md`. Recording this because it inverts the porting risk:
the danger is not that we cannot tell what their code does, it is that their
docs are good enough to make copying their layout feel safe.

### Terminology mismatch — flagged, cost me a search
Our brief §1/§4 names the two techniques "dominant-eigenvector approximation"
and "dominant-label approximation". First grep for both terms returned nothing
useful. "dominant-eigenvector approximation" appears verbatim exactly once, in
`ideas/claude_pcg_measurable_asymptotics_2026-08-29.md` §0, written today.
**"dominant-label approximation" appears nowhere in that repo in any form.**
Their name for the concept is "max-over-labels", plus per-context phrases
("which row wins", "worst-label crossing", "the argmax over h"). Anyone
grepping that repo for our brief's vocabulary will conclude the technique is
absent. It is not; it is pervasive and load-bearing.

### Dead end
Grepped for a single file that "is" the dominant-label approximation. There
isn't one. It is a recurring move applied per-route, reimplemented in
`tools/fast_filter.py`, `tools/spectral_modes.py` (bracketed version),
`tools/fast_architectures.py:974`, `plots_for_paper/fig_fast_architectures.py`,
`strong_pcg`'s h-argmax, and proved separately for the complete graph in
`ideas/complete_max_over_labels_proofs.md`. That dispersal is itself the
finding, so it moved to the anti-patterns section rather than staying here.

### Volatility measurement
mtimes of the 15 dirty files: 12:13 to 12:58 today. Three of them (README.md,
pcg_asymptotics_2026-08-29.md, test_asymptotics.py at 12:56-12:58) were written
within minutes of this survey starting. The asymptotics track
(`asymptotics.py`, `ablation.py`, `figures_asymptotics.py`, `koenigs.py`,
`fastchains.py`, `reduced_notions.py`) is being actively authored right now.
Anything in that set is a snapshot, not a fact.

### Open questions raised, not resolved
- `pcg_measurable_workplan.md` points at a derivation file
  `claude/strong_irrep_reduction_2026-08-28.tex`. A file of that name exists at
  `pm_ensemble/strong_designs_code/strong_irrep_reduction_2026-08-28.tex` (549
  lines), but the plan's §1.5 says "it is not in the repo, and the Phase-7
  write-up says it was unavailable to that run too". So either it was written
  after the complaint, or the path in the workplan is stale, or they are two
  different documents. Not resolved. Matters because it is nominally the
  document defining what the strong measurable error *is*. Did not chase
  further: §1.2-1.4 of the eight-notions plan supply the same three identities
  in checked-in-code form, so the derivation is not load-bearing for us.
- `theory/mele_strong.tex` is 2715 lines and `theory/belkin_2designs.tex` 1141.
  Neither read in full this pass. `belkin_2designs.tex` is the user's own paper
  (Theorem 1 there is cited repeatedly as the diagonal-collapse theorem);
  `mele_strong.tex` reads as an outside paper kept for reference. Provenance of
  `mele_strong.tex` NOT established — flagged before anything is copied.

## 2026-08-29 ~13:20 — pm_ensemble sweep returned

### The finding I did not expect, and that changes a project-level assumption
`pm_ensemble/findings.md` §2.3/§2.4 and §1.6: for PCG the all-zeros and
all-ones labels are **exactly tied from depth 1 on**, and the note goes out of
its way to say the mechanism is **not** a flip / time-reversal symmetry. It is
a **rank collapse** — `F K_M = K_M` for a site-covering layer — which combined
with per-gate detailed balance forces `eps_abar(t) = eps_a(t)`. §1.6 explicitly
warns against reading it as a flip symmetry. `pcg_formula.tex` makes the same
point algebraically: the absolute value in `A(h) = N sum_k nu_k a^k`,
`a = q|1-2h/N|-1`, is legitimate because `f` is even, forcing `L` even in `v`,
hence `A(h) = A(N-h)` — "the algebraic shadow of the rank-collapse identity,
*not* a time-reversal assumption".

Why this matters to us: our `README.md` and brief §4 carry the standing fact
"all families under study have time-reversal-symmetric moment operators — bake
it into shared theory and shared code from the start." That is probably still
true as a statement about the moment operators. But the most visible
`h <-> N-h` symmetry in the PCG work is **not** an instance of it, and the
source repo has already been burned enough by the confusion to write a warning
section about it. If we bake TRS into shared code and then reach for it to
explain the label tie, we will import a wrong justification for a right answer.
Raised to the Manager rather than resolved here — it is a theory call.

### Other bankable facts
- `pm_ensemble/` minus `strong_designs_code/` is **frozen**: one commit
  (`207e13a`, 2026-08-28), untouched since. Safe to survey; the volatility is
  all in `strong_designs_code/`.
- `pcg_formula.py` (195 lines) is stdlib-only, zero repo dependencies,
  deliberately built to hand to someone else. Most portable artifact there.
- **Formula discrepancy, unresolved upstream:** `pcg_formula.tex` uses
  `lam = 2/(q^2+1) + 1/N` (0.006 layers), `pcg_notes.tex` uses `1/(N-1)`
  (0.02 layers). Two `.tex` files in the same folder state different formulas;
  `pcg_notes.tex`'s own abstract acknowledges it. Whoever ports must pick, and
  should know they are picking.
- `pcg_notes.tex` §5 is titled "Two approaches that do not work" (Mehler
  kernel; Feshbach split by degree). `findings.md` §2.10-2.12 kills the Mehler
  picture too. Recorded because a fresh team will otherwise re-try both — this
  is exactly the kind of thing that is cheap to carry and expensive to
  rediscover.
- `A6` in `derivation.md` §4 — max-over-labels attained at `k=0` — is the one
  assumption that is neither definition nor proof, and is **false in the
  large-depth regime**. `max_h A(h)` at `h=0` verified only to `N=44`.
  So the dominant-label approximation has a known, documented domain of
  validity. Do not port it as unconditional.

### Dead end that is someone else's, recorded so we do not repeat it
`pm_ensemble/fable_review/` is a **completed review episode**, ~5 hours on
2026-08-26, 23 files, never touched since, and **nothing outside the folder
references it**. It proved real things (open problems 4 and 5; a closed form
for the Renyi-2 SDPI constant `rho(q) = log[q(q+1)/(q^2+1)]/log[2q/(q+1)]`;
refuted the repeat-pair mechanism) and **none of it was folded back**:
`findings.md` and `pcg_notes.tex` contain zero mentions of SDPI/Renyi/chi^2.
So `pcg_notes.tex`'s open-problems list is stale relative to what that folder
already settled. Not our problem to fix upstream, but it means: do not trust
their open-problems lists as current, and do not port `pcg_notes.tex` §8
without cross-checking `fable_review/report_for_fable.md`.

### Concrete breakage found, worth not inheriting
`fable_review/exp9b.py`, `exp11_closed.py`, `breakage.py` each `open(...).read()`
and `exec` a file from a **Claude session scratchpad path** under
`/private/tmp/claude-501/...`. That path is session-scoped and will vanish.
Three committed scripts depend on an uncommitted temp file. This is the single
clearest "do not reproduce" artifact in the repo.

### Sizes, for the porting decision later
`.cache/` 292 MB / 19,907 pickles, untracked. `data/` 52 MB with **804 of 827
files tracked in git** — deliberate policy, stated in `.gitignore`: expensive
stores stay tracked, figures do not. We should decide our own policy
consciously rather than inherit theirs; 52 MB of binaries in git is a choice.

## 2026-08-29 ~13:25 — tools/ + tests/ sweep returned

### The one that matters most for our structure
`file_cache.py` keys its cache on the **hashed source of the defining module**.
The consequence is documented all over their repo as a hard constraint on where
code is allowed to live:
- `graph_convergence.py` docstring: the four cached wrappers must stay
  physically in that file and must not be "edited for cosmetic reasons";
- `figure_common.py`: a function could not be moved there for the same reason;
- `legacy_canonicalizers.py`: plain functions all hash to `md5("")`, so the
  cache cannot distinguish canonicalizers;
- `sector_t2.py` passes symmetry as block *data* specifically to work around it.
So the caching layer is **not separable from the physics layer** — it dictates
file placement. This is the single mechanism by which their structure got
frozen, and it is the thing our `PATTERN.md` most needs to not reproduce.
Promoted to the anti-patterns section.

### Naming hazard, promoted
`sector_t2.py` and `sector_kernels.py` share a prefix and are **unrelated
concepts**: `sector_t2` = quotient by the graph's automorphism group
`Stab(label)`; `sector_kernels` = the `(p,q)` representation sectors of the
k=2 commutant. Nothing warns you. Anyone skimming the module list will merge
them in their head.

### Duplication inventory (raw, for the record)
- `subdominant_eigenvalue` three times: `eight_notions.py:205` and
  `eight_notions_reference.py:495` are byte-identical bodies; `parity_t2.py:123`
  is a genuinely different ARPACK contract under the same name.
- `kernel_from_operators` / `haar_kernel_from_operators` each defined **twice in
  one file**, `eight_notions_reference.py` at `:289`/`:600` and `:314`/`:615`.
  Lines 289-325 are unreachable. A real defect: an editor patches the wrong one.
- `class ErrorOverflow(OverflowError)` copy-pasted with its docstring into
  `bipartite_t2.py:36`, `complete_graph_t2.py:46`, `sector_t2.py:43`, and
  `tests/test_route_guards.py:77-83` exists only to assert the three copies stay
  in sync. A test compensating for a missing base class.
- `stationary` in `spectral_t2.py:39` subsumed by `sector_kernels.py:390`, but
  the old one is still what `parity_t2` and `fast_filter` import.
- Parity-block restriction implemented twice with **opposite bit conventions**
  (`spectral_t2.parity_transfer_dense` LSB vs `parity_t2.parity_block` MSB).
- `perfect_matchings` in `eight_notions.py:73` and
  `eight_notions_reference.py:404`; a third generator in `fast_architectures.py`.
- Root-dir resolution computed three times against three env vars
  (`RCC_CACHE_DIR`, `RCC_MC_DIR`, `RCC_DATA_DIR`).

### Correction to my own prior guess
I had pencilled in `spectral_t2` vs `spectral_modes` and `sector_t2` vs
`sector_kernels` as probable supersession pairs when briefing the sweep. Both
guesses were **wrong**: the spectral pair is complementary by regime (dense
exact to N~14 vs ARPACK certified beyond), and the sector pair is the name
collision above. Recording the miss because it is the exact failure mode my
role exists to avoid — inferring structure from filenames.

### Dead weight, measured
`mps_t2.py` (934 lines, ARCHIVED and guarded) plus `tests/test_mps_t2.py`
(629 lines) = 1563 lines, ~18% of `tools/`+`tests/`, maintained for a route
whose own docstring says never to call it.
`curves.py` FROZEN since 2026-08-21 yet still imported by 10 plot scripts and
a test. `legacy_canonicalizers.py` "on the way out" but still backs every
figure. Note the pattern: **three separate deprecations, none completed**, and
only two of them enforced in code (`status.py` guards `error_histories` and
`mps_t2.run`); the rest are deprecated in prose only.

### Test harness verdict
`tests/conftest.py` is 4 lines of `sys.path` munging — no fixtures, no markers,
no seeding, no cache isolation, no slow-test gate. So the harness is generic
only in the sense that there is no harness. Every test file re-derives its own
`Q`, `THRESH`, label generators and dense reference builders. ~55% of test
lines are PCG-bound. `tests/test_reduced_notions.py` imports
`pm_ensemble.strong_designs_code.strong_pcg` — a file in the shared `tests/`
tree reaching into a family-specific package.

### Runtime budget check against our 120s cap
Their stated timings: default `pytest tests/` 420 tests in 53 s;
`test_strong_pcg.py` 22 s; `test_asymptotics.py` 30 s; exact chains to n=8192
in 26 s. All inside our cap. Two exceptions, both already opt-in behind env
vars: the tester SDP (`RCC_SLOW_SDP=1`, ~9 min) and a q=3 structural check
(`RCC_SLOW=1`, 55 s). Only the SDP breaks the cap, and it is a validation
oracle rather than anything on a production path — so the cap costs us nothing
here except that one certification, which we would inherit as a recorded result
rather than re-run.

## 2026-08-29 ~13:40 — filed family-scoped findings, per the updated tier rule

`_agents/README.md` gained a "the tier is a property of the file, not the
folder" section mid-task: family-scoped working notes belong in
`families/<f>/working_notes.md`, role-scoped ones stay here. Appended a signed
entry to `families/perfect_matching/working_notes.md` covering the PCG-specific
traps (the TRS/rank-collapse confusion, the dominant-label domain of validity,
the diagonal-collapse-is-family-specific point, the two-formulas discrepancy,
the `pcg_label_curve` breakage regime), the refuted approaches, and their
current closed form. Did **not** move anything out of this log — history here is
append-only and this log is the survey narrative, which is role-scoped by nature.
Some overlap between the two files is correct under the new rule; they are
scoped by different axes, not partitioned.

Also answered, in that entry and flagged ready-to-promote, the open TODO in
`families/perfect_matching/README.md` ("pin down the exact ensemble"): matching
drawn uniformly from all `(n-1)!!` perfect matchings of `K_n`, independent Haar
gates on `U(q^2)`, layers i.i.d. across depth. Left the README itself alone —
it is living tier and not mine to edit.

### Final state check
Source repo verified unmodified at end of task: HEAD still `67ab9b8`, still 15
dirty files (6 M + 9 ??), byte-identical status to the survey start. No script
from that repo was executed at any point.

## 2026-08-29 ~14:20 — Task A2a, theory import

Source repo re-verified untouched throughout: HEAD `67ab9b8`, 15 dirty files.
No script from it executed. Two read-only `Explore` sweeps used again.

### The catch that justified the whole pass
`theory/claude/additive_vs_measurable_2026-08-29.tex` — the file I was told was
"mostly shared" and should be reconciled — **carries three claims its own
successor document explicitly retracts**, with no pointer to the retraction:

1. the cross-sector magnitude "30-500x" (corrected to O(1), asymptoting
   1.79/2.79/3.31/5.12 at n=4,6,8,10);
2. its squeeze-crossover table (corrected to n=4 never, n=6 at T=3, n=8 at T=4);
3. its naming of the **star graph** as the likely same-sign-dominant case
   (refuted: mixed dominates for linear, circle, complete and star at every
   depth tested; the real witness is a constructed non-PCG ensemble).

`ideas/eight_notions_plan.md` §5 is the merge document — it takes five items
from the .tex and sends two corrections *back*, and the correction is the
content of the source repo's most recent commit. The .tex was never updated.
Importing it as-is would have propagated all three. Recorded in
`convergence_notions.tex` Remark `rem:disagreement` rather than silently fixed.

This is the §6.7 failure mode from A1 ("results that never flow back") biting
on the exact file I was pointed at. Worth noting that the anti-pattern list
earned its keep within one task of being written.

### Belkin paper — the appendix nobody would find
`app:psd_circuits` proves PSD (hence Hermitian) vectorization **architecture by
architecture**, and it is the real location of "the moment operator is
Hermitian". Two consequences neither of us had:
- **brickwork gets it only at ODD depths** — a live restriction on two of our
  seven family folders;
- **PB is proved too**, by a conditioning-on-the-middle-layer argument, despite
  its layers not being i.i.d. So "PB is the counterexample" is true of A2 and
  **false** of A1''.

Also: `eq:experimental_multerr_hermitian` is **not** a Hermiticity theorem — the
label refers to the quadratic form `v(a)^T H v(a)`. It is Theorem 1, the
dominant-label reduction. I nearly cited it as the TRS anchor; the label name is
actively misleading and I have said so in the summary.

### Distinction I introduced, flagged as mine
Reading the appendix forced apart two things both called "time-reversal
symmetry": **transposition invariance** (collapses 4^k orientation words to two
sectors; free when layers are i.i.d.) and **PSD vectorization** (licenses the
diagonal collapse; never free, proved per architecture). They are not equivalent
and neither implies the other. Written up as A0/A1/A1'' in
`convergence_reductions.tex`. **This split is my reading of the sources, not
something any source states.** Theo should check it — if it is wrong, several
downstream citations move.

### Erratum found by cross-reference, not by reading
Their `WORKING_NOTES.md` holds an erratum against `app:dalzell_bounds` of the
Belkin paper: two mis-transcriptions making the restated lower bound ~2x too
strong (2.71x at N=32). I had already drafted that appendix as a "sanity floor"
in the summary. Corrected before publishing. Neither the erratum nor its
"changes no conclusion" assessment has been independently checked by us.

### Dead end
Looked for a single upstream document defining "which sector dominates" as a
theorem. There isn't one; it is an empirical statement in three places with
different scopes, and a constructed counterexample. Left as an open question in
`convergence_notions.tex` §5 rather than forced into a relation.

### Open-problems staleness, quantified
Of the six open problems in `pcg_notes.tex` §8: **one fully closed** (spectrum
non-negativity — closed structurally by the review's Prop. A, still listed as
open), **one half closed** (kernel rank yes, degree/block distribution no —
and an upstream status line marks the whole thing "proved", which overstates
it), **one partially addressed**, **one no longer "untouched"**, two genuinely
open. Also: `pcg_notes.tex` and `findings.md` keep *different* open lists that
were never reconciled with each other, let alone with the review.

The sharpest consequence: `pcg_notes.tex`'s Prop. "spectral" is marked *proved*
and concludes complete monotonicity, which needs the non-negativity that the
same document lists as open — and two of its "rigorous" brackets rest on it.
Prop. A supplies the missing step but appears nowhere in that document. Recorded
in the family theory doc as Remark `rem:psd`.

### Judgement call recorded
`lam_* = 2/(q^2+1) + 1/N` vs `+ 1/(N-1)`: the two differ by `1/(N(N-1))`, which
is **exactly the order of the term the second form already discards**. As
asymptotic statements they are not in conflict at all — which is probably why
the discrepancy survived unremarked. They do differ at finite N, so code must
pick; recommended `1/(N-1)` on the strength of a measured O(N^-2) residual.
Did not resolve the secondary puzzle that the two documents also claim
different depth accuracies (0.006 vs 0.02 layers) — those may not be the same
quantity, and I did not chase it.

---

# A2e — targeted read of `theory/claude/eigenstructure_notes_2026-08-29.md` — 2026-08-29 ~17:15

Upstream state at read time: HEAD `91ae5a1`, 8 uncommitted files (was 8 at the
Manager's delta pass). New since that pass: nothing tracked. The file itself is
untracked, mtime 17:02; `pm_ensemble/strong_designs_code/claude/` (four new
scripts: `lam_series.py` 15:10, `exact_split.py` 14:58, `why_rank2.py` 14:47,
`rank_check.py` 14:35) is its reproduction bundle, also untracked. Hot region
last write 17:02, i.e. ~13 min before this read. **Still warm, not settled.**

## Raw: what the file contains, section by section

1. Restatement `[X]` of existing repo results in one table: mean map
   `F(v)=(v^2+q^2)/(q^2+1)`, Koenigs lineariser, label coordinate per sector,
   whole spectrum `{2^m mu^{j+m}}`, amplitude `A = N Lam(v)^2/(q^2-1)`, erf
   readout, boundary `Lam(q^2-d) ~ C d^{-alpha}` log-periodic.
2. `[V]` Richardson over N=128..2048: `lam_1 = 2/(q^2+1) + 1/N + a2/N^2 + ...`,
   a1=1 to 1e-6, **a2 = 1.5238(1) NEW**, a3 = 8.4(4) poorly determined.
   `32/21 = 1.523810` inside the bar; `pi/6+1` excluded at ~2e-4. Neither
   claimed. Exact 40-digit `lam_1` at n=16,32,64,96 tabulated.
   Precision note: `lam_1` is well conditioned (in-block neighbours 0.19 vs
   0.42), float64 gives 1e-14, checked to 1.4e-14 at n=96.
3. `[E]` Exact rational size chain at q=2 (mu=1/5, r=1/10, matching law a ratio
   of double factorials; matches float kernel to 5e-15). Mixed block spectrum =
   union of same-sign chain's two parity-block spectra (5e-16 at n=16,
   2.5e-14 at n=32). Gap table `lam_1 - lam_2`: 1.48e-2 (n=16) down to
   8.66e-24 (n=96); `gap*q^n` grows ~N^3.3 (fit to six points, not derived).
   **Explicit correction of `rank_truncation.py` and
   `pcg_asymptotics_2026-08-29.md`'s "doubly degenerate".**
4. `[V]` Koenigs profile vs exact eigenvector, `1-|cos|` from 2.83e-3 (n=32) to
   8.09e-5 (n=2048); `N(1-|cos|)` drifts 0.090 -> 0.166, so `~0.16/N`, slightly
   slower than 1/N. Incidental bug note: `rank_truncation.eigenvector_vs_koenigs`
   emits divide-by-zero at large N where pi underflows in the function gauge;
   harmless, masked, noisy.
5. `[V]` (a) depth error at eps=1e-2: rank 1 = +1.99/+11.51/+22.31/+33.41
   layers at n=16/32/48/64; rank 2 = -0.01 flat; rank 3 = +3.9e5 relative at
   n=64. Rule: truncate by pairs, never inside one.
   (b) perturbation 1e-13: gap vs gap-to-rest (0.13..0.23), `u_1` rotation
   0 -> 3.0e-2, `||dP_top2||` ~1e-13 flat. Davis-Kahan reading.
   (c) log depth does not fix it: `1-(lam_2/lam_1)^T` at T_design ~ 2.6 ln n
   is 0.376 (n=16) -> 4.22e-22 (n=96); T needed for factor 2 is 3.29e22 at n=96.
6. `[O]` Same-sign sector: formula complete, rank 1 good to 0.05 layers.
   Mixed sector: amplitude open. Fluid closure off ~10x; top mode alone off
   1e26. Cancellation table at T=14: 4.8 (n=16) -> 1.2e13 (n=64).
   **Suggested reframing:** target `lam^T * ||P w_0||_1` with `P` the
   2-dim spectral projector, computed by projection not by differencing two
   large amplitudes. **Not attempted.**
7. Suggested writeup shape, 6 items; items 1,2,3,5 writable now, item 4 is the
   research step.

## Dead end / non-finding

Tried to verify a2 myself from `shared/kernels.py`. Cannot: the lumped **size
chain** is not ported (it lives in upstream `fastchains.py`), and `kernels.py`
carries only the per-edge/per-site layer objects and the full-label transfer.
Verifying a2 in-repo is blocked on the stage-2/A2d port. Not chased further.

## The residual-coefficient contradiction (found while checking supersession)

Three upstream statements about the SAME quantity — the `O(N^-2)` residual left
after subtracting `2mu + 1/(N-1)` at q=2:

| source | value |
|---|---|
| `pm_ensemble/pcg_notes.tex` L662-663 (Remark "Which 1/N to use") | **+0.53** |
| `strong_designs_code/pcg_asymptotics_2026-08-29.md` L52 M1(b) | **1.57** at n=64, **1.37** at n=256 |
| new eigenstructure note §2 (a2 = 1.5238, so residual = a2 - 1) | **0.524** |

The new note and `pcg_notes.tex` agree to two digits. `pcg_asymptotics`'s
1.57/1.37 is ~3x larger and *decreasing* in n, which no `c/N^2` residual does.
1.57 and 1.37 are, however, close to a2 itself (1.524) with an a3/N correction
(1.655 at n=64, 1.557 at n=256) — consistent with `pcg_asymptotics` having
subtracted `1/N` and labelled it `1/(N-1)`, or with a mislabelled column.
Not resolved here; recorded as a discrepancy, since the number was imported.

**Where it landed in our repo:** `families/perfect_matching/theory.tex` L217
cites the 1.57/1.37 pair as the measured evidence for choosing `1/(N-1)`.
That is the weaker of the two available sources and appears to be the wrong
one. The *conclusion* (use `1/(N-1)` for `lam_*` at finite N) is unaffected —
`pcg_notes` reaches it from +0.53 vs a drifting alternative, and the new note
independently confirms `1/(N-1)` absorbs 1 of a2's 1.524.

## Supersession check, per T9a item

| T9a as written | status after this note |
|---|---|
| item 1 — elevated local decay rate, descending at `T = Theta(N)`, mechanism is a near-degenerate pair with splitting eps | **stands**; eps is now quantified as `q^{-N} * poly` |
| item 2 — "rank two is a dead end as a route to a formula" | **reframed, half-retracted**. Dead end *as two separately-computed amplitudes*; §6 proposes the projector route explicitly to escape the cancellation. Still `[O]`. |
| item 3 — `L^2` closeness of eigenvectors is not evidence the amplitude is right; Davis-Kahan structurally unable to reach `A(0)` | **stands and is sharpened** — §5(b) uses Davis-Kahan constructively to show *which* object it can reach (the cluster projector) and which it cannot (an individual vector). |
| the word "degenerate" everywhere | **retracted.** Simple at every finite n. |

## What is NOT in the note (so nobody assumes it is)

- Nothing about `kappa = 20.1`.
- Nothing about the other seven convergence notions; it is scoped to the
  depth formula for strong additive/measurable error.
- Nothing about other circuit families. Every number is PM at q=2.
- No proof of the `q^{-N}` gap law — mechanism is `[O]`, fit to six points.
- The 40-digit values are for `lam_1` only, not for eigenvectors or amplitudes.

## Environment survey (for the interpreter question)

`conda env list` on this machine: base `/opt/miniconda3` plus six envs, and a
separate miniforge3 base in `~`. Measured:

| interpreter | python | numpy | pytest |
|---|---|---|---|
| `/usr/bin/python3` | system | **none** | none |
| `~/miniforge3/bin/python` | 3.12.11 | **none** | none |
| `/opt/miniconda3/bin/python` | 3.12.6 | 2.3.0 | **none** |
| `/opt/miniconda3/envs/a-spyder-env` | 3.13.7 | 2.2.6 | none |
| `/opt/miniconda3/envs/pennylane-env` | 3.12.10 | 1.26.4 | none |
| `/opt/miniconda3/envs/pg-env` | 3.13.1 | 2.2.2 | none |
| `/opt/miniconda3/envs/pgm-env` | 3.11.11 | 1.26.4 | none |
| `/opt/miniconda3/envs/qaravan-env` | 3.12.9 | **2.1.3** | **8.4.1** |
| `/opt/miniconda3/envs/test-env` | 3.12.2 | 1.26.4 | none |

`qaravan-env` is the *only* interpreter on the machine with both numpy >= 2.0
(needed for `np.bitwise_count` in `shared/kernels.py`) and pytest. It also has
scipy 1.15.2, mpmath 1.3.0, sympy 1.14.0, matplotlib 3.10.1 — mpmath and sympy
matter because the upstream 40-digit / exact-rational results we may port
depend on them.

No `uv`, no `poetry`, no `pyenv` on this machine. conda is the only environment
manager present. The source repo pins nothing — no `requirements.txt`, no
`environment.yml`, no `pyproject.toml`.

---

# A2f + T7 — the wrong supporting number in the family theory doc — 2026-08-29 ~17:35

Replaced `families/perfect_matching/theory.tex` L198-223. The subsection is no
longer titled "a recorded discrepancy"; it is settled and the Open-questions
section records the closure.

What went in, and where each number came from:
- `+0.53, -0.25, -0.69` at q=2,3,5 — `pm_ensemble/pcg_notes.tex` L662-663,
  Remark "Which 1/N to use". **The residual coefficient is q-dependent**, which
  the old text did not say; it said only that the `1/(N-1)` term is
  q-independent (true, and kept). So `0.524` must not be carried to q != 2.
- `a2 = 1.5238(1)` — the new eigenstructure note, Richardson over N=128..2048.
  `1/(N-1) = 1/N + 1/N^2 + O(N^-3)` absorbs exactly 1 of it, leaving 0.524.
  Two digits' agreement with +0.53 from a different computation is the point.
- The discarded `1.57/1.37` pair keeps a named home in the doc as a correction
  paragraph rather than vanishing, so nobody re-imports it from upstream.

T7 verified directly against the source rather than taken on trust:
`pcg_notes.tex` L653-670 states both figures and their cause. Two corrections
to how T7 was written in `TASKS.md`:
1. The figure is **0.018 vs 0.006**, and `pcg_notes.tex`'s own abstract (L42)
   says "0.02" for the same number — the abstract rounds. Our doc had inherited
   the rounded form, so "0.006 vs 0.02" and "0.006 vs 0.018" are the same
   disagreement stated twice.
2. **Both figures belong to the multiplicative error curve**
   `eps(t) = exp(gamma N lam^t) - 1`, not to the erf readout our
   `eq:closedform` states for the strong measurable error. Our doc had them in
   a subsection that reads as if they qualified `eq:closedform`. I gave the
   depth formula its own equation number (`eq:depthpcg`) and said explicitly
   that neither figure transfers to the erf form. This was not in the task
   description and would have been an easy thing to propagate.

Also added a paragraph to that subsection for whoever does A2d: upstream
`koenigs.py` L74-78 says in as many words that *the amplitudes below `lam_star`
are calibrated against the `1/(N-1)` choice*. So refining `lam_*` with the new
`a2/N^2` term decalibrates `gamma(q)` and `kappa(q)`; refine-and-refit is one
change, not two. Recorded in the family theory doc rather than only here,
because that is where the porter will be looking.

# A2b stage 2 — the port — 2026-08-29 ~17:40

## Volatility re-check before touching anything
Upstream HEAD `91ae5a1` (moved from `67ab9b8` at A1 — three commits landed).
9 dirty files. **Nothing anywhere in the repo has been written since 17:02**,
and the only writes in the preceding three hours are the eigenstructure note
and its four reproduction scripts. The hot region's last *code* write is 15:10.
None of the three files I ported from has moved today after 12:40
(`tools/eight_notions.py` 12:13, `tools/fast_architectures.py` untouched,
`koenigs.py` 12:40). Verified unmodified at the end: same HEAD, same 9 files.

## What landed
`shared/numerics.py`, `shared/notions.py`, `shared/registry.py`, plus
`tests/test_numerics.py` (11), `tests/test_notions.py` (22),
`tests/test_registry.py` (14). Full suite 76 tests, 17.8 s, inside the cap.
Run under `/opt/miniconda3/envs/qaravan-env/bin/python` — the borrowed
interpreter; `environment.yml` now proposes the replacement.

## Decisions taken during the port, with reasons

**`log_matmul` gained a working fallback.** Upstream raises and its message
says "the caller can fall back to the exact loop" — a loop that exists nowhere.
I wrote `log_matmul_exact` in the same module: it is both the fallback and the
oracle the fast route is tested against, which is worth more than either alone.
`fallback=True` is opt-in because taking it silently is a 50x slowdown, i.e. a
120s-cap problem that would present as a mystery.

**`log_matmul` refuses float32.** Upstream carries the measurement (0.25
relative at N=20, threshold crossing moved by 20 layers) in a *test file* that
the function never sees. A hazard documented somewhere the code cannot reach it
is documented nowhere. Now a `TypeError` at the door.

**Deliberately left behind: `_log_double_factorial`.** It sits five lines above
`_log_matmul` upstream and is the log of `(n-1)!!` — the count of perfect
matchings. That is PM combinatorics wearing a numerics costume. Sharing a file
upstream is not evidence of a shared concern; this is the clearest small
instance of that in the whole port.

**`notions.py` never builds a kernel.** This is the actual surgery. Upstream's
entry points are `notions_curve(n, q, layers, depths)` — they take a family
description and construct kernels internally, which is *how* a hard-coded menu
of six architectures ended up inside the module defining what a notion is. Ours
take `K` and `H`. The consequence is that the module is not runnable end to end
on its own; kernel construction is `solvers.py`'s job and is not yet written.
I judged that the right trade: an incomplete layering is recoverable, a
contaminated one is what this project exists to avoid.

**The support mask is a tolerance, not `> 0`.** Upstream `row_functionals` uses
`H > 0`; a *test file* elsewhere records that a bare positivity mask
manufactured `eps_r = 1.078` where the truth is exactly 0. Two upstream files
disagree and the newer one is the test. `tests/test_notions.py` pins it at the
exact case: n=2 one layer IS an exact 2-design, in both sectors, to 1e-15.
Caveat written into the constant: the tolerance is only sound on the dense 2^n
route, because the mixed stationary measure spans e^{-177} at n=128.

**Two new assert-oracles**, both against the recurring Haar-reference class
(three instances on record): `assert_haar_reference` (rows stochastic; the
mixed all-ones row is `delta`, not the stationary measure) and
`assert_no_leakage_off_support` (mass where the reference has none is an
infinite relative error the mask would report as zero — harmless *by structure*
in the same-sign sector, and asserting it is how that stays true when a family
with block-mixing layers arrives).

**`subdominant_modulus` offers no `dominant_eigenvector`, on purpose.** Per the
T9a retraction the shared primitive is the dominant *eigenspace*. The name says
"modulus" and the docstring says where the projector machinery goes
(`solvers.py`/`koenigs.py`) and why an individual mode is the ill-conditioned
object. Shaping this now cost one docstring; retrofitting it would have cost
every caller.

**`registry.ACTIVE` is empty.** The grid declares seven cells; none has a
Python module, so claiming one is active would convert a missing file into a
mid-sweep failure. `load()` on a declared cell raises `FamilyNotImplemented`
with the activation instructions in the message.

## Findings made while testing, not before

**The `b -> ~b` tie is a property of site-covering layers, not of the sector.**
Upstream says "PCG's same-sign row TVD is EXACTLY degenerate under `b -> ~b`".
Measured here at n=4, q=2 and q=3 with the **edge-averaged** complete-graph
layer: the same-sign argmax is label 15 with tie count **1** — no degeneracy.
The mixed sector does tie (count 4). This corroborates the A1 finding that the
`h <-> N-h` tie comes from the rank collapse `F K_M = K_M`, which needs a
site-covering layer, and is *not* time-reversal symmetry and *not* generic. It
is the first time we have measured the difference rather than read about it.
Consequence for the test suite: a tie test written against PM would not have
transferred to another family, and one written against the sector structure
would have been wrong.

**The two sectors share a spectrum, measured.** Same-sign and mixed subdominant
moduli agree to 1e-10 at n=4 for the edge-averaged complete graph
(0.753729140269278 in both). Upstream states this for PM via
`fastchains.assert_shared_spectrum`; it holds off-family too. Pinned as a test.

**Both sectors have eigenvalue 1 with multiplicity >= 2.** Measured at n=2:
moduli `[1, 1, ~0, 0]` in both. So "sort and take the second" returns 1 — a
chain that reads as never converging. Upstream drops everything within `tol` of
1 for exactly this reason; now pinned by a test that first asserts the premise.

## Dead ends / things that cost time
- Two of my first three constructed counterexamples for the `log_matmul` guard
  were wrong, and the reason is informative: **balancing is effective enough
  that tripping the guard with a natural matrix is hard.** A cell is only lost
  when the two factors peak at different `j` *for that cell* while the balance
  is set globally. The surviving construction is a 2x2 anti-diagonal pair. The
  default guard correctly declines to raise on it (the lost cell is 707 nats
  below its row max, i.e. genuinely discardable), so the raise path is
  exercised by widening the band. Written into the test docstring, since
  "this test looks like it is testing the wrong thing" is the natural reaction.
- Considered writing `families/perfect_matching/ensemble.py` so the registry
  would have a live cell. Did not: it is family code, I1 is the Implementer's,
  and a registry that is honestly inert is better than one that is live because
  the Archivist pre-empted the Implementer. Surfaced to the Manager instead.

## UNCLEAR — left alone
- Whether `logsumexp` belongs in `numerics.py` at all or should come from
  scipy. I wrote a numpy one to keep the inner loop dependency-free and to
  handle the all-`-inf` slice in one place; scipy's handles that too. This is a
  taste call and I do not have a reason strong enough to defend it. Cheap to
  reverse.
- Whether `log_matpow`'s refusal to do binary exponentiation is right in
  general. It is right for every caller we have (depth curves need every
  intermediate), and wrong for a caller that wants only a large-`T` endpoint.
  No such caller exists yet.

## Mid-task course correction from the Manager: audit F3 + two more

Arrived after `registry.py` had landed and before the report. Three items.

### F3 — the layer rule. Fixed in shared code, not just in the registry.

Adam's finding: `apply_row_transfer` implements `edge_averaged` only, while
`registry.py` declares three rules. What I did, in order:

1. `shared/kernels.py` gained **`apply_layer(S, gatesets, q, sector, probs)`**
   — a MIXTURE of gate sets, each gate set a PRODUCT over disjoint edges. That
   is the general form and it expresses all three rules. Adam's own suggested
   shape; I took it over the alternative (rename the argument) because the
   general applier is ~30 lines and the alternative leaves two of three rules
   unimplemented.
2. `apply_row_transfer` is now a thin wrapper that **raises on a matching**:
   more than one edge, pairwise disjoint. `[(0,1),(2,3)]` is a plausible
   argument for either reading and the wrong reading is silent, so the
   ambiguous case is refused and the caller says which it means. A single edge
   still passes — the n=2 exact-2-design oracle depends on that.
3. `registry.py` gained `LAYER_RULE_APPLIERS` (rule -> applier, `None` for
   `alternating_disjoint`), `applier_for(rule)` which **raises rather than
   falling back**, and a required `LAYER_RULE` attribute on every family module
   which `load()` checks **against the cell's own coordinate**. So a family
   cannot silently receive the wrong rule, and the module and the grid cannot
   disagree.

**Adam's numbers reproduce exactly.** PM additive error at n=4, q=2, from
`apply_layer` over the three matchings of K4:

| T | same-sign | mixed |
|---|---|---|
| 2 | 3.603712e-01 | 8.103529e-01 |
| 4 | 1.076949e-01 | 2.421695e-01 |
| 6 | 3.218404e-02 | 7.237100e-02 |

All seven digits, both sectors, against numbers he computed with an independent
implementation before `apply_layer` existed. `||dK||_max` reproduces as 0.81
(same) and 0.40 (mixed). Pinned in `tests/test_layer_rules.py`, including the
negative test that the WRONG operator passes every structural oracle (stochastic
to 1e-12, non-negative, same Haar limit to 1e-9 at depth 200).

**One correction to Adam's write-up.** He wrote "including, presumably,
`assert_reversible` — the one you added". It was not fooled: `assert_reversible`
takes `(q, sector, parity)` and checks detailed balance on the **one-edge**
kernel. It never sees a layer. The true statement is worse than his: **no oracle
existed at the layer level at all**, which is why nothing fired. That gap is
what `apply_layer`'s disjointness check and the matching guard now close.

### The witness ensemble — ported

`tests/witness.py` + `tests/test_witness.py`, from upstream
`strong_designs_code/verify_identities.py`.

Placement decision, and it is a real one: **`tests/`, not `families/`, and not
in the registry.** It is not an architecture. Putting a counterexample in the
registry would make every "sweep over all families" quietly include a thing
designed to violate the identities the sweep assumes. `CONVENTIONS.md` §6 tier 3
puts it under testing, so that is where it went.

The payoff is larger than the counterexample itself, because the file reaches
the moment channel by a route with **no Weingarten calculus in it** — the twirls
are rebuilt from invariant theory. So it can check `shared/kernels.py` rather
than merely agree with it:

- **`haar_kernel` is now independently confirmed at n=2, both sectors, to
  1e-16.** Including the two things that have been wrong three times between
  them: the mixed all-ones row being `delta` and not the stationary measure, and
  the same-sign sector having one reference per parity block rather than one
  overall. This is the first genuinely independent check of the Haar reference
  in this repo.
- the diagonal collapse **holds** same-sign at T=1,2,3 and **fails** mixed at
  odd T (pair/diagonal > 4x), and **happens to hold at even T** — that last one
  pinned too, because checking only at even depth is how the counterexample
  becomes invisible.
- `shared/notions.py` reads the off-diagonal maximum on it. That is the negative
  test for the decision that `relative_*` maximises over pairs.

Cost: 30 tests, 1.9 s. Upstream ran 60 random entangled inputs per (sector,
depth) in a standalone script; I measured the cost (256x256 eigendecomposition,
not the 4096x4096 I first wrote in the docstring) and kept 20 in the default
suite rather than hiding it behind the `slow` marker. A job that fits the cap
should not be marked slow.

### Adam's Class-2 gauge check — half unblocked

`shared/numerics.py` gained **`symmetrise_reversible(K)`** = `sqrt(K_ij K_ji)`,
which is item 5 of my own docstring sweep and the constructive counterpart to
the conditioning story in `theory/numerics.tex`. It builds the symmetrised gauge
**without ever forming `pi`** — the point being that `pi` spans `e^{-177}` at
n=128, so `sqrt(pi_i/pi_j)` multiplies each entry's absolute error by up to
1e38, while a geometric mean of two probabilities cannot blow up. Verified on a
real PM layer at n=4: spectrum agrees with `eig` on the raw kernel to 9e-16 in
both sectors. It **checks reversibility** rather than assuming it, because the
geometric mean of a one-way transition is still symmetric and is then similar to
nothing.

Also added `assert_reconstructed_row` — Adam's proposed positive companion,
checks (1) and (2). **Marked unvalidated in its own docstring**, because the
object the noise happens on (a lumped size chain reaching n ~ 200) still does
not exist here. His check (3) is deliberately absent: it needs the lumped
multiplicities, which are family data.

**So Adam is half unblocked and should know which half.** The shared numerics
are there; the chain is not, and it is family code — upstream `fastchains.py`,
still to be ported. Nothing in `shared/` will produce the noise this check is
for.

---

# A3 — fixing C5's F13–F17 in `shared/` — 2026-08-29 ~18:45

Raw record. Curated conclusions are in the docstrings of `shared/notions.py`
and `shared/numerics.py`, which are living documents; carryover for a future
spawn of me is in `notes.md`.

## Every counterexample was rebuilt and every one reproduced Adam's numbers

None of his scripts are in the repo — only the numbers in
`families/perfect_matching/auditor_suggestions.md`. I rebuilt each from the
description and compared before writing any fix, so that the tests pin measured
behaviour rather than quoted behaviour.

| finding | his number | mine |
|---|---|---|
| F13 parity-0 broadcast, `eps_a` at T=2,4,8,16 | `2.000000` flat | `2.000000` flat |
| F13 true `eps_a` same depths | .921/.525/.169/.0176 (PM) | .810/.242/.0216/1.7e-4 (complete) |
| F14 unit eigenvalues, single-edge layer, n=3/4 | 4 / 8 | 4 / 8 |
| F14 `subdominant_modulus` there | `1.11e-16` | `1.11e-16` |
| F16 Kolmogorov 0->1->2->0 | .0360 / .0040 | .0360 / .0040 |
| F16 `eig sqrt(K.K^T)` | .89282, -.49282, 0, 0 | identical |
| F17 rel. err at h=0, N=60/200/300/400 | 1.05e-12 / 3.00e-4 / 1.20e2 / 3.44e17 | 9.0e-13 / 1.17e-4 / 1.24e4 / 3.29e16 |
| F17 `2eps||u||/|u_0|`, N=60/120/200 | 2.49e-12 / 1.39e-8 / 1.39e-3 | identical to 4 digits |
| F17 propagated row through the gauge | `5.6e-17` | `5.55e-17`, every N |

The F13 depth curve differs because he used PM layers and my test uses the
edge-averaged complete graph (no family module needed). The flatness — which is
the finding — is identical.

## The one place my numbers do NOT reproduce his, and it is a finding

F17's last two rows. He built `log C(N,h)` with `scipy.special.gammaln`; I used
`math.lgamma` to keep `tests/` off scipy. A last-ulp difference, and past the
crossover **both the measured error and the bound move by orders of magnitude**
(bound `2.2e2 -> 2.2e1` at N=300, `7.4 -> 2.4e1` at N=400). Below the crossover
the bound agrees to four digits.

That is the sharper form of his own "a gate is not an estimate": where `u_i` is
signal the bound is reproducible to every digit, and where `u_i` is noise
**nothing about it is, including the bound**. So the tests assert properties —
above all `bound <= rtol => err <= rtol`, swept over five tolerances at five
sizes — and record his values as documentation rather than as assertions.

## F13: a third rank-1 stand-in, sharper than the two he names

His F13 counterexample (parity-0 measure broadcast) passes
`assert_haar_reference` but is caught by `assert_no_leakage_off_support` when
run through the whole collector, because odd-parity rows carry mass where that
reference has none. So the *module* was not fully blind to it.

The **trace measure** `mu(a) ~ Tr Pi_a` broadcast over every row is not caught
by anything. It is rank 1, has full support, is row-stochastic, and pins
`eps_a` at `1.0625` at every depth — which is the number in his own C1 notes
for this incident. Measured at n=4, q=2: the entire collector passes it. Both
are now in `tests/test_notions.py::test_haar_structure_refuses_a_rank_one_stand_in`.

## Two guards I did NOT write, because they could not have fired

Applying F17's fifth shape to my own fix.

1. **Support-disjointness of the two same-sign Haar rows.** I wrote it, then
   removed it: if `r0` gave mass to a row carrying `r1`, then `r0 @ H` mixes
   the two and the idempotence clause has already failed. Implied, so a clause
   for it is dead code that reads as a check.
2. **A rank check by `svd`**, which is what he suggested. Replaced by "exactly
   two distinct rows", which is the same statement, exact rather than
   threshold-based, `O(4^n)` instead of `O(8^n)`, and needs no size guard.
   Two DISTINCT probability vectors are automatically independent, so the
   distinct-row count IS the rank.

Every remaining clause is demonstrated firing in `tests/test_notions.py`,
including the parity-split one, which needed a purpose-built rank-2 idempotent
that splits the labels by low/high half instead of by parity.

## The counterexample that cannot fail, now pinned as a positive fact

Adam's methodological finding — a non-reversible birth--death chain proves
nothing — has an exact reason my implementation makes visible: **a tridiagonal
support graph is a tree, a tree carries no cycle, so `log(K_ij/K_ji)` is a
potential difference automatically.** Every birth--death chain is reversible,
whatever its rates. `test_the_cyclic_bias_chain_is_genuinely_non_reversible`
pins both halves — the cyclic chain at >2 nats residual, a lopsided
birth--death chain at <1e-14 — so nobody rebuilds the useless counterexample.

## Tolerance separation for the F16 gate, measured rather than chosen

`rev_tol = 1e-9` nats. The residual accumulates along the spanning path, so it
grows like `N*eps`: 3.6e-15 at N=60, 2.8e-14 at N=400 on the surrogate, and
~1e-16 on the PM layer kernels at n=4. A real violation is 2.2 nats. That is
fourteen orders of separation, so the default is not fitted.

## What broke, and what it says

Only the callers of the four changed signatures. `families/perfect_matching/phase0.py`
lines 151 and 153 now raise on `sector_collapse_licensed` — by design, and not
mine to fix. It is not exercised by the suite, so this will surface when Iggy
re-runs Phase 0 rather than as a red test. Reported to the Manager.

## Suite cost, and a pre-existing hazard that is not mine

188 passed, 2 skipped, **24.1 s** on a quiet machine. Re-run under load average
212 (three other sessions live): 138 s, of which **94 s is one pre-existing
test** — `test_kernels.py::test_inter_layer_local_invariance_holds[3]`, two
6561x6561 matmuls at q=3. Unchanged by me and not in my brief; surfaced to the
Manager as a Speed Auditor item. Worth recording that the 120s cap is a
function of what else is running, not only of the script.

## F20 and the slow marker — added after the Manager's mid-pass routing

**F20.** `arg_relative_*` now routes through `best_row(pair[s], all_rows)` and
emits `ties_relative_*`; `_winning_sector` replaces the two bare `>` and
returns `'tie'` within `TIE_TOL`. Both halves are demonstrated: the tie case
uses n=2 with one Haar gate, where the ensemble is an exact 2-design so both
sectors are exactly 0 and neither dominates — a bare `>` reported `'same'`
there, which reads as a claim about the physics. The test also asserts the
output shape (`arg_*` implies `ties_*`) so a future diagnostic cannot skip it.

**`test_inter_layer_local_invariance_holds[3]` marked slow.**
`@pytest.mark.parametrize('q', [2, pytest.param(3, marks=pytest.mark.slow)])`
shadows the `q` fixture, so q=2 stays in the default path and only q=3 needs
`--runslow`. Verified both ways: 1 passed / 1 skipped by default (2.8 s),
2 passed with `--runslow` (56 s under load).

**Load multiplier measured, since it is the useful half of the observation.**
The same test was 94 s at load average 212 and is ~2 s on a quiet machine —
roughly 40x. The full suite was 24.1 s quiet and 177 s at load 95. So a cap
breach measured under contention is not evidence about the code, and `uptime`
should be read before concluding otherwise.

**Final state: 191 passed, 3 skipped.** 115 s at load average 74; ~23 s
expected quiet (the same suite ran 24.1 s quiet before the slow marker removed
its largest default item).

---

## A4 — promote `cap.py` -> `shared/budget.py` — 2026-08-29 ~22:30

Landed `shared/budget.py` + `tests/test_budget.py`. Suite 201 passed / 4
skipped / 9.7 s (was 191/3). `--runslow` on the new file: 11 passed, 5.1 s.

**API is byte-compatible with `families/perfect_matching/cap.py`.** Same names,
same defaults: `CAP_SECONDS=120`, `MARGIN_SECONDS=5`, `TOLERANCE_FACTOR=4`,
`NOISE_SECONDS=1`, `CapExceeded`, `hard_cap`, `remaining`, `predict`, `check`.
All six PM call sites use `hard_cap()` with no argument, so the shim below is
exact:

    from shared.budget import *              # noqa: F401,F403 -- promoted

**Four deliberate changes on the way in**, all reasoned in the docstring:
1. `predict_bytes` / `dense_bytes` / `memory_ceiling` — NEW. The gap the time
   cap structurally cannot cover, and the one the path family needs.
   `MEMORY_FRACTION = 1/3` of measured physical RAM (`os.sysconf` gives 24.0 GiB
   here, so 8.0 GiB) — the one number in the module I chose rather than
   inherited; surfaced to the Manager.
2. `clear_cap` / `capped` — an armed `setitimer` outliving its caller fires
   inside unrelated code. Harmless in a one-shot script; not in a test suite,
   which is exactly what the promotion exposes it to.
3. `hard_cap(seconds > 120)` raises `ValueError`. Shared code is not where a
   family quietly raises the project cap.
4. The 5 s margin is not subtracted below `2*MARGIN`. `hard_cap(0.3)` under the
   old rule armed at `-4.7 s` — i.e. never. Found writing the test.

**Measured the stated limitation rather than repeating it.** `6000x6000` GEMM
under a `0.20 s` cap: **overshoot 3.34 s, factor 17**. Pinned as a passing
`@pytest.mark.slow` test. This is the number that says a dense-route cap is
decorative.

**Not done, and not mine:** `families/perfect_matching/cap.py` is still a live
second copy — duplicate infrastructure, `CONVENTIONS` §9. Iggy's folder.

## A5 — targeted upstream sweep: profiling, speed, bandwidth — 2026-08-29 ~23:00

Deliverable: `_agents/speed-auditor/upstream-performance-record.md` (working
tier, for Sammy; promotion target is our empty root `OPTIMIZATIONS.md`, which
is his file). Source at HEAD `91ae5a1`, read-only, nothing copied.

Files swept: `OPTIMIZATIONS.md` (955 lines, all of it), `TODO.md` items 8-11,
`WORKING_NOTES.md` §§ "Full orbit search", "Two performance changes", "MPS
profiling", "per-graph time budget"; docstrings of `tools/curves.py`,
`tools/eight_notions.py`, `tools/eight_notions_reference.py`,
`tools/sector_kernels.py`, `tools/multiplicative_errors_t2.py`,
`tools/parity_t2.py`, `tools/mps_t2.py`, `tools/fast_architectures.py`,
`pm_ensemble/strong_designs_code/strong_pcg/{reduced_notions,fastchains}.py`.

**The docstring sweep out-yielded OPTIMIZATIONS.md again.** The single most
load-bearing number for SP1 is a comment on a constant
(`eight_notions.MAX_N = 12`), and the cost model that corroborates n=14 is a
docstring in `curves.py` — neither appears in the 955-line optimizations
document. Third time this pattern has held.

**Arithmetic checked, not quoted.** Two of their stated ceilings do not
reproduce from their own stated formulas:
- `eight_notions.MAX_N = 12` says "two 2^n x 2^n f64 arrays = 2 GB at n=12,
  8 GB at n=13". Actual: 0.25 GB and 1.00 GB. **8x conservative**; their
  numbers are one array at n=14/n=15. Their cap should have been n=13-14.
- Their `spectral_seconds` predicts 600 s at n=14 where Sammy measures 4.5 s.
  130x. Almost certainly a build-vs-solve comparison, not a speedup.
The 2.5 GB figure is 1.25x one dense 2^14 f64 array (2.00 GB) and 0.4x three
(6.00 GB), which is the arithmetic that decides which.

Dead end worth recording: I looked for a bandwidth *benchmark* upstream and
there is none. The 10 GB/s figure in §5.2 is inferred from a single profile
line (343 us on a 2 MB array), not measured with a tool. Quoted as such.

Left UNCLEAR deliberately: whether their `spectral_history` object (2^n per
parity block) is the same object as our exact kernel. If ours is 4^n every
size in §1 shifts and the corroboration evaporates. One `assert K.shape`
settles it and it is Sammy's to run, not mine to guess.

# A6 — brickwork search — 2026-08-30, raw record

Upstream baseline: HEAD `91ae5a1`, dirty paths all under
`pm_ensemble/strong_designs_code/`, `ideas/`, `theory/claude/` — none brickwork.
Interpreter `/opt/miniconda3/envs/rqc-t2/bin/python`. Cap 600s tonight.
`uptime` load 1.7 -> 10.0 across the measurement runs (noted per §3 of the
curated file; the two heaviest rows were taken at the low end).

## Search path, in order (including the dead ends)

1. `grep -ril brickwork` over `*.py|*.md|*.tex|*.json` -> 16 files.
2. `tools/fast_architectures.py` — read first because the brief named PB as the
   lead. Confirmed PB/PBFE correlate layers. **Not a dead end after all**: its
   `_ring_half_layer` / `_ring_mpo_tensors` are plain-brickwork primitives.
3. `tools/eight_notions.py` — the hit. `brickwork_layers`, `notions_curve`.
4. `tests/test_eight_notions.py:133` — the pinning test the brief quoted.
5. Hunt for the 50-qubit figure: `grep brickwork_nscaling` -> only prose.
   `FIG_REPRODUCTION_STATUS.md` "not attempted yet"; `WORKING_NOTES.md`
   "does not exist in this repo at all".
   `git ls-tree -r 30b46f7 | grep -i 'brick|tensor|tn_'` -> EMPTY.
   `find data -iname '*brick*'` -> empty. `ls plots*/figures | grep brick` ->
   empty. Conclusion: gone, pre-dating version control.
6. `theory/belkin_2designs.tex` L413-475 — the entangled-boundaries label and
   the closed-form alpha/beta. This is where "one label, not a max" came from.
7. `grep -il 'mps|matrix product|bond dimension'` -> `tools/mps_t2.py`,
   `ideas/mps_shared_background.md`. Read both.
8. `tools/figure_common.py:73` FIGURE_MAX_N — no brickwork key. Recorded.
9. `grep 'class ErrorOverflow'` -> bipartite/sector/complete_graph only.

## Dead ends / things checked that produced nothing
- `plots/fig_fast_anticoncentration.py`, `plots/fig_complete_extended.py` —
  match `brickwork` only in prose comments about the paper.
- `pm_ensemble/*`, `ideas/prompt_tester_reduction.md` — brickwork mentioned as
  contrast only.
- `mps_t2` has NO mixed-sector object (`grep sector` -> 3 hits, all about
  Hamming *parity* inside the same sector). Its "parity" is not our sector.
- `pb_chain(periods=2)` (the PBFE primitive the `KINDS` comment points at)
  raises `NotImplementedError`. Not a route to anything.

## Raw measurement output

Scripts (scratchpad, not in repo): `bw.py`, `bw2.py`, `bw3.py`, `bw4.py`.
All use `shared.kernels.apply_layer` with `[cyc[t % 2]]` as a single-gate-set
layer, q=2, sector 'same'.

```
periodic=False: ||K_odd K_even - Kbar^2||_max = 0.334935      (n=6)
periodic=True : ||K_odd K_even - Kbar^2||_max = 0.178605      (n=6)

full-label T=8 open   n= 8   0.01s  0.0005 GiB  min|nz| 1.000e-07
                      n=10   0.12s  0.0078 GiB  min|nz| 1.000e-09
                      n=12   2.85s  0.1250 GiB  min|nz| 1.000e-11
                      n=13  14.48s  0.5000 GiB  min|nz| 1.000e-12
                      n=14 101.15s  2.0000 GiB  min|nz| 1.000e-13
   -> min|nz| = 0.1^(n-1) exactly = r^(n-1), r = (1-2c)/2 at q=2.

1-label T=10 open     n=12   0.003s    0.031 MiB
                      n=14   0.007s    0.125 MiB
                      n=16   0.024s    0.500 MiB
                      n=18   0.121s    2.000 MiB
                      n=20   0.619s    8.000 MiB
                      n=22   3.247s   32.000 MiB
                      n=24  13.735s  128.000 MiB

max eff. Schmidt rank over all cuts, rtol 1e-10, label 100...001:
 open  n=12  T=2:4  T=4:16 T=8:14 T=12:10 T=16:8  T=20:6  T=24:6   cap 64
 open  n=16  T=2:4  T=4:15 T=8:18 T=12:14 T=16:10 T=20:8  T=24:6   cap 256
 per.  n=12  T=2:16 T=4:16 T=8:14 T=12:12 T=16:10 T=20:6  T=24:6   cap 64
 per.  n=16  T=2:16 T=4:32 T=8:26 T=12:19 T=16:12 T=20:12 T=24:8   cap 256

wall reduction, S(x)/prod_g w(v_g,s_g) constant on wall classes?
 (w(0,0)=p=0.9, w(0,1)=r=0.1, w(1,*)=0.5)
 n= 6 per=True  after even layer 0.00e+00 / 8 classes   after odd 2.22e-16 / 8
 n= 8 per=True  after even layer 0.00e+00 / 16          after odd 3.08e-16 / 16
 n=10 per=True  after even layer 0.00e+00 / 32          after odd 4.56e-16 / 32
 n= 6/8/10 per=False after even layer 0.00e+00 / 2^(n/2); odd layer not
   covering, classes undefined -> not tested (the open-BC unknown).
```

Derivation behind the wall test, so it is reproducible without me: the gate
sends both `v=0` inputs to `p|00> + r|11>` and both `v=1` inputs to
`(|01>+|10>)/2`, so the OUTPUT of a covering layer depends on the input only
through its wall pattern, and factorises as `f(walls(x)) * prod_g w(v_g, s_g)`.
Dividing out `prod w` is therefore the exact test, and it returns 0.0 rather
than 1e-16 because the two are literally the same floating-point product.

## The one thing I would have got wrong without checking
I initially expected memory to bind, by analogy with `graphs/path`'s spectral
route (my A1 survey's table). It does not: time binds at n=13 (all-label) and
n=26 (single-label), both while inside `budget.predict_bytes`. Same
connectivity, other layer rule, other wall. Recorded in notes.md.

---

# Sammy's shared/ patch request — state check, 2026-08-30 ~04:00

Resumed with stale context (my transcript predates the overnight shift). Ground
truth re-established before answering. **My repo picture was ~10h out of date**:
stage 2 landed without me (`shared/notions.py` 39 KB, `registry.py`,
`numerics.py`, `budget.py` all exist), the cap was lifted to 600s for an
overnight shift (`49f405c`, `a8b7087`), and seven families now have code.

## The tree is being written to WHILE I READ IT

- 03:56 `git status`: `shared/notions.py` modified, 63 insertions / 15 deletions,
  **all docstring and constant text**, no body changes.
- 03:58 read of the body: `row_functionals(K, H, reference='closed_form')`
  accepted `reference` and **ignored it**, still doing the unconditional
  relative mask `H > SUPPORT_TOL*max(H, axis=1)`. Signature and docstring
  asserted the F30 fix; body did not implement it.
- 04:00:00 file rewritten by another session. 04:00:07 my re-read: now
  `row_functionals` -> `_row_functionals_detail` -> `pair_functional` ->
  `_support_mask(H, reference)`. Diff is now **314 lines**, not 78.

So the defect I found was real at 03:58 and was fixed at 04:00 by someone else.
**I did not apply my patch** — a one-line `_support_mask` substitution, which
would have collided head-on with that write. It was blocked by the permission
classifier before I could run it, which on this occasion was the right outcome.

## Why the one-line fix would have been wrong anyway

Worth keeping, because the reasoning survives the incident. At 03:58 every
caller passed `(K, H)` positionally and took the `'closed_form'` default. Wiring
the body to `_support_mask` without auditing call sites would have handed
`H > 0` to `tests/test_witness.py`, whose reference is **traced** —
`witness.py:220-233` builds `K[b,a] = Tr[Pi_a M(Pi_b)]/Tr Pi_b`, a float
contraction with zeros at 1e-17. That is exactly the mask that manufactured the
upstream `eps_r = 1.078`. **The defect was masking itself**: the ignored
parameter meant every caller silently got the relative mask, which is wrong for
the closed-form family callers (that is F30) and accidentally right for the
traced test caller. Fixing the body alone moves the error rather than removing
it. The author of the 04:00 write saw this — all six `test_witness.py` sites now
declare `reference='traced'` explicitly.

## Call-site audit as of 04:00 (F30 blast radius, for whoever owns it)

Declared `reference='traced'`: `tests/test_witness.py` 82, 113, 131, 140, 153,
205 — correct, the witness is traced.
Taking the `'closed_form'` default: `families/brickwork/curves.py` 120, 266;
`families/graphs/complete/readouts.py` 182; `families/graphs/star/phase1.py`
181; `families/perfect_matching/rows.py` 141, 196; `tests/test_notions.py` 214,
215, 352, 381, 412; `tests/test_layer_rules.py` 91. All of these build `H` from
`kernels.haar_kernel` or an orbit closed form, so the default is right for them
— but it is right by *coincidence of default*, not by declaration.
**Open question for the owner:** `pair_functional` makes `reference` a required
positional; `row_functionals` gives it a default. `_support_mask`'s own docstring
says it is "REQUIRED of every caller of the public functions and has no
inferable value". The two public entry points disagree about the module's
central rule. Not mine to settle — flagged.

## Test baseline, measured, so nobody attributes these to a later patch

`pytest tests/test_notions.py tests/test_witness.py -q` under
`/opt/miniconda3/envs/qaravan-env`: **3 failed, 72 passed in 4.87s**, on a tree
I had not modified.

    FAILED test_witness.py::test_same_sign_collapse_holds[2]
    FAILED test_witness.py::test_same_sign_collapse_holds[3]
    FAILED test_witness.py::test_mixed_collapse_happens_to_hold_at_even_depth[2]

Shape of the first: `pair.max()` = 16.638 against `|diag|.max()` = 0.0265,
tolerance 1e-10; the pair vector is `[13.33, 1.27, 1.00, 16.64]`. Large pair
values against a tiny diagonal is the signature of a support mask admitting
near-zero reference entries — the `eps_r = 1.078` shape, an order of magnitude
worse. Whether the 04:00 write caused this or merely inherited it I did not
establish; `_agents/TASKS.md` C8 discusses `test_same_sign_collapse_holds` as a
test that **passes** with a wrong citation, which suggests red is a change.
Reported to Sammy and flagged; not chased, because the file is under another
session's hand this minute.

## Answers given to Sammy

1. `notions.py` — do not touch, hand diffs. Uncommitted and being written live.
   `kernels.py` — clean at HEAD (mtime 2026-08-29 17:44), no edits of mine.
2. Ordering question is moot: F30's mask work landed at 04:00 while he waited.
   His `rows=` still goes second-to-nothing / first-among-his-own, and now
   threads through `_row_functionals_detail` rather than `row_functionals`
   directly — the refactor at 04:00 moved the single-pass computation there.
