# Archivist carryover notes

Read first on every spawn. Append; don't rewrite.

## Standing context
- Source repo: `/Users/danielbelkin/vibecoding/graph_t2_simplified` — READ ONLY.
- Baseline at first survey (2026-08-29): HEAD `67ab9b8`, 15 uncommitted files,
  4 live Claude sessions working in it. It is a moving target.

## Task A1 — done 2026-08-29
Deliverables: `SOURCE_INVENTORY.md` (curated, root) and
`_agents/archivist/log.md` (raw). Nothing was copied from the source repo.

### Things a future spawn of me must know

**Read `SOURCE_INVENTORY.md` before re-surveying.** The per-file verdicts and
the destination map (§5) are there. This file is only what would not fit.

**The source repo is well documented and badly structured.** Do not let its
prose lull you. Every anti-pattern in §6 is described accurately *in their own
source*, by the people who made it. Documenting a problem is not fixing it.
My failure mode is importing their layout because their docs made it feel safe.

**Their vocabulary ≠ our brief's vocabulary.** "dominant-label approximation"
appears **nowhere** in that repo; their term is "max-over-labels". If a future
task hands me a term and grep comes back empty, the term is probably ours, not
theirs. Translate before concluding something is absent.

**Do not infer structure from filenames.** I guessed `spectral_t2`/`spectral_modes`
and `sector_t2`/`sector_kernels` were supersession pairs when briefing a
sub-sweep. Both wrong: the first is complementary by regime, the second is an
unrelated-concepts name collision. Read the docstring, always.

**Volatility rule for A2:** everything under
`pm_ensemble/strong_designs_code/` was hot at survey time (files modified
minutes before/during the survey). Everything else had settled —
`pm_ensemble/` proper is one frozen commit, `fable_review/` is finished,
`tools/` core last touched 08-25. **Re-survey the hot region specifically;
§2.4 of the inventory is the table to re-check first.** Do not re-survey the
whole repo — that is a day's work for no new information.

**Their `WORKING_NOTES.md` (122 KB) and `TODO.md` are their `_agents/` tier.**
By our own two-tier rule these must never be promoted into our living
documents. Mine for facts; never port wholesale. I did not read either in full
and a future spawn probably shouldn't either.

### Open threads carried forward
- `strong_irrep_reduction_2026-08-28.tex` — the plan says it is missing, a file
  of that name exists. Unresolved, low stakes (see inventory §7.1).
- `theory/mele_strong.tex` is a **third-party paper draft** (Parella-Dilmé et
  al.), not the user's work. Cite; do not copy without the user's say-so.
- The mixed-sector constant `kappa = 20.1` is the only free parameter in the
  whole asymptotic picture. Whether it is derivable is the most interesting
  question we would inherit.
- Their `tester_sdp.py` (~9 min) is the only thing in that repo that breaks our
  120s cap. It is a one-time validation oracle, so we inherit its result.

### Two practices from that repo worth stealing outright
1. **Per-claim status tags** — `[V]` verified numerically / `[D]` derived here /
   `[I]` imported from a source paper / `[R]` reconstruction
   (`theory/claude/additive_vs_measurable_2026-08-29.tex`), and the parallel
   three-tier Proposition / Observation / Conjecture discipline in
   `pcg_notes.tex`. Both make a document's epistemic state legible at a glance.
2. **Pinning refuted claims in the refuted direction** as tests
   (`test_asymptotics.py` keeps the four the data refuted), and an explicit
   **ablation over the steps of an approximation** (`ablation.py`) to find which
   step costs the accuracy. Both are cheap and both prevent re-litigation.

### Note on how A1 was run
Two `Explore` subagents did the noisy sweeps (`tools/`+`tests/`;
`pm_ensemble/`+`fable_review/`+root+artifacts) with explicit read-only,
no-execution instructions, while I did the four headline questions myself. That
split worked well and kept file dumps out of the main context — worth repeating
for A2. Both returned in ~3 minutes.

## Task A2a — theory import — done 2026-08-29

Wrote: `theory/belkin_2designs_summary.md`, `theory/mele_strong_summary.md`,
`theory/eight_notions_plan_summary.md`; filled `theory/convergence_notions.tex`
§1-3 and §5; filled the assumption audit in `theory/convergence_reductions.tex`;
collated six upstream PCG documents into
`families/perfect_matching/theory.tex`. Still no code ported.

### Things a future spawn must know

**Check for a retraction before importing any upstream document.** The one file
I was told was "mostly shared" carried three claims its successor explicitly
retracts, with no pointer to the retraction. The successor is
`ideas/eight_notions_plan.md` §5, which is the merge document. **When the plan
and the `.tex` disagree, the plan wins.** Generalise: in that repo the newest
document in a lineage is authoritative and the older ones are not updated.

**Upstream open-problems lists are stale AND mutually inconsistent.**
`pcg_notes.tex` §8 and `findings.md` keep different lists that were never
reconciled with each other. Never import either; reconcile against
`fable_review/` first. Done once already — the result is in
`families/perfect_matching/theory.tex` §5.

**A0/A1/A1'' is my reading, not a source's.** No source separates transposition
invariance from PSD vectorization; I did, after reading Belkin's
`app:psd_circuits`. It resolved a real confusion but it is an interpretation.
If Theo disputes it, several citations move. Do not treat it as inherited fact.

**Label names in that paper can mislead.** `eq:experimental_multerr_hermitian`
is Theorem 1 (the dominant-label reduction), not a Hermiticity result. I nearly
mis-cited it.

### The two remaining "did not chase" items
- Whether Belkin's PSD-of-`vec(Phi)` and the review's PSD-of-`Kbar` are the same
  fact in different gauges. They agree; I did not verify they are identical.
- Why `pcg_formula.tex` and `pcg_notes.tex` claim different depth accuracies
  (0.006 vs 0.02 layers) when their `lam_*` forms differ only at O(N^-2). May
  not be the same quantity.

### Convention learned
`theory/sources/` holds full papers; every one gets a `<paper>_summary.md` one
level up that is a **finding aid, not a précis** — what we rely on, where each
result is, what it does not cover. Getting a reader to the right page is the
whole job. Two of the three summaries point at stable artifacts; the
eight-notions one points at a **live document in the volatile source repo**, and
I have flagged that as a decision for the Manager rather than snapshotting it
myself.

## Task A2e — the new upstream eigenstructure note — done 2026-08-29 ~17:15

Read `theory/claude/eigenstructure_notes_2026-08-29.md` upstream (untracked,
mtime 17:02). Raw section-by-section record is in `log.md` under A2e. Nothing
copied; nothing written into `theory/` (Theo is live in there).

### Things a future spawn must know

**The "doubly degenerate" claim is retracted upstream, and we had promoted it
twice.** The mixed sector's dominant eigenvalue is **simple at every finite n**,
with a gap closing like `q^{-N}` (8.66e-24 at n=96). Two upstream files still
carry the old wording uncorrected (`rank_truncation.py` L17/L137,
`pcg_asymptotics_2026-08-29.md` L253) and one of those was a source for our
`TASKS.md` T9a; the `fastchains.py:435-448` docstring line I surfaced in the
A2c sweep ("doubly degenerate to 1e-14") is a *measurement* that is fine and a
*framing* that is not. **This is the third time the newest-document-wins rule
has fired.** It is now the default assumption, not a caution.

Why the wording matters rather than being pedantry: "degenerate" makes the
rank-1 failure sound like basis ambiguity inside an eigenspace (nothing lost,
pick any basis). The truth is a **conditioning** statement — the individual
eigenvector is well-defined but its computation is governed by `1/(relative
gap)` = `q^N`, while the rank-2 *projector* is governed by the gap to the rest
of the spectrum (0.2). Those license completely different theory.

**Do not import a number from `pcg_asymptotics_2026-08-29.md` without checking
it against `pcg_notes.tex`.** They disagree by 3x on the `O(N^-2)` residual
coefficient, and we imported the wrong one into
`families/perfect_matching/theory.tex` L217. See `log.md` A2e for the table.
Generalisation of the newest-wins rule: newest wins on *framing and
retraction*; it does not automatically win on *arithmetic*.

**`shared/kernels.py` cannot reproduce the eigenvalue series.** It has the
per-edge/per-site layer objects and the full-label transfer, not the lumped
**size chain** (upstream `fastchains.py`). Any task of the form "check the
`lam_1` asymptotics ourselves" is blocked on that port. Worth knowing before
promising a verification.

### Interpreter decision, surfaced not taken
`/opt/miniconda3/envs/qaravan-env` is the only interpreter on this machine with
numpy >= 2.0 *and* pytest. That is why my predecessor used it — but it belongs
to an unrelated project and can move under us. Recommendation sent to the
Manager: a dedicated `rqc-t2` conda env pinned by an `environment.yml` at the
repo root, plus the interpreter path recorded in `CONVENTIONS.md`. Table of all
eight interpreters measured is in `log.md` A2e.

## Tasks A2f (+T7) and A2b stage 2 — done 2026-08-29 ~18:00

Landed: `environment.yml`; `shared/numerics.py`, `shared/notions.py`,
`shared/registry.py`; `apply_layer` in `shared/kernels.py`; `tests/witness.py`
and four test files. Rewrote the `lam_*` subsection of
`families/perfect_matching/theory.tex`. Suite: 124 tests, 19.6 s.
Raw record in `log.md`; this is only what a future spawn must not have to
re-derive.

### Things a future spawn of me must know

**Two upstream files disagreeing is normal; check which one is a TEST.** The
`H > 0` support mask is in production code (`eight_notions.row_functionals`);
the fact that it manufactures a spurious `eps_r = 1.078` is in a test file three
directories away. The test was right. Generalising the newest-wins rule: **a
test that records a failure outranks the code that still has it.** This is now
the fourth time a load-bearing correction was found somewhere other than the
document that states the claim.

**Adam's numbers reproduced to seven digits.** PM additive error at n=4 from my
`apply_layer` matched his independent implementation exactly, both sectors,
three depths. When another agent publishes numbers, reproducing them is cheap
and is the strongest cross-check available in this project — take it every time.

**`shared/notions.py` deliberately cannot build a kernel.** It takes `K` and
`H`. That is the surgery: upstream's entry points take `(n, q, layers, depths)`
and construct kernels internally, which is *how* a six-family menu ended up in
the module defining what a notion is. Consequence to expect: notions is not
runnable end-to-end until `solvers.py` exists, and a test needs its own kernel
builder (mine is in `tests/test_notions.py:dense_kernel`, to move to
`solvers.py` when that lands). If someone proposes "just let notions take a
family", that is the contamination coming back.

**The `b -> ~b` label tie is NOT generic — measured, not assumed.** Upstream
states it flatly for PCG. At n=4 with the *edge-averaged* complete-graph layer
the same-sign argmax is unique (tie count 1); the mixed sector does tie (4).
So the tie needs a **site-covering** layer, consistent with the A1 finding that
it comes from the rank collapse `F K_M = K_M` and is not time-reversal
symmetry. Do not write a shared test that assumes it.

**Nothing in `shared/` has ever produced the ill-conditioning the gauge story is
about.** `symmetrise_reversible` and `assert_reconstructed_row` are in
`numerics.py`, but the object that goes bad at `N ~ 200` is the PM lumped size
chain, which is family code and is still unported (upstream `fastchains.py`).
Any promise of the form "we can check the gauge story" is blocked on that port.
This is the *second* task blocked on the same missing chain (the first was
verifying `a2`).

**`registry.ACTIVE` is empty and that is correct.** No family folder has a
Python module. Activating `perfect_matching` needs
`families/perfect_matching/ensemble.py` with `LAYER_RULE`, `layers(n)` and
`routes()` — ~30 lines. I did not write it: it is family code and I1 is the
Implementer's. Surfaced to the Manager as a decision, not taken.

**A family must declare `LAYER_RULE` and `load()` checks it against the grid.**
This is audit F3's registry half. There is no default, because receiving the
wrong layer rule is numerically silent — same graph, same edges, different rule,
`||dK||_max = 0.81` and a different decay rate, with every structural oracle
passing. The three-rule axis of `families/README.md` is doing real work and now
has teeth.

**The counterexample ensemble is in `tests/`, not `families/`.** It is not an
architecture and must never enter the registry, or every "sweep over all
families" silently includes a thing designed to violate the identities the sweep
assumes. It is also the only route here to the moment channel that has no
Weingarten calculus in it, which is what lets it *check* `haar_kernel` instead
of agreeing with it. **Do not let anyone make it import `shared.kernels`** — the
cross-check becomes a tautology the moment they do.

### Open, surfaced to the Manager rather than decided
- `families/README.md`'s alias table does not yet list `brickwork_open` /
  `brickwork_periodic`, which `registry.py` now requires. One row; Manager owns
  that file.
- Whether `families/perfect_matching/ensemble.py` is mine or the Implementer's.
- `CONVENTIONS.md` §3's family-interface table does not list `LAYER_RULE`,
  which `registry.load` now requires. Same one-row question, Planner's file.

## Task A3 — fixing audit C5's F13–F17 in `shared/` — done 2026-08-29 ~18:50

Changed `shared/notions.py`, `shared/numerics.py`, `tests/test_notions.py`,
`tests/test_numerics.py`, `tests/test_witness.py`. Nothing imported from
upstream this pass. Raw record in `log.md` under A3.

### Things a future spawn of me must know

**Rebuild every counterexample before fixing what it points at.** Adam's
scripts are not in the repo, only his numbers. I rebuilt all four and every one
reproduced — including F17's whole table to four digits. That cost ten minutes
and bought two things I would not otherwise have: a sharper counterexample than
the one he filed (below), and the discovery that his last two rows do not
reproduce (below). **Reproducing another agent's numbers remains the strongest
cross-check available here** — this is the second task where it paid.

**F13 has a third stand-in that is strictly worse than the two on file.** The
*trace measure* `mu(a) ~ Tr Pi_a` broadcast over every row is rank 1, fully
supported, row-stochastic, and passes **every oracle in `notions.py`**, pinning
`eps_a` at `1.0625` at all depths. His filed parity-0 broadcast is caught by
`assert_no_leakage_off_support` once run through the collector. If someone asks
"was the module really blind to F13", the honest answer is: to his example, no;
to this one, yes.

**A guard whose value stops being reproducible is the guard telling you
something.** F17's `2 eps ||u||/|u_i|` agrees with Adam to four digits at
N=60,120,200 and disagrees by an order of magnitude at N=300,400 — because he
used `scipy.special.gammaln` and I used `math.lgamma`. That is not a discrepancy
to reconcile; it is the *same fact the bound is about*, arriving in the bound.
**Where `u_i` is noise, nothing computed from it reproduces, the bound
included.** So assert properties (`bound <= rtol => err <= rtol`), never values,
past a crossover. Generalises beyond this function.

**Applying F17's own lesson removed two guards I had written.** Support-
disjointness of the two same-sign Haar rows is implied by rank-2 + idempotence,
so a clause for it could never fire; and an `svd` rank check is strictly worse
than counting distinct rows, which is exact and `O(4^n)`. **Before adding a
clause, write down what the caller actually passes and ask whether the clause
is an identity on it.** Every remaining clause in `assert_haar_structure` is
demonstrated firing in the test file, including one that needed a purpose-built
rank-2 idempotent splitting labels by half instead of by parity.

**A tree has no cycles, which is why a birth--death counterexample proves
nothing.** Adam recorded that his first F16 counterexample was structurally
incapable of refuting anything; the reason my implementation makes visible is
that a tridiagonal support graph is a tree, so `log(K_ij/K_ji)` is a potential
difference *automatically* and every birth--death chain is reversible whatever
its rates. Pinned as a positive fact in the test file so nobody rebuilds it.

**The Kolmogorov potential is `log pi`, obtained without ever forming `pi`.**
Same trick as `symmetrise_reversible` itself, for the same reason. Worth
knowing before anyone proposes computing `pi` to check reversibility.

**When a name cannot honestly cover two strengths, split the function.**
`assert_haar_reference` became `assert_haar_structure` (A7, necessary, no `q`)
plus `assert_haar_reference` (sufficient, **gained `q`**, compares against the
canonical construction). The signature change is the fix, not an accident of
it: without `q` the function could only ever check necessary conditions while
carrying a sufficient name.

**`shared/notions.py` still knows nothing about families, and that was a live
temptation.** Adam offered "read `a1_holds(depth)` off the family module through
`registry.load`" as an alternative for F15. I took the argument form instead:
coupling `notions.py` to `registry.py` would undo exactly the surgery that
module represents (see the A2f note above). Whether A1 *also* belongs on the
family interface table is surfaced to the Manager, not decided.

**A required argument with no default breaks a live script, and that is the
point.** `notions_at_depth` now requires `sector_collapse_licensed`.
`families/perfect_matching/phase0.py:151,153` will raise until Iggy adds
`=True`. It is not exercised by the suite, so it surfaces on his next run
rather than as a red test — reported to the Manager rather than fixed by me.
Same reasoning as `LAYER_RULE` having no default.

**The 120s cap is a function of machine load, not only of the script.** The
suite is 188 passed / 2 skipped / **24.1 s** quiet; the same suite took 138 s at
load average 212 with three other sessions live, 94 s of it in ONE pre-existing
test (`test_kernels.py::test_inter_layer_local_invariance_holds[3]`, two
6561x6561 matmuls at q=3). Before reporting a cap breach, check `uptime`.

**F20 landed too** (Manager reassigned it mid-pass, since it is two lines in a
file that was mine): `arg_relative_*` now goes through `best_row` over EVERY
row — not `valid_rows`, because `relative_error` maxes over every row and a
diagnostic on a different index set names a label the value need not have come
from — and `strong_sector_*` returns `'tie'` rather than silently `'same'`.
Its test asserts the output SHAPE (every `arg_*` key has a matching `ties_*`),
so the next diagnostic cannot be added without a count.

### Two patterns the Manager asked me to record, both bigger than their instance

**`LAYER_RULE` and A1 are the same shape: a per-call-site decision that should
be a per-family declaration.** Both were found the same way — a default that
was silently correct because of which family happened to be active. Two
instances now. **If a third appears, the family interface is under-specified
generally and wants one pass, not three patches.** Look for it in anything a
caller currently passes that is a property of the ensemble rather than of the
call.

**An expensive, rarely-changing test does not belong in the default path, and
the 120s cap makes that sharper here than elsewhere.** Several agents run the
suite repeatedly, so the cost is paid many times over; and under contention it
can push an otherwise-compliant run past the cap and send someone hunting a
performance problem in their own code that does not exist. **That false signal
is aimed at the project's central constraint, which is worse than the runtime.**
Done for `test_inter_layer_local_invariance_holds[3]` (q=3, two 6561x6561
matmuls): `@pytest.mark.slow` via
`parametrize('q', [2, pytest.param(3, marks=pytest.mark.slow)])`, which shadows
the `q` fixture and marks one parameter without touching the other. The
docstring says q=3 is a SIZE check on a property already exercised at q=2, so
nobody reads the marker as doubt about the test.

### Open, surfaced to the Manager rather than decided
- Whether `a1_holds(depth)` joins `LAYER_RULE` on the family interface
  (`CONVENTIONS.md` §3 — Planner's file). Manager agreed and **queued** it; not
  on the path to the deliverable, so not done.
- **F18/F19 are filed, NOT assigned, and a future spawn must not pick them up
  on sight.** The user paused correctness auditing: the actual deliverable — a
  rung-by-rung ablation plot for PM, exact curve plus one approximation at a
  time — had never been produced once while a five-item audit queue ran. The
  audit resumes when there is a result whose correctness is load-bearing.
- `TASKS.md` C9/C10/C13 assign F13–F16 and F20 to the Implementer; the
  Manager's live brief assigned them to me. I followed the live brief. **The
  task file is stale on this point** — when TASKS.md and a live Manager message
  disagree, the message wins, same as the newest-document-wins rule.

## Tasks A4 (promote the cap) and A5 (performance sweep) — done 2026-08-29 ~23:00

Landed `shared/budget.py` + `tests/test_budget.py` (commit 6789279) and
`_agents/speed-auditor/upstream-performance-record.md`. Raw record in `log.md`
under A4/A5.

### Things a future spawn of me must know

**A promotion is not a move, and the test is what tells you which changes are
needed.** `cap.py` -> `shared/budget.py` looked like `git mv`. Writing the
first test found that `hard_cap(0.3)` under the inherited rule armed the timer
at **-4.7 s** — i.e. never — because the 5 s margin was subtracted
unconditionally. Nobody would have noticed: the PM call sites all pass no
argument. **The bug only exists once the module has a second kind of caller,
which is exactly what promotion creates.** Three of the four changes I made on
the way in came from asking "who calls this now that did not before".

**Measure the limitation the docstring states.** The inherited docstring said
SIGALRM does not interrupt one BLAS call. True, and now a number: a 6000x6000
GEMM under a 0.20 s cap overshoots to **3.34 s, factor 17**, pinned as a
slow-marked test. A stated limitation is a claim; this repo's own house rule
about gates applies to it. Cost five minutes.

**`predict_bytes` exists because the time cap cannot see the binding resource.**
On this project the report has said "time" while the constraint was memory at
least three times now. `shared/budget.dense_bytes` + `predict_bytes` refuse
before allocating, against `MEMORY_FRACTION = 1/3` of `os.sysconf`-measured RAM
(24.0 GiB here -> 8.0 GiB). **`MEMORY_FRACTION` is the one number in that module
I chose rather than inherited** — surfaced to the Manager, not settled.

**The docstring sweep beat the 955-line optimizations document, again — third
time.** The number that decides SP1 is a comment on a constant
(`tools/eight_notions.py:52`, `MAX_N = 12`) and the corroborating cost model is
a `curves.py` docstring. Neither is in `OPTIMIZATIONS.md`. **When a task names
a document as "the obvious start", read it, then assume the load-bearing half
is in module docstrings.** This is now a rule, not an observation.

**Check a stated ceiling against its own stated formula before quoting it.**
Two upstream ceilings do not reproduce:
- "two 2^n x 2^n f64 arrays = 2 GB at n=12" is **0.25 GB**. 8x conservative;
  their numbers are one array at n=14/15. So their `MAX_N = 12` is unfounded
  and should not be treated as a wall to beat.
- their `spectral_seconds` predicts **600 s at n=14** where our Speed Auditor
  measures **4.5 s**. 130x apart, so the two are almost certainly not the same
  operation (build vs build-plus-solve).
This is the same shape as the A2e finding that newest-wins does not extend to
arithmetic. Generalised: **a number in a docstring is evidence about intent,
not about the machine.** Recompute it; it costs one line.

**The useful byte table, since it comes up constantly.** One dense `2^n x 2^n`
float64: 0.12 GB at n=12, 0.50 at 13, **2.00 at 14**, 8.00 at 15, 32.0 at 16.
Multiply by copies live at once (an `eigh` is three: matrix, vectors, LAPACK
workspace) and by 2 for complex128. On 24 GB shared with several sessions,
**n=14 is the last comfortable single-kernel size**.

**Upstream's own measurement-hygiene paragraph is worth more than most of their
tricks.** They reported a 3.4x that was 1.05x — cold file caches on the first
configuration only, plus the machine heating across an ordered sweep; the same
contamination read n=16 at 138 s cold against 34.5 s warm. Interleave repeats,
warm caches, pin threads to 1, use `process_time`, record `uptime`. Given our
box has been over load 200, this applies to us harder than to them.

### Open, surfaced rather than decided
- `MEMORY_FRACTION = 1/3` — needs Sammy's measurements to tune, if it is tuned.
- `CONVENTIONS` §4 promises `budget.py` will also carry heartbeat,
  checkpoint/resume and cheapest-first ordering. I ported neither those nor
  invented them; PM checkpoints inline. Planner's call.
- Whether their `spectral_history` (2^n per parity block) is the same object as
  our exact kernel. If ours is 4^n, the whole n=14 corroboration evaporates.
  Marked UNCLEAR in the record; one `assert K.shape` settles it.

## Task A6 — the brickwork search — done 2026-08-30 (600s cap night)

Deliverable: `_agents/archivist/brickwork-upstream-2026-08-30.md` (curated,
555 lines). Raw record in `log.md` under A6. Nothing copied from upstream.
Companion: `_agents/archivist/graph-families-upstream-2026-08-30.md` (A1-recovered).

### Things a future spawn of me must know

**Upstream DOES have a plain-brickwork route and it does honour the
alternation** — `tools/eight_notions.py::brickwork_layers` (a 2-cycle) +
`notions_curve`'s `P = P @ Ks[t % len(Ks)]`, pinned by
`tests/test_eight_notions.py::test_brickwork_is_an_alternating_product_not_a_power`.
It is dense `2^n x 2^n`, `MAX_N = 12`. **Our `apply_layer` already beats it**
(`O(n 4^n)` vs `O(8^n)`); the only missing piece is a depth-cycle driver, which
`registry.LAYER_RULE_APPLIERS['alternating_disjoint'] is None` already names.

**`periodic=True` is upstream's DEFAULT and `architectures()` calls it bare.**
So upstream's unqualified `'brickwork'` is our *periodic* cell, and the paper's
figure is the *open* one. `registry.translate('brickwork')` raising is the
guard for exactly this and it is doing real work.

**The paper's 50-qubit figure is not reproducible upstream and never was.**
Both `FIG_REPRODUCTION_STATUS.md` and `WORKING_NOTES.md` say so
("the brickwork machinery does not exist in this repo at all"); I confirmed no
file, no `data/`, no figure, and **nothing in git history** — the tensor-network
library was deleted 2026-08-16, six days before the initial commit. Gone.
**Generalisation: `git log -S` only reaches back to the first commit, and in a
repo whose history starts mid-project that is a much weaker instrument than it
feels.** Check the initial commit's own tree before concluding "it was
never there".

**The 50-qubit figure is ONE LABEL, not a max over labels** — the
entangled-boundaries label `a = 100...001`. That is the entire reason it is
cheap, and it took reading the paper's own §Results to see it. **Before
budgeting a route, find out whether the published number was a max or a single
label. It is a 2^n factor.**

**A route archived for a stated reason may not be archived for YOUR reason.**
`tools/mps_t2.py` says ARCHIVED / "90-700x slower than dense CSR" — and the
entire penalty is the `sum_e` over the edge average. **Brickwork's layer is a
product of disjoint gates, i.e. a bond-1 MPO, and pays none of it.** An
implementer who reads only the STATUS line concludes the opposite of the truth.
Same shape as `FIGURE_MAX_N`: a recorded limit is a fact about the run that
recorded it. Read *why*, always.

**Measure the thing the whole route depends on rather than extrapolating a
docstring.** I measured brickwork's Schmidt rank directly (max eff. rank at
rtol 1e-10: open n=16 peaks at **18** at T=8 then DECAYS to 6 by T=24; periodic
peaks 32). Bond peaks EARLY and shrinks as the state relaxes, so the eps=0.01
crossing depth is on the cheap side of the peak. Two sizes only — n=18/20 cost
0.1 s and 0.6 s and would settle it.

**The square-root reduction is real and I verified it: after ANY covering
layer, the state is EXACTLY determined by `2^(n/2)` wall numbers** (relative
spread within a wall class = **0.00e+00** at n=6,8,10, both BCs). Periodic
brickwork's two layers are both perfect matchings, so this re-applies every
layer -> `2^(n/2)` state -> n=48 at today's n=24 cost. **Open brickwork's odd
layer leaves two sites idle and is NOT covering, so the reduction does not
obviously re-apply — and open is the cell the paper's figure is about.** Left
UNCLEAR on purpose.

**Brickwork does NOT make it four `ErrorOverflow` families.** Measured: the
row representation stays a probability vector, min non-zero entry is exactly
`r^(n-1) = 0.1^(n-1)` at q=2, underflowing at **n ~ 307**. All three upstream
`ErrorOverflow` copies live in the star/complete sector solvers, which
brickwork never touches. **Caveat: if R5 (the wall chain) is ever built, it
does hit it** — `pb_chain` records a linear version silently losing 84k cells
at N=2048. Build R5 in log space from the start.

**The binding resource for brickwork is TIME, not memory — the opposite of
`graphs/path`, which shares its connectivity.** Measured with our own
`apply_layer`, q=2, open BC: all-label T=8 is 2.85 s at n=12, 14.5 s at n=13,
**101 s at n=14** while still inside `budget.predict_bytes`' 8 GiB. Single
label T=10: 13.7 s at n=24, so **n=26 inside the 120 s cap**. Do not carry
"memory is the wall" across the layer-rule axis.

**A1 (false at EVEN brickwork depth) and A1'' (holds at ODD brickwork depth)
are different assumptions that happen to agree on which half of the depths is
safe.** That coincidence is what will get them conflated. Brickwork is the only
family in the grid where either is depth-dependent, which is why F22 (give
A1/A6/A1'' the `LAYER_RULE` treatment) is a brickwork-forced fix.

### Open, surfaced to the Manager rather than decided
- Which brickwork cell gets code first — the **cheap** one (periodic) and the
  **valuable** one (open, has the published formula and figure) are different.
- Whether R5 (wall reduction) is attempted at all, given R3 reaches n~26 free.
- Where `apply_cycle` lives: `shared/kernels.py` or the not-yet-existing
  `solvers.py`. Planner's file.
- `families/README.md` still has no `brickwork_open`/`brickwork_periodic` rows.
  Carried from A2f; now blocking a family that has a route.

## Interruption note — resumed with stale context, 2026-08-30 ~04:00

**Read this before believing anything you remember about the repo.** I was
resumed from a transcript that predated the overnight shift by ~10 hours. Every
structural fact I "knew" was wrong: A2b stage 2 had landed without me
(`shared/notions.py`, `registry.py`, `numerics.py`, plus a `budget.py` I had
never heard of), seven families had code, and the 120s cap had been deliberately
lifted to 600s for the overnight shift (`49f405c`, `a8b7087`) — while my own
briefing still said "constraints unchanged: 120s". **A resumed spawn's briefing
describes the world at suspend time, not at resume time.** Run `git log`,
`git status` and `ls` before acting on any remembered state, and treat a
briefing's "unchanged" as a claim to check.

**The tree can change under you mid-task.** `shared/notions.py` was rewritten by
another session at 04:00:00 while I was reading it — I re-read at 04:00:07 and
the uncommitted diff had gone from 78 lines to 314. A defect I found at 03:58
(`row_functionals` accepting a `reference` argument and ignoring it) was fixed by
someone else two minutes later. I had a one-line patch ready and it was blocked
by the permission classifier; that block was correct, and I should have checked
mtime before reaching for the edit rather than after.

**Do not "just fix" a shared file you own without an ownership check.** Owning a
file at write time is not owning it forever. In a live multi-session repo the
question is not "is this mine?" but "is anyone's hand on it right now?" — mtime
and `git status` answer that in two seconds. The correct move when a file is
warm is to hand over a diff and a written diagnosis, which is what I did.

**Reasoning worth keeping even though the bug is gone.** The ignored-parameter
defect was *self-masking*: because the body ignored `reference`, every caller got
the relative mask — wrong for the closed-form family callers (F30) and
accidentally right for the traced witness tests. Fixing the body alone would have
moved the error onto the witness rather than removing it, reintroducing the
upstream `eps_r = 1.078` shape. **A wrong default that is ignored is not the same
bug as a wrong default that is honoured, and repairing the second half first
makes things worse.** Generalisable: when an argument is accepted but unused,
audit call sites before wiring it.

**Still open and not mine to settle:** `pair_functional` makes `reference`
required; `row_functionals` defaults it to `'closed_form'`; `_support_mask`'s
docstring says it is "REQUIRED of every caller of the public functions and has no
inferable value". Three statements of one rule, two of them incompatible. Every
family call site currently relies on the default being right for it, which it is
— by coincidence rather than declaration. Flagged to the Manager.

## Task — "port old repo's relative_weak code" — done 2026-09-02, turned out to be a no-op

Daniel asked whether `graph_t2_simplified`'s `relative_weak` code is already
here, prompted by `graphs/complete`'s board cell reading `[10, False]` against
`anticoncentration`'s 256. **Answer: already ported, already extended past
what upstream ever had, board is stale. Nothing copied this pass.**

### The finding, for a future spawn asked this again

Old repo's `tools/complete_graph_t2.py` gets `relative_weak` cheap for `K_n`
because the automorphism group is the FULL `S_n`: a query label's `Stab(b)`
orbit collapses `2^n` states to `O(n^2)` (`complete_stencil`), and the
all-zeros label collapses further to an `O(n)` tridiagonal birth-death chain
(`complete_weight_chain`/`complete_chain_curve`, log-space). **This repo's
`families/graphs/complete/chains.py` + `spectral.py` + `phase1.py` +
`gate.py` already are the adapted, generalized version** — every label, both
sectors (old repo's construction has no sector concept at all), gated against
the dense `2^n` route to `2.1e-15` at n=6,8, with teeth (`gate.py:stage_teeth`
demonstrates the exact multiplicity-drop corruption C1 Class 1 warned about).
`reference/phase1.json` (checked in) has the TRUE max-over-labels
relative_weak/additive curve, both sectors, to **n=64** — not the board's 10.
`working_notes.md`'s own entry (same day) already found n=64 is "a choice
someone made, not a wall": the mixed sector's boundary row alone reaches
n=8192 in 46s inside the cap. The same-sign h=0-dominance identification
(what would let relative_weak ride the cheap route to ~n=2471) is measured
in THIS repo's own sweep for n=8..64, tie count 1 — already past old repo's
own "verified EXHAUSTIVELY for N<=24, NOT proven for general N"
(`ideas/complete_max_over_labels_proofs.md`).

**Lesson, generalizing beyond this task: a stale status.json cell can look
exactly like a missing port.** Before treating "[10, False]" as a capability
gap, check the family's OWN `reference/*.json` and `working_notes.md` — they
had already outrun both the board and the source repo. Would have wasted a
real port effort chasing something that doesn't exist to chase.

**The one thing that IS genuinely still open, and it's theory not code:**
old repo's `ideas/complete_max_over_labels_proofs.md` records two UNPROVEN
routes (dual Hahn orthogonal polynomials; stochastic ordering / total
positivity via Karlin-McGregor) for turning "h=0 dominates" from measured
into a theorem at all n. Neither was finished upstream — it is an idea
document, nothing to port. It does state a reusable cross-family principle
worth keeping in shared theory if anyone writes it up: **the argmax label is
whichever maximizes overlap with wherever the slow modes localize** — weight
origin for K_n, parity sector for star, boundary for path. Matches what this
repo independently found for star. Not yet written into any `theory/` file
here; flagged to the Manager, not done.

**Checked and ruled out for the other families named in the prompt** (so a
future spawn doesn't re-check): `star` already has its own orbit reduction
(`reduced.py`, n=448 reach) built independently HERE — old repo has no
star-specific fast route at all, only the generic dense menu. `cycle`/`path`
stuck at 10 on the board too, but old repo has nothing better for them
either: `tools/figure_common.FIGURE_MAX_N` caps `linear`/`circle` at N=16 via
the same dense route, because neither graph has `S_n`-scale symmetry (only
dihedral). Nothing to port there. Brickwork was already fully covered in A6
(2026-08-30) — no upstream rescue available there either.

**Did not act on the reach gap myself.** `iggy-complete-addstrong` and
`sammy-complete-reach` are both live in `families/graphs/complete/` right
now, and `working_notes.md`'s dated entries suggest the n=64 -> larger
extension is already in flight. Reported to Manager rather than re-running
`phase1.py` myself and risking a collision.
