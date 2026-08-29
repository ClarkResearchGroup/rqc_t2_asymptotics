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
