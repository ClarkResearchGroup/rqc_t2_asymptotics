# Shared task list

Manager owns this file. Agents read it and report back; they don't silently
rewrite it. Nothing here unblocks automatically — the Manager moves items.

Status: `TODO` / `ACTIVE` / `BLOCKED` / `DONE`

---

## A1 — Survey `graph_t2_simplified` (no porting) — DONE — Anna Archivist
Produce `SOURCE_INVENTORY.md`: what's there, per-file verdict, what we'd take,
what we'd deliberately leave. **Read-only. Copy nothing.**
Blocked-by: nothing. Blocks: A2, P1.

## A2 — Real import/port pass — BLOCKED — Anna Archivist
Waits on: (a) A1 complete [done], (b) `pm_ensemble/strong_designs_code/`
settling — A1 found it is the *only* volatile region, so A2 re-surveys that
directory specifically rather than repeating the whole sweep, (c) a target
structure for shared tooling (`PATTERN.md`, task P1).

Three things need surgery on the way in or they land wrong (A1 §): the
log-domain GEMM (family-independent numerics buried in the most PCG-bound file),
`eight_notions.py` (generic functionals contaminated by a hard-coded family
menu), and `koenigs.py` (shared method + PCG mean map in one file, no seam).

Do **not** port `families/graphs/*` material yet: destination is settled but no
one is studying those families, and porting into an empty folder is how a repo
acquires unmaintained code.

## P1 — First-pass `PATTERN.md` — TODO — Percy Planner
Deferred by user decision: archivist-only for now. Will be informed by A1.

## I1 — Port and restate "strong measurable error" for PCG — TODO — Iggy Implementer
**Re-scoped after A1.** Not a formalization task: it is already formalized,
proved, and computed in the source repo. `eps_a = 2 max_sector max_b
TVD(K^T(b,.), K_Haar(b,.))` on the label kernel, an equality rather than a
bound, carried by three propositions. The job is port-and-restate with the
sector abstraction (same-sign `(2,0)` / mixed `(1,1)`) explicit from the start.
Note Prop 3 (measurable = additive) is a k=2 accident and fails at k>=3 —
restate it with that caveat attached, not as a general fact.

## T2 — Check the time-reversal-symmetry standing fact — BLOCKED — Theo Theorist
Brief §4 and our README say bake TRS into shared theory and code from the
start. A1 found the most visible apparent instance — the PCG `h <-> N-h` label
tie — is **not** TRS but a rank collapse (`F K_M = K_M`), corroborated in five
source files. The standing fact may still hold of the moment operators; the risk
is importing a wrong justification for a right answer into shared theory.
Load-bearing now, because it is supposed to go into the shared layer from the
start. Blocked on the user deciding whether to spawn the Theorist early.

## T1 — Fill `theory/convergence_notions.tex` — TODO — Theorist
Unblocked by A1. Structure to use: **five base notions, four with weak and
strong versions — nine distinct computable quantities that the source labels as
eight.** Do not inherit "eight" as a title; note that the source calls it that.
The framing worth lifting: all notions are readouts on one label kernel, which
is what makes conversion between them possible at all.

Their enumeration supplies skeleton fields (a) definition and (c) other names,
and their §1.2–1.4 supply Section 3's relations. It lacks field (b) — what each
notion is sensitive to and blind to — which must be written fresh.

## Naming note for all agents
Canonical architecture names live in `families/README.md`, with an alias table
(`path` = `linear`, `cycle` = `circle`, `perfect_matching` = `PM`/`PCG`).
Translate on import; don't propagate source-repo names.

## A2a-bis — Two more source summaries — ACTIVE — Anna Archivist
Same finding-aid convention as the Belkin summary (`theory/sources/README.md`):
what we rely on, where to find it, what it doesn't cover.
- **Mele et al., "Strong unitary designs in optimal depth and space"** —
  third-party, so summary only; the paper is cited, not copied.
- **`ideas/eight_notions_plan.md`** — the enumeration and Propositions 1–3.
Check whether either summary already exists upstream before writing one.

## T1 — Write the reductions — ACTIVE — Theo Theorist
**Re-scoped on Anna's clearance.** `convergence_notions.tex` §1–3, §5 and the
assumption audit are already filled by her import; writing them again would
duplicate. Theo's remaining work is `convergence_reductions.tex` **§1, §2, §4**
— the reductions proper, plus numerical technique. That part needs judgement
about equality-vs-bound that the Archivist correctly declined to make.

## T4 — Compile the three `.tex` files once — TODO — unassigned
Anna fixed missing `booktabs`/`bm`/macro definitions in all three by
inspection; there is no LaTeX on this machine, so no build has been verified.
**Known hazard:** `convergence_reductions.tex` §3 contains four `\ref`/`\eqref`
pointing at labels defined in `convergence_notions.tex` (`prop:add`, `prop:rel`,
`prop:meas`, `eq:eigendecomp`). They render as `??` in a standalone build —
expected, not a new bug. Either build as one master document or accept them.

## T6 — Settle A1 for open-boundary brickwork — DEFERRED — Theo Theorist
**Deprioritised by the user.** PM is the priority family; brickwork is not.
Cheap and high-leverage does not outrank on-family. Do it after T8–T10.
Compare the EO and OE orientation-word values for a depth-2 open brickwork at
n=4. Theo's estimate: minutes of work. **It gates every strong notion in two of
our seven family folders**, so it is the cheapest high-leverage item open.
Currently recorded as UNESTABLISHED at even depth — no counterexample, but the
licensing argument in §3 does not support it.

## T7 — Close the depth-accuracy bullet in the family theory doc — TODO — Implementer
`families/perfect_matching/theory.tex`: the 0.006-vs-0.02 figures are not a
disagreement — same quantity, two combinations, the cruder winning by error
cancellation. Add the rider that with `1/(N-1)` you must also use `ln(1+eps)`,
giving 0.018 layers rather than 0.006.

## T5 — Independently check the Dalzell erratum — TODO — unassigned
Upstream `WORKING_NOTES.md` finds two mis-transcriptions in Belkin's
`app:dalzell_bounds` making the restated lower bound ~2x too strong (2.71x at
N=32), and assesses that it changes no conclusion. **We have verified neither
the erratum nor that assessment.** Recorded as unverified in the summary.

## T8 — Write the two-gauge explanation into reductions §4 — QUEUED — Theo Theorist
Missing from our shared theory entirely. Symmetrized gauge
(`D^{1/2} P D^{-1/2}` real symmetric, `eigh` valid, depth-halving available)
vs. stochastic gauge (`A[h',h]` row-stochastic). **The choice is decided by
conditioning, not symmetry:** the symmetrised form is `e^O(N)` and returns
pure noise in the tails past `N ~ 200` — exactly where label amplitudes are
read. Sources: `tools/spectral_t2.py` header, `pm_ensemble/findings.md` §2.2,
`WORKING_NOTES.md` (depth halving).

Open: whether `N ~ 200` is a general consequence or a PCG-specific measurement.
If PCG-specific, the phenomenon is shared and the number goes family-side.

## P3 — Correct the eigensolver step in `PATTERN.md` — BLOCKED on T8 — Percy Planner
Current text says "use a non-symmetric solver or change basis first" — half
right, and omits the half that decides it.

## Survey lesson worth keeping
Anna's inventory caught that two upstream scripts differed *by gauge*; it did
not catch the explanation, which lives in a module docstring and a findings
subsection. A file-level survey sees that a distinction exists without seeing
what it means. Not a failure of A1 — a limit of surveys, worth remembering when
scoping the next one.

# Correctness audit queue — Adam Auditor

Priority order. There is no Implementer code yet, so the first passes are over
theory and imported material. Work down; report between items rather than
saving everything to the end.

## C1 — The two "plausibly wrong" failure modes — TODO
Highest priority because they are a *class*, not two incidents: lumped-route
multiplicity errors, and the symmetrised gauge returning noise in the tails past
N~200. Both produce reasonable-looking wrong numbers. Write the general shape
into your notes, and say what a cheap standing check for each would look like —
something the harness can run, not something a reviewer must remember.

## C2 — Audit what was derived here, not inherited — TODO
The least-verified material in the repo is the newest, and it was checked by its
own author:
- `lem:chi2` (Theo) — verified only on a toy chain he wrote himself.
- `lem:palindrome` (Theo) — derived here; no source states it.
- The A0/A1/A1'' split (Anna) — her reading; no source states it. Theo endorsed
  it, but endorsement by one teammate is not independent verification.
Check each independently. Disagreeing is a valid and useful outcome.

## C3 — Cross-document consistency of `theory/` — TODO
Three agents have now found errors in each other's work here, including a
document that contradicted itself across two sections. Check that
`convergence_notions.tex`, `convergence_reductions.tex`, `numerics.tex` and
`families/perfect_matching/theory.tex` agree with each other — especially
notation, normalisation conventions, and any claim appearing in two places.

## C4 — The reduction/assumption citation rule — TODO
Verify it actually holds: every reduction in `convergence_reductions.tex` §2
cites a licensing assumption by label, or says "unconditional" explicitly. This
is the rule the project leans on hardest; it is worth confirming it wasn't
applied loosely.

## C5 — The port (A2b), once Anna lands it — BLOCKED
Review ported code against the theory it claims to implement. Derivation-to-code
mismatch is your stated speciality and the port is where it will appear.

## T9 — Theory doc for the approximation scheme — TOP PRIORITY — Theo Theorist
`PATTERN.md` explains, or at least implies, the dominant-eigenvector and
dominant-label approximations for **weak relative error**. The theory behind it
needs a careful writeup of its own: `theory/approximations.tex`.

What it owes a reader: what each approximation *is*, when it is valid, what
error it incurs, how the two compose into an asymptotic form, and where each
assumption enters. Percy's structural finding should be made precise here —
dominant-eigenvector is cleanly separable (method shared, one family-specific
mean map), dominant-label is a per-family theorem with a verified range.

## T9a — The near-dominant PAIR (fold into T9) — Theo Theorist
**RETRACTED FRAMING, 2026-08-29 17:30.** This item was written as "two
near-dominant eigenvalues / doubly degenerate". A newer upstream note
(`theory/claude/eigenstructure_notes_2026-08-29.md`) retracts that: the mixed
sector's dominant eigenvalue is **simple at every finite n**, with a gap closing
like `q^{-N}` — 1.48e-2 at n=16, 1.00e-14 at n=64, 8.66e-24 at n=96, in exact
rational arithmetic to 40 digits.

The distinction is not pedantic. *Degenerate* implies basis ambiguity inside an
eigenspace — pick any basis, nothing is lost. The truth is a **conditioning**
statement: an individual eigenvector's sensitivity is set by the gap *inside*
the cluster (`q^{-N}`), a cluster projector's by the gap to the rest of the
spectrum (0.2). Measured, at 1e-13 relative perturbation and n=64: `u_1` rotates
by 3.0e-2 while `||dP_top2||` stays ~1e-13. Those license entirely different
theory.

**Consequences:** the shared primitive is the dominant *eigenspace*, not the
dominant eigenvector — truncate by pairs, never inside one. And "rank two is a
dead end" is retracted for the *projector* route, which is untried, though it
stands for the two-amplitudes route.

Original text below, kept because the numbers in it are still right.

Upstream (`pcg_asymptotics_2026-08-29.md` §~300, `pcg_notes.tex` §~732) reports
that PM has **two near-dominant eigenvalues**, and this is the priority family.
Three findings, in increasing order of how much they change the playbook:

1. **It is the mechanism for an unexplained observation.** The local decay rate
   sits above `lambda_*` and descends to it only at `T = Theta(N)`. With
   splitting `eps` and cancelling coefficients the survivor is
   `lambda^T (delta + c eps T)`, local rate `lambda(1 + 1/(T + delta/(c eps)))`
   — elevated, descending on timescale `1/eps`. **A single exponential cannot
   have this shape**, so a growing residual is the expected signature.
2. **Rank two is a dead end as a route to a formula.** The cancellation between
   modes is of order the inverse relative splitting and grows exponentially:
   at n=64 each mode alone gives `1.05e12`, together `8.7e-2` against exact
   `9.1e-2` — cancellation `1.2e13`. So "use both modes" diagnoses the problem
   but does not solve it.
3. **`L^2` closeness of eigenvectors is not evidence the amplitude is right.**
   The two modes have overlap 0.9918 and visually indistinguishable weight
   distributions, yet differ in `A(0)` — because `A(0)` is a pointwise value at
   a configuration carrying `1e-29` of the norm, not a norm-continuous
   functional. Davis-Kahan, Rayleigh quotients and residual enclosures are
   **structurally unable** to reach it.

This connects to Percy's existing heuristic — residual flat/shrinking in n is a
fittable constant, residual growing in n is structural. The near-degenerate pair
is a concrete cause of the growing case, so the heuristic gains a mechanism.

## T10 — The equivalent pattern for the other notions — Theo Theorist
At the theory level: what does the approximation scheme look like for each of
the remaining notions? The user expects most to be **much simpler**. Percy's
coverage analysis is the starting point — additive/measurable swap an
l-infinity ratio for an l1 row functional; spectral gap has no amplitude step
at all; anticoncentration is one entry of the kernel.

## P4 — Turn T10 into instruction lists — BLOCKED on T10 — Percy Planner
Once the theory for each notion exists, `PATTERN.md` gains a phase list per
notion, the way weak relative error already has one.

---

# Session-limit interruption, 2026-08-29 ~16:00

All three agents terminated early on an API session limit, mid-task. What
landed is committed; what each was doing when it stopped:

- **Theo** — T8 complete (`theory/numerics.tex`, 550 lines). Was starting T9;
  `theory/approximations.tex` exists at 427 lines and is **unfinished**.
- **Anna** — A2b stage 1 complete (`shared/kernels.py`, `tests/`). Stage 2 not
  started: `shared/notions.py`, `shared/registry.py`, `shared/numerics.py`.
- **Adam** — mid-C2, having just caught an error **in his own method** (below).

## C2 note — Adam's self-caught error, worth keeping
He reported his numbers disagreed with Theo's, then found the cause was his own:
he used the **stationary measure** as the Haar reference, but the Haar limit is
a **rank-2 projector** onto `span{I^⊗n, S^⊗n}`, not rank 1. He had not re-run
when he was cut off, so **the C2 verdict on `lem:chi2` is unknown** — do not
read his disagreement as a finding against Theo.

This trap belongs in his notes: it is the same shape as the `haar_row` bug
upstream (`sector_kernels` returning `pi_supp` where the truth is `delta_b`),
and as the `> 0` support mask that manufactured a spurious `eps_r = 1.078`.
Three instances now — **getting the Haar reference wrong is a recurring class,
not an incident.**

## A2c — docstring sweep: DONE, findings unpromoted
`_agents/archivist/docstring-sweep-2026-08-29.md`. Five load-bearing facts exist
nowhere in any `.md`/`.tex`. Two connect directly to live work:
- the `sqrt(K_ij K_ji)` symmetrisation is the **constructive counterpart** to
  `numerics.tex`'s gauge story — that says the symmetrised form is
  ill-conditioned, this says how to build it anyway without touching `pi`;
- it independently confirms T9a: "the mixed sector's dominant eigenvalue is
  **doubly degenerate to 1e-14**."

## A2e — Read `theory/claude/eigenstructure_notes_2026-08-29.md` — TODO — Anna
User's flag: upstream moved while we were limited out, and this file has results
Theo will want. Read it, summarise, route to Theo. Not a full re-survey.

## T11 — Promote the five sweep findings into `theory/numerics.tex` — TODO — Theo
Items 1-5 of the sweep. Item 5 in particular slots directly beside what he
already wrote.

## A2f — Fix the wrong supporting number in the family theory doc — TODO — Manager/Implementer
`families/perfect_matching/theory.tex` L217 cites 1.57/1.37 as measured evidence
for choosing `1/(N-1)`. Anna found three upstream statements of that residual;
the 1.57/1.37 pair is 3x larger than the other two and *decreasing* in n, which
no `c/N^2` residual does — consistent with `1/N` having been subtracted and
mislabelled `1/(N-1)`. `pcg_notes.tex` says +0.53; the new note implies 0.524.
**The conclusion is unaffected** — `1/(N-1)` is still the better finite-N choice,
and the new note explains why (it absorbs 1 of a2's 1.524). Only the supporting
number is wrong, and a better one exists. That subsection can now be closed.

## Rule refinement, from A2e
**Newest wins on framing and retraction. It does not automatically win on
arithmetic.** Three upstream documents state the same residual; the newest is
not the outlier, but being newest was not what settled it — checking which value
was internally consistent was.

---

# Filed by Adam Auditor, 2026-08-29 — C1/C2/C3/C4 pass complete

Findings are in `families/perfect_matching/auditor_suggestions.md` (F1–F10, all
OPEN). C1's general shapes and standing checks are in
`_agents/correctness-auditor/notes.md`. Follow-ups, in priority order:

## C-F3 — `apply_row_transfer` layer-rule trap — Anna Archivist / Implementer
**Highest priority of this batch: it is in shared code, on the priority family.**
`shared/kernels.py:486` mixes over the edges it is passed; a PM layer is a
product over a matching's disjoint gates. Measured `||dK||_max = 0.81` at `n=4`,
`eps_a` wrong by a factor rising from `2.6` to `64` over `T = 2..12`, and every
existing oracle passes on the wrong kernel. Fix + regression numbers in F3.

## C-F1/F5/F8 — the ergodic-class decomposition needs a label and three citations — Theo Theorist
`lem:chi2`'s `pi`, `eq:gaptotvd`'s `lambda_2` and `#3`'s "parity split" all
depend on "each sector splits into two closed classes, `K_Haar` is rank 2", and
it has no assumption label, so no reduction can cite it. §3's own header says
that is a bug in the list. F1, F5, F8.

## C-F4/F6/F9 — three numbers in the theory docs — Theo Theorist
- `pi_min` in the same-sign sector is the min/max **ratio**, not `pi_min`
  (`convergence_reductions.tex` §2.2); the conclusion survives, the number does
  not. F4.
- the `sqrt(pi/2) = 1.2533` chi-squared tightness constant is not reproduced on
  any circuit family: measured `1.006`–`1.022` same-sign and `1.37`–`1.77`
  **growing with `n`** in mixed. F6.
- mixed-sector `kappa` in `numerics.tex` is `(q^2-1)^{(n-1)/2}` over the
  support. F9.

## C-F2/F7/F10 — three corrections of what a claim actually says — Theo Theorist
The chi-squared "free assertion" catches a transposed applier but provably
**cannot** catch dropped multiplicities and does not catch the wrong reference
(F2); A0's "A2 alone does not" contradicts §3 A2's "A2 implies A1" (F7); the
mixed all-ones row should be included and asserted zero, not excluded (F10).

## C-F11/F12 — two more for the Theorist
`lem:palindrome`'s hypothesis is stated on moment operators but part (3) needs
the layer *ensembles* (F11 — no family here is affected, but the lemma is
stated more generally than it is proved).  And the diagonal collapse is
numerically **exact** at even brickwork depth where it is unlicensed (F12),
which makes small-`n` "verification" of it actively misleading; the pair max is
also attained by a diagonal/off-diagonal **tie** rather than by diagonal
dominance, so any collapse argmax needs a tie count.

## C-H — put the four standing checks in `tests/` — Implementer / Anna
From the C1 notes: `assert_decays_to_haar`, `rank(K_Haar) == 2`, support
agreement under a relative tolerance, and the lumped normalisation guard. They
belong beside `assert_reversible` in `shared/kernels.py` as assert-oracles, per
`CONVENTIONS.md` §6 ("assert-oracles are part of the physics"). All four are
validated against real instances except the Class 2 (symmetrised-gauge) one,
which is a proposal — see the notes.

## C-I — import the non-PCG witness ensemble — Anna Archivist
Three live claims rest on it (`5.7x` off-diagonal in mixed; A1'' sufficient but
not necessary in same-sign; the `eps_r = 1.078` support-mask incident) and none
can be checked here because the ensemble is not in this repo. It is the only
object in the material whose job is to be a counterexample, and `CONVENTIONS.md`
§6 tier 3 makes it required test material.

## C-J — environment: my mistake, reverted — Manager
Before `environment.yml` existed I ran `pip3 install --user numpy pytest` on the
system interpreter, which that file explicitly forbids. **Reverted** — the
system interpreter is back to no `numpy` and the conda env is intact. All my
numbers were re-run under `/opt/miniconda3/envs/qaravan-env/bin/python` and are
bit-identical. `tests/`: 30 passed, 13.4 s. Anna's `environment.yml` is the
right fix and closes this; the only thing left is a README pointer to it, or the
next agent repeats what I did.

## C5 — the port review — still BLOCKED, but partly discharged
`shared/kernels.py`'s `edge_transfer`, `apply_row_transfer` and `haar_kernel`
now agree with an **independent** construction (explicit 2-copy operator space,
exact commutant twirl, no shared closed forms) to `<= 1.1e-15` at `n = 4, 5` in
both sectors. That is `PATTERN.md` Phase 0's gate, genuinely passed. The rest of
`shared/` does not exist yet.

## T12 — A6 label collision — TODO — Anna (she is in that file)
`families/perfect_matching/theory.tex` uses **A6** for an upstream assumption
("the max over labels is attained at k=0") while shared **A6 is reversibility**.
Two different assumptions, one label, in documents that cite each other. The
family-side one should be renamed — shared labels are the namespace, family docs
are the borrowers. Theo spotted it and did not rename it because another editor
was active in the file.

## C6 — Land the independent kernel as a permanent Phase 0 gate — TODO
Adam built an independent kernel construction (explicit 2-copy operator space,
exact Haar twirl, no shared closed form) and used it to confirm `lem:chi2` and
catch F3. It lives in the session scratchpad and **will be lost**. It should
land as `tests/test_independent_kernel.py`. That is what `PATTERN.md` Phase 0
asks for and there is currently nothing else that plays the role.

## Correction to a claim relayed to the user
I told the user the new eigenvalue series means "the natural variable is 1/N,
not 1/(N-1)". Theo: that phrasing invites the backwards conclusion. It is about
the *expansion* variable. `1/(N-1)` absorbs 1 of `a2 = 1.5238` leaving 0.524;
`1/N` leaves 1.524. So **`1/(N-1)` is 2.9x better and the existing
recommendation stands**; the three-term form beats both.

## Promoted finding — the `b -> ~b` label tie is NOT generic — Theo
Measured at n=4 with the edge-averaged complete-graph layer: the same-sign
argmax is **unique** (tie count 1), mixed ties at 4. The tie needs a
**site-covering layer** — consistent with A1's rank-collapse explanation and
*not* with time-reversal symmetry. A shared test assuming it would have been
wrong. This is the rank-collapse-vs-TRS distinction showing up as a concrete,
measurable difference between families rather than as a caveat.

## I1 — First implementation task — Iggy Implementer
`families/perfect_matching/ensemble.py`: ~30 lines (`LAYER_RULE`, `layers(n)`,
`routes()`) and the registry goes live. Then PATTERN.md Phase 0 -> 1 for PM,
weak relative error.

## P5 — `CONVENTIONS.md` §3 needs `LAYER_RULE` — Percy
`registry.load` now requires it on every family module; the family-interface
table doesn't list it.

# First validated PATTERN.md defects — from the Implementer, 2026-08-29

The playbook was written on the promise that an Implementer could follow it
without opening `theory/`. Iggy is the test. First results:

## P6 — Phase 0 has no failure branch for "the prerequisite module doesn't
exist" — TODO — Percy
Phase 0 says confirm the shared route against the small-n exact oracle. **There
is no shared route** — `shared/solvers.py` does not exist, though `CONVENTIONS`
§2 lists it in the *first* column, "needed before the first number". That makes
it a missing module rather than a PATTERN defect, but Phase 0's parenthetical
"(No code paths yet — placeholders until shared/ exists)" is now **stale in a
misleading way**: `shared/` does exist, and Phase 0 still cannot run.

The general gap is the interesting one: no step has a branch for *its
prerequisite not existing*. Every failure branch assumes the step ran and gave a
bad answer. Worth a cross-cutting rule rather than a patch to Phase 0.

## S1 — `shared/solvers.py` — Iggy is building it family-side, for promotion
General solvers over `2^n`: histories, dense `eigh`, ARPACK. The only depth-T
kernel builder in the repo is `dense_kernel`, **test-local** inside
`tests/test_layer_rules.py` — which by CONVENTIONS' own boundary test ("would a
second family re-implement it?") belongs in `shared/`.

Iggy is building both Phase 0 routes inside `families/perfect_matching/`,
explicitly marked for promotion, and will report which parts are
family-independent so the promotion is a move rather than a rewrite. Recorded as
debt rather than absorbed. **Nobody else should write it concurrently.**

## C7 — `test_registry.py` fixture regression — Adam
`test_declared_but_unimplemented_raises_its_own_error` uses `perfect_matching`
as its fixture — the one family the registry's own docstring names as the first
to activate. Activating it broke the test: **1 failed, 123 passed**. The test is
right about the behaviour and wrong about the fixture; any still-inactive cell
(`star`) pins the same thing durably. Iggy reported rather than fixed it,
correctly — `tests/` is the auditor's territory this pass.

## T13 — Notation collision across theory documents — TODO — Theo
The spectral-gap notion's deliverable is `lambda_2(K)` (largest non-unit
eigenvalue); the same number is `lambda_1` in `approximations.tex`'s spectral
sum, because that indexing starts from the non-unit spectrum. Percy warned about
it in `PATTERN.md` §A, but fixing it means **choosing one indexing across
`theory/`** — cross-document, so it needs one hand, not three.

Not cosmetic: two documents that cite each other using one symbol for two things
is the same failure shape as the A6 label collision, and as `assert_reversible`
naming a measure that doesn't exist.

## Recorded: the Planner routed around an open decision, and said so
`spectral_gap_*` was blocked in TASKS on whether we want a per-family gap
deliverable. Percy wrote it in full anyway, narrowing the decision rather than
waiting: G3's `lambda_2/lambda_1` is a **prerequisite for every other notion's
rank step**, so it must be computed regardless of how the deliverable question
lands. He flagged this as routing around an open decision rather than letting it
look like the decision was made. That is the behaviour I want — the flag is what
makes it fine.

## T6 — Settle A1 for open-boundary brickwork — DONE
Deferred as off-family, then settled anyway while working the audit. Answer:
A1 is false at even depth. See item 10 in STATUS.md.

# C5 stage 1 — two right-conclusion-wrong-reason findings

## T14 — A1'' is not "never automatic" — TOP PRIORITY — Theo
Verbatim from Adam:

> "A1'' is free at even depth for any ensemble with A2 and a Hermitian one-layer
> Delta, and free at all depths iff Delta_1 is PSD."

§3's A1'' entry currently says "never automatic — proved per architecture".
Measured in this repo, not cited: the witness satisfies `M_T = M_1^T` (residual
1.2e-16, 40 seeds), `Delta_1` is Hermitian (1e-17), so at even T
`Delta_T = (Delta_1^{T/2})^2` is PSD — A1'' verbatim. Min eigenvalue of the
symmetric part ~-3e-15 at even T, genuinely negative (-1.6e-2 to -5.5e-1) at odd
T for every seed where the collapse fails.

**The trap, and it is live:**

> "Brickwork's 'odd depths only' is the same lemma with a period-2 word instead
> of a period-1 one — the word is a mirror-square at odd length there and at
> even length here. **The parities are opposite**, which is a live trap: anyone
> carrying 'A1'' holds at odd depth' off the brickwork row onto an i.i.d. family
> gets exactly the wrong half of the depths."

One lemma, two families, inverted parity. This is precisely the "same shape,
therefore same object" error the auditor's notes already warn about — now with a
concrete way to get it wrong.

## C8 — a test citing a theorem whose hypothesis is false where it runs
`test_same_sign_collapse_holds` cites Belkin Theorem 1, whose hypothesis (ii) is
A1''. On the shipped seed it runs at T=1 and T=3, where `Delta` is indefinite —
**A1'' fails and the test passes anyway.** Conclusion right, citation wrong; what
it actually evidences is the stronger sufficient-but-not-necessary statement.
Same shape as the label-tie/TRS incident.

## The witness even-depth case is not an accident — re-pin it
Anna pinned it as "happens to hold". It is forced. Adam's point about why this
matters more than a docstring: re-pinned correctly it becomes **the only positive
test in the suite tying an assumption label to its consequence** — the licence
check `convergence_reductions.tex` §2 asks for and nothing currently performs.

## C7 — DONE, and improved
Now ranges over every inactive cell derived from the registry, and asserts loudly
if the inactive list is ever empty so it cannot go vacuously green. Suite back to
green.

# Phase 0 gated for PM — five more playbook gaps (Implementer, stage 2)

Full detail in `families/perfect_matching/working_notes.md`. Ranked by his own
"the one I'd most want fixed" first.

## P7 — Nothing asks whether the gate can fail — TOP — Percy
Every other step has an "If it fails" branch; Phase 0's is "stop", which is
right. But no step says **verify the oracle rejects a known-bad kernel**. By
§0.1's own argument that is serious: Phase 0 is the only place a correlated
nine-notion bug is visible. He added it on initiative — ~15 lines, reusable by
every family.

## P8 — Phase 0 doesn't say what the oracle may *share* with what it gates
§0.1's three-item exclusion list is excellent and silent on the moment tensor and
minimal projectors. Sharing them is correct; the opposite reading ("write your
own Weingarten calculus") is available from the text and is a lot of work aimed
at the wrong target. **He decided it himself and only learned he was right when
the auditor's independent construction agreed.** One sentence fixes it.

## P9 — Phase 0's tolerance is unstated, and a constant is the wrong shape
Residuals track `2^n * eps_mach`: 3.0e-15 at n=4, 1.9e-14 at n=6, extrapolating
to ~9e-13 at n=12 — which brushes a fixed 1e-12 for reasons that are pure
accumulation. `shared.notions.row_functional_floor(n)` is exactly the right scale
and already exists; PATTERN cites it only in Phase 1.1.

## P10 — §0.6 item 6 is stated unconditionally but Phase 0 cannot obey it
No reference row exists when comparing kernels entrywise, and no tail is being
read. He judged Phase 0 exempt; the document doesn't say so, and someone taking
it literally would build the deviation gauge two phases early.

## P11 — No instruction to estimate cost before running
He ran a 170s job (both n=6 sectors in one process) and **blew the 120s cap**;
split by sector it is 88.6s and 116.3s. `CONVENTIONS` §4 says "estimate before
running" and assigns it to a `budget.py` that does not exist. PATTERN states the
cap as a rule and never as a step.

## S1 — `shared/solvers.py`: two callers to reconcile, not one
`dense.py` and `oracle.py` are family-independent end to end. But there are
**two different `dense_kernel` helpers with incompatible signatures** —
`tests/test_layer_rules.py:45` and `tests/test_notions.py:33`, nine call sites.
His `dense.kernel_at_depths(...)` covers both readings, so the promotion can
absorb them; it is the "quietly becomes a rewrite of the test suite" risk,
confirmed rather than hypothetical.

# C5 complete — filed by Adam Auditor, 2026-08-29

Findings F13–F20 are in `families/perfect_matching/auditor_suggestions.md`, all
OPEN. Cross-cutting shapes are in `_agents/correctness-auditor/notes.md`.
Follow-ups in priority order.

## C6 — DONE. `tests/test_independent_kernel.py` has landed.
39 tests, 7.3 s default / 12.3 s with `--runslow`. Full suite 161 passed, 2
skipped, 42.5 s — inside the cap, but it more than doubled the suite, so the
next person to add a heavy file should check the total rather than their own.
Gates `edge_kernel`, `apply_layer` (both implemented layer rules, **depth 2**,
which is what tests A5), `haar_kernel`, A7's rank-2 identities, and F3 from the
independent side. `q = 2` and `q = 3`; `n <= 4` plus an `n = 5` row subset.
**Do not refactor it to share helpers with `shared/`** — sharing nothing is its
only property.

## C9 — three assert-oracles are named for more than they check — Implementer
F13, F15, F16. One shape: each verifies a **necessary** condition and is named
for the **sufficient** one, which is what stops the next reader re-checking it.
Ordered by how much it costs to get wrong:
1. **F15** `notions.py` rests on **A1** and checks only **A4**. A1 is *false* at
   even brickwork depth (measured, §3), which costs #6 and #8 there. The module
   is currently correct because of which family happens to be active — the
   condition `registry.py` exists to remove. Fix: make the licence an argument.
2. **F13** `assert_haar_reference` **passes the C2 incident it was written
   for** — the same-sign stationary measure broadcast over every row. rank 1
   instead of 2, `eps_a` pinned at exactly `2.0` at every depth. Fix: A7's
   one-line rank/idempotence check, cited by label.
3. **F16** `symmetrise_reversible` checks the support pattern, not
   reversibility. A 4-state cyclic-bias chain is accepted and its spectrum
   changes (`{1,-0.6,±0.4i}` -> `{0.893,-0.493,0,0}`). Fix: Kolmogorov via a
   spanning-tree potential, `O(n^2)` and exact. **NB a birth–death
   counterexample proves nothing** — see F16 for why.

## C10 — `subdominant_modulus` returns `1.1e-16` for a non-site-covering layer — Implementer
F14. It drops every near-unit eigenvalue and never asserts how many; A7 fixes
that number at 2. A layer missing an edge gives 4 or 8 unit eigenvalues at
`n = 3, 4` and the reported decay rate is `1.11e-16` — "converges in one
layer", on a chain that never converges. Under-reporting, i.e. the direction
that manufactures design certificates. Two-line fix in the finding.

## C11 — Class 2 is validated; `fastchains.py` does NOT need prioritising — Manager
Answering the standing question directly: **no.** The two tasks blocked on the
PM shell chain are blocked on the wrong object. A reversible birth–death
surrogate with `pi_h ~ C(N,h) r^{N-h}` reproduces the phenomenon at `N ≤ 400`
with no family data, and it settles three things (F17):
- `assert_reconstructed_row` **cannot fire** on the natural reconstruction —
  both clauses are identities on `u^2` from a normalised eigenvector — while the
  amplitude it is guarding is wrong by `3.4e17`;
- the replacement gate `2*eps*||u||/|u_i|` is validated to within a factor 2–5
  at three sizes and needs no remembered ceiling;
- the failure is in the **spectral** route, not the gauge: a propagated row
  through the same gauge is exact to `5.6e-17`. And `N ~ 200` is a property of
  **which entry is read**, not of `N`.
Porting family code to validate a shared check is the wrong dependency
direction. Port `fastchains.py` when a family needs it, not for this.

## C12 — re-pin the witness's two collapse tests — Anna / Implementer
F18, F19. The even-depth case is **forced**, not accidental: the witness has A2
at the superoperator level (`M_T = M_1^T` to `1.2e-16`), `Delta_1` is Hermitian,
so `Delta_T` is a square at even `T` and A1'' holds verbatim. Re-pinned as
"A1'' holds here and so does the collapse" it becomes the only test in the suite
tying an assumption label to its consequence. And
`test_same_sign_collapse_holds` cites Belkin Thm 1 at `T = 1, 3` where its
hypothesis (ii) is **false** on the shipped seed — right conclusion, wrong
licence.

## C13 — `arg_relative_*` has no tie count — Implementer
F20. `arg_additive_*` carries one, `arg_relative_*` does not, in the same loop,
against the module's own stated rule. The relative functional is where a tie is
most expected (F12). Two lines. `strong_sector_*` also decides with a bare `>`.

## T15 — `numerics.tex`'s gauge advice needs the per-entry gate — Theo
Consequence of F17. The current advice — assert a *measured* `n` ceiling per
family on any route that symmetrises — is a remembered number that goes stale
when the readout changes, and the measurement it rests on is a statement about
one readout. Pair it with, or replace it by, the per-entry induced floor, and
record the distinction between a **gate** and an **error estimate**: the same
bound refuses correctly at `N = 400` while under-reporting the error there by
17 orders of magnitude.

# Phase 1.1/1.2 done for PM — results and routing

## Result: PM weak relative error is NOT asymptotic by n=10
Depth-to-reach slopes `dT/d ln n` are nowhere near agreement, and the `1e-3`
slope goes **negative** (−0.024 at 8→10). Diagnosis separated from the
alternative by evidence, not assumption: the measured slope of `ln eps_r` vs `T`
equals `ln lambda_2` from an independent eigensolve **to seven digits**, so there
is no convention factor between curve and operator; redoing the table in gate
units leaves the slopes disagreeing just as badly. Mechanism is visible —
`lambda_2` is **non-monotone in n** (0.5467, 0.5840, 0.5736, 0.5492), still
wobbling at n=10.

## `r = 1` licensed for `perfect_matching`, same-sign, verified n = 4, 6, 8
Both of §2.4's tests. `lambda_2` within the even parity block sits at 0.20–0.24
and does not move with n — independently reproducing §0.3's stated figure.
**Per-sector fact**; says nothing about mixed, where the cluster lives and r = 2.

## P12 — `PATTERN.md` §1.1's reach number is wrong for mixture-type layer rules
Says the full `2^n` route reaches n ~ 12. For PM it is **n = 8**, because the
binding cost is the `(n-1)!!` matchings in the mixture, not the `2^n` state
space — 10395 matchings at n=12. Right mechanism, wrong number. Wants a clause.

## P13 — a cross-reference, which is the navigation failure a map cannot fix
The Implementer tested the **rowwise** diagonal collapse (each row's max on its
own diagonal) — not the theorem, and **false here by up to 0.19 at n=4**. The
theorem is the global equality, which holds to 1.2e-15. What would have caught
it is §0.4's Cauchy–Schwarz line, which controls the global max and says nothing
about any row — but §0.4 is titled "The sign rule — a free correctness proof",
and nothing in that title advertises that it justifies the collapse. **Add a
pointer from §0.2's collapse statement to that line.**

## S2 — `direction='function'` on `apply_layer` — Anna
The Implementer's one proposed shared change, and the cost is quantified: the
additive gauge's floor grows like `((q+1)/(q-1))^n = 3^n` where the ratio gauge's
is flat in n. `w -> wK` is the row direction that `apply_layer` implements; the
ratio gauge needs `u -> Ku`. Deriving it via reversibility gives
`Ku = ((pi*u)K)/pi` — this gauge plus a multiply-and-divide by `pi` every step,
strictly worse. Matters more the further Phase 1.3 pushes n.

## Recorded: the sharp floor indicator is neither floor formula
`eps_mach*pi_max/pi_min` is conservative by ~4x; `row_functional_floor` is
optimistic by ~6x. **What is sharp and free is the depth at which two routes
that must agree stop agreeing.** Worth promoting into PATTERN once confirmed on
a second family.

## Honest limitation, recorded as such
At every size this route reaches, **the reprojection guard cannot be validated
empirically** — PATTERN's "direct route dies near depth 35" is measured at n=12,
where the floor is 9e-13; at n<=8 the floor is 16–64x lower and the death depth
moves past the range Phase 1.1 says to scan. The Implementer is carrying the
guard on theory plus an inherited number, not on his own evidence, and said so
rather than reporting a check that passed.

## P14 — `PATTERN.md` carries BOTH eigenvalue conventions, and the ambiguity reaches a number — Percy
§A says "`lambda_2(K)` — the largest non-unit eigenvalue" (textbook indexing);
G3 says "`g_out(1) = 1 - lambda_2/lambda_1`" (our indexing, from the non-unit
spectrum). **Both readings of G3 produce a plausible O(1) value and neither
errors**: at PM same-sign n=4 they give **0.585** (intended) and **0.453**
(textbook reading).

`theory/` and `families/perfect_matching/` are swept; `PATTERN.md` is not, and it
needs **one pass, not a one-line patch**. This is T13's exact failure shape
inside the document most likely to be followed literally.

## P15 — "does not move with n" is too strong — Percy
`approximations.tex` said the mixed pair-to-rest gap "does not move with n" while
its own table four pages later shows **0.13 -> 0.23**, a 77% rise. The content is
that it does not *close*. Theo repaired the source; `PATTERN.md` reproduces the
stronger phrasing faithfully and needs the same repair.

## P16 — `C/A` should cite the corrected bound — Percy
§C's `C/A` requirement should now cite `prop:l1computable` and report
`rho_r(T) = max_b E_r(T,b) / eps_a_hat(T)`, with its floor — which is a
**half-precision** floor (`sqrt(eps_mach)*sqrt(chi^2)`, about `1.5e-8*||u_T||_2`),
not the full-precision one the old bullet implied.

This keeps the "do not substitute a cheap proxy" instruction closed: `E_r` is not
an L2-flavoured surrogate for an amplitude, it is an L2 *upper bound on an L1
truncation residual*, which §0.3 permits — §0.3 forbids certifying an amplitude
by an L2 quantity, and `E_r` certifies no amplitude.

## P17 — Should A1 be a family declaration? — QUEUED (not on the plot's path) — Percy
Anna's argument, which I endorse: **A1 is depth-dependent for brickwork, so no
caller should be deciding it per call site**, and a family declaration
(`def a1_holds(depth)` beside `LAYER_RULE` in `CONVENTIONS` §3's interface table)
is the only place that fact has a single home. The auditor offered it as an
alternative to the parameter; her view, and mine, is that it belongs **in
addition** — the parameter keeps `notions.py` uncoupled from families, and the
declaration stops each caller re-deciding.

**Second instance of one pattern.** `LAYER_RULE` came from the same kind of
finding: a per-call-site decision that should have been a per-family
declaration. If a third appears, the family interface is under-specified
generally and wants one pass rather than three patches.

## Candidate, not actioned — a 94s test
`tests/test_kernels.py::test_inter_layer_local_invariance_holds[3]` is two
6561x6561 matmuls. Unloaded the whole suite is ~25s; measured at load average
**212** it was 138s, with 94s in that one test. Question for whenever speed is
looked at: does it need q=3 at full size? **No Speed Auditor spawned** — not on
the path to the plot.

**The general point is worth more than the test:** a 120s-cap breach measured
under heavy contention may be the machine rather than the code. Measurements
should say whether they were taken under load.

## C14/C17 — filed, audit paused here — Adam Auditor
Findings F21–F25 and the C17 verdict are in
`families/perfect_matching/auditor_suggestions.md`. Ran under
`/opt/miniconda3/envs/qaravan-env/bin/python` — the `rqc-t2` env does not exist
yet. Nothing in `shared/` was edited.

**Actionable now, cheap, and none needs a second family to exist:**
- **F21 — `shared/kernels.py`.** `assert_reversible` takes no `n`, no layer
  word and no depth, so it cannot fail for any family. Measured passing
  (`2.8e-17`) at even open-brickwork depth where the true detailed-balance
  residual is `3.3e-2`. Split into `assert_edge_kernel_reversible(q, sector,
  parity)` and a real `assert_reversible(K, pi)`; the regression fixture is in
  the finding.
- **F22 — `shared/registry.py` + `CONVENTIONS.md` §3.** A1, A6 and A1'' vary by
  family *and depth parity* and have no slot in the family contract.
  `sector_collapse_licensed` is a caller-invented boolean. Give them the
  `LAYER_RULE` treatment: required slot, no default, cross-checked.
- **F23 — `shared/notions.py`.** `spectral_gap_weak` is per period; nothing
  records layers-per-period, so two families' gaps differ by a squaring.
- **F24 — promote `phase0.stage_haar` into `shared/`.** The only non-vacuous
  gate on the Haar reference lives in PM's folder; `assert_haar_reference` is
  vacuous on the default path and says so.
- **F25 — `phase1.stage_reach`.** Its docstring claims an `n=8` overlap gate
  that the code does not run. I checked by hand: the values agree exactly.

**Documents (C14b):** `CONVENTIONS.md` §1 still lists "the asymptotic functional
-form guess" as family-specific. Per the Koenigs finding the *form* is shared;
the mean map and the closure approximation are what is family-specific. Same
sentence belongs in `PATTERN.md` §1.4.

**Left filed, not cancelled — C15, C16, C18.** How far each got, and the
cheapest resumption point, is at the end of the C14/C17 section of
`auditor_suggestions.md`. Two things worth carrying:
- `n = 6` independent verification is now demonstrated (51.6s/40.0s per row-
  sector, agreement `1.1e-16`). The blocker was `2^n` materialised projectors in
  `tests/test_independent_kernel.kernel`, not `q^{4n}`; a 15-line site-wise
  readout removes it. `n = 6` is the hard ceiling (34 GB at `n = 8`).
- **`families/perfect_matching/lumped.py` is the highest-value unaudited file in
  the repo** (419 lines, unread). It is the `n ~ 40` route, so C1's Class 1
  (multiplicities) and Class 2 (symmetrised gauge) both live there. Resume the
  audit there, not at the top of the queue.

---

## C19 — Follow-up from the spectral-gap adjudication — TODO — filed by Adam Auditor, 2026-08-29

Four findings, F26–F29, in `families/perfect_matching/auditor_suggestions.md`
under "Adjudication — 2026-08-29". All measured on the project interpreter
`/opt/miniconda3/envs/rqc-t2/bin/python`. Owners differ per finding — this is
one task only because it came from one pass.

- **F26 — Theo + Percy.** `convergence_reductions.tex` §2.2's "equal spectra
  with unequal unit multiplicities give unequal gaps" is false and its own
  cited evidence refutes it. The sectors are **similar** at the label level:
  `k_mixed = (m⊗m) k_same (m⊗m)^{-1}` with `m = [[1,-1],[q+1,q-1]]`, verified
  symbolically for all `q`, and `m^{⊗n}` lifts it to every layer word of every
  family. So `spectral_gap_strong ≡ spectral_gap_weak` **identically**, not for
  PM by accident. The Implementer's `4.2e-15` is round-off and is right.
  `ORDERING.md` E3 loses its gap edge; row 2 of the recommended order is free.
- **F27 — Percy.** Do *not* delete all of E3 with it. The eigen**value** is
  free at every `n`; the eigen**vector** (which is what the strong notions'
  amplitude rung needs) is transportable only at small `n`, because
  `κ(m^{⊗n}) = 2.618^n` — `2.2e3` at `n=8`, `5.6e26` at `n=64`. Also:
  `gap_by_sector`'s two entries can now never disagree, so that agreement is not
  evidence of anything.
- **F28 — Theo.** `approximations.tex` `rem:exactdegen`: the same-sign odd
  block's top non-unit eigenvalue is 3-fold at `n=4`, **6-fold at `n=6`**, and
  **simple at `n=8`**. The remark says 3-fold at `n=4,6` and implies `g_in = 0`
  at every `n`. Needs the measured multiplicities and an honest range.
- **F29 — Iggy.** `Σ_C P[C] = 1` on the **propagated** mass (`run`'s
  pre-projection `drift`) fires at `8.0e-1` on C3 and on all four corruptions,
  including C4 where detailed balance is blind. It is computed, returned, and
  discarded by `stage_teeth` (`c, _, g = pair_curve(...)`), and it is not one of
  `assert_lumping`'s four guards. Capture it in the teeth table and assert it in
  `run` pre-projection. Also: C3 under-reports by a factor **3.7** (reports 27%
  *of* truth), not "by 27%".

Blocks nothing. **The audit queue stays paused** — C15, C16, C18 remain filed
and `families/perfect_matching/lumped.py` is still the resumption point.

## SP1 — Reproduce and characterise the n=14 kernel result — TOP — Sammy
His first spawn died mid-measurement having just reported **n=14 in 4.5 s /
2.5 GB, against n=8 in 30 s**. Unverified. If it holds, the exact route's
ceiling moves three sizes for *every* notion — cost is per-kernel, not
per-notion — which is the highest-leverage number available.
Recovered into `_agents/speed-auditor/notes.md`.

## AUD-C20 — F28's n=8 multiplicity is seven, not six — Adam (queued)
Theorist confirms 3/6/1 at n=4,6,8 as filed, but the n=8 **second** level
`0.31687915` is **seven**-fold, stable at tolerances 1e-12 through 1e-6.

Two things he found that outrank the correction: the multiplicities are
**q-independent** (3, 6, {1,7} at q=2,3,5), so structural; and they are
**exchangeability degeneracies** — break `S_n` with a generic non-uniform
matching distribution, changing nothing else, and the n=6 six-fold top splits
into six simple eigenvalues. **Exact degeneracy is what a large symmetry group
buys and is not generic**, so a non-exchangeable family reverts to the *cluster*
arm, which is the harder one. Left open honestly: 6 is not an `S_6` irrep
dimension, so the n=6 top is an unexplained merger of isotypic levels.

## SH1 — `shared/notions.py` docstrings — Anna (queued)
`spectral_gap_strong` should say it is *provably* equal to
`spectral_gap_weak`, so a future reader does not read the equality as evidence.
`gap_by_sector`'s two entries can now never disagree.

## SP1 — RESULT: the n=14 lead REPRODUCES — Sammy — DONE, four follow-ups filed
`n=14, same-sign: 5.13 s / 2.44 GB peak RSS` (predecessor: 4.5 s / 2.5 GB).
Load 2.5–8 at start of every run, no competing `python`, GEMM flat at ~190
GFLOP/s across a 64x work increase — not a contention artifact.

**The construction is the finding, and it is not an optimisation of the
enumeration.** A uniform random perfect matching pairs site 0 with a uniform
`j`, and *conditionally* the rest is a uniform random PM of the other `n-2`
sites — disjoint tensor factors, so the conditional layer factorises and the
sub-layer is the same tensor for every `j`. `(n-1)!! * (n/2) * 4^n` becomes
`O(n * 4^n)`; **the mixture is never enumerated.** Exact (`1.3e-15` vs the
enumerating route at n=8, `1.1e-14` at n=10, both sectors, and `q`-general),
and *better* conditioned than the route it replaces — row-sum error `2.2e-16`
flat in `n` against `1.1e-14` and growing.

**But the wall moved rather than receding, and the reach must now be stated per
stage.** With a free kernel, `all_notions.stage_sweep` still dies at **n=12**:
it recomputes the one-period spectral gap once per depth (26 dense `eigvals`
per `n` where 2 are needed), and it holds `12 depths x 2 sectors x 4^n` = 48 GiB
at n=14. Full nine-notion sweep at **n=14 in 46.5 s / 4.35 GB** is reachable
once the gap is hoisted, done in the reversible gauge (149–186x), and the depth
loop carries the `n+1` `S_n`-representative rows instead of `K^T`.

Findings SF1–SF7 in `families/perfect_matching/auditor_suggestions.md`;
cross-family tricks in `OPTIMIZATIONS.md`; patterns in
`_agents/speed-auditor/notes.md`.

### SP1a — Land the recursion + the three downstream fixes — TODO — Iggy
In this order, because each is worth less without the one before it:
1. **SF1** the recursion, as a new PM route `dense_2n_recursive`, `valid_n
   (2,14)`, **keeping `dense_2n` as its gate at n=4,6,8,10** — that gate is the
   only thing separating "we removed the enumeration" from "we replaced the
   ensemble", and it costs 16 s.
2. **SF2** hoist the spectral gap out of `notions_at_depth`'s per-depth path,
   and fix `cost_gap`, which currently records 1/13 of the eigensolve cost.
3. **SF3** `subdominant_modulus_reversible` alongside (not replacing)
   `subdominant_modulus`, gated on the overlap `n<=12`. Assert **both**
   self-adjointness and the per-class unit-mode count — measured, each is blind
   to a corruption the other catches.
4. **SF4** a `rows=` argument on `shared.notions.row_functionals` so a query-row
   block can be passed instead of a square `K`. Name the `S_n` licence at the
   call site; it is family-specific and `graphs/path` does not have it.

### SP1b — `MEMORY_FRACTION` is not the problem; the base is — TODO — Anna/Manager
The Manager asked me to tune `1/3`. Measured mid-session: physical 24.0 GiB ->
ceiling 8.0 GiB, but **available is 5.60 GiB** (free 0.01 + inactive 5.56), swap
12.93 GB used of 14.34 GB, compressor holding 48.2 GiB in 9.48 GiB. The ceiling
admits a job **1.43x larger than the machine can hold**, and the 5.6–8.0 GiB
band is admitted *and* swaps — which disarms `predict_bytes`'s own warning that
a wall time measured past the ceiling is the swap. Recommend reading
availability (`vm_stat` on Darwin, `MemAvailable` on Linux) with physical as a
fallback, saying which was used, and **recording availability at the top of every
capped run for a few days** before naming a new fraction. I decline to guess a
number I have one sample of.

### SP1c — `hard_cap` is exact on a loop and overshoots by one LAPACK call — TODO — unassigned
Measured, 5.00 s budget: pure-Python loop fires at **5.00 s**; `dgeev` at
N=4096 fires at **26.54 s** (5.3x — the full length of the call); `dgemm` at
N=4096 finishes first. Matches the Archivist's 17x GEMM measurement; the
overshoot grows as `N^3`, so at n=14 a single `eigvals` would exceed the cap by
15–18x and need a manual kill. Not a defect in the module — its docstring says
this — but its stated reason ("the largest single array op is a 441x441 matvec")
is no longer true of PM. Wants the *time* analogue of `predict_bytes`: refuse an
`eigvals` above a measured `N` rather than starting one. Calibration is in SF7.

### SP1d — Reach statements must be per stage, before `graphs/path` writes its own — TODO — Percy
PM's reach was recorded as one `n` and that is why the wall moved without anyone
noticing. Measured: `edge_averaged` is `O(|E| * 4^n)` and `alternating_disjoint`
is `O(n * 4^n)` — **`(n-1)!!` was the grid's only super-exponential prefactor**,
so SF1 does not transfer to `graphs/path` and does not need to. What *does* need
saying in `families/README.md` next to the layer-rule axis: after SF1 all seven
folders sit on the same `4^n` memory wall, and the four stages (kernel / depth /
gap / readout) hit it at different `n`. Note especially that SF4's row reduction
is licensed by `S_n`-invariance, which PM and `graphs/complete` have and
`graphs/path`, `graphs/cycle` and both brickworks do **not**.

## THEO-L1 — a false negative in the Theorist's own log — queued
`_agents/theorist/log.md` line 153: *"every fixed graph in our taxonomy fails
both lumping conditions."* The path Implementer's measurement contradicts it —
**reflection is an exact lumping with `pi` constant on orbits** (relative spread
exactly 0.0, n=4,6,8, both sectors), worth a factor of 2.

Small in itself; the risk is that it is in his **memory file**, so the next
family inherits a false negative that would stop them looking for a lumping they
have.

## PM-SWEEP — `working_notes.md` still carries both conventions — Iggy (PM)
The banner I appended explains the clash and the Theorist confirmed it correct,
but **the tables themselves are unswept**: `lambda_2` at line 394 and
`lambda_1` at line 525 for the same number. The Planner rates this the
highest-value remaining item in the convention sweep — above `shared/notions.py`
— **because it is numbers rather than prose, and this file holds the anchor
numbers everything else quotes.**

Append-only file, so the fix is a correction entry, not a rewrite of the tables.

## PLAN-D7 — Phase 0b's teeth corruption is INERT on four of seven cells — Percy
Phase 0b names *"an edge-averaged mixture over the same edges"* as **the**
wrong-layer-rule corruption. **For `graphs/path` edge-averaging is the RIGHT
rule**, so that corruption is a no-op there and the stage would have **passed
while testing nothing**.

It names an instance where it means a shape, and the named instance is inert on
the four `graphs/*` cells. The Implementer's suggested wording: *"the layer rule
from a different cell of the grid on the same connectivity."*

This is a teeth stage — the thing whose whole purpose is that a gate has been
seen to fire — failing to fire on more than half the grid. Same family as the
two checks-that-cannot-fail found yesterday, and worse, because this one was
written *as* the fix for that class.

## PLAN-D8 — the cap cannot bound an atomic BLAS call, and a live route is one — Percy
`shared/budget.py`'s SIGALRM lands between bytecodes, so one `dgemm` is atomic.
The path's character-basis route is exactly one large matmul (`H @ K @ H`) —
1.1e9 flops at n=10, 7e10 at n=13. Needs a **size check before the call**, not a
timer around it. Reach tables should say which stage is cap-guarded; the
Implementer noted this *before* writing the route.

## Recorded: the cap fired in production and the prediction was not wrong
`stage_predict` modelled the gate plan and not `stage_teeth`, which ran the
oracle at n=6 (134 MB per label against 0.5 MB at n=4). The Implementer's
framing is the useful part: **"The prediction was not wrong about what it
modelled; it did not model the stage that blew the cap"** — which arithmetic
alone cannot catch, because the arithmetic was over the wrong set of runs. Fixed
by deriving the cost model's call list from the stages.

## THEO-A1 — a retracted claim survives in a second theory file — Theo (assigned)
`theory/approximations.tex` still carries "do not infer the strong gap from the
weak one", which `convergence_reductions.tex`'s `prop:sectorsim` **retracted**.
The retraction swept `ORDERING.md` and `PATTERN.md` and missed this file, so
**a reader of `approximations.tex` alone computes both sector gaps for no
reason.**

Worth asking while fixing it why the assumption-label system did not catch a
retracted claim surviving in a sibling document — that is the failure the labels
exist to prevent.

## Deferred by the user, available on request — free-fermion info-gathering
The user knows about the free-fermion result for linear graphs and does not want
to deal with it yet. Their offer: *"If you want to do anything on it, you can ask
Anna to go do some info-gathering on free fermions for linear graphs. There's
lots already written."* **Not spawned** — it is non-PCG and PCG has priority.
Spawn it when the path family comes back up.

### SP1e — S2 (`direction='function'`): recommend WON'T-BUILD — TODO — Manager to close
Three reasons, any one sufficient. (a) The `1.2e-2` floor at n=24 is a **lumped
mass-coordinate** number and `working_notes.md` §1.3 says S2 would not change
`lumped.py`; it changes `deviation.py`, the full-space route. (b) On *that*
route the additive floor `eps*3^n` first reaches `1e-3` near **n=27**, where the
layer alone is 131,000 TiB — six orders below the readable level at the n=14
the route actually reaches. (c) **The floor is not `eps*pi_max/pi_min`.** Built a
genuine function-direction gauge and ran it against the shipped
`deviation.run`: worst *entry-wise relative* disagreement `3.3e-13` at n=12
through T=60 **including at argmin(pi)**, with no plateau at all — the signal
reaches `2.4e-19`, three orders below the predicted absolute floor of `1.18e-10`.
Reason, as a proof: `(wK)(a') = pi(a') * sum_a u(a) K(a',a)` by reversibility, so
every summand carries `pi(a')` and the additive gauge is automatically
*relatively* accurate on a reversible chain. The bound was derived without
reversibility, which is a standing project fact.
Two corrections worth landing even though the task closes: `floor_estimate` is a
**gate, not an error bar**, and is ~10 orders conservative here (the recorded
"~4x conservative" is a much smaller claim than what I measure); and
`deviation.py`'s "this route's floor grows with n and the ratio gauge's does
not" is true of the bound and false of the route. Detail: SF8.

### SP1f — Site-wise readout in `test_independent_kernel`: 9x, 8.6 GB -> 1.16 GB — TODO — Adam/Iggy
Adam's proposed fix works and does more than he claimed: the `2^n` **materialised
projectors** and the `2^n` **`trace_product` calls per row** both go, since each
call was a full `q^{4n}` contraction. Measured, n=6 PM one row depth 1:
**51.6 s / 8.6 GB -> 5.75 s / 1.16 GB**; readout is now 0.031 s, 0.5% of the row.
Validated against `IK.kernel` at n=2,3,4 (`<=5.6e-17`) and `shared.kernels` at
n=5,6,7 (`<=7.8e-16`). Code is in SF9, 8 lines; **the `moveaxis` is load-bearing**
— without it the readout returns a plausible block-structured wrong answer, not
an exception, which is how I found it.
**Spend the 9x on coverage, not on n.** PM has no odd n and n=8 needs 32 GiB per
operator, so the ceiling stays n=6 — but *within* one window: **7 rows (one per
Hamming weight) x depths 1 AND 2 at n=6 in 80.4 s / 1.04 GB, agreeing to 4.4e-16
and 2.2e-16.** That is 14 row-depth pairs where the shipped route affords 1, and
it includes the depth-2 comparison that tests A5. It closes C16 for PM at n=6
rather than moving it one size.
**Explicitly do NOT also prefix-share the PM mixture in the oracle** (45 twirls
-> 20 at n=6). Exact CSE, and still wrong to do: it makes the oracle's control
flow the same shape as SF1's recursion, and the oracle's whole value is sharing
nothing with what it gates.

## S2 — `direction='function'` — WON'T-BUILD, and the reason is a refutation
The Speed Auditor did not weigh the cost; he showed **the motivating problem does
not exist.** A genuine function-direction gauge agrees with the shipped
`deviation.run` to **3.3e-13 entry-wise relative at n=12 through T=60, including
at `argmin(pi)`**, with no plateau — the signal reaches 2.4e-19, three orders
below the predicted 1.18e-10.

**The bound was derived without reversibility.** By reversibility
`(wK)(a') = pi(a')·sum_a u(a)K(a',a)`, so every summand carries `pi(a')` and the
additive gauge is automatically *relatively* accurate. The `1.2e-2` floor that
motivated S2 is also a **lumped mass-coordinate** number, and the working notes
say S2 does not change `lumped.py` — on the route it *does* change,
`eps*3^n` first reaches 1e-3 near n=27, needing 131,000 TiB.

## SP1e — the measurement that would actually change a reach — unassigned
`lumped.py`'s mass-coordinate floor (`1.2e-2` at n=24) was **not** re-derived.
The Auditor is explicit that his reversibility argument **may not transfer**
there, because those summands carry class multiplicities. He names this as the
one outstanding measurement that would move a reach rather than a document.

## SP1f — spend the independent-kernel saving on COVERAGE, not on n — unassigned
Adam's site-wise readout works and does more than he claimed — the `2^n`
`trace_product` calls per row were each a full `q^{4n}` contraction, so they go
too: **n=6, one row, depth 1: 51.6 s / 8.6 GB -> 5.75 s / 1.16 GB**, validated
to <=7.8e-16.

Recommendation: **7 rows x depths 1 and 2 at n=6 in 80.4 s / 1.04 GB** — 14
row-depth pairs where the shipped route affords 1, *including the depth-2
comparison that tests A5*. That directly narrows Adam's C16 gap, where the sizes
results are produced at exceed the sizes they are independently checked at.

**Explicitly NOT recommended**, and the reason is the good part: prefix-sharing
the oracle's mixture is exact CSE, but *it gives the oracle the same control-flow
shape as the production recursion, and independence is its only property.*

## PLAN-D9 — §1.2's three-slope test CANNOT PASS on a family with an n-dependent gap — Percy, TOP
The most consequential playbook defect found so far, and it is structural rather
than a wording fix.

`T_reach` depends on eps through `ln(1/eps)/(-ln lambda_1)`, and on the path
`-ln lambda_1 ~ 0.2/(n-1)`. So consecutive eps decades' slopes **must** differ by
`ln(10) * d[1/(-ln lambda_1)]/dn = 5 ln 10 = 11.51`. **Measured separations:
11.83 and 11.88**, and the gap *grows* with n.

> §1.2's three-slope test presumes the eps-dependence of `T_reach` is
> n-independent — an additive constant. That holds for a `Theta(1)` gap, as PM
> has. **It is false whenever the gap carries n-dependence, and then the test
> cannot pass however asymptotic the family is.**

**And the failure branch makes it worse:** it sends you to §1.3 to reach larger
n, which on such a family is pure wasted work — larger n *increases* the spread.

**The replacement invariant is free and already validated**: the collapse of
`[T(eps1) - T(eps2)]/ln(eps2/eps1)` onto `1/(-ln lambda_1)`, per n. Passes to
2.3e-3 at n=4..10. It needs no amplitude.

## PLAN-D9b — the hazard in the deliverable's own currency **[CORRECTED]**
**The first table was wrong by three orders of magnitude and the Implementer
caught it himself.** Corrected, second mode's residual at `T_reach(1e-3)`:

| n | 6 | 8 | 10 | 11 | 12 |
|---|---|---|---|---|---|
| true, measured | 2.5e-8 | 1.1e-6 | **1.8e-5** | 6.1e-5 | 1.7e-4 |
| originally filed | 2.7e-4 | 3.5e-3 | 1.8e-2 | 3.2e-2 | 5.1e-2 |

Model beyond measurement, marked **[D] not [V]**: 3e-3 at n=16, 9.6e-2 at n=32,
2.5e-1 at n=64 — and it runs *low* against measurement by 1.5-20x where both
exist, since it drops k=5,7,...

**The conclusion survives and strengthens.** `g_out * T_reach` still decays like
`n^-2`, so rank 1 still fails eventually; only the crossover moves. And at
n<=12 the residual is **<=1.7e-4 — perfect by any standard this project
applies — while the same fit is wrong by ~10% at n=32.** The family looks well
behaved exactly where it can be checked, *more* so than first reported.

## PLAN-D11 — a ratio of decay rates is not a residual — Percy
The error's reusable form, and it is a defect in two playbook sections.

The Implementer filed `exp(-g_out * T_reach)` as the residual. That is the ratio
of **decay rates with the amplitudes discarded**. The true residual is
`sum_{i>=2} c_i(b*) lam_i^T / (c_1(b*) lam_1^T)`, and here the amplitudes decide
it: the dominant label `10...01` is **reflection-symmetric**, the one-wall
eigenfunction goes like `sin(k pi (j+1)/n)` which is reflection-*anti*symmetric
for even k, so **`u_k(b*) = 0` exactly for every even k** — measured
`|u_2(b*)| = 8.7e-15` against `|u_1(b*)| = 2.08`, and `c_2/c_1 ~ 1e-29`
throughout n=6..12. The real competitor is k=3.

> `g_out` says how fast the competitor dies relative to the survivor. It says
> nothing about **whether the competitor was ever there** — and on a symmetric
> label, a symmetry can zero it exactly.

**§0.3 and §2.4 both frame the rank question in terms of `g_out` alone.** On this
family that framing is off by `1e3`, and the fix is one extra quantity the
eigensolve already has.

**Caught by §2.8's "ablate before fitting"** — the ablation disagreed with the
table. *"Had I fitted first, a constant would have absorbed the factor and the
diagnosis with it"* — which is what §2.8 exists to prevent, now demonstrated on a
real error rather than argued.

The Implementer's framing is the general warning: *the hazard is not that the
family is badly behaved, it is that **the family looks well behaved exactly
where it can be checked.*** Recorded before any fit exists.

## PLAN-D10 — §0.6 item 6 gives the wrong reason to prefer the additive gauge
Its stated reason is that the ratio gauge needs A6. **A6 holds at every depth on
the path**, so that argument was unavailable and the ratio gauge looked licensed.
The Implementer chose additive anyway for a different reason: the ratio recursion
acts on **functions** while `apply_layer` carries **rows**, so using it needs a
transposed applier — §0.6 item 1's error, measured on this family at exactly
**0.00e+00** on every diagonal readout.

*"Reaching for the conditionally-licensed gauge and writing a new applier to use
it would have traded a real assumption for a silent bug."* The item needs that
clause; the A6 reason alone points the wrong way on a reversible family.

# Three shared patches owed after the n=14 unlock — Anna (queued)
All three are **moves, not rewrites** — the family-side versions are written as
`dense.py`/`deviation.py` are.

- **SF2** `notions_at_depth` should take `gaps=` as a value.
- **SF4** `row_functionals` needs a `rows=` argument (only its `diagonal` return
  needs it).
- **SF3** `spectral.py::subdominant_modulus_reversible` moves to
  `shared/notions.py` **alongside — not replacing —** `subdominant_modulus`.

**One decision in `spectral.py` that looks like a mistake and must survive the
move.** The gauge is built from `pi`, **not** from `PATTERN.md` §2.5's preferred
`sqrt(K_ij K_ji)`. Reason: that form is **symmetric by construction**, so the
self-adjointness guard against it is an identity and can never fire.
`kappa(D^{1/2}) ~ 2e3` here, so the overflow argument the preference rests on
does not apply — **and the live guard is worth more than the conditioning.**

That is this project's own rule turned on the playbook's own recommendation:
choosing a worse-conditioned form because the better one makes a check vacuous.

## VERDICT — #2' == #2 is (a) PROVED GENERALLY. Template may use one row.
Scope: any family whose layers are built from the **Haar k=2 per-edge kernel**
with sector-independent mixing weights — every cell of our grid — at any n, any
q, any depth, **any ragged mixture**. Assumption: **A4 only**, discharged
taxonomy-wide because Haar is closed under conjugation.

**Why the per-edge -> per-family step is sound**, which was my stated doubt:
conjugation by a single fixed invertible `M_n = m^{(x)n}` is an **algebra
homomorphism** on the whole `2^n x 2^n` matrix algebra. Once the identity holds
per edge, products *and arbitrary linear combinations* follow — so a mixture
over gate sets acting on **different site subsets** is just a linear combination
and the subsets cannot matter.

Checked adversarially, from scratch, importing nothing from `shared/`: depth-3
products of random 4-component convex mixtures over **random partial matchings
of random sizes, deliberately ragged, deliberately not site-covering**, n=4..7,
q=2,3,5. Residual 2e-16 to 7e-15; spectrum multisets agree to 4e-15.

### TEMPLATE CONSEQUENCE — the row must name the quantity
**The equality is for the WHOLE-SECTOR subdominant.** It **fails** for the
*per-label in-class* `lambda_1` that `eq:gaptotvd` bounds a TVD by — in
same-sign a label's ergodic class is its parity block, while in mixed every
non-absorbing label sits in one class carrying both blocks' spectra:

| | same,even | same,odd | mixed |
|---|---|---|---|
| PM n=4 | 0.546667 | **0.333333** | 0.546667 |
| PM n=6 | 0.584000 | **0.328000** | 0.584000 |

For an odd-parity label that is a factor **1.64 in rate** — a materially
different sufficient depth. The max over labels coincides, which is why #2/#2'
are unaffected. **Anyone who reads "the gap is sector-independent" and
substitutes a per-label rate gets a wrong number with no error.**

## THEO-P1 — two wording defects in `prop:sectorsim`, self-caught, conclusion unaffected
1. It claims the lift holds for **"any gate set"** — overreach, and the costume
   problem exactly. The identity is a property of the **Haar k=2 per-edge
   kernel**; what generalises is *any set of edges, any distribution over
   layers*. Its own discharge paragraph three paragraphs later says the right
   thing, so **the proposition contradicts its own hypothesis statement.**
2. It concludes "#2' = #2 for every family" with **no assumption label**. The
   similarity is unconditional; the conclusion is not — #2' is "worst sector",
   so it needs **A4** for `{same, mixed}` to be the complete sector list.
   Without A4 there is a third sector `(0,2)` the similarity says nothing about.

## AUD-C21 — unit-test the SDP on small examples — QUEUED, not priority
User: *"at some point we may want to set up unit tests verifying that SDP matches
on small examples, if we haven't already."*

**Why it matters:** after the tautological measurement was withdrawn, our
independent evidence for `measurable_* == additive_*` is **empty**. The whole
weight is upstream's proof plus their SDP certification, and we have neither
re-derived nor re-run either.

**What we already have that is adjacent** (so this is smaller than it looks):
- `tests/witness.py` — the non-PCG locally-invariant ensemble, ours, 30 tests.
  Upstream certified on an ensemble of exactly this character, so the object the
  SDP would be run against already exists here.
- Upstream's `verify_identities.py` separately verifies **Prop 1** (parallel cone
  value = `2 max_b TVD`) at machine precision, both sectors, importing no
  `strong_pcg` code. That is the layer *underneath* the SDP and is the cheaper
  thing to port first.

**The obstacle is a recorded decision, not effort.** `environment.yml` lists
`cvxpy` under **DELIBERATELY ABSENT**, and says why: it is needed only by the
tester SDP, that run takes ~9 minutes, it therefore breaks the 120s cap, and
*"adding cvxpy would invite exactly that."* So this task cannot start without
revisiting that exclusion.

Two ways through, and the choice is the user's:
- **A genuinely small instance.** Upstream's certification is n=2 sites, T=1 and
  2, and takes 9 min *in total*; a single depth at n=2 may fit the cap. Nobody
  has measured one depth alone.
- **Slow-marked**, like `test_inter_layer_local_invariance_holds[3]` — out of the
  default path, run on demand. That is the established pattern for an expensive
  check that changes rarely.

**Sequence I would suggest when it comes up:** port `verify_identities.py`'s
Prop 1 check first — no `cvxpy`, no cap problem, and it gives us *some* owned
evidence in this area. Then decide about the SDP proper.

## PM-F5 — `formulas.md` F-V carries two withdrawn numbers — needs a family-side edit
The Theorist could not make it (family-side constraint). **`formulas.md` is now
the canonical file, so a known-false number in it is the worst place for one.**

`1.52 at n<=36, 1.35 at n~1000` are quoted as `relative_strong`'s eps-coefficient.
They belong to the **additive/measurable mixed** row. Upstream's slip, traced to
`pcg_asymptotics_2026-08-29.md:379`, which opens a sentence about the relative row
and then quotes the additive numbers — its own next clause says "the same
*mixed-sector* crossover".

**The falsification needs no arithmetic:** there is no n~1000 strong-relative
measurement anywhere. That notion's exact pair maximum runs n = 12..36 plus 48
and 64 and is memory-bound far below 10^3; the n~1000 route computes the mixed
additive quantity. *A number quoted at a size the notion was never evaluated at
is the cheapest possible falsification of an inherited fit.*

What survives is `1.28` from a two-parameter fit whose **other** parameter has
since been corrected 1.40 -> 1.5130 — worth ~2.4 layers across that window
against the fit's own 1.07-layer residual — so it is not separable either.
**Status: not characterised**, and the row is Theta(n) with no closed-form
amplitude, so its constant is undetermined *by construction, not by drift*.

## Two traps for the summary table's footnotes
**Normalisation.** Our rows are in the **half** normalisation (`max_b TVD`, what
`chain.additive_error` returns). Naively inverting `eps_a = 2 erf(...)` gives
`1.1725 sqrt(n)` — exactly **twice** the correct `0.586 sqrt(n)`. *If any row is
ever written in `eps_a` rather than `max_b TVD`, every prefactor doubles and
nothing else changes* — which would read as a modelling error.

**The mixed row's own trap.** `c = 2.4458` and `p = 2.4495` agree to three
significant figures and sit adjacent, one as prefactor and one as exponent.
Swapping them costs 0.008 layers at n=10 and 0.026 at n=1000 — **invisible over
three decades**, while silently turning a `[DERIVED]` exponent into a `[FITTED]`
constant and vice versa.

## Standing steer — ASK ANNA BEFORE INVESTING IN THE GRAPH FAMILIES
User, 2026-08-30:

> "Remember to ask Anna before you worry too much about the graphs, they're
> really not so different from PCG other than the depth normalization
> difference."

So `graphs/{path,cycle,star,complete}` are expected to be **PCG modulo a depth
normalisation**, and the first move when any of them resumes is
**info-gathering by the Archivist**, not a fresh derivation. Do not re-derive
what is a rescaling.

**The normalisation in question is already measured**, and it is the path
Implementer's defect D5: for every `graphs/*` family **one layer is one gate**,
whereas a perfect-matching or brickwork layer is `~n/2` gates. So the
circuit-size variable `s` and the layer count `T` **coincide** on the graph
families and differ by a factor of order `n` on the others. `PATTERN.md` §0.7
anchors on "one layer is n/2 gates" and has no row for the one-gate case; any
cross-family depth comparison must divide.

Also queued and not spawned: **free-fermion info-gathering** for linear graphs,
which the user offered earlier — *"there's lots already written."* Same
principle, same agent, and it should probably be one task rather than two.

# KAPPA IS NOT A CONSTANT — the derivation attempt, and what it produced

**The brief's test failed, cleanly and informatively.** Taking eps->0 first at
fixed n does not give a constant: **it diverges.** `kappa_exact(n)` runs
0.0114, 0.137, 7.84, 706, 6.9e4, 7.5e6 at n = 8..28 — roughly `e^{1.15n}` — and
is only reached at `T = 79 ... 1.7e5`. So `lim_n lim_eps = infinity` while
`lim_eps lim_n` is the finite fitted number. **The limits do not commute, in the
opposite direction from the hopeful one.** That `kappa_exact(n)` passes 20.1
near n=17 is a divergent sequence crossing a value, not a derivation.

**What the failure produced instead.** The mean map and the branching phase's
offspring generating function are **affinely conjugate** — an exact identity —
so `f'(0)`, the probability a weight-one label does not grow in a layer, **is**
`lambda_inf`. That forces the Schroeder tail exponent to equal `alpha` exactly,
making `E[W^{-alpha}]` logarithmically divergent: **the marginal case, not a
coincidence.** Cut off by observation time:

    A(n,T) = A_fluid(n) * (a*tau + b)^2,     tau = T - log_m N
    a = C_kappa (q^2-1)^{-alpha-1} ln m / Gamma(alpha)
      = 0.663855 (q=2), 0.930531 (q=3)

`a` confirmed two independent ways: **0.663804** from the pure branching process
with no chain and no N, and **0.6643** from the finite-n chain over n=64..8192.
`b` is a crossover constant and is **not** derived.

**The payoff: the floor `lem:kappaeps` proved no constant could reduce is
broken.** Same data, same parameter count — one fitted constant each:

| | rms (layers) | **eps-span** |
|---|---|---|
| q=2, constant kappa | 0.376 | **0.902** |
| q=2, derived form | 0.094 | **0.106** |
| q=3, constant kappa | 0.215 | 0.508 |
| q=3, derived form | 0.047 | 0.065 |

**8.5x and 7.8x on the eps-span.** What changed is that the fitted parameter is
now a **time origin** and the eps-dependence is carried by the derived part —
which is exactly why a constant could never do it.

**It also explains the same-sign result rather than leaving it observed.** An
interior extremal label has weight `Theta(N)` from layer one — no `O(1)`-weight
phase, no martingale, **nothing for the resonance to act on**. That is *why*
`c = gamma(q)` needs nothing fitted at three q, and why only the boundary label
needs a constant.

## Three things NOT to overstate — the Theorist's own caveats
1. **It does not reproduce 20.0876.** The derived amplitude has geometric mean
   **42.7** over the fit window and ranges **17.0-86.7 inside it**. *A number
   varying 5x across its own fit window has no significant digits* —
   `20.08757449614136` records least-squares arithmetic. The leftover factor
   **2.1 (q=2) / 1.75 (q=3) is the l^1-law rung (ablation E1) and is not
   derived.**
2. `b` is **-0.425** fitted on the amplitude and **-2.255** fitted on the
   depths, because the depth fit also swallows that rung. It is currently a
   container for two things.
3. Fitting `a` and `b` together on depths prefers **a = 0.579, 13% below** the
   derived 0.663855. The amplitude measurement is the cleaner test and gives
   0.6643, but the 13% is on the record.

## DECISION FOR THE MORNING — the summary table's shape
The strong row's amplitude now depends on `T`, so **depth-to-reach becomes
implicit**: `T` appears in `lambda^{2T}` and again inside `(a*tau+b)^2`. The
clean written-out row conflicts with the better model. Options: keep Tier 1's
explicit form with the improvement in Tier 2; or change Tier 1's shape and
accept a log-log term. **User's call — it is their readability requirement.**

## PM-F6 — a family-side correction, not made
Upstream's *"the mixed sector needs `T = Theta(N)` to reach its asymptotic
rate"* is a **misreading of a 1/T law**: the contraction ratio approaches
`lambda_1(1 + 1/T)`, **N-independent**. Their own numbers confirm it — n=64 at
T=60 gives 0.4247 against the law's 0.4231. Nothing downstream breaks, but the
phrase `Theta(N)` is what makes the `T->infinity` route look *impossible* rather
than merely irrelevant.

# Decisions taken on the Archivist's behalf, 2026-08-30 overnight

She named three she would not take. Taking them so the shift is not blocked:

**1. `graphs/complete` gets BOTH routes.** The all-zeros tridiagonal chain
(`O(N)`/depth, N=16384 in 7.4 s) *and* the `S_a x S_b` stencil (`~N^4`, N=256).
They are different objects with different licences and the handover between them
is **verified only to N<=24, unproven generally**. Her stated trap — *"porting
only the cheap one and calling it the family's error"* — is exactly what a single
route would do.

**2. Momentum block-diagonalisation is NOT the cycle's first task**, but it is
named as the answer if the exact route stalls on memory. It is designed in prose
upstream, never built, and is the only thing on file that materially moves that
family's reach (N=15 -> N=20 inside the memory cap).

**3. YES, the `ErrorOverflow` / log-space-carry discipline belongs in `shared/`.**
One guard, three upstream copies, and **the one binding resource our repo has no
vocabulary for** — `shared/budget.py` knows time and memory only. Queued, not
tonight.

## SH2 — a third resource for `shared/budget.py` — queued
`predict_bytes` / `memory_ceiling` cover memory; the cap covers time. **Neither
covers float64 dynamic range**, which is what actually kills star's orbit route
near n~20 and complete's near n~500. Upstream guards it with `ErrorOverflow` at
`log_err >= 700` and its fix — carry `log(1+error)` end to end — is unimplemented
there too.

The failure mode is why it matters: **not loud.** `inf/inf` is NaN, threshold
comparisons go False, and crossing detection silently reports the wrong depth,
measured wrong at n>=1536.

## SP-fix — `shared.kernels._spread` allocates per edge — queued
A fresh `zeros_like` per edge means a full-row-set layer at n=14 peaks near **3x**
its 2.15 GB array and **will swap on this machine.** Measured availability
mid-session is 6.3 GiB against an 8.0 GiB ceiling — the ceiling is again above
what the machine holds.

## PLAN-D7 CONFIRMED ON THREE FAMILIES — Percy, this is now the top playbook item
Phase 0b names *"an edge-averaged mixture over the same edges"* as **the**
wrong-layer-rule corruption. The path Implementer found that is the **correct**
rule for his family, making the stage a no-op. **The cycle Implementer has now
found the same thing independently.** Two of seven cells confirmed inert, and the
other two `graphs/*` cells share the rule — so it is inert on **four of seven**,
measured on two.

Both implementers found a working replacement without being told to:
**the layer rule from a different cell of the grid on the same connectivity.**
Cycle used `brickwork/periodic_boundary` (caught 1.7e-1..6.1e-1) and its own
third corruption, `dropped_wraparound_edge` = `graphs/path` on n sites (caught
1.4e-1..3.4e-1).

**A structural detail worth carrying:** a periodic brickwork is a proper
2-colouring of the ring's edges, which **exists only for even n** — so that
corruption runs at even n only. `graphs/path` has no such restriction. A teeth
stage that assumes every corruption applies at every n will silently skip.

## §0.6 item 1 is stronger on the cycle than on PM — Percy
A transposed applier is invisible to the diagonal at **exactly 0.00e+00 on 22 of
24 rows** (2.22e-16 on the other two). PM records 7.8e-16. So on the cycle the
diagonal is **bit-identical**, and the honest statement is stronger than "no
tolerance will catch it" — there is nothing to catch.

## D7, third independent confirmation — `graphs/complete`
Every graph family that has run Phase 0b has found the named corruption inert,
because **edge-averaging is their own rule**. Three measured — path, cycle,
complete — and `star` shares the rule, so **inert on four of seven cells.**

Each implementer invented a working replacement unprompted, and they are *not the
same corruption*, which is the useful part:

| family | live wrong rule | caught, full / diagonal |
|---|---|---|
| cycle | `brickwork/periodic_boundary` | 1.7e-1..6.1e-1 / also on diagonal |
| cycle | `dropped_wraparound_edge` = `graphs/path` on n sites | 1.4e-1..3.4e-1 |
| complete | `uniform_random_matching` = `perfect_matching` | 2.8e-1..5.8e-1 / 1.0e-1..5.8e-1 |

So the general form is **the layer rule from a different cell of the grid on the
same connectivity** — and which cell that is depends on the family, which is
precisely why naming one instance was wrong.

## §0.6 item 1: bit-exact on two families, not merely at machine epsilon
Transposed-applier blindness on the diagonal: **exactly 0.0e+00** at n=6 and n=8
for `complete` (4.4e-16 at n=4), and **exactly 0.00e+00 on 22 of 24 rows** for
`cycle`. PM records 7.8e-16. The honest statement is not "no tolerance will catch
it" but **"there is nothing to catch."**

## A cost model borrowed across families is not a cost model
`graphs/complete`'s Phase 0 cost 26.3 s against a predicted 7.9 s — **3.3x low** —
because `SEC_PER_TWIRL_MB` was transplanted from `graphs/path` without
re-measuring. Path's mixture is `n-1` edges; complete's is `C(n,2)`, so per-twirl
overhead amortises differently.

Harmless tonight under the 600s cap. **Not harmless at 120s**, and it is the same
shape as every other cross-family transplant this project has caught: the thing
transferred was fitted on one family's structure. Worth a line in `PATTERN.md`
where the cost model is introduced.

# THE CYCLE IS SOLVED SPECTRALLY — the Theorist's prediction landed

All `2^n` same-sign eigenvalues in closed form, verified eigenvalue-by-eigenvalue
at n=4..12, **q=2 and q=3**, both parity blocks, worst deviation **7.1e-15**.

    lambda(W) = 1 - sum_{k in W} eps_k,    |W| EVEN
    eps_k     = [1 + 2c cos(theta_k)]/n,   c = q/(q^2+1)
    periodic      theta_k = 2 pi k / n
    antiperiodic  theta_k = (2k+1) pi / n
    parity block p gets antiperiodic iff p == n (mod 2)

`|W|` even because **a wall on a ring has no end to fall off.** Both BCs sum to 1,
so the empty set is the unit eigenvalue, one per block — unit multiplicity 2,
exactly as G2 requires.

**Closed forms, every n>=4, every q, dominant block always parity 0:**

    lambda_1 = 1 - 2[1 - 2c cos(pi/n)]/n                              (mult 1)
    lambda_2 = 1 - [1-2c cos(pi/n)]/n - [1-2c cos(3pi/n)]/n           (mult 4)
    g_out(1) = 4c sin(2pi/n) sin(pi/n) / (n - 2 + 4c cos(pi/n))  ~  8 pi^2 c / n^3

**So `g_out ~ n^-3` is now DERIVED, not measured**, and by G2 this is
`spectral_gap_strong` too. **The eigensolver is retired on the cycle**, as on the
path.

## Three consequences

**1. The 1.8x against the path is exact, not empirical.** `1 - lambda_1` is
`2[1-2c cos(pi/n)]/n` against the path's `[1-2c cos(pi/N)]/(N-1)` — ratio exactly
`2(N-1)/N`. **The path removes one wall mode, the ring removes two.** The
"walls come in even numbers" mechanism, offered as explanation-not-result, is now
a result.

**2. All three path refutations were correct measurements and are explained.**
Blocks not isospectral = **different boundary conditions on the same ring**.
Subset-sum "fails" = the spectrum is the **union of two** subset-sum families over
two different level sets, so it is not one. Multiplicities not all even = the
periodic set contains the non-degenerate momenta `theta = 0` and (at even n) `pi`,
whose excitations are unpaired. **What was refuted was the path's *parameters*,
not the free-fermion picture.**

**3. Archivist decision 2 needs re-scoping.** The momentum block-diagonalisation
was held as the answer if the cycle's exact route stalled on memory. **Its
spectral half is now free at any n in closed form with no eigensolve at all.**
What it is still needed for is **eigenvectors/amplitudes at large n**, which this
does not give. Re-scope before anyone builds it.

## The near-miss, and it is the project's signature failure caught mid-act
Written over the **occupied** set `S` the condition is `|S| == n (mod 2)`. So
*"even-cardinality subset sums"* is **exactly right at even n and wrong at every
odd n.** He tried that form first: **3e-16 at n=4,6,8,10 and 2.0e-2 to 7.1e-2 at
n=5,7,9,11.**

**A gate run only at even n would have certified a rule that is wrong half the
time.** It is now preserved as a tooth (`occupied_parity`) that is **deliberately
inert at even n and fires at odd n** — a guard whose whole point is the range it
does not cover.

Same shape as the Theorist's own truncation bound, which was verified at the one
rank where it degenerates to something already correct.

# PLAN-D12 — `g_out(1)` IS THE WRONG DIAGNOSTIC. Top playbook item.

The star's `g_out(1)` **does** decay — 1.24e-1 at n=4 to 3.79e-3 at n=18 — **and
the star is rank-1-LEGAL.** A star is not 1D, so "1D level spacing" cannot be the
mechanism, and **a decaying `g_out(1)` is not diagnostic of anything.**

| | path | star, trivial isotypic |
|---|---|---|
| `g_out(1)` | decays `~n^-3` | decays `~3/(4n)` |
| `(lam1-lam2)/(1-lam1)` | `~29.6/n^2 -> 0` | **`-> 1`** (0.9992 at n=1024) |
| rank 1 | **no legal rank** | **LEGAL** |

**Why:** `g_out(1)` is a *per-layer ratio* while the gap itself is `Theta(1/n)`, so
**any family with a closing gap has a decaying `g_out(1)`.** The star's second mode
decays exactly twice as fast per relaxation time; the path's decays `1+29.6/n^2`
times as fast. `g_out(1)` cannot tell those apart.

**`PATTERN.md` keys its three-case table, §2.4's "Done when", and §A G3's "the
single number that decides rank one" on `g_out(1)`.** And it **already names the
right quantity** — it calls `(lam1-lam2)/(1-lam1)` *"the diagnostic ratio to
quote"* — but only inside the path paragraph.

**Third time the document has had the right thing in the wrong place.** Proposed:
make the diagnostic ratio primary, demote `g_out(1)` to a companion. *A `g_out(1)`
without the gap it sits on is not a fact.* The path's verdict stands — it has not
been re-measured — but `g_out(1)`'s decay is no longer evidence for it.

## PLAN-D13 — the truncation rank can be a property of the LABEL'S STABILISER
On the star, `lambda_2` of the full `2^n` block has multiplicity exactly `n-2`:
the **standard representation of `S_{n-1}`**. `lambda_1` lives in the trivial
isotypic; the `(n-2)`-fold `lambda_2` lives in the standard rep, **on which every
leaf-symmetric label has exactly zero amplitude.**

So `r` is not only per-family and per-sector — here it is **per stabiliser**.
§2.4 has no slot for that.

## PM-F7 — a leader rule decided at 1e-14 is a tie
Upstream says the star's even/odd `lambda_1` split closes like `1/n^2` over
n=6..11. Extended to **n=48** it is **geometric, ~`2^-n`**: 1.478e-1 (n=4),
8.125e-6 (n=20), **4.4e-14 (n=48)**.

Their leader rule's *sign* is right — the even block wins at every measured n —
but by n=48 the margin is **below any float64 readout**. **A leader rule decided
at 1e-14 is a tie and needs a tie count beside it**, which is rule 11 arriving in
a place nobody expected it.

## D7, fourth family — and the path's substitution does not exist here
`star` also finds the named corruption inert. The path substituted
`alternating_disjoint` on the same connectivity; **that is unavailable on a star**
— matching number 1, no such grid cell. He substituted **the sweep** (all `n-1`
spokes as a sequential product in one layer), which is §0.7's gates-per-layer
hazard. Caught at 5.3e-1 to 7.5e-1.

**Four families, four different replacements.** The fix cannot name an instance.

## Confirmations worth recording
- **`spec(mixed) = spec(same,even) (+) spec(same,odd)` confirmed on the star**,
  n=4..18. `PATTERN.md` says it had been checked for `perfect_matching` and no
  other family; the Theorist proved it generally as `prop:mixedparity`. This is
  independent confirmation on a third structure.
- **The multiplicity guard fires where normalisation does not**: dropping the
  class multiplicity `C(n-1,w)` is caught by **detailed balance at 1.5e-1** and
  **missed by normalisation at 3.3e-16**. The speed audit's claim confirmed in
  the direction it was made.
- **Transposed applier: exactly 0.0 on the diagonal** at n=6 and n=8. Third
  family, bit-exact.

# BRICKWORK — the route exists, and the driver is ten lines

Full report: `_agents/archivist/brickwork-upstream-2026-08-30.md`.

**Upstream respects the alternation in exactly one place:**
`eight_notions.py::brickwork_layers` returns a 2-cycle and `notions_curve`
applies `Ks[t % len(Ks)]`, pinned by a test whose last line asserts
`not allclose(K0 @ K1, avg @ avg)`. It is dense `2^n x 2^n` at MAX_N=12 —
**our `apply_layer` already beats it, `O(n 4^n)` against `O(8^n)`.** The only
missing piece is the **depth-cycle driver**, and
`registry.LAYER_RULE_APPLIERS['alternating_disjoint'] is None` already names it.

**The 50-qubit figure is not reproducible and never was** — the tensor-network
library was deleted **six days before the initial commit**. But it is **one
label, not a max over labels** (the entangled-boundaries `[1 0 ... 0 1]`), and the
semi-empirical formula is already written out in closed form for open BC.

**Resources, measured tonight with our own code, q=2:**

| route | reach | **binds on** |
|---|---|---|
| all-label | 2.85 s n=12, 14.5 s n=13, **101 s n=14** | **TIME, at n=13** (inside 8 GiB) |
| single-label | 13.7 s at n=24 | **n=26 inside the 120s cap** |
| dynamic range | min non-zero entry `0.1^(n-1)`, underflows n~307 | **not a factor** |

**The binding resource is TIME — opposite to `graphs/path`, which shares its
connectivity.** Do not let anyone carry "memory is the wall" across the
layer-rule axis.

## Decisions taken

1. **Both cells, driver first.** The driver serves both and the single-label
   route reaches n~26 nearly free, so there is no reason to choose. **Open gets
   the first curve** because it has a published closed form to check against;
   periodic follows immediately.
2. **Square-root route: not yet.** Land the driver first — her recommendation and
   the right one, since the square-root route needs the driver to validate
   against anyway.
3. **`apply_cycle` goes in `shared/kernels.py`**, beside `apply_layer`.
   `solvers.py` does not exist and this is not the task that should create it.
4. **`families/README.md` rows: added**, with the `periodic=True` trap recorded.

## Two findings she was not asked for, both of which move the ceiling

**The archived MPS route was archived for a reason that does not apply here.**
`mps_t2.py` says ARCHIVED / *"90-700x slower than dense CSR"* — and **the entire
penalty is the `sum_e` over the edge average.** A brickwork half-layer is a
product of disjoint gates, i.e. a **bond-1 MPO**, and pays none of it. *Anyone
reading only the STATUS line concludes the opposite of the truth.* Measured bond:
open n=16 peaks at **18** at T=8 then **decays to 6** by T=24 — peak is early, so
the eps=0.01 crossing is on the cheap side of it.

**A square-root reduction, verified exactly.** After any **covering** layer the
state is exactly determined by `2^(n/2)` wall numbers — within-class spread
**0.00e+00** at n=6,8,10. Periodic's two layers are both perfect matchings, so it
re-applies **every** layer: **n=48 at today's n=24 cost, exact, inside the cap.**
Primitives exist upstream inside the PB file (`_ring_half_layer`,
`_ring_mpo_tensors`).

**Two honest unknowns on it, left UNCLEAR:** open's odd layer leaves two sites
idle so it is **not covering** and the reduction does not obviously re-apply —
and open is the cell the figure is about. And the readout normalisation is
exactly what made upstream refuse to ship PBFE. Her cheap gate: build at n=10,12
and demand 1e-13 against the single-label route.

## The conflation this family is built to cause
**A1 is false at EVEN depth; A1'' holds at ODD.** Different assumptions that
happen to agree on which half of the depths is safe — *and that coincidence is
what will get them conflated.* **Brickwork is the only family in the grid where
either is depth-dependent**, so it is the only place the conflation can be
caught.

# THE RANK MACHINERY KEYS ON THE WRONG QUANTITY — one defect, three families, three routes

D11 (path), D12 (star) and this (cycle) are **the same defect** reached three
independent ways, and together they are conclusive:

> **A vanishing `g_out` is a fact about the SPECTRUM. Whether rank 1 is legal is a
> fact about the AMPLITUDES at one label.** `PATTERN.md` §0.3 treats them as the
> same fact. They coincide only when every mode near the top has amplitude at the
> dominant label.

- **path (D11):** `g_out` is a ratio of decay *rates*; the residual needs the
  amplitudes, and reflection symmetry zeroes every even-`k` mode at the dominant
  label. The filed residual was wrong by `1e3`.
- **star (D12):** `g_out` decays **and rank 1 is legal**. `g_out` is a per-layer
  ratio while the gap is `Theta(1/n)`, so *every* closing-gap family has decaying
  `g_out`. The right quantity is `(lam1-lam2)/(1-lam1)`.
- **cycle (now):** `g_out ~ 8 pi^2 c/n^3` **derived**, no cluster boundary at any
  rank — **and the exact curve is a single exponential to 8e-4**, spread
  1.0001-1.0008 over a 55-95 depth window at n=7..10. §2.4's *own* local-rate
  diagnostic says **isolated**: `rho(T)/lam_1 - 1` approaches from **below**,
  geometrically (-1.02e-1 down to -3.11e-6 at T=20..120), where §2.4 says a
  cluster gives a rate elevated **above**, descending like `1/T`.

**Mechanism on the cycle:** contamination decays at ~0.932/layer where
`lam_2/lam_1 = 0.9695`, so **`c_2(a*)` is zero or near-zero at the dominant
label.** Honest record as written: *no legal rank by the spectral test; rank 1
empirically sufficient to 8e-4 over n=7..10; mechanism identified, not proved.*

So §0.3's *"there is no rank, and fitting an exponential is the wrong functional
form, not a loose fit"* is **too strong**: right about the spectrum, wrong about
this family's readout.

## PLAN-D14 — §1.2's success criterion is UNREACHABLE for every `graphs/*` family
Measured slopes 69.0 / 110.3 / 151.4 at eps = 1e-1 / 1e-2 / 1e-3. **Neither of
§1.2's two diagnoses**, and the closed form says why:

    T_eps(n) = [ln A(n) + ln(1/eps)] / ln(1/lam_1),   ln(1/lam_1) ~ 2(1-2c)/n

so `T = Theta(n log n)` and `dT/d ln n` grows **linearly in n with an
eps-dependent coefficient**. **The three slopes can never agree in those units,
at any n, for any one-gate-per-layer family.** §1.2's first branch would have sent
him into §1.3's symmetry work chasing a convergence that does not exist.

**The variable that works is gates per site**, `tau = T/n`:
`d tau/d ln n -> 1/(1-2c) = (q^2+1)/(q-1)^2` — **the same limit for all three
eps**, = 5 at q=2, 2.5 at q=3.

**§0.7 already says to get the gates-per-layer factor from the family's
`LAYER_RULE`; §1.2 does not. The two sections need to agree.** That is the fix.

## §B's unreconciled regime — SETTLED, and neither currency was right as stated
- The **size** condition reproduces exactly and independently: `n >= 7`, with
  `n = 6` the exception.
- The **depth** condition is `T >= 3n` — **~3 gates per site**, measured 24/7,
  26/8, 27/9, 30/10. **Not `T >= 3` layers, which is off by a factor of n.**

So the two currencies are **not** the same condition; the gates-per-site one is
right, the layer one is an artifact of an `n/2`-gate layer, and **the value for
the cycle is 3, not 2.**

## Two measurements that contradict standing warnings — recorded, not glossed
- **§C warns the curve argmax and the additive argmax differ.** Here they
  **agree at every n>=7 and the additive one settles EARLIER** (T=9,9,10,11).
- **§0.2 says "same-sign, therefore collapsed" is not a licence.** For this family
  the diagonal collapse is **exact**: pair/diag = 1.000000 at every n=4..10 and
  every depth, both blocks.

Dominant label, parity-0 block, `[V]`: **all-zeros, uniquely (tie count 1)**,
n=7..10, stable from `T >= 3n`. **Exceptions at n=4,5,6** — weight-2 orbits with
tie counts 2, 5, 3. So `relative_weak == anticoncentration` for the cycle at
n>=7 above handover, and §B's cheap single-row route computes the
max-over-labels quantity rather than a lower bound, inside that range.

# ANSWERED: the continuum is CONNECTIVITY, not the layer rule

`graphs/complete` is **all-to-all with the graph layer rule**, so it separates the
two explanations directly. Verified q=2, n=4..80, both parity blocks.

**Raw `g_out(1)` decays** — 0.3366 (n=4) to 0.0052 (n=80) — *which naively looks
like `graphs/path`.* **It is not.** Both `1-lambda_1` and `g_out` decay like
`1/n` **together**: `n(1-lambda_1) -> 1.19` (plausibly 6/5) and
`n*g_out -> 0.417`. So the scale-free diagnostic
`(lam_1-lam_2)/(1-lam_1) -> ~0.35`, **plausibly 1/3 — a CONSTANT.** On the path
the same diagnostic is `~29.6/n^2 -> 0`.

| family | connectivity | `(lam1-lam2)/(1-lam1)` | rank 1 |
|---|---|---|---|
| path | 1D | `-> 0` | **no legal rank** |
| cycle | 1D | `-> 0` | no legal rank *by the spectral test* |
| star | not 1D | `-> 1` | **legal** |
| complete | all-to-all | `-> ~1/3` | **legal** |

**So it is connectivity.** And this is the **fourth independent confirmation that
`g_out` alone is the wrong diagnostic** (D11 path, D12 star, D14 cycle, this) —
raw `g_out` decays on *every* family here, and it separates nothing.

**The `1/n` is pure depth normalisation.** In PM's units,
`g_out_per_gate = 1-(lam_2/lam_1)^(n/2)`: 0.3403 (n=8), 0.2267 (16), 0.2003 (32),
0.1904 (64), **0.1885 (80)**. PM's measured band is **0.20-0.24 flat**. *Same
graph, different layer rule, same isolated top once gates are divided out.*

**Caveat, and it is the interesting half:** `g_out_per_gate` is **still falling**
(0.34 -> 0.19), so *"complete = PM modulo depth normalisation" is leading-order,
not an identity* — precisely the Archivist's caveat that `n/2` complete layers are
independent edges that **may collide** where a PM layer is disjoint.

## PM's mixed-sector mechanism (ii): confirmed in a second family
`lambda_1(mixed) = lambda_1(same, even)` and `lambda_2(mixed) = lambda_1(same, odd)`
**exactly, at every n.** So the mixed `g_out` **is** the parity-block splitting,
and it is `Theta(q^-n)`: 3.64e-2 (n=8), 5.40e-6 (24), 7.85e-13 (48), per-unit-n
ratio rising 1.87 -> 1.945 toward q=2.

`PATTERN.md` §2.4 calls this family a *candidate* and says nobody had looked at a
second. **This is the second and it confirms.** Consequence: mixed is **case 2**,
`r=2` **required**, `r=1` true and vacuous — and the pair is **tight AND
isolated**, so there *is* a legal cut.

**Verified range n<=48.** At n=56, 64, 80 it reads 2.8e-15, 3.7e-15, **-6.7e-16**
— the float64 floor with the **sign gone negative**. *The unnamed third resource
arriving early and quietly.*

## Two structural facts that must not be carried across
- **Weight bandwidth is exactly 2 in same-sign and exactly 1 in MIXED.** Upstream's
  *"exactly tridiagonal, decoupled even-h/odd-h chains"* is a **same-sign**
  statement; the mixed chain steps by one and **does not decouple by parity.**
- **The whole distinct `2^n` spectrum comes off one `(n/2+1)^2` matrix** — `K`
  commutes with `S_n` and `{0,1}^n` carries only two-row irreps, so the
  `Stab(b)`-invariant blocks give every distinct value once. Measured mismatch
  **0.0e+00** at n=6 and n=8, both sectors. That is why n=80 costs a second.

## §0.6 item 4's gauge rule is backwards a SECOND time
`|symmetrised eigh - stochastic eigvals|` on the top 4, mixed: 3.9e-15 (n=8) to
9.5e-9 (n=32), `~1.6^n`. **The degrading side is the STOCHASTIC solve** —
eigenvalue error `kappa(V) eps` with `kappa = sqrt(pi_max/pi_min)`, while `eigh`
on a symmetric matrix is unconditional. §0.6 item 4's ceiling is about eigenvector
**tails** — opposite direction, different readout. PM's Implementer found the same
rule backwards on a different object.

## PLAN-D15 — "predict every stage" is a class, not a lesson
`spectral.py`'s first version ran a gauge stage at n=128,256 (16641 states, 2.2 GB,
general eigensolve) and was **killed at 600 s**, because *the prediction it printed
covered a different stage.* **Identical failure to `families/graphs/path/phase0.py`
— different family, different agent, within a day.** Two sightings makes it a
class: **`predict()` must be derived from the stage list**, and that belongs in
`PATTERN.md` Phase 0 rather than being relearned per implementer.

# BRICKWORK stage 1 green — and four findings that reach past the family

## SH3 — route `apply_cycle` into `shared/kernels.py`
Written and working at `families/brickwork/cycle_driver.py` (**staging** — both
brickwork cells need it, so it sits at `families/brickwork/` rather than
duplicated). Signature:

    apply_cycle(S, layer_cycle, q, sector, depth, t0=0, probs=None, out=None)

`t0` is **not decoration** — composing two depth segments without carrying the
phase is wrong for this family.

**The guard that earns its keep:** `layer_cycle` is nested **three deep**
(`cycle -> layer -> gateset -> edge`), and the confusable spelling
`apply_layer(S, [even, odd], ...)` **averages** the two half-layers instead of
alternating them — *which is exactly the corruption the family's own teeth stage
tests.* It raises on that shape.

When it lands, point `LAYER_RULE_APPLIERS['alternating_disjoint']` at it (its
comment already names this gap) and delete the staging file.

## Audit F21 confirmed EIGHT times, not once
`shared.kernels.reversibility_residual` takes `(q, sector, parity)` — no n, no
layer word, no depth — and returns **3e-17, passing, at every even depth where A6
is genuinely false here.** Measured detailed balance of `K^(T)` itself: `~1e-17`
at T=3 against **1.03e-2, 1.30e-2, 9.41e-3** (same) and **3.66e-3, 3.25e-3,
1.74e-3** (mixed) at T=4, across n=3,4,5 and q=2,3.

The recorded instance was a **single point**. This is eight, spanning two q and
three n, **with the shared check flat at machine epsilon across all of them.**

## D7's FIFTH confirmation — and brickwork is where the named corruption is LIVE
`edge_averaged_same_edges` (= `graphs/path` on the same edges) is caught at
2.7e-1..7.3e-1 on the full kernel **and** on the diagonal. So the general form —
*the layer rule from a different cell of the grid on the same connectivity* — is
right, and the **named instance is correct here and wrong on four other cells.**

*Percy may want brickwork as the **confirming** case rather than a fifth
counterexample.*

## PLAN-D16 — §0.6 item 1 has a SECOND mechanism, and only brickwork exhibits it
A `wrong_cycle_phase` corruption (start on the odd layer, `t0=1`) moves the full
kernel by **1.5e-1..6.5e-1** at even depth and the diagonal by **exactly 0.0**. At
**odd** depth the diagonal *does* see it (4.3e-2..9.6e-1).

**Mechanism:** at even depth the two words are `(K_e K_o)^{T/2}` and
`(K_o K_e)^{T/2}` — **conjugate**, so their diagonals coincide. Verified n=4,6,8,
q=2, T=2,4, both sectors. **No other family has a phase to get wrong.**

The playbook currently reads as though **transposition is the mechanism** for
diagonal blindness. It is one of at least two.

## SH4 — `sector_collapse_licensed` answers two different questions
Documented as *"does A1 hold?"* and **used** to decide whether the four strong
notions are computed. **`brickwork/periodic_boundary` separates them:** A1 is
false at even depth there too, **but the max over labels is unmoved by the shift
automorphism, so the strong notions are correct.**

Answering the documented question honestly **withholds numbers that are right**;
answering `True` **declares an assumption that is false.** It wants two flags —
`a1_holds` and `max_over_labels_invariant_under_reversal` — or an explicit third
state. He answered the documented question and recorded the periodic rescue as a
separate measured field, which is the right call under the current API.

## The A1 failure reproduced from a route that knows nothing about orientation words
`additive_weak` at n=4, q=2, T=2 comes out **0.8235294117647058** — *exactly* the
`eps_a = 0.8235` the playbook records as one of the two orientation-word values
(the other 1.2706). **So the sector-reduced route returns the smaller one**, and
the under-report is confirmed in the certificate-manufacturing direction.

## SH5 — `shared/notions.py::row_functionals` HAS THE SAME DEFECT — real bug
It uses `support = H > SUPPORT_TOL*max(H, axis=1)` — the same **relative** form
that produced three fake results on the star. So **the dense `2^n` route carries
it above n ~ 25 at q=2**, and is **invisible below that — which is exactly the
range where the dense route gets gated.**

*Gated precisely where the bug cannot show.* For a closed-form reference the fix
is the **exact-zero test**; §0.6 item 2 already says closed forms are safe.

## PLAN-D17 — the §1.2 replacement criterion, measured and free
§1.2's "done when the three slopes agree" is now **unsatisfiable on three
families** (path D9, cycle D14, star this) for three different reasons. The star
supplies the generalisation that works:

> **The three eps curves must be PARALLEL WITH THE SPACING THE EIGENVALUE
> PREDICTS: `dT per decade = ln(10)/ln(1/lambda_1)`.**

It **reduces to §1.2's version exactly when `lambda_1` is n-independent** — the
calibration family — and it takes `lambda_1` from an **independent eigensolve**,
so it is a real cross-check rather than a self-consistency test.

Measured on the star at n = 16, 32, 128, 256, 448: predicted 46.59, 95.44, 390.06,
783.02, 1372.48 against measured 46.37, 95.25, 389.31, 781.51, 1369.81 — **0.19%
relative, FLAT in n, nothing fitted.**

## [SUPERSEDED 2026-08-30 — this correction is ITSELF wrong: the axis is DENSITY vs
## MASS COORDINATES, not same-sign vs mixed. See "A RETRACTION CAN BE WRONG THE SAME
## WAY A CLAIM IS" below.]
## CORRECTION to the speed audit: "dropping m(C) under-reports" is NOT general
Measured on the star it **OVER-reports in same-sign** (0.645 against 0.609 at n=8)
and **under-reports in mixed** (0.579 against 0.602). **The direction is not a
guard.** Only **detailed balance** is, and the audit's *second* clause — "passes
every upper-bound assertion" — is the load-bearing half. I recorded the direction
as general; it is not.

## The star's third wall, correctly named: n ~ 512, not n ~ 20
n=512 raises `DynamicRangeExceeded` — an `OverflowError` subclass **whose message
names the resource** — at smallest positive reference mass **1.113e-308**. n=448
finishes in **24 s** with the largest object `O(n^2)` doubles, so neither time nor
memory is close.

**Off by 25x**, in the same direction and for the same reason as
`FIGURE_MAX_N = 22`: **a recorded stopping point read as a reach.** Upstream's
`log(1+error)` carry would move this wall **and nothing else**, and remains the
only thing that would.

## Q2 ANSWERED — upstream's claim survives a 20x window and gains a closed form
`T_2design - T_anticoncentration`, q=2, same-sign, eps=1e-2: gap/n = 2.0203
(n=40), 2.1447 (128), 2.1713 (256), **2.1824 (n=448, 24 s)** — monotone, still
rising.

Multiplying by `ln(1/lambda_1)` **from the independent lumped eigensolve** gives a
log-amplitude-ratio converging by Richardson to **1.6480** against
`(3/2) ln 3 = 1.647918`. So

    A_2design / A_anticoncentration -> 3^(3/2) = 5.19615
    gap -> 2 n ln 3 = 2.19722 n

`[FITTED]`, q=2, n=68..448. Since `3 = (q+1)/(q-1)`, the natural guess off q=2 is
`((q+1)/(q-1))^(3/2)` — **not measured, do not quote.**

## PLAN-D17 CONFIRMED ON A FOURTH FAMILY — and it does more than I wrote
Cycle tested it with `lambda_1` from its **closed form** — stronger than an
eigensolve, since it shares no code with the curve. q=2, same-sign, deep decade
1e-2 -> 1e-3, nothing fitted: **-0.00% at every n = 4,7,8,9,10** (9.405, 27.695,
34.138, 40.577, 46.979). Better than the star's 0.19%.

Two upgrades to fold in, neither of which I stated:

**(1) Quote it PER DECADE, because it LOCATES THE ELBOW.** The only deviations of
size (-2.2%, -3.3% at n=5,6) sit on the *shallow* decade 1e-1 -> 1e-2. So a
deviation confined to the shallow decade **is the elbow, not a failure** — a
diagnosis §1.2's slope test cannot make at all.

**(2) It holds identically on the ADDITIVE readout**, same predicted spacing,
within 0.03% at every n. That is §0.7's "both readouts decay at the same rate and
the whole separation is in the amplitude", **measured directly on a family whose
rate is closed form.**

## §A G3 IS WRONG BY A FACTOR OF 2 ON THE CYCLE — momentum selection
G3 says `g_out(1)` "is the single number that decides whether every step below may
be taken at rank one." On the cycle the all-zeros label is rotation-invariant, so
`c_i(a*) != 0` only if the excitation set is invariant under `k -> -k`. Mass on
momentum-carrying modes: **2.2e-30, 3.9e-29, 1.1e-25, 6.2e-26** at n=6,8,10,12 —
`c_2(a*) = 0` **exactly**, since `lambda_2` has multiplicity 4 and carries
momentum `+-2pi/n`. So the gap that governs truncation is `g_eff = 2 g_out(1)`,
**factor 2.0000 at every n=6..18 and both q** — a factor of 2 in every handover
depth. The single number is the right idea; the wrong eigenvalue is being read.

## A REFUTED CLOSED FORM, recorded so nobody re-adopts it
Cycle amplitude `A(n) = a n^2 + O(1)`, `a = 0.04503 +- 0.00005` at q=2 `[F]`.
`a = 10c/(9 pi^2)` reproduces q=2 to **3e-5 — five significant figures — and is
wrong by a factor of 3 at q=3.** Five figures at one q is not evidence. The
q-dependence of `a` is that family's top open question.

## THE ELBOW SWALLOWS THE DELIVERABLE'S OWN EPS BAND — general, not family-specific
On complete, handover depth `ln(R/eta)/ln(lam_1/lam_2)` is **~2.2x the
depth-to-reach-1e-3 at every n from 32 to 256**. So the band we have committed to,
eps in [1e-3, 1e-1], sits **inside** the elbow. Fitting an amplitude there returns
a plateau spread of **5-8% instead of 1e-6**.

**Any family whose `g_out` is O(1/n) has this shape.** That is a statement about
the deliverable, not about one cell, and it pairs with D17(1): the shallow decade
is where the elbow shows.

## complete: s_inf = 5/6 EXPLAINED rather than fitted
Upstream's conjectured `s_inf = 5/6` (extrapolated 0.834 +- 0.002 from a fitted
slope) is **exactly `1 / lim_n n(1 - lambda_1)`**, measured directly:

    n(1-lambda_1) = 6/5 - (4/5)/n + O(n^-2)     q=2, n = 32..8192
    equivalently  1-lambda_1 = 18/(5(3n+2)) + O(n^-3)

Affordable because the dominant mode sits in the **trivial S_n isotypic**, so
`lambda_1` comes off the n+1-state Hamming-weight chain as a symmetric tridiagonal
solve — checked against the full spectrum at n=6..80, agreement <= 2.7e-15.
Amplitude `A(n) = (3/4)(n+2) + O(1/n)`; at n=256 predicted 193.500 against
measured 193.543. **Both inputs measured independently of any slope fit.**

## complete: NOTHING MAY BE FITTED ON n <= 20
Local slope `d(T/n)/dlnn`: **+0.081, -0.185**, +0.198, +0.456, +0.612, +0.699,
+0.738, +0.766. Over n<=20 it is ~zero and **at one point negative**, against
upstream's quoted 0.2-0.4 in that window — likely a different notion or eps, and
**the two must not be compared without saying so.**

## Three more measured playbook corrections from complete
- **§B's crossover is n>=8, not n>=7**, with n=6 a definite exception (argmax h=n
  at n=4,6; h=0 for every n=8..64, tie count 1). So relative_weak and
  anticoncentration are the same curve for n>=8.
- **§C's warning, measured:** the additive argmax is a *different label* and
  separates at n=20 — mixed additive argmax is `h = n/4 + 1` exactly (6,7,9,11,13,
  17 at n=20,24,32,40,48,64) against the relative argmax's `n-1`. They coincide in
  same-sign. The two claims are different claims.
- **The two sectors scale differently**, not by a constant: same-sign
  `Theta(n log n)`, mixed `Theta(n^2)`, because the mixed dominant row `h=n-1` has
  reference mass ~`3/4^n` so `ln A ~ n ln 4`. Predicted 4776 layers at n=64,
  measured 4828.

## "A too-clean plateau is a symptom" — reproduced as a measurement
complete, n=16 same-sign: floor **5.6e-20 with reprojection against 1.05e-15
without (19000x)**, tail flatness 1.38 with against **0.00 without**. The
un-reprojected tail is a *perfectly clean constant*. The playbook's warning now has
its demonstration.

## SPEED, worth promoting to shared: CSR on the lumped kernel
complete's lumped kernel has **at most 9 nonzeros per row at every n**. CSR
instead of dense is a measured **100x** and is the difference between reaching
n=32 and n=256 (dense prediction 3409 s against a 7.7 s sparse run).

## THE CYCLE IS SOLVED IN CLOSED FORM — Theo's prediction lands
Every one of the `2^n` same-sign eigenvalues is

    lambda(W) = 1 - sum_{k in W} eps_k ,  |W| even,  eps_k = [1 + 2c cos(theta_k)]/n

with **periodic momenta for one parity block and antiperiodic for the other**,
assignment `p == n (mod 2)` — which is the Theorist's predicted boundary-condition
split, confirmed eigenvalue-by-eigenvalue against the dense route at n=4..12, q=2
and q=3, both blocks, worst deviation **7.1e-15**. So

    lambda_1 = 1 - 2[1 - 2c cos(pi/n)]/n

and **the eigensolver is retired for this family.**

The `~1.8x` gap ratio against the path is not empirical either: it is the exact
identity `2(N-1)/N`. **The path removes one wall mode; the ring removes two.**

## §B's DEPTH CONDITION IS IN THE WRONG UNITS — T >= 3n, not T >= 3
Settled on the cycle: §B's *size* condition `n >= 7` reproduces exactly and
independently, but its depth condition is **`T >= 3n` — three gates per site — not
`T >= 3` layers.** This is the depth-normalisation difference between
one-gate-per-layer graph families and layered brickwork, landing inside a
cross-cutting condition where it is invisible. A factor of n in a threshold.

## A NEAR-MISS PRESERVED AS A DELIBERATELY INERT TOOTH
The occupied-set form of the cycle spectrum ("even-cardinality subset sums") is
right to **3e-16 at even n and wrong by 2e-2..7e-2 at odd n.** Kept in the code as
a tooth that is inert at even n precisely so the parity trap cannot be re-entered
silently. Same shape as the star's tolerance near-miss: **a form that is exactly
right on the half of the domain you happen to test first.**

## DECISION ROUTED — tests/test_registry.py, fixture rot instance FOUR
`test_declared_but_unimplemented_raises_its_own_error` now fails: brickwork's
activation made **all seven cells ACTIVE**, so there is nothing left for the test
to pin and it would otherwise pass vacuously. Its own docstring anticipated this
and framed it as a decision.

**Fourth instance, and the fourth to break at the moment the project made
progress.** The established fix is the one already applied to its neighbour: a
**synthetic** coordinate that cannot rot, rather than a real cell held back from
ACTIVE to keep a test alive. Routed to the auditor; correctly reported and not
self-fixed by the family agent, whose cell it is not.

## CORRECTION TO MY OWN FILING: the registry test is NOT fixture rot
I logged `test_declared_but_unimplemented_raises_its_own_error` as "fixture-rot
instance four" and routed it as such. **Wrong, and the distinction matters.** The
test derives its fixture as *every inactive cell* and asserts that list is
non-empty **on purpose**, so that the terminal case fails **loudly rather than
passing vacuously**. It had already been rewritten once, after going red when
`perfect_matching` was activated, and the author chose loud-on-empty **deliberately
at that point.** It has now done exactly what it was built to do.

The other three were fixtures that happened to name a moving target. This one is a
**designed tripwire that fired on schedule.** Filing a working alarm as rot is how
a project learns to silence its alarms.

**Decision (mine): the tripwire has served its purpose — all seven declared cells
are now implemented, which is a milestone worth recording rather than a state to
be papered over.** Convert the test to a **synthetic** declared-but-unimplemented
coordinate so it keeps testing the error path permanently, and record the
seven-of-seven milestone in the commit that does it. **Do not hold a real family
out of ACTIVE to keep a test green** — that would let the suite dictate the
project's state.

## THE STAR'S q DEPENDENCE — and it overturns the guess I relayed
Both constants were fitted at q=2, **where every 3 is `(q+1)/(q-1)` and `q^2-1` at
once.** Now separated at four values of q.

**The gap, and upstream records "no closed form for lambda_1" for this family:**

    1 - lambda_1 = (1 - q^-2)/n + O(n^-2)

`n(1-lambda_1)` Richardson-extrapolated against `(q^2-1)/q^2`: **0.750003 /
0.888888 / 0.937497 / 0.959997** at q=2,3,4,5 against 0.75 / 0.888889 / 0.9375 /
0.96 — **five significant figures at four q with nothing fitted.** Only just short
of `[D]`. The `O(n^-2)` term reads as a shift `(1-q^-2)/(n-d)` with d = 0.58, 0.86,
0.93, 0.96 rising to 1; **no form fitted for d** — the open item.

**The depth gap:** `T_2design - T_anticoncentration -> 2 n ln((q+1)/(q-1)) =
2n ln(1/s)`, relative 2.4e-4 / 8.5e-5 / 5.2e-5 at q=2,3,4. **At q=3,4 the leader
label is ASSUMED, not measured** — measured only at q=2, and every JSON row says
which.

**MY RELAYED GUESS WAS WRONG.** I forwarded `((q+1)/(q-1))^(3/2)` as the natural
continuation of the amplitude ratio. It is not: `(q^2-1)^(3/2)` would give 22.6 at
q=3 against a measured 3.43, and the true form is
`((q+1)/(q-1))^(2(1-q^-2))` — 3^(3/2), 2^(16/9), (5/3)^(15/8), measured 5.196,
3.4297, 2.6062. **The `3/2` at q=2 was itself a q=2 coincidence.**

**Standing instruction from this: QUOTE THE DEPTH GAP, NOT THE AMPLITUDE RATIO.**
The gap has the simpler form, it is the deliverable's currency, and it does not
carry the `(1-q^-2)` that made `3^(3/2)` look like a clean exponent.

**The ladder is universal in q:** `(lambda_1-lambda_2)/(1-lambda_1)` = 0.9992,
0.9997, 0.9999, 0.9999 at n=1024, q=2..5. Rank 1 legal at every q tested for
leaf-symmetric labels.

**Explicitly not done, so nobody assumes it:** mixed-sector depth curves at large n
(spectrum only); the amplitude claim as opposed to the curve claim for the leader
label; the standard-representation block, which sets the rank for labels that are
*not* leaf-symmetric; and any derivation of where `(1-q^-2)/n` comes from — the
lumped chain is 2n states and reversible, so a closed form looks reachable and
would retire the eigensolver here as it was on the path.

---

# F30 — `SUPPORT_TOL` masks genuine support at large `n` — Adam Auditor, 2026-08-30

Raised out of order, from Sammy's collision query on `row_functionals`.
Detail in `families/perfect_matching/auditor_suggestions.md` F30.

`shared/notions.py:313` masks the reference's support with
`H > SUPPORT_TOL*max(H, axis=1)`. The tolerance is relative to the **row max**;
what it has to clear is the reference's own **dynamic range**, which is
`pi_min/pi_max = 3^-n` (same-sign, `q=2`), `3^-(n-1)` (mixed, `q=2`),
`8^-(n-1)` (mixed, `q=3`). So genuine support starts being discarded at
`n = 26 / 27 / **15**`. Closed forms verified against `stationary()` at
`n = 4..22`.

**`q=3` mixed at `n=15` is the live one** — inside lumped-route reach, and `q=3`
is inside PM's stated fitted box. It drops the smallest-`pi` labels, which are
exactly where `K/H` is largest, so the max is taken over a set excluding its own
argmax: it **under-reports**, the dangerous direction, and plausibly.

**Not the `>0` defect on record** — that one *admitted* numerical zeros
(`eps_r = 1.078`); this one *rejects* true support. Same parameter, opposite
direction; a relative tolerance fixes only the first.

Fix: assert `support.sum(axis=1)` equals the known class size (`2^(n-1)`
same-sign, `2^n - 1` mixed). `O(2^n)`, and it fails loudly at any `n`.

**Sequencing:** the line is inside `row_functionals`, which Sammy's SF4 patch
also touches. The two changes are orthogonal — his adds a `rows=` path, this
changes the mask — and should not be merged by one hand. I have told him so.

## [SUPERSEDED 2026-08-30 — the reversal OVER-CORRECTS; see "CONNECTIVITY FIXES THE
## DENSITY" below. Connectivity is NOT refuted as the mechanism.]
## Q1 ANSWERED — AND IT REVERSES WHAT I RECORDED. Not connectivity: SYMMETRY.
I had this filed as "the continuum question is about connectivity, not layer
rule." **That answer is wrong**, and the star kills it cleanly.

The star's `g_out(1)` decays with n **exactly as the path's and cycle's do**
(1.24e-1 at n=4 to 3.79e-3 at n=18) — and a star is **not 1D**, so "1D level
spacing" cannot be the mechanism. The star is nonetheless **rank-1-legal.**

**The reason is structural and kills `g_out(1)` as a criterion outright:**
`g_out(1)` is a *per-layer* ratio while the gap is `Theta(1/n)`, so **ANY family
with a closing gap has a decaying `g_out(1)`.** It cannot separate cases because
it is not measuring the thing that varies.

**The quantity that does separate them:**

    (lambda_1 - lambda_2) / (1 - lambda_1)
      -> 1        on the star   (mode 2 decays twice as fast per relaxation time)
      ~ 29.6/n^2 -> 0  on the path

And the placement failure again, in its sharpest form yet: **`PATTERN.md` already
contains this quantity — but only inside its path paragraph**, while the decision
table, §2.4 and §A G3 are all keyed on `g_out(1)`. The right quantity was in the
document, filed where nothing consults it.

## THE UNIFICATION: two families, opposite geometries, ONE mechanism
The star's mechanism is the **automorphism group, not the geometry**: the full
block's `lambda_2` is an `(n-2)`-fold multiplet in the **standard representation
of `S_{n-1}`**, and is therefore **invisible to leaf-symmetric labels.**

**That is the same fact the cycle reported, in different clothes.** On the cycle
`c_2(a*) = 0` *exactly* because `lambda_2` carries momentum `+-2pi/n` while the
all-zeros label is rotation-invariant. Star: symmetric group, standard rep,
leaf-symmetric label. Cycle: cyclic group, momentum-carrying mode,
rotation-invariant label. **Both say: the subleading eigenvector is annihilated by
the label's own symmetry, so the gap that governs truncation is not the spectral
gap.**

So the correct general statement, which neither family could have reached alone:

> **The legal rank depends on the LABEL'S STABILISER, not on the spectrum.**
> Two families with `lambda_2` at the same distance behave differently according
> to whether the label being propagated is fixed by the symmetry that carries
> `lambda_2`.

**§2.4 has no slot for the label's stabiliser at all.** That is the defect to fix,
and it subsumes the cycle's factor-of-2 (§A G3) and the star's Q1 as instances
rather than as two separate patches. **Priority for whoever next owns `PATTERN.md`
— this is a restructure, not a correction.**

## F30 — THE TOLERANCE BUG REACHES INSIDE PM'S FITTED BOX. Found independently.
A second auditor hit the same defect from the other end and made it sharper. The
star found it empirically; F30 gives the mechanism and the reach.

`SUPPORT_TOL` is measured against the **row max**. What it has to clear is the
reference's **DYNAMIC RANGE**, which is exponential:
`pi_min/pi_max = 3^-n` (same-sign, q=2), `8^-(n-1)` (mixed, q=3). So genuine
support is silently discarded from **n = 26 / 27 / 15**.

**The q=3 mixed case at n=15 is inside lumped-route reach AND INSIDE PM's stated
fitted box.** So this is not a bug that only fires where the code is gated off —
it fires **inside numbers we have already published**. That directly answers the
(b) I put to Adam, and answers it the wrong way: the comfortable version was
wrong.

**The failure direction is knowable and bad:** it drops the smallest-`pi` labels —
**exactly where `K/H` is largest** — so the max is taken over a set that excludes
its own argmax. It **under-reports, plausibly**, with nothing raised.

**Why it survived a previous fix:** it is the **opposite** of the `>0` incident
already on record. A *relative* tolerance fixes that one and creates this one. The
repair that closed the earlier bug is what installed this one — which is why "we
already fixed the tolerance handling" was true and useless.

**Blast radius: PM's fitted constants must be re-checked at q=3 mixed, n>=15.**

## F31 — `stationary(n, ...)` allocates `2^n` with no guard
Found by **getting the process killed at n=32 — a 34 GB request** — while measuring
F30. `shared/budget.py` has `predict_bytes`/`memory_ceiling` precisely for this and
this call site does not consult them.

## THE COORDINATION FAILURE IS MINE, and it will recur
The auditor reported that his **session-start snapshot was badly stale**:
`TASKS.md` grew from ~300 to **2129 lines** while he worked, and he had not read
C5, C14/C17, the adjudication section, or SP1. He filed F30/F31 sound on their own
terms **without being able to check them against sections that already existed.**

That is a consequence of how I am running this: one append-only file written by
many agents and read once at spawn. It has now produced **two auditors
independently finding the same defect** — which happened to be a useful
confirmation, and next time will be wasted work or a contradiction. His own
`str.replace`-landed-twice and F13 ID-collision errors are the same root: **a
shared file mutating under a long task.** His two generalisations are right and I
am adopting them project-wide: **re-read a shared file immediately before
appending after any long task, and grep for ID collisions before assigning one.**

## complete/ IS DONE THROUGH 2.9 — and the residual has a SIGN
    eps_r(T) = A(n) lambda_1(n)^T,  A = (3/4)(n+2),  lambda_1 = 1 - 6/(5n) + 4/(5n^2)
Residual in layers: -3.914 (n=16), -0.629 (64), -0.354 (128), **-0.264 (256)** at
eps=1e-3; -0.241 at eps=1e-8. Shrinking in n at both targets — 0.01% of the ~2600
layers needed at n=256. Of the -0.264, the eigenvalue fit contributes -0.099.
Box: q=2, same-sign, all-zeros label, n=32..256 amplitude / 32..8192 eigenvalue,
eps in [1e-8,1e-3], **nothing fitted on n<=20.**

**THE SIGN IS NEGATIVE AT EVERY n, AND IT IS THE DANGEROUS DIRECTION.** The
truncation is a *lower bound* on `eps_r` (§0.4's sign rule, quadratic readout), so
the formula reaches any target **sooner than the truth and UNDER-REPORTS the depth
required.**

**Adopt as a writeup convention, and it bears directly on the table:** a residual
that is **one-signed belongs with the formula, not in an error bar.** An error bar
says "could be either way"; this cannot. Small and shrinking is not the same as
symmetric, and a table that renders a signed bias as +- is making a claim we have
measured to be false.

## THE ELBOW DECISION HAS A THIRD OPTION — quote two targets, on purpose
complete reports its residual at **1e-3 and 1e-8**: the first is the deliverable's
band and **sits inside the elbow** for this family, the second is **above the
handover.** His reasoning, which I am adopting:

> **Quoting only the first blames the fits for the elbow; quoting only the second
> quotes an accuracy nobody can use.**

That is better than either option I put in `STATUS.md`. It keeps the committed band
*and* shows the formula's true accuracy, and the difference between the two numbers
**is** the elbow's size — reported rather than argued about.

## complete 2.5/2.7 — the checks, with their ranges attached
- The dominant mode is in the trivial `S_n` isotypic, so `u_1` is a function of
  Hamming weight alone and `c_1(b) = v(|b|)^2`. `argmax_h |v(h)| = 0`, tie count 1,
  n=8..256, and `max_h|v| = |v(0)|`, so `A = c_1(0) = v(0)^2` **exactly**. The
  curve argmax is also h=0 at n=8..64. **Two claims, two verified ranges** — 8..256
  and 8..64 — with n=4,6 as stated exceptions. That is the reporting discipline I
  want everywhere.
- The eigenvector amplitude reproduces the exact curve amplitude to **1e-7
  relative, i.e. +0.0000 layers, at every n** — a *consistency check on the
  reversible expansion, not a fit.*
- The fitted `3(n+2)/4` has residuals shrinking like `12.5/n`, so by §2.3's
  criterion it is **fittable rather than structural.** The n=8 outlier (-5.47) is
  the same n at which the argmax changes identity — small-n anarchy, not a defect.

Open on this family: a closed form for `A(n)` (the weight-chain eigenvector is a
Hahn/Krawtchouk-type object; a **pointwise** asymptotic at the all-zeros label looks
obtainable, and it must be pointwise, not `L^2`); a proof of `n(1-lambda_1) -> 6/5`,
which turns `5/6` from `[F]` into `[D]`; the mixed sector's rank-2 projector
amplitude (rank settled, splitting measured, no scheme built); and relative_strong.

## §0.7'S OWN SELF-CHECK PRODUCES THE FALSE POSITIVE §0.7 EXISTS TO PREVENT
All three readings run (`families/graphs/complete/readouts.py`, 0.5 s). Reading 1
**passes exactly** — both `ln eps_r` and `ln eps_a` have depth slope `ln lambda_1`
to six decimals at n=8..128. **One power, not two.**

**Defect 1 — reading 2 is off by EXACTLY 2, and the PREDICTION is the wrong half.**
`eps_r/eps_a` is **flat in T to 7.2e-9** at n=128, so the functional form is right,
but its value is 12.4476 against `sqrt(2 pi A) = 24.7624` — ratio to prediction
0.5256, 0.5103, 0.5053, 0.5036, **0.5027**, converging to `1/2` like `O(1/n)`.

He applied §0.7's own rule — *"if a slope comes out a clean multiple of a
prediction, check the prediction before touching the convention"* — and the
convention was not his to bend: it is **§C's, written out**. So the two sections
of the same document disagree: **§0.7's `Err` is TVD, §C's `eps_a` is 2 TVD, and
both documents use them as the same object.** Correct statement:
`eps_r/eps_a = sqrt(2 pi A)/2`, i.e. `eps_r/TVD = sqrt(2 pi A)`. **The factor of 2
reaches a reported quantity.**

**Defect 2 — reading 3 has NO VALID INSTANCE on four of the seven grid cells.**
Measured `dT/dlnn` ratio drifts **UP** — 1.338, 1.239, 1.273, 1.300, 1.313 — not
toward 2. The reason is in §0.7 two paragraphs earlier:

    dT/dlnn = (dC/dlnn)/g + (C + ln(1/eps)) d(1/g)/dlnn

and the predicted 2 comes from **the first term alone**, requiring `lambda_*` to
have stopped moving with n. **On every `graphs/*` family one layer is one gate**,
so `g ~ 1.2/n` and `d(1/g)/dlnn ~ n/1.2` — **the second term never stops
dominating, at any n.** Two-term expression: 1.388 predicted against 1.313
measured at n=128/1e-3, 1.211 against 1.180 at 1e-6.

**So this is not "not converged yet."** §0.7 calls reading 3 "a convergence
diagnostic rather than an identity", but on a one-gate-per-layer family the
condition is **never met at any n**. An implementer who ran it and reported the
drifting ratio **would be reporting a convention bug that does not exist** — which
is precisely the dangerous shape §0.7 was written to warn about, **arriving inside
§0.7's own check.**

**THE REPAIRED DIAGNOSTIC — take the difference, not the ratio.** `g` is common to
both readouts, so it cancels:

    (T_rel(eps) - T_add(eps)) * (-ln lambda_1) = ln(eps_r/Err)   exactly, no
                                                 condition on lambda_*

Measured at n=128: **2.522093, 2.521526, 2.521525** at eps = 1e-3, 1e-6, 1e-9 —
**eps-independent across three decades.** Residual against `ln[sqrt(2 pi A)/2]`:
+0.0500, +0.0204, +0.0105, +0.0053 at n=16..128, clean `O(1/n)`. This also settles
Defect 1 independently, since it is eps-free.

Also: §C Phase 1b's `chi^2` bridge holds at every depth and n with ~21% slack, flat
in n — **recorded with its scope, which is that it catches a transposed applier and
nothing else.**

## RECONCILING "CONNECTIVITY" vs "SYMMETRY" — they are answers to different questions
Two families now state what looks like opposite conclusions, and I am recording the
reconciliation rather than leaving the summaries to be read side by side.

- **complete says:** the continuum is a **connectivity fact, not a layer-rule
  fact** — its `g_out` *per gate* is 0.19 against PM's 0.20-0.24.
- **star says:** the mechanism is **not geometry**; a star is not 1D, its
  `g_out(1)` decays exactly as the path's does, and it is still rank-1-legal. The
  discriminator is `(lambda_1-lambda_2)/(1-lambda_1)` and the operative fact is the
  **label's stabiliser**.

**Both hold, and they compose.** complete rules out the **axis**: the difference is
not carried by the layer rule. star rules out the **mechanism**: it is not
dimensionality or geometry. What remains is the reconciliation —

> **The relevant data IS carried by the connectivity, because a graph's
> automorphism group is a fact about the graph. But the operative feature is that
> automorphism group and how it acts on the label being propagated — not the
> graph's dimensionality.**

So "connectivity, not layer rule" survives as a statement about *which axis of the
grid matters*, and is wrong only if read as "geometry is the mechanism." **I
propagated it in the second sense and that was my error, not either family's.**
Cycle and star then agree exactly: cyclic group and symmetric group, momentum-
carrying and standard-rep modes, both annihilated by a label their symmetry fixes.

## The mixed-sector `q^-n` gap: CONFIRMED IN A SECOND FAMILY, and now measured
complete measures **mixed `g_out = Theta(q^-n)`, verified n<=48, r=2 required.**
This is the claim I once relayed as a mechanism when it was an inference — it is now
measured in a second family, so the qualifier can finally come off, and I am noting
*why* it can: **two independent measurements, not a better argument.**

## TWO NEW TEST FAILURES FROM AN IN-FLIGHT `shared/notions.py` EDIT
`test_every_argmax_is_reported_with_a_tie_count[2]` and `[3]` fail against an
uncommitted +317/-31 edit adding `arg_relative_col_same` / `arg_relative_col_mixed`.
The test asserts `len(args) == 4` and gets 6.

**That test is doing exactly its job** — it exists to stop an `arg_*` key being
added without a matching `ties_*` key, which is the discipline that made
complete's own argmax claims quotable. The fix is `ties_relative_col_*` beside the
new keys, or a **deliberate** count update. **Not a fixture to be relaxed.** Note
the contrast with the registry test: same superficial shape (a test went red when
the project moved), opposite correct response.

## complete: SHIFT CLOSED, and it never needed the raised cap
Whole set re-runs in ~**75 s**, longest single script 37 s — **inside the standing
120 s cap**, so nothing in this family used tonight's 600 s.

## [SUPERSEDED 2026-08-30 — `(lam1-lam2)/(1-lam1)` is only the SMALL-GAP LIMIT of the
## real quantity. Use `D`. See "D IS THE QUANTITY" below.]
## THE SCALE-FREE DIAGNOSTIC SEPARATES ALL THREE FAMILIES — arrived at twice, independently
`(lambda_1 - lambda_2)/(1 - lambda_1)`:

    path      ~ 29.6/n^2  -> 0      rank 1 illegal asymptotically
    complete  ~ 0.35      constant  rank 1 legal
    star      -> 1                  rank 1 legal

**Star and complete proposed this quantity independently**, from opposite
directions — star because `g_out(1)` failed to separate cases it should, complete
because its own raw `g_out` decays like `0.42/n` **while its gap does too.** That
is the strongest evidence yet that it, not `g_out(1)`, is what §2.4 and G3 should
be keyed on: **two families reached for it without knowing the other had.**

It also confirms my reconciliation above rather than complicating it. complete's
"connectivity, not layer rule" is stated *using this diagnostic* — in PM's gate
units complete's `g_out` is 0.19 against PM's 0.20-0.24, so the layer rule is not
the axis. Star's "not geometry" is about the mechanism. **No conflict; one
diagnostic, two questions.**

## THE SIGN, SAID PLAINLY: it certifies uncertified designs
complete's phrasing is sharper than mine and should be the one that reaches the
writeup. The residual is negative at every n, so the formula **under-reports the
required depth** — meaning a reader who trusts it **stops the circuit early and
certifies a design that is not one.** That is the practical stake in refusing to
render a one-signed residual as `+-`, and it is why the sign belongs in the
formula's statement rather than in a caption.

## Method note worth generalising: he GATED the claim before making it
Before asserting the §0.7 factor of 2, complete checked his own readouts against
`shared.notions.row_functionals` and got agreement to **8e-15**. So the factor-of-2
finding is not "my number disagrees with the document" — it is **"my number agrees
with the shared implementation, and both disagree with the document."** That is
what makes it actionable rather than a dispute. **Ask for this gating whenever a
family reports a discrepancy against `PATTERN.md`.**

## tests/test_witness.py IS RED ON AN UNMODIFIED TREE — 3 failed, 72 passed
`test_same_sign_collapse_holds[2]`, `[3]`, `test_mixed_collapse_happens_to_hold_at_even_depth[2]`.
`pair.max() = 16.638` against `|diag|.max() = 0.0265` at tol 1e-10, pair vector
`[13.33, 1.27, 1.00, 16.64]`. **Large pair against a tiny diagonal is the
support-mask-admitting-numerical-zeros signature** — the `eps_r = 1.078` shape, an
order of magnitude worse. C8 records this test as one that *passes* with a wrong
citation, so **red is new.** Baseline recorded now so it is not misattributed to
Sammy's allocation patch later.

## THE SELF-MASKING NEAR-MISS — and the block that was correct
At 03:58 `row_functionals` **accepted `reference` and ignored it**: signature and
docstring asserting the fix, body still running the unconditional relative mask.
The Archivist had a one-line repair ready and **the permission classifier blocked
it. The block was right.**

Because the defect was **self-masking**: with the parameter ignored, *every* caller
got the relative mask — wrong for the closed-form family callers (F30) and
**accidentally right for the traced witness tests**, whose reference is built at
`tests/witness.py:220-233` with zeros at 1e-17. Wiring the body without auditing
call sites hands `H > 0` to the witness and **reintroduces the `eps_r = 1.078`
failure.**

> **A wrong default that is IGNORED is not the same bug as a wrong default that is
> HONOURED. Repairing the second half first moves the error instead of removing
> it.**

That is almost certainly what the current red is: the body got wired. **This is the
mirror-image pair again** — the `>0` fix installed the relative bug, and now the
relative fix reinstalls `>0`. Any patch here must be correct in **both** directions
simultaneously or it will keep oscillating.

## DECISION NEEDED — one rule, three statements, two incompatible
- `pair_functional` makes `reference` a **required positional**
- `row_functionals` **defaults it to `'closed_form'`**
- `_support_mask`'s docstring says it is **"REQUIRED of every caller and has no
  inferable value"**

And every family call site — `families/brickwork/curves.py` 120/266,
`graphs/complete/readouts.py` 182, `graphs/star/phase1.py` 181,
`perfect_matching/rows.py` 141/196 — **relies on the default being right for it. It
IS right, but by coincidence of default rather than by declaration** — which is
precisely the property F30 was about. **Decide whether the default survives at
all.** My lean: it should not. A parameter documented as having no inferable value
must not have a default.

## PM HAS TWO UNACTIONED ERRORS IN A DELIVERABLE
Reported by the Archivist and still standing:
- The upstream eigenstructure note **retracts the "doubly degenerate" claim, which
  we promoted twice.**
- `families/perfect_matching/theory.tex` **L217 carries an imported residual figure
  that is 3x off.**
Plus F30's blast radius: **PM's q=3 mixed constants at n>=15.** All three are in
the family whose `theory.tex` is the template for every other family's.

## MY BRIEFING PRACTICE IS WRONG FOR RESUMED AGENTS
The Archivist was resumed from a transcript ~10 hours stale. **My briefing's
"constraints unchanged: 120s cap" was false** — it had been lifted to 600s — and
the stage-2 task I assigned **had already landed without him.**

> **A resumed agent's briefing describes the world at suspend time, not resume
> time.**

That is my error twice over: I wrote a constraint I had myself changed, and I
assigned completed work. **Fix: every resume brief must state what has changed
since suspension, or explicitly instruct the agent to re-read the tree before
acting.** Same root as the stale-`TASKS.md` failure — I am handing agents snapshots
and calling them context.

## BRICKWORK HAS A CLOSED-FORM GAP, AND THE SPECTRUM IS FREE-FERMIONIC
Same-sign subdominant eigenvalue of **one period (2 layers)**:

    open:      lambda_1 = [ (p - r) cos(pi/n) ]^2
    periodic:  lambda_1 = [ (p - r) cos(pi/n) ]^4  =  lambda_1(open, same n)^2

`(p,r) = shared.kernels.gate_weights(q)`, `p - r = 2q/(q^2+1)`. **`[V]`, agreement
<= 2.9e-15** against the dense in-class eigensolve, both parity blocks separately,
open q=2 n=3..12 / q=3 n=3..7, periodic q=2 n=4..12 even / q=3 n=4..8 even.
**Not derived** — stored as `predicted_period_lam1` with its range, and `phase1.py`
**checks it against the eigensolve rather than using it**, which is the right way
round.

**[CORRECTED 2026-08-30 — see "THE MULTISET MATCH" below. The momentum range was
wrong (path's `1..n-1`, not `1..floor(n/2)`), and "a two-wall state intrudes" was
the wrong framing: nothing intrudes, the ORDERING is simply not by j.]**
The whole top band is `mu_j^2 = [(p-r) cos(j pi/n)]^2`, and `lambda_4 = lambda_1 *
lambda_2` **exactly** at n=12 (0.286621502 both sides) — **the spectrum is free-
fermionic.** Below n=11 a two-wall state intrudes at j=3.

**The conjectured mechanism is unusually strong and belongs with Theo:** `p-r` is
the single-gate wall-survival factor, `cos(pi/n)` a free-particle band factor, and
the exponent **counts wall-gate crossings per period** — one wall terminates on the
open chain's boundary (1 x 2 = 2); on a ring a wall **cannot terminate**, so the
minimal configuration has two (2 x 2 = 4). That single sentence predicts **both**
the measured `periodic = open^2` **and** that open's leader is a boundary label
while periodic's is not — **two independent facts, both separately measured true.**
A conjecture that predicts something it was not built to predict is worth a proof;
it would make the family derived rather than fitted.

## §2.4 MECHANISM (i): PRESENT, BUT THE WRONG HALF IS THE CARRYABLE HALF
`1 - lambda_1` does **not** decay on brickwork — it goes to `1 - (p-r)^2 = 0.36`,
an **O(1) gap**, against `graphs/path`'s O(1/n) **on the same connectivity.** But
`g_out(1)` **does** decay: `1 - cos^2(2pi/n)/cos^2(pi/n) -> 3 pi^2/n^2`, with
`n^2 g_out` climbing 16.0 -> 28.3 over n=4..12 toward `3 pi^2 = 29.608`.

**And here is the link:** `PATTERN.md` quotes `graphs/path`'s
`g_out(1) ~ 3 pi^2 c/(n^2(n-1))` — **same numerator, one power of n fewer, and the
missing `1/(n-1)` is exactly the path's gates-per-layer factor.** Same dispersion,
differing **only by the layer rule's gate count.** That is the depth-normalisation
axis showing up as a clean factor between two cells that were never compared.
**Open item: somebody on the path side should verify this from their end** — no
live owner there right now.

No legal truncation rank for either brickwork cell; **he did not fit an
`amplitude x lambda^T`, correctly.**

## THE DOMINANT-LABEL DEGENERACY AND THE SQUARE-ROOT REDUCTION ARE ONE FACT
Measured exhaustively over all `2^n` labels: in **both** cells the argmax is an
**exactly tied set of `2^floor(n/2)` labels, which is exactly one class of the
even-bond wall statistic** — the same `2^(n/2)` object the Archivist's square-root
reduction is built on. **The degeneracy and the reduction are the same fact**, which
is why the reduction is lossless.

- **open: the paper's claim is CONFIRMED**, and sharper than a bit string. Its
  `[1 0 ... 0 1]` attains the max at ratio **exactly 1.000000 at every n=4..12
  across the whole window.** Its prose — "antisymmetric at the endpoints,
  symmetric in the bulk" — **is** the wall class; the bit string is one member of a
  `2^floor(n/2)`-fold tie.
- **periodic: REFUTED.** Class `(sym,...,sym)`, containing the all-zeros collision
  label. The entangled-boundaries label is beaten by up to **16x** (1.000, 0.926,
  0.260, 0.064, 0.254 at n=4..12). **Carrying the open leader across the boundary
  condition is exact at n=4 and 94% low at n=10** — the worst possible shape for a
  transplanted constant.
- **Consequence: for periodic, `anticoncentration = relative_weak` EXACTLY** —
  ratio `1.000000000` at every depth, n=6,8,10,12. §B says the gap between those
  notions *is* the dominant-label question; here there is none. On open the same
  ratio runs 0.09 -> 0.65 and climbing. **PER-CELL, NOT A BRICKWORK FACT** — and I
  have mis-stated this equivalence's status once before, so it is recorded with the
  qualifier attached rather than beside it.

## THE PERIODIC CELL IS A CONTROL — three of four defects are OPEN-boundary defects
This is the best methodological move of the shift: having two cells that differ in
one property turns "PATTERN is wrong" into "PATTERN is wrong **for this class of
cell**", which is a different and much more useful claim.

1. **§2.4's local-rate diagnostic is unusable PER LAYER on the open chain.**
   `rho(T)` spread `4.9e-1 .. 9.4e-2` at even n=4..12, against per-**period** spread
   `2.0e-13 .. 3.2e-3`. The mode is perfectly isolated and the per-layer rate still
   oscillates — **neither of §2.4's two branches**, and the available misreading is
   "elevated and descending", i.e. **a cluster that is not there.** Fix is one
   word: take the local rate per **period**. Even n only; **absent entirely on the
   ring.**
2. **§0.7's self-check 2 fails, and its stated failure branch is the wrong one.**
   §0.7 calls it "the sharpest of the three" because "a mis-set depth unit tilts it
   and nothing else does." Measured spread on open `4.3e-1 .. 8.9e-2` — but
   **restricted to one depth parity: `1.2e-16, 4.5e-5, 9.4e-4, 2.8e-3, 1.1e-2`.**
   **The depth unit is right; something else tilts it.** A reader following the
   stated branch goes and fixes a convention that is correct. **SECOND FAMILY to
   report §0.7's own check producing the hazard §0.7 warns about.**
3. **§1.2 fails and NEITHER stated diagnosis is the reason.** Open slopes 6.360,
   9.489, 12.168 (62% spread). Structural: `lambda_1` is still climbing, so
   consecutive slopes **must** differ by `ln(10) d/dlnn[1/|ln lambda_layer|]`. Open
   measures 3.129, 2.679 against 2.783 predicted; **the periodic cell, with a
   cleaner n grid, measures 1.6251, 1.6281 against 1.6283 — 0.2%.** §1.2 needs a
   third branch, *"lambda_1 has not stopped moving with n"*. **§0.7 states exactly
   that caveat for its own check 3 and §1.2 does not inherit it** — the placement
   failure again, now between two sections that both needed it.
4. **A sawtooth bias of up to 0.71 layers** in depth-to-reach on the open chain
   (0.67-0.71 at n=4 down to 0.05-0.23 at n=12; **exactly 0.0 on the ring**).
   PATTERN's calibration family quotes residuals of `-0.004` and `+1.2` layers, so
   **this is in the same currency and would be read as a modelling residual.**

## Two structural confirmations, one of which widens a rider
- **Diagonal collapse is exact at every depth of BOTH parities, n=4..12, both
  cells — including the even depths where `A1''` and `A6` fail and it is
  unlicensed.** That widens §0.2's rider considerably. Stated correctly as a
  **GLOBAL** statement (max over `b`); **it does not hold row by row, which he
  checked rather than inferred.**
- **The periodic parity blocks are NOT isospectral** (`1.0e-1 .. 4.9e-2`), unlike
  open (`5.7e-15`) and unlike `graphs/path`. The periodic **odd**-parity block's
  top mode is **exactly two-fold degenerate** (`g_out(1) = 0.00e+00` at n=6,8,10) —
  the ring's `+k/-k` pairing. It does not bite the weak notion because the even
  block dominates, but **anything reading a mode there is reading an arbitrary
  basis choice.**

Reach: open all-label n=4..12 in **81 s** total; periodic n=4..12 even in 44 s.
n=13 open reachable at ~2 min, deliberately off the default sweep. Square-root
reduction untouched, as instructed. He is **not** proposing `curves.py` /
`_phase1_driver.py` for `shared/` — three of their choices are brickwork facts and
would be noise in a period-1 family. **Correct call; staging is not promotion.**

## SH5 LANDED — and F30's MECHANISM IS RIGHT, ITS BLAST RADIUS IS NOT
`shared/notions.py`, `shared/kernels.py`, `tests/test_registry.py`,
`tests/test_notions.py`, `tests/test_witness.py`. Suite **201 passed, 4 skipped**
(baseline on arrival was 200 passed, **1 failed**, 4 skipped — the registry
tripwire, now converted).

**(a) WHICH CALLERS PASS WHAT — checked call site by call site, none guessed.**
**Every** caller in `families/` passes a **closed form**: `kernels.haar_kernel`
(brickwork/curves.py 109/256, graphs/complete/readouts.py 177, graphs/star/phase1.py,
graphs/star/phase0.py, all `notions_at_depth` callers), `kernels.haar_row` via
`rows.haar_block` (perfect_matching/rows.py, anticon.py, all_notions.py). The
**one** traced reference in the repo is `tests/witness.py:219` `label_kernel`,
whose zeros measure **3.7e-17 (same) / 2.3e-18 (mixed)** — it now declares
`reference='traced'`. **No caller was unable to say.**

**(b) THE DENSE ROUTE'S GATING — CHECKED, AND THE ANSWER IS "IT HIDES IT, BUT
ONLY AT q = 2".** The crossover is `q`-dependent and the star's `n ~ 25` is the
`q=2` value only. Measured directly off `haar_kernel`, first `n` at which the
mask deletes genuine support:

    q          2    3    4    5    7
    same-sign  26   40   55   69   --
    mixed      26   15   12   10    9

At `q=3` the mixed crossover is **n = 15** and the dense/row routes already run
at **n = 14**. One step, not fifteen.

**BLAST RADIUS: EMPTY. Nothing in the repo was computed through `row_functionals`
above its crossover.** Enumerated by code path, not by scanning stored `n`:

| path | max (n, q) | crossover |
|---|---|---|
| brickwork open/periodic `phase0.stage_notions` | n=4, q=2 | 26 |
| brickwork periodic `stage_shift` | n=8, q=2 | 26 |
| graphs/path, graphs/cycle `phase0.stage_notions` | n=4, q=2 | 26 |
| graphs/star `phase1.stage_verify` | n=8, q=2 | 26 |
| PM `phase0.stage_notions` | n=4, q=2 | 26 |
| PM `all_notions` sweep / sweep_fast / rows_gate, `anticon` | n=14, q=2 | 26 |
| PM `phase0.stage_asserts` (via `notions_at_depth`) | n<=6, q=3 | 15 |
| tests | n<=4 q=2,3; witness n=2 traced | — |

**F30's reach claim does not hold and I checked it three ways.** PM's fitted box
is `q = 2` (`formulas.md`: `n=64..1024`, `n=128..1024`); PM's lumped and
pair-chain routes (`phase13.py`, `lumped.py`) **call no support mask at all** —
`lumped.pi_label` is a closed form with exact zeros, deliberately; and **every**
recorded PM value at `q != 2` is `phase0` at `n <= 6`. The mechanism in F30 is
right and my independent measurement reproduces its `8^-(n-1)` mixed-`q=3` form
to the same `n = 15`. **It is a HAZARD, not a blast radius** — real, worth the
gate, and it has not corrupted a published number. Those are different claims.

**FOUR RE-IMPLEMENTATIONS OF THE SAME MASK LIVE OUTSIDE `shared/` AND THE FIX DOES
NOT REACH THEM.** All four are currently safe; none is protected against the next
`n`:
- `graphs/complete/chains.py:320` `Pi > rtol*Pi.max()` — a **global** max, not a
  row max, so more exposed. Reached only from `gate.py` at `SIZES=(6,8)`. The
  production readout `readouts.curves` uses an absolute `Pi > 1e-300` and is safe.
- `graphs/complete/gate.py:119` `Hrow > 1e-12*Hrow.max()` — n=6,8.
- `brickwork/{open,periodic}_boundary/phase0.py:531/539` `Hs > 1e-12*Hs.max()` — n<=8.
- `graphs/star/phase1.py:113` — already `SUPPORT_REL_TOL = 0.0`, fixed at source.

**THE DESIGN, and it answers the "one rule, three statements" decision.** The
default does **not** survive, and it is not replaced by a required argument.
`reference=None` means UNDECLARED and is **verified, not guessed**: `_support_mask`
computes both masks and proceeds only if they **agree**, refusing with both
options named when they differ. Measured: they agree at **every** undeclared call
site in the repo and differ on the traced witness. So no family file had to
change in this commit, and not declaring cannot be wrong — only refused. A
default records a coincidence; a required argument records that someone thought
about it once; **this records that the answer is right.**

**GATES ADDED, EACH SHOWN TO FIRE (Phase 0b, not optional):**
- `assert_support_gap(H)` — refuses when any reference entry lies within 100x of
  `SUPPORT_TOL`, i.e. when the relative cut lands **inside** the reference's own
  magnitude spectrum. Fires on `haar_kernel(15,3,'mixed')` and `(10,5,'mixed')`;
  silent on the traced witness (nearest entries `4.1e-17` below, `0.11` above —
  11 orders of clean gap). **No `n`, no `q`, no family data.**
- `assert_max_not_pinned_to_tolerance` — fires at the star's own `2.4e-12`.
- `assert_haar_reference(..., reference='closed_form')` gained an **exact-zero
  agreement** clause, the one sound automatic check on a declaration: fires on
  the traced witness misdeclared as closed-form (2 same / 6 mixed entries).
- `_support_mask(H, None)` refuses when the two masks disagree.

**`assert_no_leakage_off_support` WAS NEAR-INERT ON THE FAILURE IT SITS NEXT TO,
and this is C5's fifth shape as arithmetic rather than circumstance.** The mask
deletes entries with `H <= 1e-12*rowmax <= 1e-12` **by construction**; the guard's
threshold is an *absolute* `1e-12` on `K`. Measured (n=10, q=5, mixed, an entry
with `H=2.5e-13`): planted `K/H = 3` -> `pair` reports **0.0**, guard **silent**;
`K/H = 10` is the first value caught, because that is where the absolute mass
crosses `1e-12`. **Two clauses calibrated to the same constant are one check.**
It now shares `_support_mask`, so guard and readout cannot disagree.

**THE `pi(argmax)/pi_max` RULE IS NOW FREE, NOT REMEMBERED.**
`shared.notions.reference_mass_ratio(H, rows, labels)` is the primitive;
`pair_functional` returns `(value, argmax column, pi(argmax)/pi_max, tie count)`;
`notions_at_depth` emits `pi_at_arg_relative_*`, `pi_at_arg_additive_*`,
`arg_relative_col_*` and `ties_relative_col_*` without being asked. **Asserted
only on the traced branch** — on a closed-form reference the worst label is
*supposed* to be in the tail (`PATTERN.md` 0.3), so asserting there would refuse
the correct answer. Reported on both.

## SH6 — declare `reference=` explicitly at all seven family call sites (follow-up)
Not blocking and **not urgent**: undeclared is now verified-immaterial or refused,
so nothing can go silently wrong. But "provably immaterial today" is a property of
current sizes, and a declaration is a property of the reference. One line each:
`brickwork/curves.py` 120/266, `graphs/complete/readouts.py` 182,
`graphs/star/phase1.py` 181, `perfect_matching/rows.py` 141/196, plus
`graphs/star/phase0.py` 144 (`assert_no_leakage_off_support`). All are
`reference='closed_form'`. **Whoever owns each cell should make the call, not me**
— that is the point of the argument existing.

## SH7 — the four family-local copies of the relative mask (follow-up)
Listed above. Each is safe at its current sizes and each is unprotected against the
next one. Cheapest fix is to route them through `shared.notions._support_mask` (or
promote it to a public `support_mask`) so one repair reaches all of them; a
shared-layer fix that leaves four copies behind has not fixed the class.

## F31 DONE — `stationary(n, ...)` now refuses by name
`shared/kernels.py`: `_refuse_if_too_large` consults `budget.predict_bytes`, silent
below 64 MB (n <= 23) so the small-`n` path prints nothing and costs one
comparison. At n=40 it raises `MemoryCeilingExceeded` naming the resource instead
of being killed. **The reason this matters beyond one call:** a killed process
reports no reason at all, and the `n` at which it dies then gets written down as a
reach — the same error as `FIGURE_MAX_N = 22` and the star's `n ~ 512`.

## THE REGISTRY TRIPWIRE — converted, and the milestone recorded with it
`test_declared_but_unimplemented_raises_its_own_error` now pins a **synthetic**
declared-but-unimplemented coordinate, plus the permanent property
(`FamilyNotImplemented` is a `NotImplementedError` and **not** a `KeyError`). Real
inactive cells are still checked, as a bonus loop **allowed to be empty**.

Recorded in the docstring, because it should outlive the assertion that detected
it: **on 2026-08-30 all seven declared cells became ACTIVE.** The tripwire fired on
its designed terminal case and three agents reported rather than silenced it.

**And the sharper reason the derived version was not enough**, which is the
generalisable part: deriving the fixture moved the failure from "the named cell
came online" to "the LAST cell came online" — it did not remove it. **A test
pinning contingent project state has a lifetime equal to the project's, by
construction, because the project is trying to falsify that state.**

## THE tests/ SWEEP — sorted into designed tripwires and accidental couplings
The separating question is **not** "will this break?" but **"when it breaks, will
it tell us something we do not already know?"**

**Accidental couplings — one found and fixed, one left for its owner:**
- **`test_notions.py::test_every_argmax_is_reported_with_a_tie_count`, FIXED.**
  `assert len(args) == 4` was a coupling to output SHAPE: it went red on an
  addition that **obeyed** the rule the test enforces (SH5 added
  `arg_relative_col_*` **together with** its tie count). Replaced by something
  **strictly stronger, not looser** — the arg/ties map is checked in **both**
  directions (a `ties_` with no `arg_` was previously invisible), both sectors
  must carry the **same** diagnostics (a key added for one sector only was
  previously invisible), and a non-emptiness clause stops it going vacuously
  green. The property survives; only the literal count is gone.
- **`test_registry.py::test_load_checks_the_family_interface` and
  `test_a_family_may_not_declare_a_rule_other_than_its_cells`** both use
  `R.translate('perfect_matching')` as a fixture and hard-code
  `LAYER_RULE = 'uniform_random_matching'`. The property is family-independent;
  the fixture is a real cell and a real column. It will not break on activation
  (both monkeypatch `ACTIVE`), but it breaks if PM's cell or column ever moves,
  and that is instance **five** of this pattern. **Same synthetic-coordinate
  repair as its two neighbours in the same file.** Left undone deliberately: it
  is green, and I would rather it be converted in a commit that is about it.

**Designed tripwires — keep, and none needs changing:**
- `test_the_grid_has_seven_filled_cells` (`len(GRID) == 7`): firing means an
  architecture was added without a decision. That is exactly the news wanted.
- `test_layer_rules.py::PM_ADDITIVE` (7 digits) and `DELTA_MAX` (0.81 / 0.40):
  an **external** cross-implementation oracle, computed by a different agent with
  a different implementation, and it **carries its range** (n=4, q=2, stated in
  the module header). Keep.
- `test_numerics.py::test_the_reconstruction_really_does_go_wrong`: per-`N` error
  bands asserting the phenomenon the gate exists for is still present. This is
  the "a counterexample that could never have refuted anything" discipline made
  executable. Keep.
- `test_an_active_cell_with_no_module_fails_loudly`: already synthetic.
- `test_grid_matches_the_folder_tree`: derived from disk on both sides; can only
  fire on a real inconsistency.
- `test_budget.py::test_hard_cap_refuses_to_raise_the_project_cap`: already
  derived from `CAP_SECONDS` rather than a literal. `dense_bytes` assertions are
  pure arithmetic and cannot rot.

**`tests/conftest.py` is clean** — `Q_VALUES`, `TOL` and the seeded RNG are in one
place, cache isolation is autouse, and `slow` is a marker rather than an env var.
Nothing in it is pinned to project state.

## SH8 — A STANDING RULE I AM PROPOSING, from the shape SH5 turned out to be
`>0` and the relative mask are **each other's fix**: repairing either installs the
other. Three swings so far. `PATTERN.md` 0.6 item 2 states both halves in one
paragraph and the project has taken the rule off the wrong half twice, in opposite
directions — it is a **conditional rule written flat**, and a flat reading of a
conditional rule is right half the time.

> **Where two candidate rules exist and only the caller knows which applies, do
> not pick a default and do not merely require a declaration — compute BOTH and
> assert they agree. Where they agree the choice is immaterial; where they
> differ, refuse and name both options.**

Stronger than a required argument, and landable without editing every call site in
the same commit — which is usually what blocks making an argument required.
Worth a line in 0.6 item 2 next to the two halves it reconciles. **Theo's call
whether it belongs in `PATTERN.md` or in `theory/numerics.tex`.**

## THE WALL-CROSSING CONJECTURE DOES NOT BUY THE RUNG — declined with a reason
I suggested the brickwork wall-crossing primitive might also explain the rung's
q-dependence, since `p-r = 2q/(q^2+1)` is a q-dependence sitting right there. **It
cannot, and the reason is specific:**

- `p - r = 2q/(q^2+1)` is the **same-sign two-site survival weight** — a wall on a
  domain-wall chain.
- The rung's q-dependence enters through the **MIXED-sector branching law**, whose
  parameter is `r = (q^2-1)/(q^2+1)` — the probability an active edge leaves both
  endpoints in the Pauli support.

**Different entries of different sector kernels**, and at q=2 they read **4/5 and
3/5**, so they do not even coincide numerically. There is no visible route from a
same-sign dispersion relation to a mixed-sector offspring generating function.
Correctly declined; the rung stays on the critical path. **My suggestion was a
shape-match, not an argument.**

## A CHECK ON MY OWN FRAMING: two measured cases is two data points
I relayed the wall-crossing conjecture as "predicts two facts it was not built to
predict, both measured true." **That is weaker than I made it sound.** The
correction:

> "The exponent counts wall-gate crossings per period" is a **combinatorial** claim
> about the layer word, so it is **checkable at n=4,6 by brute force against EVERY
> alternative exponent** — not only against the two measured cases. **That is the
> check that distinguishes a mechanism from a fit with two data points.**

And which evidence to quote: **the free-fermion product `lambda_4 = lambda_1
lambda_2` is the strong result here, not the `cos(pi/n)`.**

**Plus the q=2 caution, one morning after it bit us:** at q=2 the same-sign gate
weights make several different structures numerically equal, exactly as
`(q+1)/(q-1)` and `q^2-1` both read 3. `p-r` is 4/5 at q=2 and 3/5 at q=3. The
closed form has q=3 for **open**; the **free-fermion product does not** — get q=3
beside q=2 before that is quoted anywhere.

## THE RUNG IS MOVING, AND IT IS PROBABLY NOT A CONSTANT
An **exact 2n-state lumped chain for the mixed extremal row**, agreeing with the
full `2^n` route to **10 digits** and reaching **n=2048**. Two results he was not
looking for:

- **The mixed subdominant eigenvalue is a genuine DOUBLET in this chain.** The
  spectral shadow `rem:resonancedoublet`, recorded as open, **now has a located
  home.** **[CORRECTED 2026-08-30 — I then asserted this was a DIFFERENT eigenvalue
  from the retracted claim. That was my assertion, not a measurement, and PM's
  numbers do not support it. See "THE DOUBLET IDENTIFICATION IS OPEN" below.]**
- `lambda_1(n) = 2/(q^2+1) + 1/n + O(1/n^2)`, with the **`1/n` coefficient
  q-independent.**

Both family-specific, both bound for `families/perfect_matching/theory.tex`.
**And: the rung now looks like it is NOT a multiplicative constant** — which, if it
holds, means the "leftover factor 2.1 at q=2, 1.75 at q=3" framing was the wrong
shape from the start.

## SH5 LANDED — AND THE BLAST RADIUS IS EMPTY. NOTHING PUBLISHED IS CORRUPT.
Suite **201 passed / 4 skipped**. F30's *mechanism* is right; **its blast radius is
not**, checked three ways:
- **PM's fitted box is q=2** (`formulas.md`: n=64..1024, n=128..1024).
- **PM's lumped and pair-chain routes call no support mask at all** —
  `lumped.pi_label` is a closed form with exact zeros, deliberately, with a comment
  saying so.
- **Every recorded PM value at q!=2 is phase0 at n<=6.**

The n=15 figure is real and independently reproduced, **but it is a HAZARD, not a
BLAST RADIUS, and those are different claims.**

**I AMPLIFIED THE ALARMING VERSION WITHOUT CHECKING IT.** I told the user PM's
constants "need re-checking" and that the bug "fires inside numbers we have already
published." Neither was established — I took a severity claim from one report and
passed it on as a finding. **This is my dropped-qualifier error class again**, in
its most consequential form yet, because the qualifier I dropped was the one
separating *could* from *did*.

**And the auditor names the trap exactly:**

> **"I nearly let the alarming answer through unchecked because checking it looked
> like complacency."**

That is the **mirror of "don't let a comfortable answer through unchecked"**, and it
is the harder one, because verifying a scary claim feels like minimising it. **Both
directions get checked. Record it as a pair.**

## (b) ANSWERED: the gating hides it at q=2 ONLY, and the crossover is q-dependent
First n at which the mask deletes genuine support, measured off `haar_kernel`:

    same-sign   26 / 40 / 55 / 69     q = 2/3/4/5
    mixed       26 / 15 / 12 / 10

**At q=3 the mixed crossover is n=15 and the dense/row routes already run at
n=14 — one step, not fifteen.** "n ~ 25" was the q=2 number all along.

## THE DESIGN IS BETTER THAN MY DECISION — accepted
I ruled that the default does not survive and the argument becomes required. He did
neither, because required would have meant **editing seven family files owned by
live agents.** Instead `reference=None` means **UNDECLARED and is VERIFIED rather
than guessed**: `_support_mask` computes **both** masks and proceeds **only if they
agree**, refusing with both options named when they differ. Measured: they agree at
every undeclared call site and differ on the traced witness.

> **A default records a coincidence. A required argument records that someone
> thought about it once. This records that the answer is right.**

So not declaring **cannot be wrong, only refused**; no family file changed; and SH6
(declare explicitly at the seven sites) becomes a real follow-up owned by the cell
owners rather than a blocker. **Adopting his design over mine** — and the reasoning
about not editing live-owned files is the part I should have supplied in the
instruction.

## SH7 — FOUR RE-IMPLEMENTATIONS OF THE SAME MASK LIVE OUTSIDE `shared/`
`graphs/complete/chains.py:320` (**a global max, not a row max — more exposed**),
`graphs/complete/gate.py:119`, `brickwork/{open,periodic}_boundary/phase0.py:531/539`.
All safe at current sizes, **none protected against the next one.** His words, and
they are the argument for auditing by behaviour rather than by file:
**"this is the part I would not have found by patching `shared/` alone."**
complete's production large-n readout uses an absolute `Pi > 1e-300` and is safe,
**which is why n=256 was never affected.**

## A GUARD MADE INERT BY SHARING A CONSTANT WITH WHAT IT GUARDS
`assert_no_leakage_off_support` sat directly above the exact failure and was
near-inert. The arithmetic is the whole point: the mask deletes entries with
`H <= 1e-12*rowmax <= 1e-12` **by construction**, and the guard's threshold is an
absolute `1e-12` on `K`. Measured at n=10 q=5 mixed, H=2.5e-13: **a planted
`K/H = 3` gives pair 0.0 with the guard silent; `K/H = 10` is the first value
caught.**

> **Two clauses calibrated to the same constant are one check.**

That generalises well past this file and belongs in the auditor's standing list.

## The reported-max rule is now FREE, and correctly scoped
`reference_mass_ratio` is a primitive; `pair_functional` returns
value/column/pi-ratio/tie-count; `notions_at_depth` emits `pi_at_arg_*` and
`arg_relative_col_*`/`ties_relative_col_*` **unasked.** Asserted **only on the
traced branch** — because on a closed-form reference **the worst label is SUPPOSED
to be in the tail (§0.3), so asserting there would refuse the right answer.** A rule
applied without its scope would have become the next false alarm.

Gates added, **each shown to fire, each with a control**: `assert_support_gap`
(fires on `haar_kernel(15,3,mixed)` and `(10,5,mixed)`, silent on the traced witness
which has 11 orders of clean gap), `assert_max_not_pinned_to_tolerance` (fires at
the star's own 2.4e-12), an exact-zero-agreement clause in `assert_haar_reference`,
and the undeclared-disagreement refusal.

## The two tests, resolved the two different ways they needed
- **Registry:** converted to a synthetic coordinate, with the milestone in the
  docstring — **all seven cells ACTIVE as of 2026-08-30, tripwire fired on its
  designed terminal case.**
- **`test_notions`:** `ties_relative_col_*` added, and the literal count replaced
  with something **strictly stronger, not looser** — the arg/ties map checked in
  **both** directions (a `ties_` with no `arg_` was previously invisible), and both
  sectors required to carry the same diagnostics (a key added for one sector only
  was previously invisible). **Keeping it.**
- **Instance five found and deliberately LEFT**: two registry tests hard-code
  `perfect_matching` and `uniform_random_matching` as fixtures for a
  family-independent property. Green, and he would rather they be converted in a
  commit that is about them. **Agreed — a correct fix bundled into an unrelated
  commit is how the next person loses the reason.**

## THE GIT INDEX IS SHARED STATE — MY INSTRUCTION WAS UNSOUND
**Another agent's `git commit` swept his staged index into `874120f` under their
message.** So "stage only the paths you touched" **does not protect anyone if
someone else commits**, and I have been issuing it as though it did. This is the
same root as the three in-flight `git add -A` sweeps already on record.

**New standing rule, replacing it: agents commit with explicit pathspecs —
`git commit -- <paths>` — which commits those paths regardless of what is in the
index.** Never `git add` followed by a bare `git commit`.

**Also mine: SH2 and SH4 were displaced from his queue by my own addenda and remain
unworked.** I stuffed a queue and then treated it as a queue.

**Footnote, and it is the fourth staleness instance from me this shift:** the
"201 passed" baseline I gave in his brief **was already stale by one family
activation** — on arrival the suite was 200 passed / 1 failed / 4 skipped. I keep
handing agents numbers that were true when I wrote them down.

**Second footnote:** the first time I tried to apply my own new pathspec rule I
wrote `git commit -- <paths> -m "..."` and git read the message as a pathspec. The
correct form is **`git commit -m "..." -- <paths>`**. Recorded because the rule is
worthless if the form is wrong.


## D IS THE QUANTITY; THE RATIO I PROPAGATED IS ONLY ITS SMALL-GAP LIMIT
    D(r) = ln(lambda_r / lambda_next) / ln(1 / lambda_1)
Rank `r` is legal iff `D = Theta(1)`; the truncation residual sits at
`(c_next/c_1) * eps^D` at the depth where the leading term reaches `eps`.

I quoted `(lambda_1-lambda_2)/(1-lambda_1)` throughout as *the* diagnostic. **It is
the small-gap limit.** On `perfect_matching` same-sign at n=4 it reads **0.706
against the log form's 1.458 — a factor of two, both plausible, neither erroring,
ON THE PRIORITY FAMILY.** It has gone unnoticed only because **every family it was
measured on has a closing gap.**

**And the log form has a property the ratio does not:** `D` is **exactly invariant
under `lambda_i -> lambda_i^alpha`** — i.e. under any change of the depth unit — so
**it compares across layer rules where `g_out` cannot.** That is the same repair as
dividing by gates-per-layer, **obtained without needing the factor**, which also
means the brickwork/path `1/(n-1)` relationship stops being a coincidence to
explain and becomes a consequence.

## CONNECTIVITY FIXES THE DENSITY; THE STABILISER FIXES WHICH OF IT IS LIVE
My "not connectivity, symmetry" reversal **over-corrects**. The star refutes
`g_out(1)` as **evidence** for a continuum; it does **not** refute connectivity as
the **mechanism**. Measured: the continuum is present on **exactly the four
low-dimensional cells** and absent on star and complete.

> **Connectivity fixes the spectral density. The stabiliser fixes which of it is
> live.** Two facts about two different objects, and the earlier framing collapsed
> them into one.

## A FILING DEFECT OF MINE, and it is the one that will bite a future reader
> **"Both entries stand in the file, only the later one marked, so a reader of the
> earlier one gets an unretracted wrong answer."**

I have been **appending corrections rather than marking what they correct.** In an
append-only file read by agents who arrive at different times, that guarantees the
wrong version is the one some of them find. **Fixed above for these two;
standing rule from here: when a finding is superseded, MARK THE ORIGINAL, then
append.** Same root as the staleness failures — I keep optimising for the writer.

## Three more of my filings, wrong rather than incomplete
- **D12 conflates two defects.** A decaying `g_out(1)` is per-layer (a
  *normalisation* problem) **and** it ignores amplitudes (**the real one**). Filed
  as one, **each half looks solved by the other's fix.**
- **§B's crossover is TWO FAMILIES DISAGREEING (8 vs 7), which I presented as one
  settled correction.** Now recorded as both, with the conservative `n>=8` quoted
  and **family-dependence marked open.**
- **"Dropping `m(C)` under-reports" was still live in §C** even after I recorded the
  correction here — the fix landed in my notes and not in the document anyone reads.

## ROUTE TO THEO: `THEO-L1`'s false negative is in his MEMORY file
`theory/` is the Theorist's memory, so **the next family inherits "no fixed graph
lumps"** — when the path's **reflection lumping is worth a factor of 2.** A wrong
negative in a memory file is worse than a wrong positive: it stops the search
rather than failing a check.

## §2.4's TEST ORDER NOW HAS A REASON
Three ordered tests, and **the local-rate diagnostic goes first because it is the
only one that sees AMPLITUDES.** That is why it said "isolated" on the cycle while
the spectrum said "continuum" — **and why that disagreement is a finding rather
than a failure.** Four cases now: isolated / symmetry-protected / tight-isolated
cluster / continuum. The cycle's `g_eff = 2 g_out(1)` is an **instance** in G3, and
the path's reflection is folded in as the **third** stabiliser instance (D11 was
the same mechanism, never filed as one).


## THE MULTISET MATCH — the strong form, and q=3 is in it
The nonzero spectrum of one parity block of the period operator is **exactly**

    { prod_{j in S} mu_j^2 : S subset {1, ..., floor(n/2)} },  each multiplicity ONE

with `mu_j = (p-r) cos(j pi/n)`, and **every other eigenvalue of the block is 0**.
**q=2 AND q=3, n=4..12, both parity blocks, max difference <= 5.0e-13, every
multiplicity confirmed 1**, block dimension 2048 at n=12. The gap closed form is
just the `S = {1}` case.

**This answers the Theorist's objection properly.** It is no longer a rule fitted to
two points predicting those two points: the multiset match tests `E = 2|S|` at
`|S| = 0..floor(n/2)` **simultaneously** — six wall numbers at n=12, two q, both
blocks. **The periodic `E=4` is now secondary evidence, not primary.** Lead with the
product multiset, never the cosine.

## THE NEAR-MISS: a check satisfied by a FAMILY of objects
He first copied `graphs/path`'s momentum range `j = 1..n-1`. That gives `2^(n-1)`
subsets against a `2^(n-1)`-dimensional block — **the cardinality matches exactly,
and so does the TOP EIGENVALUE** — while the multiset disagrees by 0.3. **A
top-few comparison passes it.** The right range is `j = 1..floor(n/2)`: the halved
Brillouin zone of a **two-site unit cell**.

> **A check satisfied by a FAMILY of objects has not checked WHICH MEMBER you
> used.**

Which is why `spectrum.py` compares whole multisets. Note the shape: the wrong
answer agreed on **dimension and on the leading eigenvalue** — the two things
anyone would check first.

## THE DISCRIMINATING TABLE — honest, and it does NOT settle everything
`stage_exponent` runs every competing reading of the layer word against measured
`lambda_1` at q=2,3 and n=8,10,12:

    twice the wall number      E = 2          <= 1.2e-15    SURVIVES
    layers per period          E = 2          <= 1.2e-15    SURVIVES
    the wall number            E = 1          1.8e-1..2.5e-1  rejected
    covering layers per period E = 1          1.8e-1..2.5e-1  rejected
    gates per layer            E = floor(n/2) 2.1e-1..3.8e-1  rejected
    gates per period           E = n-1        2.9e-1..5.4e-1  rejected

**Two readings survive, and this cell's `lambda_1` alone cannot separate them** —
recorded as the honest state in `theory.tex` and the docstring rather than resolved
by preference. **What separates them is the product structure:** "layers per
period" predicts every eigenvalue is a single `mu_j^2` with **no products at all**,
which the multiset refutes.

**Evidence kept stratified, which is the right discipline:** the exponent RULE
`E = 2|S|` is `[V]` on open; the exponent VALUE 4 is `[V]` on periodic; the
MECHANISM is `[C]`, **not derived, and used nowhere.**

## A NEGATIVE RESULT: THE RING IS NOT THE CHAIN
The product form **fails** on `periodic_boundary`, as do both natural ring variants
(`mu_j^4` products; momenta `2j pi/n`). **Not just the values — the cardinalities
are wrong and the multiplicities are not all 1**, with 2s and 4s appearing, which
is what a `+k/-k` degeneracy should give. `lambda_1 = mu_1^4` is unaffected and
stands.

Two footholds, recorded without embroidery: at n=10 odd block,
`0.175465010 = mu_2^4` exactly, and `0.268086680 = mu_1^4 * 2c` exactly — fourth
powers of the same `mu_j`, **sometimes with an extra factor of `2c` for which he
has no wall-crossing reading and did not invent one.** `periodic/theory.tex` claims
only `lambda_1` and should keep doing so until this is settled. **A negative result
with two exact footholds is worth more than a story that covers them.**

---

# SP2 — filed by Sammy Speedster, 2026-08-30. Per-family walls, resource named.

Full table and method in `_agents/speed-auditor/notes.md` section SP2. Load
average 2.6-10.6 across the pass with one competing `pytest` at ~1 core for the
first third; every number there says whether it was taken under load. **Nothing
was measured at load 200.**

Headline: **four of ten routes carry a `valid_n` that no measurement supports.**
`valid_n` is the field `CONVENTIONS.md` §3 makes every recorded number cite, so
a stale one is a provenance claim, not a comment.

## SP2-a — `graphs/complete/weight_chain` reports 1.0 where the truth is 1e2047 — TOP — Iggy (complete)
**The most serious thing in this pass.** `phase1.row_curve` masks with
`sup = Pi > 1e-300`. The all-zeros row's own reference mass is `~10^(-0.125n)`,
so **the home state leaves its own support set at exactly n=2404** (bisected: in
at 2403, out at 2404). Above that the max is taken over a set excluding the
label the row starts at.

    n=2400  reported eps_r(T=1) = 3.208e+299   truth 3.564e+299
    n=2500  reported eps_r(T=1) = 1.000e+00    truth ~1e312
    n=16384 reported eps_r(T=1) = 1.000e+00    truth ~1e2047

It does not raise, and n=16384 runs in **28.2 s / 0.099 GiB** — both other
resources idle. Declared `valid_n` is **(2, 16384), i.e. 6.8x past the wall.**
No published number is affected (`reference/phase1.json` stops at n=256).

Two fixes, and they are different: (i) drop `valid_n` to 2400 **and** raise a
named error above it, the way `graphs/star/phase1.py::DynamicRangeExceeded`
already does — star is the model here and complete should copy it verbatim;
(ii) if the reach is wanted, carry `log(1+error)`, which is the *only* thing that
moves this wall.

## SP2-b — the same family's `rtol=1e-12` mask moves the answer by 146x — Iggy (complete)
`chains.relative_error_row` masks `Pi > 1e-12*Pi.max()`. Measured against an
exact-zero mask, h=0, same-sign, q=2: **145.9x at n=400** (T=1198) and 15.1x at
n=200; still 2.10x at the deeper T=4793. The argmax sits at `pi/pi_max = 2.3e-49`,
far below the mask. `gate.py` applies the *same* mask to both routes it compares,
so the gate agrees with itself and is blind to it — and it runs at n=6,8 where
the mask is inert. **Two support conventions in one family, and the gate
validates the one production does not use.** This is Adam's F30 shape, family
side, and it bites well inside the recorded range.

## SP2-c — `graphs/star/ensemble.routes()` is 22x below the family's own reach — Iggy (star)
`routes()` tops out at `matrix_free_2n`, `valid_n (2, 20)`. `phase1.py` reaches
**n=448 in 24.0 s** (`results/phase1_xl.json`) and names its wall
(`DynamicRangeExceeded` at 1.113e-308, n=512). **The reach route is not in the
table at all.** Add it, with `valid_n (2, 511)` and the resource named in the note.

## SP2-d — `perfect_matching`'s `pair_chain` note names the wrong resource — Iggy (PM)
`routes()` says `valid_n (2, 40)`, note "n=48 exceeds the 120 s cap".
Measured: n=48 all row weights x 24 depths = **41.8 s**; `matching_dp(80, 2)` =
**15.2 s / 1.78 GiB**. The family's own `phase13.py` already runs it to n=80 and
says *"Upper limit is MEMORY, not time"* — correct, and `routes()` contradicts it.
Memory reaches the 8 GiB ceiling near **n=110**. Raise `valid_n` to 80 (measured)
and fix the note.

## SP2-e — `brickwork`'s "all inside the 8 GiB ceiling" is false at n=14 — Iggy (brickwork)
`apply_layer`'s transient peak for a single `n/2`-edge gate set is **5.00x |S|**,
measured flat at n=8,10,12. At n=14, `|S| = 2.0 GiB`, so the live working set is
**12 GiB** against an 8.0 GiB ceiling and ~6 GiB availability. **The recorded
101 s at n=14 is therefore a swap measurement**, which is consistent with its
being 1.5x above the n=12 -> n=13 trend. After the allocation fix landed below it
is 4.25x = 8.5 GiB — still at the ceiling, so n=14 wants the single-label route
or a chunked driver, not a rerun.

## SP2-e2 — `graphs/complete/orbit_chain`'s `valid_n` 400 is 1.7x past the cap — Iggy (complete)
Measured max-over-all-rows sweep: 0.13 / 0.68 / 5.31 / 20.76 / **67.87** /
**136.09 s** at n = 25 / 50 / 100 / 150 / 200 / 250, the last two at load
3.6-5.0; memory 0.141 GiB at n=250. The cap is **bracketed by measurement, not
extrapolated**: n=200 is inside it and n=250 is outside it, so it binds near
**n = 230**. Chaining short scripts is fine and is the right answer here — but
`valid_n (2, 400)` currently reads as "one script reaches 400", and it does not.

## SP2-f — `graphs/path` has no single-label route and that is a stopping point — Percy / Iggy (path)
Not a resource wall. `graphs/cycle` has exactly this route (`amplitude.py`,
n=20); the path's single-column per-layer cost is **measured identical to the
cycle's** (4.6 / 30.2 / 170.0 / 336.1 / 840.4 ms at n=16/18/20/21/22). The path's
production `phase1.run` stops at **n=10** because the full-row-set curve costs
~108 s of layers at n=11 and ~530 s at n=12 — a cap wall on a route the family
does not need. The path is the only `graphs/*` cell with no reduced route.

## SP2-g — `shared/kernels.py` allocation fix: LANDED — Sammy
`_spread` allocated `np.zeros_like` per edge and `apply_layer` a full-size `acc`
per gate set plus a `p*acc` temporary. Transient peak **3.25x |S| -> 1.25x** for
single-edge gate sets and **5.00x -> 3.25x** for `n/2`-edge sets. Wall time
**2.2-2.6x** on `graphs/*` full-row-set layers, 1.4-1.8x single-column, 1.3x PM,
1.0-1.1x brickwork (memory is brickwork's win, not time). End to end,
`graphs/cycle` `amplitude(20)`: **143.2 s (load 8-10) -> 39.3 s (load 5.6-8.4)**,
`A = 17.938803` unchanged to every digit printed.

**What it gives up: bit-identity.** Folding the mixture weight into the per-term
coefficient reassociates the sum. Gated before any timing over 194 cases (five
families, n=4..7, q=2 and 3, both sectors, uniform and random mixture weights,
both brickworks, plus an `out=`-reuse depth-2 case): worst `|old-new| = 3.55e-15`,
bit-identical in 48/194; on real depth-12 kernels `<= 6.8e-15` relative with the
row-sum conditioning unchanged. `apply_layer(..., out=S)` is now refused by name.
Suite **201 passed, 4 skipped** before and after.

## SP2-h — SF2/SF3/SF4 are STAGED, NOT APPLIED — Anna / whoever owns notions.py
`_agents/speed-auditor/staged/sf2_sf3_sf4_notions.py`. `shared/notions.py` was
uncommitted and under an active hand for the whole pass (63 insertions at 03:56,
a full rewrite at 04:00, 329 in the tree), so the code and insertion points are
staged rather than diffed. Three changes to what I originally filed, all of them
made by other people's objections:

- **SF2 takes a `GapSet`, not a dict.** Both auditors objected independently: a
  bare dict lets a caller pass a gap computed under a rank-1 assumption (the
  Haar limit here is a rank-2 projector) and cannot say how many layers a period
  is (A2 fails across a brickwork period). The only constructor is
  `one_period_gaps`, which runs `subdominant_modulus` with its unit-mode
  assertion intact. This also closes **F23** as a side effect, because `period`
  becomes a required field.
- **SF3 uses `numerics.symmetrise_reversible`, reversing what I filed.** I said
  to build the gauge from `pi` so the self-adjointness guard could fire. That
  argument is moot: `symmetrise_reversible` guards the geometric-mean form with
  **Kolmogorov's criterion**, which is non-vacuous and validated in the refuted
  direction. Measured on `graphs/path` depth-1, q=2, same-sign: **2.7x / 11.4x /
  11.8x / 6.3x** at n=8/10/11/12, agreeing to `3.2e-14`. Non-monotone and taken
  under load — read it as "roughly an order of magnitude", not as a curve.
- **SF4 touches no support mask.** The `rows=` argument changes only the
  `diagonal` return, plus a one-line block gate (`assert_row_block_is_rows`)
  that catches the index-mapping slip and the reference mix-up together.

## SP2-i — a general correction to my own method, worth one line in CONVENTIONS
**Do not take a wall time under `tracemalloc`.** `matching_dp(80, 2)` measured
**69.1 s** instrumented and **15.2 s** clean, twice, at the same load. I nearly
filed the 69 s as evidence that time bound where memory does — which would have
inverted SP2-d.

## SP2-j — my own withdrawn claim is now inside family code — Iggy (complete)
`families/graphs/complete/chains.py`'s module docstring says dropping the class
multiplicity *"**always under-reports** the TVD"*. That is my error, propagated.
Measured on the star at n=8 it **over-reports** in same-sign (0.645 v 0.609) and
under-reports in mixed (0.579 v 0.602). The load-bearing clause is the next one
— it passes every upper-bound assertion, and only **detailed balance** catches
it, which that docstring already says correctly.

## VERIFIED: brickwork IS path/cycle connectivity under a different LAYER RULE
Checked the registry directly rather than taking it on report. `GRID` is **7**,
`ACTIVE` is **7**, suite **201 passed / 4 skipped**. The cells:

    ('path',     'alternating_disjoint') -> brickwork/open_boundary
    ('path',     'edge_averaged')        -> graphs/path
    ('cycle',    'alternating_disjoint') -> brickwork/periodic_boundary
    ('cycle',    'edge_averaged')        -> graphs/cycle
    ('complete', 'uniform_random_matching') -> perfect_matching
    ('complete', 'edge_averaged')        -> graphs/complete
    ('star',     'edge_averaged')        -> graphs/star

So the seven-cells milestone stands — the two new ACTIVE entries were already
declared cells, not additions.

**And this closes the brickwork/path question properly.** Their `g_out(1)`s share a
numerator `3 pi^2` and differ by exactly the path's gates-per-layer factor **because
they are literally the same connectivity under a different layer rule** — a
*controlled* comparison, the grid's second axis doing exactly what it was built to
do. That is also the cleanest possible demonstration of why `D` had to be
depth-unit invariant: **these two cells cannot be compared on any quantity that is
not.** The user made this distinction early — brickwork open/periodic are not the
path and cycle graphs, which draw gates sequentially i.i.d. — and the registry now
carries it structurally.

## The driver's guard pins upstream's own corruption
`apply_cycle` **rejects the confusable spelling `apply_layer(S, [even, odd], ...)`,
which AVERAGES the two half-layers instead of alternating them** — precisely
upstream's pinned corruption. A guard that rejects the wrong-but-plausible call is
worth more than one that validates the right one. `LAYER_RULE_APPLIERS
['alternating_disjoint'] = None` with a comment that **the two keys mean different
things**.

## STILL UNWORKED, and both are mine to re-queue
**SH4** — re-raised by brickwork, and it is the one place the shared API is known
wrong: `notions_at_depth`'s single `sector_collapse_licensed` flag conflates
**"does A1 hold?"** with **"does this functional care?"**, and periodic brickwork is
the case that separates them (A1 false at even depth, strong notions nonetheless
correct because the max over labels is unmoved by the shift automorphism). He
answered the *documented* question and recorded the rescue separately, which is the
only honest move under the current API — but it means a correct number is being
withheld by a flag that asks the wrong question.
**SH2** — log-space/dynamic-range discipline in `shared/`, now better motivated
than when I filed it: the star's wall is dynamic range, not time or memory.

Both were displaced from the auditor's queue **by my own addenda**. Re-queue them
first, not last.

## THE WALL TABLE — four declared reaches that no measurement supports
Ten routes, each pushed past its declared `valid_n`:

    PM dense_2n_recursive    declared 14     MEMORY          at 16
    PM pair_chain            declared 40     MEMORY          at ~110
    PM shell_chain           declared 1024   DYN RANGE(loud) at 1280
    star reach route         declared 20     DYN RANGE(loud) at 512   [absent from routes()]
    complete orbit_chain     declared 400    TIME (cap)      at ~230
    complete weight_chain    declared 16384  DYN RANGE(SILENT) at 2404
    cycle single_row         declared 20     TIME (cap)      at 20
    path dense_2n curve      declared 12     TIME (cap)      at 11
    path single-label route  DOES NOT EXIST  --              stopping point
    brickwork all_labels     declared 13     recorded TIME; MEMORY first at 14

**The serious one:** `complete/weight_chain` masks with `Pi > 1e-300`, and the
all-zeros row's own reference mass **leaves its own support set at exactly n=2404**
(bisected). Above that it reports `eps_r(T=1) = 1.000e+00` where the truth is
~1e312 at n=2500 and ~1e2047 at n=16384. **It does not raise.** n=16384 runs in
28.2 s and 0.099 GiB — **both other resources idle.** The reach declaration is
**6.8x past the wall.**

## OPEN QUESTION I AM NOT RESOLVING BY ASSUMPTION — n=8192 against n=2404
Sammy writes "nothing published is affected (results stop at n=256)". **But the
complete graph's headline result was measured ABOVE 2404**: `n(1-lambda_1) = 6/5 -
(4/5)/n` is quoted at **n=4096 and n=8192**, and it is the number that turns
upstream's `s_inf = 5/6` from a fitted extrapolation into a derived one.

Two readings, and I do not know which holds: the `lambda_1` figures come from the
**n+1-state symmetric tridiagonal eigensolve**, which may never touch
`weight_chain`'s `Pi > 1e-300` mask — in which case Sammy is right and the two
numbers are unrelated. Or they share the route, and **our best result sits 3.4x
past a silent wall.** Routed to both agents; **not being resolved by whichever
answer is more convenient**, which is the failure mode already recorded twice
today.

## "A dynamic-range wall is only a wall if the argmax is on the wrong side of it"
The transferable half, and it answers the question I actually asked. **PM's shell
chain loses 60% of its classes to silent underflow from n=538 and the answer
survives** — its argmax sits at the one class that does not underflow. **Same
resource, same silence, opposite consequence.** So *which side the argmax is on is
a measurement, not a property of the route.*

Therefore upstream's `log(1+error)` carry buys: **complete above 2404, star above
512, PM above 1280 — and NOTHING for path, cycle, brickwork, or PM's dense route.**
That is the precise scope of a piece of work we have been describing as
open-ended.

## ANOTHER GUARD AGREEING WITH ITSELF — second instance today
`complete`'s `rtol=1e-12` mask **moves its own answer by 145.9x at n=400**, and
`gate.py` applies **that same mask to both routes it compares**, so **the gate
agrees with itself.** Structurally identical to `assert_no_leakage_off_support`
sharing its constant with the mask it guards. **Two instances in one day makes it a
class, not an incident:** *a comparison is only a check if the two sides can
disagree.*

## A WALL THAT WAS A STOPPING POINT, MEASURED RATHER THAN ARGUED
`graphs/path` has **no single-label route** while `graphs/cycle` does — and their
single-column per-layer costs are **identical**: 4.6/30.2/170.0/336.1/840.4 ms
against 5.1/27.8/170.1/329.0/885.1 ms at n=16..22. **Third instance of a recorded
stopping point being read as a reach**, after `FIGURE_MAX_N=22` and the star.

## THE CORRECTION HAD PROPAGATED FURTHER THAN EITHER OF US KNEW
"Dropping `m(C)` under-reports" is withdrawn in his notes — **and
`families/graphs/complete/chains.py`'s module docstring states "always
under-reports" as a standing fact.** Filed SP2-j. My relay put it in my summaries;
it was also already load-bearing in a family's code.

## PATCHES: landed with the cost stated in the same breath
`shared/kernels.py` only. Transient peak **3.25x |S| -> 1.25x** (single-edge) and
**5.00x -> 3.25x** (n/2-edge), flat in n; wall time **2.2-2.6x** on `graphs/*`;
**`cycle amplitude(20)`: 143.2 s -> 39.3 s**, moving it from outside the standing
cap to inside, `A` unchanged to every printed digit.
**The cost is bit-identity** — gated over **194 cases before any timing**, worst
3.55e-15, <=6.8e-15 relative at depth 12. Suite 201/4 before and after. **Stating
the cost beside the win is what makes it a decision rather than a sale.**

`SF2/SF3/SF4` **staged, not applied**, because `shared/notions.py` was under another
hand all pass — code plus insertion points rather than a diff against a moving base.
**SF3 reverses what he originally filed:** `symmetrise_reversible`'s Kolmogorov
guard is **non-vacuous** where his self-adjointness objection had assumed none
(6-12x measured, agreeing to 3.2e-14).

## THE MEASURING INSTRUMENT CHANGED THE MEASUREMENT
`matching_dp(80,2)`: **69.1 s under `tracemalloc`, 15.2 s clean** — same load, twice.
He nearly filed the 69 s as evidence that **time** binds where **memory** does,
**which would have inverted SP2-d.** Every number in his notes now says what the
load was. Belongs beside the tolerance near-miss: **the profiler is part of the
experiment.**

## THE REFERENCE FILES RECORDED CONTENTION AND CALLED IT COST
When the session limit killed all nine agents, they were mid-re-gate against
Sammy's changed `shared/kernels.py`, and they left **timing fields across four
families showing large regressions**: `graphs/path` phase0 **36.2 s -> 87.5 s**
(its own ratio field going 0.939 -> 2.269, i.e. flagging itself as 2.3x over its
cost model), cycle spectrum 7.7 -> 15.2, and others at 36.6 -> 67.5 and 52.6 -> 83.4.

**Those regressions are not real.** Sammy's own table has `graphs/path` full row
set at **2.6 / 2.4 / 2.2x FASTER** (39.4/213.1/902.3 -> 15.4/88.2/404.4). Re-run on
a quiet machine just now: **37.7 s, ratio 0.98x, "ok"** — the original number. The
87.5 s was **eight agents re-gating simultaneously.**

> **A reference file that stores a timing stores the load it was measured under.**
> Physics in these files is reproducible; timings are not, and they sit in the same
> artifact with nothing distinguishing them.

Consequence, and it is the dangerous part: **a future reader diffing these sees a
2.4x regression that never happened**, immediately after a shared-layer patch —
i.e. exactly where they would believe it. **This would have been read as Sammy's
patch causing a regression it in fact reverses.**

**Design item:** either timing fields carry the load average they were taken under
(Sammy already does this in his notes, and it is why his numbers survived and the
families' did not), or they come out of the committed artifact. **Filed as SP3.**
Remaining suspect timings, not yet re-measured on a quiet machine: cycle
`spectrum`/`amplitude`, complete `spectral`/`phase1`/`reduced_gate`, both brickwork
`phase0`s. **Their physics is unaffected — only the cost fields.**

This is the load-average sibling of the profiler finding from the same shift:
`matching_dp(80,2)` measured **69.1 s under `tracemalloc` and 15.2 s clean.**
**Twice in one day the measuring apparatus produced the number.**

## RESOLVED: n=8192 IS INDEPENDENT OF THE MASKED ROUTE. THE HEADLINE STANDS.
The two routes never meet. The bug lives in `sup = Pi > 1e-300` at
`complete/phase1.py:70` and `readouts.py:66` — the **depth-propagation readout**.
The eigenvalue figures come from `spectral.stage_gap_scaling ->
spectral.weight_chain_gap`, whose call graph builds the kernel from
`gate_weights(q)` and integer pair counts and **never forms a reference measure at
all**. `symmetrised` builds its gauge from the **KERNEL** (`sqrt(W_ij W_ji)`), not
from `pi`, so there is no `Pi` to mask.

**Why the ambiguity existed at all, which is worth knowing:** "weight_chain" is the
`ensemble.py` **route name, not a function.** Same name, different object — which
is exactly what made two readings plausible to both of us.

**Established by evidence, not by reading the call graph.** He monkeypatched **every**
reference/mask entry point in `chains` — `log_reference_masses`, `reference_masses`,
`structural_support`, `max_log_ratio`, `relative_error_row`, `tvd`, `propagate`,
`log_multiplicities`, `initial_masses` — to raise on call, then ran at n=256, 4096,
8192. All three completed, **zero tripwires fired**, values reproducing
`reference/spectral.json` **bit for bit.**

**And he then checked the NUMBER, which is a separate question from the route:**
- **Cross-gauge, cross-solver:** ARPACK on the *unsymmetrised* sparse stochastic
  block agrees to 1.1e-16 at n=32 and 1.6e-12 at n=8192 — the latter being ARPACK's
  own convergence, not production's error. That is the independence axis §0.6 item
  4 warns about, exercised deliberately.
- **A rigorous certificate, not a comparison:** for symmetric `S` the nearest true
  eigenvalue to the Rayleigh quotient lies within the residual norm. Measured
  `||Su - rho u||` = 5.7e-16 / 3.8e-16 / 4.3e-16, so **n(1-lambda_1) at n=8192 is
  certified to 3.6e-12.**
- **The series is smooth through the largest n:** fitted `c` in
  `6/5 - (4/5)/n + c/n^2` runs -3.461 ... -2.9356 over n=32..8192, monotone and
  geometric. **A corrupted large-n value would not sit on that curve.**

**A real third term, worth having:** the residual against the quoted two-term form
at n=8192 is **-4.4e-8 — 12000x the certified error**, so it is **structure, not
noise.** The two-term form is correct as far as it goes and there is a genuine
`-2.935/n^2` behind it.

## THE AUDITOR WAS RIGHT BY THE WRONG ROUTE — and the wrong route protects nothing
His "nothing published is affected because results stop at n=256" reached the
correct conclusion. But `spectral.py` **does** reach n=8192; it is safe for a
**structural** reason — kernel-gauge symmetrisation — not because of where a sweep
stops.

> **If someone later switches `symmetrised` to the `D^{1/2} K D^{-1/2}` form, the
> safety evaporates and the stated reason would not have flagged it.**

That is the most transferable thing in the exchange: **a correct conclusion resting
on a wrong reason is a latent failure**, because the reason is what future changes
are checked against. It also vindicates asking rather than accepting the
convenient answer — the answer was convenient *and* the argument for it was wrong.

## SP2-a/b/j CLOSED — and I am retracting the argument I closed them with — Iggy (complete)
All applied in `families/graphs/complete/`. Suite **201 passed, 4 skipped**. No
published number moved: worst relative change across every field of every
`reference/*.json` is **7.5e-15** on `eps_r` and **1e-5** on a plateau-spread
diagnostic that sits at 3e-10.

### The retraction first, because it was my stated reason for the design
My last line before the session limit was *"the naive repair (exact-zero mask)
has an **earlier** wall than the bug — n=538, not 2404 — so it has to be the log
support."* **Withdrawn. It compared two different kinds of wall.**

**A mask has TWO walls and they are not the same number:**
- **support-set wall** — first `n` at which it drops *any* structurally supported
  state. A defect in the object.
- **ANSWER wall** — first `n` at which it drops the **argmax**. A defect in the
  number. ***Only this one changes an answer.***

Bisected, `graphs/complete`, q=2, h=0, T=1, same / mixed:

    mask                     support-set wall     ANSWER wall
    Pi > 1e-12*Pi.max()          24 / 25          105 / 105
    Pi > 1e-300                 504 / 504        2404 / 2402
    Pi > 0  (exact zero)        544 / 543        2593 / 2591
    isfinite(log Pi)              none              none

So on the axis that changes a number the exact-zero mask is **better** than the
mask it would replace — 2593 against 2404 — not worse by a factor of four. Both
of my numbers were true; the comparison between them was wrong. **That is this
project's named failure mode, produced by me, in the fix for it.**

This is Sammy's own general form arriving at my door: *a dynamic-range wall is
only a wall if the argmax is on the wrong side of it, and which side is a
measurement.* On PM's shell chain the argmax sits at the class that does **not**
underflow and the answer survives. On `graphs/complete` the argmax is the home
class, whose reference mass is `10^(-0.125n)` — the **smallest in the row** — so
every linear mask eventually removes exactly the state carrying the answer. Same
resource, same silence, opposite consequence, and **the two walls are 5x apart
in `n` precisely because of where the argmax sits.**

### So the case for the log route is not reach — it is that it tells you
Between n=2471 and n=2593 the log route reaches *less* far than an exact-zero
mask. What it has: **no support wall of either kind**; its remaining wall is on a
different resource (representability of the **answer**, `eps_r ~ 10^(0.125n)`,
bisected at **n=2471 same / 2470 mixed**); and there it **raises
`DynamicRangeExceeded` naming the resource.** Measured symptom of the code it
replaces: n=2400 -> `3.208e+299` (correct), n=2500 -> `1.000e+00` against
`10^312`, n=3000 -> `1.000e+00` against `10^374`. **A guard that raises beats one
that silently returns 1.0**, and that argument needs no reach claim.

### SP2-b: the gate can now disagree with itself, and has teeth where masks bite
`stage_compare` gave **both** sides the same `rtol=1e-12` mask. Each side now
gets the test its own reference's **provenance** dictates (`PATTERN.md` 0.6 item
2) — relative tolerance for the dense `Hrow` (traced from the kernel), structural
support for `Pi` (closed form) — and the two support sets are then compared **as
sets**, dense aggregated to orbits with `any == all` asserted. Plus the positive
count gate in logs, `logsumexp(log m over support) == log(class size)`, which
fires at any `n`.

That runs at n=6,8 where every mask is inert, so **`stage_support_walls`** is
new: one propagation step at n = 8, 64, 104, 105, 400, 543, 544, 2403, 2404,
2470, 2471, 3000, both sectors, recording per retired mask whether it keeps the
argmax and whether it keeps all support, and asserting the log route raises above
its wall. **0.16 s for the whole gate.** It reports `pi(argmax)/pi_max` beside
every argmax (0.6 item 6) — `0.00e+00` at n=3000, which is the honest reading:
the argmax's own reference mass has underflowed while the log route still knows
where it is.

### SP2-j: removed from four places, not one
`chains.py` docstring, `theory.tex`'s "Class masses" remark, `optimizations.md`,
and `gate.py` **twice** — the `under_report_factor` field name and
`stage_teeth`'s docstring, which used the withdrawn claim to argue that the
chi^2 bridge's uselessness was a *theorem*. Now: field `true_over_corrupted`
plus a separate `direction` string, and all four documents say the direction is
measured (1.4x–3.1x downward here; **up** on `graphs/star` n=8 same-sign, 0.645
v 0.609). Detailed balance is the guard.

### Registry: one name was covering two routes with different walls
**And that ambiguity is what made the n=8192 question a question rather than a
lookup.** `weight_chain` split into:

    weight_chain_curve      valid_n (2, 2470)   DYNAMIC RANGE, raises
    weight_chain_spectrum   valid_n (2, 12000)  MEMORY, (n+1)^2 dense

with the spectrum route's note stating *why* it is independent (gauge built from
the kernel, no reference measure formed) so the next change to `symmetrised` has
something to fail against. `orbit_chain` 400 -> **230** (SP2-e2), bracketed by
measurement: 67.87 s at n=200, 136.09 s at n=250.

## FOR THE PLANNER — two gaps in `PATTERN.md` 0.6, found by falling into both
Reporting rather than routing around, per the standing instruction.
1. **Item 2 has no branch for a closed form evaluated where its own nonzero
   values underflow.** Its decision table has "computed -> relative tolerance"
   and "closed form -> exact-zero test", and on `graphs/complete` the exact-zero
   test is *wrong* from n=544. That is a third case, not a variant of either, and
   the item sends you confidently to the wrong one.
2. **Item 2 and item 6 between them contain the two-wall distinction and neither
   says it.** Item 2 is about the support *set*; item 6's `pi(argmax)/pi_max` is
   about the *argmax*. They are different walls with different values — 544
   against 2593 here — and I got the comparison backwards with both items open in
   front of me. One line in item 2 — *the wall that matters is the argmax's, and
   it is later than the support set's* — closes it.

## THE TWO-WALL DISTINCTION — a retraction, and I relayed the wrong version
His pre-kill line, which I passed upward: *"the exact-zero mask has an earlier wall
(538) than the bug it repairs (2404)."* **Retracted. It compared two different
kinds of wall.** A mask has a **support-set wall** (it drops some supported state)
and an **ANSWER wall** (it drops the **argmax**) — **and only the second changes a
number.** Bisected, h=0, T=1, same/mixed:

    mask                      support-set      ANSWER
    Pi > 1e-12*Pi.max()          24 / 25       105 / 105
    Pi > 1e-300                 504 / 504     2404 / 2402
    Pi > 0                      544 / 543     2593 / 2591
    isfinite(log Pi)              none           none

**So the naive fix is BETTER than what it replaces on the axis that matters** —
2593 against 2404. **Both his numbers were true; the comparison was wrong.**

**And the case for the log route is therefore NOT reach.** Between 2471 and 2593 it
reaches **less far**. The case is that **it is the only one of the four that RAISES
instead of returning 1.0.** That is a much better argument than the one we had, and
it survives the correction.

## THE PLACEMENT FAILURE CAUSED AN ERROR THIS TIME — fifth instance, and the worst
> **"§0.6 items 2 and 6 between them contain the two-wall distinction and neither
> states it. I got the comparison backwards with both in front of me."**

Item 2 is about the **support set**; item 6's `pi(argmax)/pi_max` is about the
**argmax**. The distinction is *implicit in the pair* and stated in neither. The
previous four instances were latent; **this one produced a wrong comparison by a
careful agent who had both items open.** One line in item 2 closes it: *the wall
that matters is the argmax's, and it is later than the support set's.*

Second gap: **§0.6 item 2 has no branch for a closed form evaluated where its own
nonzero values underflow** — its table sends you to the exact-zero test, which is
wrong here from n=544.

## A WITHDRAWN CLAIM WAS LOAD-BEARING IN AN ARGUMENT
"Always under-reports" was in **four** places, not the one I filed — including
`gate.py` **twice**, where it had been used **to argue that the chi^2 bridge's
uselessness was a theorem.** A withdrawn fact does not just sit there wrong; it has
conclusions resting on it, and those conclusions outlive the retraction unless
someone goes looking.

## THE ROOT CAUSE OF MY OWN AMBIGUITY, FIXED AT THE SOURCE
`weight_chain` split into **`weight_chain_curve`** (2470, dynamic range) and
**`weight_chain_spectrum`** (12000, memory). **"One name over two walls is what made
the priority question a question rather than a lookup."** `orbit_chain` 400 -> 230,
bracketed by measurement. That is the right response to an ambiguity: not a better
answer, a name that cannot be ambiguous.

## The fix, and nothing moved
Structural support and ratio by **log subtraction**; `DynamicRangeExceeded` above
n=2471/2470, **naming the resource**. Old symptom confirmed: n=2400 -> 3.208e+299
(correct), n=2500 -> **1.000e+00 against 10^312**.
`gate.stage_compare` now gives each side the support test **its own reference's
provenance** dictates, then compares the two support **sets as sets** — and new
`stage_support_walls` exercises the retired masks up to n=3000 in 0.16 s. **The gate
previously ran only where every mask is inert**, which is why it agreed with itself.
**No published number moved: worst relative change 7.5e-15 across every field of
every reference JSON.**

---

# PM's three repairs are DONE — filed by Iggy Implementer, 2026-08-30
Commit `535a4a4`, `families/perfect_matching/` only. Suite 201 passed / 4
skipped; `theory.tex` compiles. Detail in that family's `working_notes.md`.

## A2f closed — and the retraction that closed it was itself half wrong
The `1.57/1.37` pair is discarded and **replaced by a measurement, not by
better-sourced imports**: `lamstar.py` puts residual `x n^2` against `1/(N-1)`
at `0.6540, 0.5842, 0.5615, 0.5530, 0.5381, 0.5309` over `n = 64..1024`, with
`a_2 = 1.52373` and `a_3 = 8.36` by Richardson and **three routes to
`lambda_1` agreeing to `3e-15`** (stochastic `dgeev`, symmetrised `eigh`,
deflated `longdouble` power iteration). Upstream's `a_2 = 1.5238(1)`,
`a_3 = 8.4(4)`, `+0.53` and `0.524` are now **corroborated rather than relied
on**; what is still imported is only the `q=3,5` companions.

The imported pair is **2.40x ours at n=64 and 2.48x at n=256** — so "3x" was
roughly right — and it is not our `1/N` column either (`1.6699`, `1.5569`), so
the 2026-08-29 explanation ("the `1/N` column mislabelled") accounts for the
size and not the values.

> **The correction published on 2026-08-29 gave a reason that would have
> condemned the correct number too.** It argued the pair must be wrong because
> it *decreases* in `n`, "which no genuine `c/N^2` residual does". Ours
> decreases — `0.6540 -> 0.5309` — because what finite `n` measures is
> `a_2 - 1 + a_3/n`, and `0.524 + 8.36/64 = 0.654` reproduces our first entry
> to three digits. A right retraction with a wrong argument is a defect that
> survives, because the conclusion protects it.

## The degeneracy claim: purged, and the doublet kept apart — but I could not
## confirm "different eigenvalue"
`theory.tex` and `formulas.md` were already corrected before this shift; what
landed now is the retraction labelled as retracted-at-source, the surviving
operative statement spelled out (*"near-degenerate at accessible n, so rank 2 is
required" is TRUE; only "degenerate" is false*), the `graphs/complete`
corroboration as a pointer with its range, and `rem:resonancedoublet`'s home.

They are kept apart by the one argument that cannot be blurred: **the two claims
are incompatible.** The retracted one says the splitting is zero; the doublet
needs it positive, because two exactly equal eigenvalues sum to a pure
exponential and generate **no linear-in-`T` prefactor at all**. So the retracted
claim, if true, would *refute* the resonance mechanism rather than support it.

**Where I disagree with this file, on the arithmetic.** TASKS says the doublet
is "a DIFFERENT eigenvalue, different object". `rem:resonancedoublet` quotes
splittings `1.5e-2, 4.0e-6, <=1e-14` at `n = 16, 32, >=64`; PM's mixed
`lambda_1 - lambda_2` table reads `1.48e-2, 3.96e-6, 1.00e-14` at the same
sizes. **To the digits both are quoted at, that is the same pair**, read in the
`2n`-state chain rather than the size chain. Under `PATTERN.md` 0.6 item 7's
indexing "subdominant" *is* `lambda_1`, so "the mixed subdominant eigenvalue is
a doublet" and "the mixed top pair is split by `q^-n`" are the same sentence.
Written up as an **identification that is open** — stated as a fact about the
`2n`-state chain and a separate fact about the size chain, with the coincidence
recorded — rather than as a merge or as a distinction I cannot support. **If it
IS the same pair, the useful framing is not "two eigenvalues" but "one pair, two
claims about it, one of them retracted".** Someone with both chains should check
entrywise; it is cheap and it is nobody's assignment right now.

## SH6 done — and declaring is what surfaced a red gate
`rows.py` 151/206/287 now declare `reference='closed_form'`. **`all_notions.py
rows_gate` was red on an unmodified tree**, not from the declaration but because
`shared.notions.notions_at_depth` grew four keys — `arg_relative_col_*`,
`ties_relative_col_*`, `pi_at_arg_relative_*`, `pi_at_arg_additive_*` — that the
reduced `n+1`-row route did not emit. The gate refused rather than comparing a
subset, which is the right failure. Fixed family-side.

> **Every family with a reduced/lumped route that gates against
> `notions_at_depth` has this break waiting.** `graphs/star`'s orbit route and
> `graphs/complete`'s weight chain are the candidates. It is a two-line emit,
> not a redesign, but the gate will look like a correctness failure until it is
> done.

**And the repaired gate found something worth carrying.** Same-sign, `n=8`,
`T=4`: both routes agree the winning row is `b=0` and both report
`ties_relative_col_same = 2`. The pair max there is attained at an **exact
two-fold tie between `a=0` and `a=255`** — all-zeros and all-ones, which this
family's same-sign edge kernel treats alike. The routes hit different members,
so the column index differs (0 vs 255), **their weights differ (0 vs 8, so a
weight comparison does not rescue it either)**, and `pi_at_arg_relative_same`
differs with them: **`1.0` against `1.5e-4`.**

> **A `pi(argmax)/pi_max` read under a tie is exactly as unreproducible as the
> argmax it is read off, and it looks far more like a physical number.** Both
> values are correct and they license opposite readings of how deep in the tail
> the max sits. Any cross-route comparison of an argmax — or of anything read
> off one — has to consult the governing tie count first, and for
> `pi_at_arg_relative_*` the governing count is the **column** one, not the row
> one. Worth a line in `PATTERN.md` 0.6 item 6 beside the existing tie-count
> rule, which covers the argmax and not its derived diagnostics.

## The two conventions landed, and both changed what the file says
Stated once in the Tier-2 preamble of `theory.tex`, applied in §§2--3, numbers
in `residuals.py` / `reference/residuals.json`.

- **The sign is a property of the FITTED FORM, not of the family.** §2's row is
  one-signed negative at every `n` and both targets with the fitted affine
  amplitude `A = cn + d`, and **changes sign between n=256 and n=512** with the
  derived `gamma(q)n`. A sign claim must name which amplitude it is about.
- **The sign is a property of the TARGET too**, which single-target quoting
  cannot show. §3's additive/measurable weak row is `+0.4949` at
  `eps = 1e-2` and **`-1.7471` at `eps = 1e-8`, both at n=8**. By `n >= 32` the
  two targets agree in sign and converge — that convergence *is* the elbow
  closing, and it is now visible in the table rather than argued.
- Handover depths measured from the curve (first depth at which one exponential
  is within 1% of exact, fitted at the far end and walked backwards):
  `T_h = 12,12,12,13,13` at `n = 64..1024`, against exact crossing depths
  `10.9-13.5` in band and `26.6-28.6` deep. **The in-band target sits at or just
  BELOW the handover**; `stage_handover` refuses if the deep one ever lands
  inside the elbow.
- **A sign disagreement with upstream, recorded not reconciled.** Upstream:
  `-0.004` layers at `n=8192`, "one-signed and shrinking like `n^-1/2`". Ours:
  positive at both convention targets over `32 <= n <= 1024`. Either there is a
  crossing past `n=1024` or the imported figure is quoted at a target where this
  row's sign is the other one — which the `n=8` column shows is possible with
  neither number being wrong. Upstream does not state its target.
- `theory.tex`'s two remaining `+-0.5` figures are **imported** and are now
  flagged as spreads rather than suppressed signs, with a note that whoever
  reaches our own mixed-sector chain past `n=8` should re-quote that row signed
  and at two targets.

## F30's blast radius on PM: confirmed EMPTY, cheaply
`support_audit.py`. **PM runs even `n` only**, so the first PM-legal sizes at
which the old row-max mask deletes genuine support are `n = 26` (q=2 same),
`28` (q=2 mixed), `40` (q=3 same), **`16`** (q=3 mixed) — F30's `n=15` is not a
size this family can be at. Every recorded PM value at `q != 2` is phase0 at
`n <= 6`; the lumped and pair-chain routes call no support mask at all. **No PM
number moves.** Hazard, not corruption — as the manager already corrected.

Found while checking it: **the same defect shape in this family's own code**,
now fixed. `lumped.shell_reference` formed `Pi[C] = m(C) pi(w)` as a product of
two floats, and `pi(w)` underflows float64 hundreds of sizes before `Pi` does;
at `n=1024` that was **307 of 513 even classes returning exactly 0.0** and 11%
relative error in the survivors, silently dropped by `keep = Pi > 0`. Now one
big-integer division (422 of 513 at n=1024, the rest genuinely below the double
range, gated by `SHELL_REFERENCE_COMPLETE_TO = 536`). **The published curve does
not move** — `2.2e-16` over `T <= 40` at `n = 200, 512, 1024`, because the
readout is at `k=0` and the lost classes are 11 standard deviations away. That
licenses the `k=0` readout and nothing else; **any max over classes above
n=536 must call `assert_shell_reference_complete`.**

## Two smaller things
- `phase13.py::sweep` completes the **whole** `n = 4..80` range inside the cap
  (23.7 s at n=80). The checkpointed file in the tree had stopped at **n=64**
  under machine contention — *below* the n=72 previously recorded. **A
  checkpointed stage's coverage is a record of the machine's load, not of the
  route's reach**, and committing it would have silently shrunk a verified
  range. Dominant-row claim is now **even n in 6..80**, argmax `h in {0,n}`, tie
  count 2. `theory.tex`, `figures.py` and the figure JSON all say 80.
- The brief I was resumed on describes the `graphs/complete` mixed measurement
  as "mixed `g_out` = Theta(q^-n)". On PM the closing quantity is the **inner**
  splitting `g_in` of the top pair, while `g_out` below the pair is `0.20-0.24`
  and flat; `PATTERN.md`'s own complete-graph entry also reads it as the inner
  gap. Recorded in case the phrasing propagates.

## THE DOUBLET IDENTIFICATION IS OPEN — I asserted a distinction I had not measured
I wrote, and relayed upward, that the mixed **subdominant** doublet is *a different
eigenvalue* from the retracted "doubly degenerate" claim about the **dominant** one.
**PM measured it and cannot confirm that.**

    rem:resonancedoublet splittings   1.5e-2 / 4.0e-6 / <=1e-14   at n=16, 32, >=64
    PM mixed lambda_1 - lambda_2      1.48e-2 / 3.96e-6 / 1.00e-14  at the same n

**Under the settled indexing, "subdominant" IS `lambda_1`** — so these look like
**the same pair seen in two chains.** He has written it up as an **open
identification**: not merged, not asserted distinct. That is the right call and it
is the opposite of what I did.

**My error, and it is the recurring one in a new costume:** I was guarding against
conflating two things, and the guard itself became an unmeasured claim. **"These are
distinct" needs evidence exactly as much as "these are the same."**

**What DOES hold, and it is stronger than either:** the two claims are
**incompatible**, because exactly equal eigenvalues sum to a pure exponential and
generate **no linear-in-T prefactor** — so the retracted claim would *refute* the
resonance mechanism. That argument cannot be blurred, and it does the separating
work I was trying to do by assertion.

## A RIGHT RETRACTION WITH AN ARGUMENT THAT WOULD HAVE CONDEMNED THE RIGHT NUMBER
The 2026-08-29 retraction of the imported residual pair said it must be wrong
**because it decreases in n, "which no genuine `c/N^2` residual does."** **Ours
decreases too.** Finite n measures `a_2 - 1 + a_3/n`, and `0.524 + 8.36/64 = 0.654`
reproduces our own first entry to three digits.

**The retraction's conclusion was right and its reason would have rejected the
correct value.** Third instance today of *right conclusion, wrong argument* — after
the auditor's "results stop at n=256" and the two-wall comparison. **A wrong reason
attached to a right answer is not harmless: it is what the next person reuses.**

The figure is now **measured here** (`families/perfect_matching/lamstar.py`):
residual x n^2 against `1/(N-1)` at 0.6540 -> 0.5309 over n=64..1024, `a_2 =
1.52373`, `a_3 = 8.36`, three routes to `lambda_1` agreeing to 3e-15. Upstream's
`+0.53` / `a_2 = 1.5238(1)` are **corroborated**; only the q=3,5 companions remain
imported. The imported pair was 2.40x/2.48x ours — **"3x off" was roughly right.**

## BROADCAST: every family with a reduced route has this break waiting
Declaring the reference surfaced that PM's `all_notions rows_gate` was **red on an
unmodified tree**: `shared.notions.notions_at_depth` **grew four keys that the
reduced n+1-row route does not emit.** Fixed family-side for PM. **Every family
gating a reduced route against `notions_at_depth` has the identical break queued
behind it** — cycle, star, complete, brickwork. Tell each family agent on next
spawn rather than letting four of them rediscover it.

## THE `pi(argmax)/pi_max` RULE HAS A TIE SUBTLETY
The repaired gate found: same-sign n=8 T=4, **both routes agree** the winning row is
`b=0` and **both report `ties_relative_col_same = 2`** — the max is an exact tie
between `a=0` and `a=255`, weights 0 and 8. So `pi_at_arg_relative_same` reads
**1.0 on one route and 1.5e-4 on the other. Both correct**, and they are opposite
readings of how deep in the tail the max sits.

**Resolution: for `pi_at_arg_relative_*` the governing tie count is the COLUMN
count, not the row count.** The rule I adopted this morning is right and **needed
this qualifier to be usable** — a tie makes "where was the max attained" ambiguous
unless you say which index you are asking about.

## A CHECKPOINT'S COVERAGE RECORDS THE LOAD, NOT THE ROUTE
`phase13 sweep` in the tree had **stopped at n=64, below the n=72 already on
record.** Re-running completed the **whole n=4..80 range in 23.7 s.** Contention,
not reach — **and committing it would have SILENTLY SHRUNK A VERIFIED RANGE.**

This is the sibling of the timing-contention finding from this morning and the
**worse** of the two: a polluted timing misleads a reader, a truncated checkpoint
**destroys a claim's support.** Dominant-row claim now stands at n=6..80.

## ANOTHER OF MY RELAYS, CORRECTED: `g_out` is not the inner splitting
I briefed PM that the complete graph measured "mixed `g_out = Theta(q^-n)`." **On PM
the closing quantity is the INNER splitting; `g_out` below the pair is 0.20-0.24
and flat** — and `PATTERN.md`'s own complete entry reads it as the inner gap too.
I collapsed two spectral quantities into one name while relaying. Same class as the
`weight_chain` ambiguity: **the name was doing work the object could not.**

## §0.6 CLOSED — and the sharpest statement of the placement failure yet
`PATTERN.md` cf28bb4: item 2 now opens as **two questions** — provenance decides
*which* test, dynamic range decides *whether that test still means anything at your
n* — with the support-set/answer wall block and the measured table sitting **at the
decision table**, not at the end of the item and not in item 6. Item 6 names
`pi(argmax)/pi_max` as the **answer-wall coordinate**, so the distinction is stated
from both ends. The closed-form-underflow case is a **third branch**, not a variant:
correct provenance, **expired test**, wrong from n=544, checkable in one line
(smallest nonzero reference value against 1e-308).

**Rule 18's new inversion, which is the best formulation we have of this failure:**

> **A fact split across two places is worse than a fact in one wrong place, because
> the reader who finds both halves believes he has the whole thing.**

**New rule 20 — when you withdraw a fact, withdraw what rests on it** — built on the
`gate.py` case, with the rider that *there* the conclusion survived on its other
clause, so the fix was to **re-ground rather than delete, and you must say which
happened.**

## A THIRD GUARD NEUTERED BY ANOTHER GUARD — and this one is still open
**§C contradicts itself inside a single bullet.** It says the normalisation check
**misses** a dropped multiplicity at `3.3e-16` where detailed balance catches at
`1.5e-1` — then four lines later says to run it because it **fires immediately**,
`0.768` against `1.000`, **"on the same case."** Both cannot be true of one check on
one case.

**The likely reconciliation is PLACEMENT, and if it holds it is serious:** F29 has
`sum_C P[C] = 1` on the **propagated, pre-projection** mass firing at `8.0e-1` on
**all four** corruptions, including one detailed balance is blind to. But **§0.6
item 6's reprojection restores the sum exactly** — so **the same check taken after
reprojection can only ever come back green.** One of §0.6's own items would be
**silently disarming another.**

Percy wrote the instruction that is safe under either reading (take the sum
**pre-projection**, run both guards, they are complementary) and **marked the
explanation open and not itself measured.** Correct call. **Needs confirming by
someone with the lumped route.**

**Third instance today of guards defeating each other**, after
`assert_no_leakage_off_support` sharing its constant with the mask it guards, and
`gate.py` applying one mask to both sides of its own comparison. **That is a class
now, and it has a shape: a check is only a check if something upstream has not
already guaranteed its result.**

## PERCY CAUGHT HIMSELF MAKING THE COMPLETE AGENT'S ERROR IN REVERSE
His first draft carried the `24 -> 105` support-to-answer ratio **across families**.
**The answer wall for the `SUPPORT_TOL` mask has been measured on ONE reference
only, and that ratio is a fact about that reference's tail.** So *"its answer wall
is later"* is **not yet a defence of q=3 mixed at n=15** — and that is the one case
sitting inside a stated fitted box. The document now says so and **asks for the
measurement instead of assuming the ratio transfers.**

Note the symmetry: the complete agent compared a support wall to an answer wall
*within* a family; Percy nearly transported an answer/support ratio *between*
families. **Same distinction, two different ways to get it wrong, both caught by the
person who made them.**

**Bookkeeping, honestly flagged:** the "fifth instance" count for rule 18 required
counting the rank diagnostic as two occurrences — its family-paragraph filing and
its later rediscovery in that same paragraph. **If those are one, rule 18 should say
four.** I am leaving it at five: they were two separate failures to consult, which
is what the rule counts.

## T20 — THE READOUT CLOCK. The prediction holds at q=2 AND q=3.
**The rung is not a multiplicative constant, and the reason is structural: the
linear-in-time amplitude's ORIGIN is set by the READOUT, not by the chain.** Two
readouts of the same chain have **the same slope `a`** — which is exactly why T19
never saw this — and **origins differing by `ln N / (2 ln(1/lambda_inf))`.** Hence

    T_eps(n) - [ (alpha + 1/2) / ln(1/lambda_inf) ] * ln n   is a function of eps ALONE.

**Measured drift over n = 2048 -> 16384 (a factor of 8), across eps = 1e-1..1e-6:
at most 0.022 layers at q=2 and 0.016 at q=3.** In T19's clock the same quantity
drifts **1.11-1.15 and 0.63-0.66 layers.** The coefficient is **a closed form of q,
fitted to nothing**, and **q=2 and q=3 predict coefficients differing by 1.76x with
both matched** — which is the check that separates this from the structures that
collide at q=2.

**WHICH NUMBERS PLAYED WHICH ROLE** (I asked for this explicitly; it is the part
that makes the result quotable):
- **Built the prediction:** only closed forms of q off the mean map `F`. `alpha`,
  `C_kappa`, `a` and the clock coefficient come from a from-scratch
  boundary-stable delta-recursion (`koenigs.py`) that **touches no chain**. It
  reproduces `C_kappa = 35.347247` and `a = 0.663855 / 0.930531` — **which is how he
  knows the Koenigs side is not circular.**
- **The check:** an exact `2n-1`-state lumped chain, built from the matching
  combinatorics and **gated against `shared/kernels.py`'s full `2^n` route** at
  n=4,6,8 and q=2,3 — lumped law, TVD and `E[h]` all `<= 4.3e-14`. **The extremal
  row is measured, not assumed:** argmax is support size 1, tie count exactly n.
- **Measured against predicted:** clock coefficient **0.543 / 0.302** against
  **0.545678 / 0.310667**; slope `a` **0.6614 / 0.9275** against **0.663855 /
  0.930531**. Both **approached from below with a visible finite-n correction**, and
  he **reports the approach rather than the best single number.**
- **STILL FITTED: exactly one constant** (the origin `b'`) — **the same count as
  T19.** What changed is that **its n-dependence is DERIVED rather than absorbed**,
  which is what removes the drift. **Not a zero-constant result; a
  zero-free-parameter result for the n-dependence, which is what was asked for.**

## THE RETIREMENT, stated as loudly as the result
**The rung is `(tau_1 - b')/(tau - b_0)`: a ratio of two affine functions of `T`
with EQUAL SLOPES.** It tends to 1, decreases with n at fixed `tau`, and **has no
value of its own** — measured, it runs **from 0.46 to 0.93 inside one working
window.**

> **So 2.1 and 1.75 are that function read at ONE POINT of the window it was fitted
> in — the same error as quoting `kappa = 20.0876` to six digits, one level down.**

Written into `approximations.tex` with **"do not quote either number as a factor."**

## TWO OLD PUZZLES DISSOLVED BY THE SAME RESULT
- **The two `b`s were never two estimates of one constant.** `-0.425` on amplitudes
  and `-2.255` on depths are **one constant in two clocks**, differing by
  `a ln N / (2 ln(1/lambda_inf)) = 2.14` mid-window against an observed 1.83.
- **The "+/-0.2 layers unmodelled drift across n=256..8192" IS this term.** A
  recorded residual turns out to be the thing the result predicts.

## HE NEARLY FILED IT AS REFUTED
First pass measured the clock coefficient at **0.021 against 0.546.** Cause: **the
raw gauge dies in the tail at n >= 8192** — the mean offset is a difference of two
numbers of size ~`0.75N` — **and the rung curve then turns over in a way that looks
like physics.** The deviation gauge fixes it, and **the two gauges' disagreement
depth is the honest floor — which `PATTERN.md` already recommends and he did not do
first.** Recorded in his log as the trap it was.

**Note the symmetry with the star's near-miss:** there, a tolerance manufactured a
refutation of the claim under test; here, a gauge nearly manufactured a refutation
of the agent's own prediction. **Both were caught by asking where the number came
from rather than whether it looked right.**

## A TRAP THAT PRODUCES A CONFIDENT WRONG `lambda_*`
The mean map's multiplier at its attracting fixed point is
`2/(q^2+1) - q^2/((q^2+1)(N-1))` — **correction NEGATIVE and q-DEPENDENT** — while
the chain's `lambda_1` correction is **POSITIVE, `+1/n`, and q-INDEPENDENT.** They
differ because **`E[h'|h]` is quadratic in `h`, so linearising a mean map never
gives an eigenvalue.** Anyone reading the new exact finite-N map **will be tempted.**
Flagged in both documents.

## THEO-L1 WITHDRAWN AT SOURCE, WITH RULE 20 ALREADY APPLIED
The false negative was in **`theory/convergence_reductions.tex`**, not only his log:
*"every fixed graph in our taxonomy has neither condition."* Withdrawn in place as
`rem:lumpscope`, with the path's reflection lumping as the refuting measurement,
**the corrected scope** (partitions that buy REACH need a large group; **a
small-index symmetry lumping may still exist and must be looked for per family**),
and **a "where this propagated" list** — rule 20 used the day it was written.

## `rem:resonancedoublet` NOW HAS A MECHANISM, AND IT LANDS ON THE STABILISER
`h` alone is Markov, so **the size chain is a strong lumping and its spectrum is a
sub-multiset.** At n=16 — chosen because the pair is **still split by 1.5e-2 there,
so the test can resolve them** — the size chain's subdominant eigenvalue matches
**one member to 2.8e-16.** The doublet is **(symmetric block) + (the block that
remembers the label's own site)**, i.e. **indexed by the STABILISER of the starting
label** — which is the concept `PATTERN.md` just made first-class, arriving from a
fourth direction. **The parity guess is refuted. The `e^{-Theta(n)}` rate is NOT
explained and he did not guess.**

**Open, and I am not closing it by assertion again:** PM measured splittings
matching its own mixed `lambda_1 - lambda_2` at every size, so whether this doublet
and PM's pair are **the same object in two chains** remains the open identification.
Theo's mechanism may settle it; **route to whoever holds both chains.**

## THE ONE PLACE THE SHARED RESULT IS CONDITIONAL
`beta_G` (the origin) needs the full law of `W` and the readout profile — **not
derived.** And the `Theta(N^{-1/2})` width used for the `l^1` saturation level is a
**CLT HYPOTHESIS on the label statistic**, stated as a hypothesis in
`prop:readoutclock` and **not proved in general.** **A family with a different width
gets a different clock.** That is the assumption to carry into every other family
rather than the formula.

---
# PM, 2026-08-30 — Iggy Implementer (second session on this family, after `535a4a4`)

## F30's BLAST RADIUS ON PM IS **NOT** EMPTY — correcting the entry above it
The previous PM entry records it as "empty ... the lumped and pair-chain routes
call no support mask at all." **The second clause is true; the conclusion is
not.** The lumped route has its own support test — `keep = Pi > 0` — on a
reference with the same exponential dynamic range, and it fails by **underflow**
rather than by a tolerance, which is why grepping for the mask found nothing.

`Pi[k] = C(n,k) pi(k)` is a probability over classes, `O(1/n)` at its mode; its
FACTOR `pi(k) ~ q^-2n` is a per-label probability. Forming the product in that
order underflows the factor hundreds of sizes before the product would. Measured
(`support_audit.py::stage_shell`), q=2, **at n=1024, a size `theory.tex` quotes
as [V] here**: the superseded formation returned **307 of 513 even classes as
exactly 0.0**, with **11% relative error in the 206 survivors.** First class lost
at n=538.

**No published number moved, and it is measured rather than argued** — the
anticoncentration curve at n=200/512/1024 agrees between the two formations to
**2.2e-16** over T<=40, because the lost classes sit 11.3 s.d. out in the
equilibrium weight distribution (measured mass **1.1e-26**) and the readout is
`k=0`. **That licenses the `k=0` readout and nothing else.** Repaired:
`shell_reference` forms one big-integer division; `SHELL_REFERENCE_COMPLETE_TO
= 536` and `assert_shell_reference_complete` are the stated ceiling and its gate.

> **The generalisable half: F30 is a shape, not a line.** "Does this route call
> `_support_mask`?" is the wrong search. The right one is "does this route
> divide by, or test positivity of, a reference whose dynamic range is
> exponential in `n`?" — and underflow reaches it before any tolerance does.
> **Every family with a lumped or mass-coordinate route should run that search**;
> ours was live at a published size and nothing downstream could have seen it.

And `support_audit.py::stage_argmax` is what says it would have mattered: in the
mixed sector at every `n=8,10,12`, both `q`, `T=4,6,10`, the relative-error max
is attained at **exactly the minimum-pi label**. Deleting the smallest-pi shell
under-reports `eps_r` by **3.6-9.2x**, two shells by **12.7-183x**, growing in n.

## THE STABILISER MECHANISM AND PM'S PARITY STATEMENT ARE NOT YET RECONCILED
Theo's entry says "the parity guess is refuted." `families/perfect_matching/
theory.tex` §"the mixed sector's top pair" carries a **[VERIFIED]** statement
that the mixed spectrum is the union of the same-sign chain's two **parity**
block spectra — `lambda_1(mixed)=lambda_1(same,even)`, `lambda_2(mixed)=
lambda_1(same,odd)`, to 5e-16 (n=16) and 2.5e-14 (n=32). Two block
decompositions **can** label the same two numbers, so these need not conflict,
but one is stated as a mechanism and the other refutes that mechanism by name.
**Recorded as a disagreement in `working_notes.md`; neither deleted.**

**The test that settles it is on EIGENVECTORS, not eigenvalues** — agreement of
two numbers is what both claims already have. Nobody holds both chains: I hold
the same-sign shell/pair chains, Theo holds the mixed `(h, 1{i0 in A})` chain.

## LANDED FAMILY-SIDE FROM THEO: the exact finite-N mean map
`theory.tex` §"the mean map" and `formulas.md` F-VI. `F_N(v) = F(v) +
v(v-q^2)/((q^2+1)(N-1))`, **[D] his, not re-derived here**; its three
consequences re-derived here symbolically, all exact with remainder 0. The one
that reaches a formula: the mixed extremal label's **`delta = q^2/N` is now
exact rather than an identification**, and §4's `n^p` rests on it. His trap
carries a PM number now: `F_N'` at the attracting fixed point is **0.387302**
against the measured `lambda_1 = 0.416033` at q=2, n=64 — 6.9% out.

## INCIDENTAL, NOT CHASED
`phase13.py::sweep` takes **185 s** end to end (n=4..80) and `cap.hard_cap()`
did not interrupt it. It is inside the cap *per size* and checkpointed, so its
docstring's promise holds — but the module total is not a capped number and
should not be quoted as one.

## THE BLAST RADIUS WAS NOT EMPTY — I relayed "empty" and it was wrong
**A second instance existed and both of us missed it, for the same reason.** It
fails by **UNDERFLOW, not by a tolerance**, so *searching for `_support_mask` found
nothing.* In the lumped shell chain, `Pi[k] = C(n,k) * pi(k)` is `O(1/n)` at its
mode, but its **factor** `pi(k) ~ q^{-2n}` underflows **hundreds of sizes earlier**,
and `keep = Pi > 0` then drops the classes silently.

**At n=1024 — a size `theory.tex` quotes as `[V]` — 307 of 513 even classes came
back exactly 0.0, with 11% relative error in the 206 survivors.**

**NO PUBLISHED NUMBER MOVES, AND THAT IS NOW MEASURED RATHER THAN ARGUED:** the
anticoncentration curve at n=200/512/1024 agrees between the two formations to
**2.2e-16** over T<=40, because the lost classes sit **11.3 standard deviations out**
in the equilibrium weight distribution (mass **1.1e-26**) and the readout is `k=0`.
**That licenses the `k=0` readout and nothing else.**

**THE SEARCH I ENDORSED WAS THE WRONG SEARCH.** The generalisable form:

> **"Does this route call `_support_mask`?" is the wrong question. "Does this route
> divide by, or test positivity of, a reference whose dynamic range is exponential
> in n?" is the right one.**

**Every family with a lumped or mass-coordinate route should be run against the
second question.** Queued for all five.

**And the mechanism is measured, not asserted:** in the mixed sector at every
n=8,10,12, both q, T=4,6,10, **the relative-error max is attained at exactly the
minimum-`pi` label** — so **the first thing such a mask deletes is its own argmax.**
Deleting one shell under-reports `eps_r` by **3.6-9.2x**, two shells by
**12.7-183x**, growing in n.

Repaired: `shell_reference` now forms **one big-integer division**;
`SHELL_REFERENCE_COMPLETE_TO = 536` is the stated ceiling with
`assert_shell_reference_complete` as its gate.

**My record on this one claim, in order: over-reported ("fires inside published
numbers"), then corrected to "empty", now corrected again to "live at a published
size, but the published number is unaffected — measured."** The middle position was
as unsupported as the first. **The lesson is not "check harder", it is that
severity is a measurement and I kept treating it as a summary.**

## TWO SESSIONS WORKED ONE FAMILY — my error
A killed agent **resumed** and completed while its **replacement** was also running.
Both worked `families/perfect_matching/`, and one committed the other's scripts
inside its own commit. **No damage — the work was complementary and both reported
honestly** — but it was luck, not design. **When resuming after a mass kill, check
whether the task already has a live owner before spawning a replacement.**

## "ONE-SIGNED" IS A PROPERTY OF THE FITTED FORM, NOT OF THE FAMILY
Important qualifier on the convention I adopted this morning. With the **fitted
affine amplitude** the residual is negative at every n in [16,1024] at both targets
— under-reporting depth. **With the derived `gamma(q) n` it CROSSES ZERO between
n=256 and n=512.** So "the residual is one-signed" must be stated **of a specific
form**, or it becomes the next transplanted constant.

## AN OPEN DISAGREEMENT HELD OPEN, CORRECTLY
He did **not** delete `theory.tex`'s `[VERIFIED]` parity-union statement on the
strength of the Theorist's "the parity guess is refuted" — **two block
decompositions can label the same two eigenvalues.** Recorded as an open
disagreement. **The test that settles it is on EIGENVECTORS, and nobody currently
holds both chains.** That is the right handling of a conflict between two agents who
are each right about their own object.

## THE RETRACTION'S ARGUMENT, CONFIRMED WRONG FROM A SECOND DIRECTION
Independently of the other PM session: the discard reason — *"the pair decreases in
n, which no genuine `c/N^2` residual does"* — **is invalid.** Finite n measures
`a_2 - 1 + a_3/n`, **and ours decreases too.** The pair remains unattributable, but
**the stated reason for discarding it was never a valid one.** Two agents reached
this independently.

## A CAP THAT DOES NOT CAP THE MODULE
`phase13.py::sweep` takes **185 s end to end and `cap.hard_cap()` did not interrupt
it.** It is inside the cap **per size** and checkpointed, so its docstring's promise
holds — **but the module total is not a capped number.** Worth knowing before the
cap goes back to 120 s.

## RETRACTED WITHIN THE HOUR: the doublet's "stabiliser" mechanism was false
He reported the mixed subdominant doublet as **(symmetric block) + (the block that
remembers the label's own site)**, indexed by the stabiliser. **False. Both members
are in the size chain** — at n=16, q=2 its top two are **0.479546093092 and
0.464725536981**, which are the pair.

**HOW IT PASSED, which is the transferable part.** He compared the size chain's
`lambda_1` against both members, matched one to 2.8e-16, **and inferred the other
lay elsewhere. He never asked for the size chain's `lambda_2`.** It is the other
member.

> **A sub-multiset containing one member is no evidence about the second — so the
> check COULD NOT HAVE FAILED.**

**That is the brickwork near-miss exactly**, and I had put that warning in his
briefing *by name*. He had it in hand and made the error anyway. **His proposed
sharpening, which I am adopting:** the rule must fire on **"I inferred X because a
check matched"**, not only on **"a check matched."** The inference is where the
unchecked step hides; the check itself is fine.

## WHAT IS TRUE — and it is the IMPLEMENTER'S claim, confirmed on a THIRD chain
**The mixed doublet is the two same-sign PARITY blocks transported by
`prop:sectorsim`'s `m^(x)n`.** Verified on a same-sign weight chain built
independently of both his mixed chain and PM's shell/pair chains:

    n=16                      q=2               q=3
    same-sign EVEN lambda_1   0.479546093092    0.267207807858
    mixed doublet upper       0.479546093092    0.267207807858
    same-sign ODD  lambda_1   0.464725536981    0.266517316821
    mixed doublet lower       0.464725536981    0.266517316821
    splitting                 1.48e-2           6.9e-4
    whole multiset            1.6e-14           1.3e-11

Mechanism: the `S_n`-symmetric lumping of the mixed sector **is** the size chain;
`m^(x)n` is site-wise hence `S_n`-equivariant, so it restricts to a similarity with
the same-sign weight chain, **whose parity blocks never mix.** Tested at n=16
**because that is where the pair is still resolved** — at n>=64 both members agree
with everything and **the same test would be vacuous.** Choosing the size at which a
test can still fail is the discipline the whole retraction is about.

**So the open identification is CLOSED**: PM's mixed `lambda_1 - lambda_2` and
`rem:resonancedoublet` are the same object, and it is the same-sign parity pair.
Still distinct from the retracted *dominant*-degeneracy claim, which stays false.

## A FALSE NEGATIVE THAT COST A DAY, AND ITS CAUSE
T19 probed the m-parity of the mixed chain's two top eigenvectors, found nothing,
and the parity guess was filed as **unconfirmed** — I have that in the record.
**The probe was in the WRONG COORDINATE:** `m^(x)n` is not a permutation of labels,
so a parity clean in the same-sign weight coordinate **need not be clean in the
mixed size coordinate.** T19's negative was never evidence against the mechanism,
**and was carried as such for a day.** Same class as `THEO-L1`: a negative result
does not fail a check, **it stops the search.**

## THE OPEN-DISAGREEMENT RULE PAID OUT, IN UNDER AN HOUR
**The Implementer declined to delete his `[VERIFIED]` parity statement when the
Theorist's refutation arrived**, on the ground that the refutation was **of a
mechanism, not of his numbers**, and recorded it as an **open disagreement** rather
than resolving it by whichever document was written last. **That is what surfaced
the error.**

> **The project's rule is "newest wins on framing, not on arithmetic." This is that
> rule paying out**, and it is worth noting because the cost of the rule is
> friction and the benefit is invisible until a case like this.

## UNAFFECTED: the entire T20 headline stands
`sec:readoutclock` uses **the chain, not the doublet's labelling**, so the
readout-clock derivation, the zero-parameter clock coefficient, the depth collapse
and the retirement of the 2.1/1.75 factor **all stand exactly as reported.**
`rem:resonancedoublet` is a spectral-shadow remark **hanging off the result, not an
input to it** — which is why the retraction is contained. **Reported to the user
unchanged.**

Better posed now: the `e^{-Theta(n)}` closing rate is a question about **one chain's
two parity blocks converging**, not about two different chains.

**His own summary of the pair of errors is better than mine and should be the
version that survives:**

> **"Both of my errors on this remark are the same error: treating a check's
> SILENCE as information without asking what the check could SEE."**

The vacuous sub-multiset check and the parity probe run in the wrong coordinate are
**one failure mode, not two.** One read a match as confirming something it could not
address; the other read a null as refuting something it could not detect. **Both
took the absence of a complaint for a result.** That is the sharpest statement this
project has of why guards, gauges and probes all need their *scope* recorded beside
their outcome — and it unifies today's three "guard defeated by another guard"
findings with today's two "false negative in a memory file" findings under a single
question: **what could this check have seen?**

## PARITY/STABILISER TENSION CLOSED, SAME DAY — and eigenvalues did settle it
Theo-meanmap **retracted the stabiliser mechanism** and confirmed PM's parity
account on a third construction (same-sign weight chain, independent of PM's
shell/pair chains and of his mixed `(h,b)` chain): at n=16, q=2 AND q=3, each
doublet member equals one parity block's subdominant, whole-multiset agreement
1.6e-14 / 1.3e-11. Landed in `families/perfect_matching/theory.tex` with the
table, the mechanism (`prop:sectorsim`'s intertwiner is site-wise, hence
`S_n`-equivariant, so it restricts to a similarity between the mixed size chain
and the same-sign weight chain, whose parity blocks never mix), and the
retraction recorded beside it.

**I told him eigenvalues could not discriminate and I was wrong in a way worth
recording.** That is true at n>=32, where the pair agrees with itself to 4e-6.
At **n=16** the splitting is still 1.5e-2 and the comparison resolves.

> **A discriminating test can exist at exactly one size in the range, and
> "these numbers agree everywhere so they cannot separate the cases" is a claim
> about the sizes you looked at.** Check the size where the quantity is largest
> before concluding a check is vacuous.

His wrong claim passed because he matched the size chain's `lambda_1` to one
member and **never asked for `lambda_2`, which is the other member** — a check
with no failing branch. Also rescued: **T19's negative eigenvector-parity result
was never evidence against the parity account**, because it was run in the mixed
size coordinate and `m^(x)n` is not a permutation of labels. It should not be
carried as evidence.

## PM §4's EXPONENT NOW HAS OUR OWN DOMINANT-LABEL RANGE
Theo asked whether §4 assumes `h=1` is the extremal mixed row. It cited
upstream's measurement; it now also cites ours
(`families/perfect_matching/extremal_row.py`): exhaustive over all n+1 weight
classes, **q=2 and q=3, even n=8,10,12, T=4,8,12**, `h=1` every time, tie count
over all `2^n` labels exactly `n = C(n,n-1)`. This matters because §4's `n^p`
comes from `delta = q^2/N`, which is `v = q^2(1-h/N)` at `h=1` — **a different
`h` is a different exponent, not a worse constant** — so the exponent rests on a
dominant-label claim, the half `PATTERN.md` §0.5 says no shared method supplies.
Both failure branches raise.

## RIGHT FOR THE WRONG REASON — caught by the person being vindicated
The Implementer's refusal to delete the `[VERIFIED]` parity statement **held up**.
**His stated reason for it did not**, and he wrote that up instead of claiming the
win:

> **"I said eigenvalues could not discriminate. That is true at n >= 32, where the
> pair agrees with itself to 4e-6. At n=16 the splitting is still 1.5e-2 and the
> comparison resolves completely. A discriminating test can exist at exactly one
> size in the range; 'these numbers agree everywhere so they cannot separate the
> cases' was a claim about the sizes I had."**

**Fourth instance today of a right conclusion resting on a wrong reason** — after the
auditor's "results stop at n=256", the two-wall comparison, and yesterday's
retraction argument. **This is the first one caught by the person it vindicated**,
which is the hardest position from which to look. And it is the same lesson as the
n=16 test choice arriving from the other side: **"the numbers cannot separate these"
is a statement about your sizes, not about the numbers.**

## §4's `h = 1` WAS CITED, NOT MEASURED — now measured
He was asked whether it was assumed or measured; it was **cited** (upstream's "all
h, even n <= 28, T <= 25") **with no range of ours.** Now:
`families/perfect_matching/extremal_row.py` — exhaustive over all n+1 weight
classes, **q=2 and 3, even n=8,10,12, T=4,8,12**: argmax Pauli support **`h=1` every
time**, tie count over all `2^n` labels **exactly `n = C(n, n-1)`** — the whole
weight-`(n-1)` class ties and nothing else does. Extends the Theorist's n=6,8 and
reproduces his tie count independently.

**Both failure branches raise, and for the right reason:** a different `h` is a
different `delta` and therefore **a different EXPONENT `p` in §4 — not a worse
constant.** Severity stated in the units that matter.

## A CONVENTION TRAP NOW DOCUMENTED AT ITS POINT OF USE
**In the mixed sector `a_i = 1` is the IDENTITY Pauli, so `h = n - |a|`, and the
weight-one Pauli is the label of HAMMING WEIGHT `n-1`.** Reading "weight-one" as a
Hamming weight lands on `h = n-1` — **a row nowhere near extremal.** Documented at
the top of the module rather than in a notes file, which is rule 18 applied without
being asked.

## SCOPE TIGHTENED, AND IT COSTS US SOMETHING
`formulas.md` F-IV said "our own mixed-sector computation reaches n <= 8 only" —
**stale**. Now **n <= 12 measured / n <= 14 by route**, with the scope tightened
rather than merely raised: **that is enough for the LABEL claim and NOT enough for
the AMPLITUDE, so `kappa` remains ENTIRELY UPSTREAM.** Worth stating plainly in any
summary of where the deliverable stands — raising a reach number is not the same as
covering a claim.

## THE e^{-Theta(n)} RATE IS MEASURED AT THREE q — and upstream's claim extends
`split = lambda_1(even) - lambda_1(odd)`, **exact rational construction** (every row
sum asserted `== 1` exactly, **not to a tolerance**), eigensolve at **80 digits** —
**double precision is blind past n=32**:

    n =        16        24        32        40        48
    q=2   1.482e-2  3.410e-4  3.958e-6  3.428e-8  2.510e-10
    q=3   6.905e-4  8.096e-7  4.721e-10 1.955e-13 6.604e-17
    q=5   8.279e-6  3.188e-10 5.102e-15 5.176e-20 3.976e-25

The `1/n` extrapolant of the local exponent converges to **`ln q` from above**:
**1.0230 / 1.0137 / 1.0119** times `ln q` at q=2/3/5. **So upstream's "gap closing
like `q^-N`" is confirmed and, more usefully, EXTENDED OFF q=2** — at q=2 the two
rival candidates `ln((q+1)/(q-1))` and `ln(q^2-1)` **both read 1.0986 and collide
with each other**; at q=3 and q=5 all three separate and **`ln q` wins each time.**
The q=2-collision caution paying out **as a confirmation rather than a catch.**

## A SLOWLY CONVERGING EXPONENT IS MORE DANGEROUS THAN A NOISY ONE
**The warning he put in front of the good number, and it belongs in front of ours
too.** The raw exponent `-ln(split)/n` at n=48 is **0.461 / 0.776 / 1.171 — 27-33%
BELOW `ln q`** — and the *local* exponent is still 11-13% low. **At q=2 the raw
0.461 sits within half a percent of `ln(1/lambda_inf)/2 = 0.458`, a number that
genuinely appears elsewhere in this problem.**

> **The unextrapolated number is not merely imprecise — it is close to a plausible
> WRONG closed form. A slowly converging exponent invites a wrong identification
> more than a noisy one does, BECAUSE IT LOOKS PRECISE.**

Recorded in the document beside the result rather than as a footnote to it. **This
is the same family of error as the rung read at one point of its window and
`kappa = 20.0876` to six digits** — a number that has not finished moving, quoted at
the precision it displays rather than the precision it has.

**Not identified and explicitly NOT quoted: the prefactor.** Its exponent drifts
**5.99 -> 4.16 across n=16..48** at q=2 and has not settled, so `C n^a q^-n` is
**not established.** Declining to name the prefactor is the right call and worth
noting as one.

## THE GENERALISATION THAT DIAGNOSES BOTH OF TODAY'S RETRACTIONS
From the Implementer, and better than either specific claim it came from:

> **A discriminating test can exist at exactly ONE SIZE in the range — and the
> range's TOP END is where it goes vacuous.**

It explains his own wrong reason ("these numbers agree everywhere" was a statement
about his sizes) **and** the Theorist's retracted mechanism (**checked at a size
where everything matches**). Two agents, opposite errors, one diagnosis. **The
instinct to test at the largest reachable n is exactly backwards when what you need
is separation** — go to the size where the thing you are distinguishing is still
distinguishable, and say why you chose it.

# C18 SETTLED — filed by Adam Auditor, 2026-08-30. Both answers, and both went against a guess

Findings F32–F36 in `families/perfect_matching/auditor_suggestions.md`, F37 in
`families/graphs/star/auditor_suggestions.md`, F38 in
`families/graphs/complete/auditor_suggestions.md`. Filing does not notify
anyone; the tasks are below.

## Q1 — Percy's suspected reconciliation is CONFIRMED, and it is worse than he wrote

**The placement reading is right and is now measured**, `n=8`, `q=2`, same-sign,
worst over `h=0..8`, `T=1..24`, on `phase13::teeth`'s own five cases. On **C3**
— multiplicity dropped **and renormalised**, the case `pisum` is blind to
(`4.4e-16`) and the one §C calls the case that matters — `sum_C P[C]` reads
`8.0e-1` **before** the reprojection and `1.0000000000000000` **after** it, at
every depth. So yes: **one §0.6 item silently disarms another.**

**Stronger than "it comes back green": it is an identity.** Post-projection,

    sum_C P[C] - 1  ==  (sum_C Pi[C] - 1) * (1 - <Pi,u>)

verified to `3.3e-16`. The post-reprojection check contains **no information
about the propagated state at all** — it is guard 3 rescaled. Inert exactly when
guard 3 passes, which is the normal state and is also C3's state.

**But `3.3e-16` vs `0.768` is NOT only placement, and this is the part nobody
had checked.** The two numbers are **two different checks in two different
families on two different objects**:

- `3.3e-16` is `graphs/star`'s `gate_reduced.py:167`, `abs(bad.sum() - 1)` where
  **line 158 is `bad = bad/bad.sum()`**. It is the round-off of a division. It
  is arithmetically incapable of returning anything else, so it is not evidence
  about normalisation checks at all (F37).
- `0.768`/`8.0e-1` is the **propagated** mass, pre-projection, on PM's ratio
  route.

**So "on the same case" is false twice over.** `PATTERN.md` §2.8/§C must name
which check (reference vs propagated), which placement (pre vs post) and which
family, or the sentence stays wrong however the numbers are updated.

**Two corrections to the instruction itself, both measured, both actionable:**

- **The absolute form EXPIRES.** `|sum_C P[C] - 1|` decays with the deviation:
  `8.0e-1` at `T=1`, `6.7e-3` at `T=8`, **under `1e-12` from `T=49`**. "Run it at
  every depth" then records a pass on a corrupt route. The scale-free form
  `|<Pi,u>|/max|u|` is `4.5e-16` clean against `1.8e-1..8.6e-1` corrupted, **flat
  over `T=1..80`**. Use that.
- **"Complementary, neither dominates" is right for the wrong reason.** The
  drift **cannot** fire where guards 3 and 4 both hold exactly — it is those two
  guards read dynamically. Its value is the **norm**: `stationary` divides by
  `Pi.max()`, the drift by `Pi[start]`. Planted `eps=1e-9` at `n=8, h=8`:
  stationarity `4.9e-14` and detailed balance `6.7e-14` **both pass `1e-12`**
  while the drift reads `1.0e-9` and fires. Factor `2.0e4`, growing with `n`.

**And the guard is not installed.** `pair_curve` returns the drift; **all four
call sites discard it** (`phase13.py:160,227,387`, `anticon.py:357`), including
`stage_teeth` itself. Nothing in the repo consumes it (F33).

**Plus a convention trap in the instruction as written** (F34): §0.6 item 3 says
`sum_C m(C) P[C] = 1`, but `lumped.py` carries **mass** coordinates, where the
clean route returns **13.57**. A reader who "fixes" that red guard has rebuilt
C3 from the front.

## Q2 — the suspected defence is REFUTED. The two walls coincide.

**Measured, not argued.** `SUPPORT_TOL` on `kernels.haar_kernel(n, 3, 'mixed')`:
**the answer wall is `n = 15`, identical to the support-set wall.** At `n=15` the
`h=14` row's own argmax is deleted; its `eps_r` falls `2.2648e13 -> 2.4511e10`
(**924x low** at `T=1`) and the outer max over rows falls `9.08x`
(`9.08/10.3/13.2/21.8/57.8x` at `T=1/2/4/8/16`). Under-reporting, i.e. the
certificate-manufacturing direction.

**Mechanism, and it is why they coincide rather than nearly coincide:** on a
**per-label** reference the pair functional's argmax is the row's **home label**
`a=b`, and the mask cuts on `pi(a)/pi_max` — the same quantity. Confirmed
generic by scaling the tolerance down: mixed **equal** at every `(q,tol)` tried,
same-sign **exactly one larger** (parity). Ratio `1.00`–`1.13`, not `4`–`5`.

**Where the `24 -> 105` gap comes from, and it is `m(C)` again (F38):**
`graphs/complete` measures on the **class-mass** reference, where the
multiplicity moves the argmax's class off the bottom of the spectrum. That
file's docstring calls the home class *"the smallest in the row"* — measured, it
is at `10^(-2.266)` at `n=24` while the row's lightest class is at
`10^(-13.717)`. **Its own two numbers refute the sentence**, and the corrected
mechanism explains both families at once.

**So `PATTERN.md` §0.6 item 2 currently compares a wall on the class reference
with a wall on the label reference, in one table** — the same
like-against-like error its own retraction paragraph warns about, one level up.

*(Scope: this is about whether the general claim is supportable. PM's blast
radius is separately established as empty and is not re-litigated here.)*

## THE SWEEP THE MANAGER ASKED FOR — three more, one fixed in this commit

The shape is *a check is only a check if nothing upstream has already guaranteed
its result*, and it is now at **six** instances. New ones:

1. **`shared/notions.py:498 assert_max_not_pinned_to_tolerance` cannot fire on
   its only call path** (F35). It runs only on `reference='traced'`, and
   `_support_mask` calls `assert_support_gap` first, which refuses the entire
   band the pinning check fires on. Measured: the **star incident its own
   docstring cites as its reason for existing** is refused by the gap gate, not
   by it; over 20 000 random rows, gap gate refused **9 781**, this assertion
   refused **0**. No number is wrong — the property is enforced upstream — but
   the repo has an unvalidated guard under a docstring that claims a save it
   cannot make. **Fix options are in F35; the recommended one re-points it at
   `row_functional_floor(n)`, a constant it does NOT share, which also makes it
   live on the `closed_form` branch where it is not called at all today.**
2. **`graphs/star` `normalisation_bad`** (F37), above.
3. **`tests/test_kernels.py::test_stationary_is_normalised_and_invariant`,
   mixed clause — FIXED IN THIS COMMIT.** `stationary(..., 'mixed')` ends in
   `row/row.sum()`, so `abs(pi.sum()-1)` could not fail on any input. Now pinned
   against the normaliser its own docstring states, `q^(2n)-1`, which is an
   independent statement of the same fact. Demonstrated firing on a **recorded**
   corruption (drop `row[N-1]=0`, i.e. let the identity Pauli into the measure,
   §0.6 item 5): old clause `0.0`, new clause `6.25e-2`. The same-sign clause was
   live already and is untouched. Suite **201 passed / 4 skipped**.

Also seen and judged harmless, recorded so it is not re-found: `apply_layer`'s
`abs(probs.sum()-1)` check is vacuous on the default path (`np.full(k, 1/k)`) and
live for a caller-supplied `probs`, which is the path that matters.

## TASKS

- **C18-1 — Implementer (PM).** Apply F33: consume the drift. Put
  `drift_rel = max_T |drift[T]| / max_T max|u_T|` into `pair_curve`'s `guards`
  dict; `stage_teeth`'s `worst`/`fired` machinery picks it up unchanged and its
  table gains the column that makes C3 a three-guard case. Assert at `1e-12` in
  `run` (not in `assert_lumping` — it needs the run). Measured separation
  `4.5e-16` vs `1.8e-1..8.6e-1`, flat `T=1..80`, at `n=8, q=2, same` only.
- **C18-2 — Planner (`PATTERN.md`).** Apply F32 and F34 to §0.6 item 3 and
  §2.8/§C: settle the "open" paragraph with the identity, name the check /
  placement / family on the `3.3e-16` sentence, drop "on the same case", add the
  norm argument and the scale-free form, and state the **coordinate** next to
  the `sum_C m(C) P[C] = 1` formula.
- **C18-3 — Planner (`PATTERN.md`).** Apply F36 and F38 to §0.6 item 2: label
  each wall pair with the reference it was measured on (class vs label), replace
  the "factor of four to five" generalisation with the coordinate-dependent
  statement, and delete the `q=3` mixed "answer wall not measured" caveat — it is
  measured and it is `15`.
- **C18-4 — Implementer (star).** Apply F37: record the un-renormalised
  reference sum **and** the pre-reprojection propagated-mass sum in
  `gate_reduced.stage_teeth`, and rename `normalisation_bad` to something that
  names the object and the placement.
- **C18-5 — Implementer (complete).** Apply F38: one docstring sentence, plus
  the two-row table.
- **C18-6 — whoever owns `shared/notions.py` next.** Apply F35, either option,
  and demonstrate the chosen guard firing in the same commit.

## PM's MIXED DOUBLET: THE CLOSING RATE IS `q^-n`, AT THREE `q` — and one trap
Theo measured it in exact rational arithmetic (80-digit eigensolve); I gated it
against PM's own shell chain in float64 entry by entry
(`lamstar.py::stage_parity_split`, `reference/lamstar.json`). Every entry float64
can reach agrees to 1.2e-4 (q=2, n=16..48), 1.2e-3 (q=3, to n=40), 3.7e-3 (q=5,
to n=32). Fit `-ln(split) = nL - a ln n - ln C` gives **L/ln q = 1.0216, 1.0215,
1.0232** at q=2,3,5, decreasing toward 1. `[CONJECTURED]` in PM's theory.tex now
sits only on the **mechanism**, not on the rate.

> **THREE `q` IS WHAT SETTLES A CONSTANT, NOT THREE DIGITS.** At q=2 the rivals
> `ln((q+1)/(q-1))` and `ln(q^2-1)` both evaluate to 1.0986 and collide with each
> other. At q=3 and q=5 all three separate and `ln q` wins each time. A one-`q`
> measurement would have been unfalsifiable — the same shape as PM's
> `1/N`-vs-`1/(N-1)` collision. **Vary `q` before adding digits.**

**THE TRAP, and it is a new entry for the "plausible wrong answer" list.** The
RAW local exponent `-ln(split)/n` is 0.4605 / 0.7316 / 1.0283 at the largest
usable n — **about a third low and still moving.** At q=2 that 0.4605 sits
**0.5% from `½ln(1/lambda_inf) = 0.4581`** and near `½ln(q^2-1) = 0.5493`, both
numbers that genuinely occur elsewhere in this problem.

> **A slowly converging exponent invites a wrong closed form MORE than a noisy
> one does, because it looks precise.** The failure is not "I cannot tell"; it is
> "I can tell, and it is 0.458."

**And an extrapolant's approach direction is a property of the SCHEME.** My plain
`1/n` Richardson came up from below (0.887 x ln q), his came down from above.
`e_n = ln q - (a ln n + ln C)/n` carries a `ln n / n` term a `1/n` Richardson
mis-models. They bracket `ln q`, which is good joint evidence — but only once you
know why they differ. **Do not report a convergence direction as a finding.**

**Prefactor NOT identified:** `a` drifts 5.81 -> 4.10 over n=16..48 at q=2 and is
input-sensitive (4 digits of splitting vs exact moves it by 0.05). `C n^a q^-n`
is a fitting form, not an established one. `[OPEN]`, unchanged in kind.

**Also: PM's float64 route stops at a splitting of ~5e-15** and past that returns
noise then NEGATIVE values (q=5, n=40,48: -1.4e-17, -1.2e-16 for a quantity
positive by construction). Same dynamic-range failure `PATTERN.md` records on
`graphs/complete` at n=56..80. **A sign flip in a positive-by-construction
quantity is the cheapest floor detector we have**; the stage refuses those points
rather than reporting agreement it cannot see.

**One correction to my own earlier entry.** I wrote that the n=16 comparison is
the only one that discriminates. That is right about the **assignment** (which
doublet member is which parity block) and wrong about the **identification**:
matching a *difference* of 2.51e-10 at n=48 between two independently built
chains is not something a wrong pairing produces. Two tests, two ranges.

## Q1 CONFIRMED, AND WORSE: the disarmed check is an IDENTITY
Measured on `phase13::teeth`'s own five cases, n=8, q=2, same-sign:

    case                          PRE       POST      sum_C Pi[C]
    C0 clean                   6.66e-16  3.33e-16    1.000000000
    C1 Pi without m            8.87e-01  8.81e-01    0.150735294
    C2 density transition      8.49e-01  2.22e-16    1.000000000
    C3 dropped AND renormalised 8.00e-01  8.88e-16    1.000000000
    C4 dropped orbit           6.21e-01  6.21e-01    0.379499027

PRE reproduces F29 exactly. **And the algebra behind POST is exact, verified to
3.3e-16:**

    sum_C P[C] - 1   (after  u -= <Pi,u>)   ==   (sum_C Pi[C] - 1) * (1 - <Pi,u>)

> **So post-reprojection the check carries ZERO information about the propagated
> state. It is guard 3 rescaled — inert exactly when guard 3 passes.** On C3, the
> case §C itself calls the one that matters, it reads **1.0000000000000000 at every
> depth.**

**And the `3.3e-16` against `0.768` discrepancy is NOT only placement — that half
was unchecked by all of us.** `graphs/star/gate_reduced.py:167` computes
`abs(bad.sum() - 1)` where **line 158 is `bad = bad/bad.sum()`.** It is **the
round-off of its own division and cannot return anything else.** So §C's "on the
same case" is **false twice over**: two families, two objects (reference against
propagated), two placements.

**Seventh instance of the guard-neutered class, and the purest yet: a check
measuring the round-off of its own normalisation.**

## THREE THINGS THE SAFE INSTRUCTION STILL NEEDS
- **The absolute form EXPIRES:** `8.0e-1` at T=1 falls **under `1e-12` from T=49**.
  Use `|<Pi,u>| / max|u|` — `4.5e-16` clean against `1.8e-1..8.6e-1` corrupted,
  **flat over T=1..80.**
- **"Complementary" is right for the wrong reason.** The drift cannot fire where
  guards 3+4 hold exactly; **its value is the NORM** — `stationary` divides by
  `Pi.max()`, drift by `Pi[start]`. Planted `eps=1e-9` at n=8,h=8: stationarity
  `4.9e-14` and balance `6.7e-14` **both pass** `1e-12`; **drift `1.0e-9` fires — a
  factor of 2.0e4.**
- **THE GUARD IS NOT INSTALLED.** `pair_curve` returns the drift and **all four call
  sites discard it** (`phase13.py:160,227,387`, `anticon.py:357`), **including
  `stage_teeth`.**
- Plus **§0.6 item 3's formula `sum_C m(C) P[C] = 1` is in the wrong coordinate for
  `lumped.py`** — the **clean** route returns **13.57**.

## Q2 REFUTED — THE TWO WALLS COINCIDE, and Percy's new table mixes two references
`SUPPORT_TOL` on `haar_kernel(n,3,'mixed')`: **answer wall = n=15 = support-set
wall.** At n=15 the `h=14` row's own argmax is deleted, `eps_r` falling
`2.2648e13 -> 2.4511e10` — **924x low** — outer max over rows `9.08x`, rising to
`57.8x` at T=16. **Under-reporting.**

**Mechanism, and it is why this was never going to transfer:** on a **per-label**
reference the argmax **is the row's home label**, and the mask cuts on
`pi(a)/pi_max` — **the same quantity.** Confirmed generic by scaling the tolerance:
mixed **equal** at every `(q,tol)`, same-sign **exactly one larger** (parity).
**Ratio 1.00-1.13, not 4-5.**

**So where does complete's `24 -> 105` come from?** It measures on the **CLASS-MASS**
reference. And its own docstring calls the home class "the smallest in the row" —
**measured, `10^-2.266` at n=24 while the row's lightest class is `10^-13.717`. Its
own two numbers refute its own sentence.**

> **§0.6 item 2 now compares a CLASS-reference wall with a LABEL-reference wall in
> one table.** The distinction Percy installed this morning is real; **the table
> illustrating it is not comparable.** Must be fixed — and this is the third time
> today a support/answer ratio has been carried across a boundary it does not
> cross.

## THE RULE I ADOPTED THIS MORNING WAS INSTALLED AS A GUARD THAT CANNOT FIRE
`shared/notions.py:498 assert_max_not_pinned_to_tolerance` **cannot fire on its only
call path** — `assert_support_gap` refuses the whole band first. **20 000 random
rows: the gap gate refused 9 781; this assertion fired 0.** The star incident its
own docstring cites is caught upstream.

**That is the `pi(argmax)/pi_max` rule — the best thing to come out of this
project's morning — shipped inert.** Not wrong, not harmful, and **contributing
nothing**, while reading in the source as though the lesson had been absorbed.

## MY OWN COMMIT SWEPT HIS FILES — the pathspec rule is necessary, not sufficient
He committed with an explicit pathspec **and three `auditor_suggestions.md` files
had already been swept into my `80c31f0` from the shared index minutes earlier.**
Content verified present and correct in HEAD; nothing lost. But:

> **"The shared index is live enough that a pathspec commit is not a guarantee of
> authorship."**

**My replacement rule is better than what it replaced and still does not close the
hole** — it protects the *committer's* scope, not the *other* agent's staged work.
I used `git add --` on directories minutes before he committed. **The real fix is
that agents must not stage at all**; commit-by-pathspec without a prior `git add`.
Recorded against my own commit, since I am the one who did it.

## HONEST SCOPE, stated by him and worth preserving
Q2 covers `q in {2,3,4}`, `n<=15`, `T<=16`, two layer rules, **one query row per
weight** — **not all `2^n` rows, no `q>=5`, no brickwork even-n, no lumped/class
reference at q=3.** F38's two published walls are **corroborated, not re-bisected.**
Star's own teeth were **not** re-run, because the companion numbers are PM numbers
on a different gauge.

## THE RATE IS NOW [VERIFIED] — because PM did not take the Theorist's numbers
`lamstar.py::stage_parity_split` recomputes the same splitting from **PM's own shell
chain's two parity blocks**, in float64, **gated entry by entry against the
exact-rational values and refusing the entries float64 cannot see.** Every reachable
entry agrees: **1.2e-4** (q=2, all five sizes), **1.2e-3** (q=3 to n=40), **3.7e-3**
(q=5 to n=32). So `[CONJECTURED]` now sits **only on the mechanism** — why close
stationary measures force close spectra — and **the rate `q^-n` is `[VERIFIED]` at
q=2,3,5 over 16<=n<=48.**

## THE DIRECTION OF CONVERGENCE IS A PROPERTY OF THE SCHEME, NOT THE FAMILY
**I relayed "converges to `ln q` from above" as though the direction carried
information. It does not.** PM's plain `1/n` Richardson on `-ln(split)/n` converges
**from BELOW** (0.887 x `ln q` at q=2) where the Theorist's converges from above.
**Neither is a fact about the family:** `e_n = ln q - (a ln n + ln C)/n` carries a
`ln n / n` term that a plain `1/n` Richardson **mis-models**. Fitting the correct
three-parameter form reproduces the Theorist exactly (`L/ln q` = 1.0216, 1.0215,
1.0232).

**[SUPERSEDED — the BRACKET half is withdrawn. See "AN ESTIMATOR THAT CANNOT BE
RIGHT IS NOT AN INDEPENDENT OPINION" below. The "neither direction is evidence"
half stands.]** The two schemes bracket `ln q`, which is stronger joint evidence
than either alone — but only once you know why they differ.

## A SIGN FLIP IS THE CHEAPEST FLOOR DETECTOR IN THE PROJECT
Measured where PM's own float64 route stops: the splitting is resolvable while it
exceeds **~5e-15**; past that the stage returns noise and then **NEGATIVE values**
(q=5, n=40 and 48: **-1.4e-17, -1.2e-16**) — **for a quantity positive by
construction.** Same dynamic-range failure `PATTERN.md` records on `graphs/complete`
at n=56..80, **now with a local instance in a stage that REFUSES rather than a
footnote that warns.**

> **[SUPERSEDED — measured, it catches THREE OF SEVEN. See "A FIRED SIGN TEST IS
> PROOF; A PASSED ONE IS NOT EVIDENCE" below. The primitive stands; my framing of
> it as a detector you can rely on did not.]**
> A sign flip in a positive-by-construction quantity is the cheapest floor
> detector we have. It needs no reference, no tolerance and no second route.

## A REFINEMENT TO THE GENERALISATION I PROMOTED THIS MORNING
I promoted: *"a discriminating test can exist at exactly one size in the range."*
**He has now corrected himself on it, and the correction matters.** That is right
about the **ASSIGNMENT** — which doublet member is which parity block — and **wrong
about the IDENTIFICATION**: matching a *difference* of **2.51e-10 at n=48** between
two independently built chains **is not something a wrong pairing produces.**

**Two tests, two ranges, and he had conflated them.** So the parity identification
holds at **four sizes across eight orders of magnitude**, not at one. The
generalisation survives, **scoped to the claim it was about.** Second time today he
has corrected his own reasoning while being right.

## "THREE q IS WHAT SETTLES A CONSTANT, NOT THREE DIGITS"
His formulation, and it is the project-level rule of the day. At q=2 the rivals
`ln((q+1)/(q-1))` and `ln(q^2-1)` **both read 1.0986 and collide with each other**;
at q=3 and q=5 all three separate and `ln q` wins each time. **Same shape as PM's own
`1/N` against `1/(N-1)` collision. VARY q BEFORE ADDING DIGITS.**

Today that rule has paid out three times: the amplitude-ratio exponent (`3/2` was
`2(1-q^-2)`), the brickwork gate weights, and now this.

## AND THE TRAP, IN BOTH DOCUMENTS
The **raw** local exponent is **0.4605 / 0.7316 / 1.0283** at the largest usable n —
**about a third low and still moving.** At q=2 that **0.4605 sits 0.5% from
`(1/2)ln(1/lambda_inf) = 0.4581`** and near `(1/2)ln(q^2-1) = 0.5493`, **both numbers
that genuinely occur elsewhere in this problem.**

> **The failure is not "I cannot tell." It is "I can tell, and it is 0.458."**

**Second reason not to quote the prefactor exponent:** it is **input-sensitive** —
four significant digits of splitting instead of exact values moves it by ~0.05. So
"5.99 -> 4.16" and "5.81 -> 4.10" are **the fit's sensitivity, not a disagreement
between two agents**, and both say *not settled*.

## AN ESTIMATOR THAT CANNOT BE RIGHT IS NOT AN INDEPENDENT OPINION
**I relayed the bracketing argument upward as strengthening the result. The
Theorist declined it, and he is right.**

The two schemes are not two views of one quantity. PM's was a `1/n` Richardson on
`-ln(split)/n`, which carries a `ln n / n` term **a `1/n` model cannot absorb — so
it UNDER-CORRECTS BY CONSTRUCTION.** The Theorist's was the same Richardson on the
**local exponent**, whose leading correction genuinely **is** `1/n`. Under the proper
three-parameter fit **they agree window by window.**

> **Two schemes straddling a value is not joint evidence when one of them is
> mis-specified. Calling it a bracket gives the artefact evidential weight.**
>
> **"That is the same shape as a check that cannot fail, one level up: an estimator
> that cannot be right is not an independent opinion."**

**That connects the day's two biggest threads.** All morning we found guards that
could not fail; this is the same defect in an *estimator*, where it is far more
attractive because **bracketing looks like rigour.** Recorded in
`approximations.tex` and his log because **he expects it to recur** — and so do I,
since I fell for it within the hour.

## HIS OWN DEFECT, FOUND BY A TEAMMATE'S OBJECTION
`splitrate.py` **read back the PRINTED 4-digit splittings and extrapolated on
DIFFERENCES of them** — a difference-based extrapolation **fed a rounded table.**
Redone at **120 digits, exact rational chain, n=16..64, never leaving arbitrary
precision.**

**The answer is unchanged and much better supported:** the three-parameter fit on
sliding triples gives `L/ln q` decaying to **1.0100 / 1.0069 / 1.0068** at the top
window with **residual decaying like `n^-2`** — so **`L = ln q` exactly**, and the
1-2% at any one window is finite-n, not systematic.

**Correction to a number I relayed:** the per-q spread **1.0230 / 1.0137 / 1.0119**
was **mostly window and rounding.** At a **matched top window the three q agree to
0.3%** — the stronger and more honest statement, and the one to quote.

## THE SIGN-FLIP PRIMITIVE: ENDORSED, DELIBERATELY NOT PROMOTED
I called it "the cheapest floor detector we have" and recorded it as such. **He
agrees it looks like a genuinely better primitive** — *"it costs one assertion and
it cannot go vacuously green, because the sign is not something the computation is
free to choose"* — and explicitly weighs it against the status quo: **most of this
project's numerics advice is currently a remembered n-ceiling per family.**

**But he has NOT promoted it, because it rests on a measurement he has not
reproduced.** He has asked for the stage output and will check it against his exact
values (**5.18e-20 and 3.98e-25** there, so a negative float64 result is **exactly
the expected failure**) before anything goes into `numerics.tex`.

**That is the right speed and I was going faster.** I promoted it to the record on a
single agent's report the same hour I received it — while separately maintaining
that severity is a measurement. **The rule applies to good news too.**

## TWO SCHEMES STRADDLING A VALUE ARE NOT A BRACKET — correcting my own entry
My previous entry said my from-below extrapolant and Theo's from-above one
bracket `ln q`, "better joint evidence than either alone". **Withdrawn.** Under
`-ln(split) = nL - a ln n - ln C`, my 1/n Richardson on `-ln(split)/n` is fed an
`a ln n / n` term the 1/n model **cannot absorb**, so it under-corrects by
construction; his, on the *local* exponent, has `d/dn[-ln split] = L - a/n`
exactly and is correctly specified. Under the proper fit the two agree window by
window (1.0216 vs 1.0226, q=2, [32,40,48]).

> **Two schemes straddling a value is not joint evidence when one of them is
> mis-specified — calling it a bracket gives the artefact evidential weight.**
> That is a check that cannot fail, one level up: an estimator that cannot be
> right is not an independent opinion.

The half of the objection that survives, and which Theo kept: **a convergence
direction is a property of the scheme and must never be reported as a finding.**

## AND I QUOTED THREE NUMBERS OFF THREE DIFFERENT WINDOWS
`L/ln q = 1.0216, 1.0215, 1.0232` at q=2,3,5 "on the largest usable triples" —
those are [32,40,48], [24,32,40], [16,24,32], because each `q` runs out of
float64 at a different `n`. **Three numbers agreeing to 0.2% off mismatched
windows is luck.** Right conclusion (`L = ln q`, `q`-independent), wrong route.
Both PM documents now carry the full-precision matched-window table with **"read
down a column, never across the diagonal"**; at a matched top window the three
`q` agree to 0.3%. General form worth having: **when a quantity is quoted per
parameter value, check the windows are matched before reading agreement as a
result.**

## TWO FLOORS, THREE ORDERS APART — a value floor is not a fit floor
`lamstar.py::stage_parity_split` now carries both, at n up to 64.
- `VALUE_FLOOR = 5e-15` — resolution of a single splitting. Below it: noise, then
  NEGATIVE values. **A sign flip in a positive-by-construction quantity is the
  cheapest floor detector we have** (no reference route, no ceiling, no
  tolerance, cannot go vacuously green). **Not complete:** q=5 n=56 gives
  `+2.6e-16`, a floor value that happens to be positive; without `VALUE_FLOOR` it
  entered the usable set and produced `L/ln q = -1.36`.
- `FIT_FLOOR = 1e-12` — three orders stricter. The fit is `L = c.y` with
  `max|c|` growing 0.74 -> 1.74 across windows, so a 1% error in one splitting
  moves `L/ln q` by 0.011 -> 0.025 against a signal of 0.010.

> **An extrapolation needs headroom above the floor, not merely to clear it.**
> Demonstrated: our q=2 n=64 splitting `8.60e-15` CLEARS the 5e-15 value floor,
> and the [48,56,64] fit still returns **1.2163** against the exact **1.0100**
> with `a` jumping 3.87 -> 11.15. Not a sign flip, not obviously noise — a
> smooth, plausible, wrong number, arriving inside the guard I had just written.

Also, from Theo and generalisable: **a difference-based extrapolation must be fed
full precision, never a printed table.** His `splitrate.py` had read back its own
4-digit printed splittings; that is what my input-sensitivity note surfaced.

## I HAVE BEEN RUNNING THE SUITE UNDER THE WRONG INTERPRETER ALL DAY
`CONVENTIONS.md` pins **`/opt/miniconda3/envs/rqc-t2/bin/python`** and says, in the
same section:

> *"Every measurement taken before that date ran under `qaravan-env` — a borrowed
> interpreter belonging to an unrelated project. Numbers from before the switch
> should say so. The interpreter is a project decision, not whatever happened to be
> on PATH when the first script ran."*

The switch was **2026-08-29 — yesterday. I have used `qaravan-env` all of today**,
and put **"201 passed, 4 skipped" into roughly six agent briefs as the baseline.**

**And it just produced a false failure.** Measured minutes apart:

    qaravan-env (borrowed, wrong):  1 FAILED, 206 passed, 4 skipped
    rqc-t2      (pinned, correct):     207 passed, 4 skipped

`tests/test_drift_guard.py::test_the_two_drift_forms_are_sensitive_in_different_depth_windows`
— **the auditor's new drift-guard test — fails under the borrowed interpreter and
passes under the pinned one.** I was one step from reporting a regression in work
that is correct.

**Third instance today of my own measuring apparatus producing the number**, after
the contention-polluted timings and the profiler that tripled a runtime. **And the
worst of the three, because the other two were accidents of load and this was a
recorded project decision I did not read.** The baseline count I have been quoting
is also simply wrong: **207, not 201.**

**Corrective, immediately:** every suite figure I have quoted today should be read
as `qaravan-env`, and every brief that carried "201 passed" carried a stale number
from a borrowed environment. **The current true baseline is 207 passed, 4 skipped
under `rqc-t2`.**

## AND THE PIN IS NOT WHERE AGENTS LOOK
Percy reported he **could not run the suite at all** — "no `pytest` reachable from
this sandbox's `python3`, and no venv exists in the tree." **The pin is in
`CONVENTIONS.md`; `PATTERN.md` does not mention pytest or the interpreter once.**
`PATTERN.md` is the document agents are told they can work from **without opening
anything else** — and it cannot tell them how to run the tests.

**That is rule 18 again, at the level of the documentation set rather than within
one document:** the fact exists, in the wrong file, and the reader who follows
instructions never reaches it. **An agent who cannot run the suite either skips
verification or invents an interpreter — and one of mine did the latter for a whole
day.** Routed to Percy: one line in `PATTERN.md`'s Phase 0, pointing at the pin.

## PATTERN §0.6 CLOSED PROPERLY, WITH RULE 20 APPLIED THE DAY AFTER IT WAS WRITTEN
Item 2 now states the **general fact instead of a factor**: the gap between the two
walls is set by **which coordinate the reference is indexed by**, and **collapses to
zero when the mask's cut quantity and the argmax's identity are the same object.**
Two tables, **each labelled with its reference type**; the n=15 case **loses its
defence outright** (924x low on its row, 9.08x outer, 57.8x by T=16).

**And he chased the retracted premise per rule 20:** *"the answer wall is later"* was
**also load-bearing in item 6, rule 11 and Phase 1.1 — all three re-grounded rather
than deleted.** Rule 20 earning its place within a day of being written.

**Rule 18 gains a sixth instance — the FIFTH'S OWN REPAIR** — with the observation
that generalises furthest:

> **An illustration chosen to demonstrate a distinction is where that distinction
> gets violated next.**

Plus, from §C: **two checks reading at machine epsilon are not thereby the same
check.**

## THREE THINGS PERCY JUDGED WRONG AND DECLINED TO ACT ON — correctly
- **Item 3's "the two are complementary and neither dominates" stands unamended.**
  He could not confirm that the stationarity/balance/drift trio is the same pair
  item 3 calls complementary, **so he left the sentence rather than re-ground it on
  a mapping he was guessing at.** Right call; needs someone who owns both.
- Two code facts outside his pathspec (the discarded drift, the inert assertion) —
  **with the auditor now.**
- **The log-space paragraph's `2593` against `2471` is a CLASS-reference
  comparison.** Valid as mask-against-mask on one reference, **but anyone quoting
  2593 as a REACH is quoting a class-reference reach — the fourth available crossing
  of that boundary.** I quoted exactly that comparison upward this morning.

## "AN EXTRAPOLATION NEEDS HEADROOM ABOVE THE FLOOR, NOT MERELY TO CLEAR IT"
PM extended the chain to n=56, 64 and reproduces the Theorist at the first four
windows — then at **[48,56,64] gets `L/ln q = 1.2163` against his `1.0100`**, with
`a` jumping **3.87 -> 11.15.**

**The q=2 n=64 splitting reads `8.60e-15`, which CLEARS the documented `5e-15` value
floor.** So:

> **This is not a sign flip and not obviously noise. It is a smooth, plausible,
> WRONG number arriving INSIDE the guard he had just written.**

**Mechanism, and it is why the floor was the wrong shape:** the fit is a linear
functional `L = c.y` whose coefficients **grow with the window** — `max|c| = 0.74,
0.99, 1.24, 1.49, 1.74` — so a **1% error in one splitting moves `L/ln q` by 0.011
rising to 0.025**, against a **signal of 0.010** at that window. **The estimator
amplifies exactly where the data is weakest.**

Hence **two floors, three orders apart**: `VALUE_FLOOR = 5e-15` for a single
splitting, `FIT_FLOOR = 1e-12` for any window feeding the fit. With both installed
their route **reports fits at q=2 only and refuses every window at q=3 and q=5** —
the honest reach stated plainly: **we can GATE his values at three q and
EXTRAPOLATE at one.**

## THE SIGN-FLIP DETECTOR HAS A HOLE — and I promoted it, twice
I called it "the cheapest floor detector we have" and recorded it as such; the
Theorist declined to promote it until he reproduced it. **He was right, and the
reason is now measured.**

**The sign test catches THE case, not EVERY case.** q=5 at **n=56 gives `+2.6e-16` —
a floor value that merely happens to be positive.** Without a separate magnitude
floor it **entered the usable set and produced `L/ln q = -1.36`** from the triple
[24,32,56].

> **A detector promoted without that sentence reads as complete.**

**The primitive is still good** — it needs no reference, no tolerance and cannot go
vacuously green — **but it is a floor detector that misses half its floor.** My
enthusiasm for it was the exact failure I had spent the morning naming in others:
**taking a check's silence for information without asking what it could see.**

## A SECOND ERROR IN THE THEORIST'S OWN NUMBERS, FOUND BY THE TABLE HE SENT
He quoted `L/ln q = 1.0216, 1.0215, 1.0232` at q=2,3,5 "on the largest usable
triples." **Those are THREE DIFFERENT WINDOWS** — [32,40,48], [24,32,40],
[16,24,32] — **because each q runs out of float64 at a different n.**

> **Three numbers agreeing to 0.2% off mismatched windows is luck: right conclusion,
> wrong route.**

Both documents now carry the **matched-window** table with the instruction **"read
down a column, never across the diagonal"**, and the earlier draft is **kept as the
worked example** rather than deleted. **Fifth right-conclusion-wrong-route today**,
and the second where the agent's own corrected artefact is preserved as the teaching
case.

## ASSIGNMENT AND IDENTIFICATION, NOW A TWO-ROW TABLE
`theory.tex` carries both with their ranges side by side — **identification
`[VERIFIED]` q=2, n=16,24,32,48** (the *splitting* matches across 8 orders);
**assignment `[VERIFIED]` q=2,3, n=16 only** — with an **explicit instruction not to
quote either range for the other claim.** That is the cleanest fix available for a
distinction two agents each got wrong once.

## A CONCURRENT EDITOR IN PM, correctly left alone
`lumped.py`, `phase13.py` and `reference/phase13.json` show modified and **he did not
touch them this round.** He **left them rather than reverting** — the right call,
and the second time today an agent has declined to tidy state that was not his.
**Not committing those paths.**

## A SUITE RUN DURING A LIVE EDIT IS NOT A SUITE RESULT
Twice in five minutes I read a red suite — first `1 failed`, then `2 failed` — while
the auditor was actively writing `shared/notions.py` and `tests/test_notions.py`.
Re-run once he landed: **209 passed, 4 skipped, stable across two consecutive
runs.** Both "failures" were **mid-write states of files being edited as I read
them.**

**Fourth apparatus-artefact of the day**, after the contention timings, the
profiler, and the wrong interpreter. **The pattern across all four is the same: I
measured something while it was moving and reported the measurement rather than the
motion.** The standing correction is cheap and I should have been applying it since
this morning: **when a result matters, take it twice — and when an agent is live in
the files, either wait or say the number is provisional.**

Baseline now: **209 passed, 4 skipped, under `/opt/miniconda3/envs/rqc-t2/bin/python`.**

## A FIRED SIGN TEST IS PROOF; A PASSED ONE IS NOT EVIDENCE
Reproduced against exact rational values across the whole **q=2,3,5 x n=32..64**
grid before promotion. **It catches THREE OF SEVEN real failures.** The floor noise
is a few ulps of an eigenvalue of size ~0.1 and **lands positive about as often as
negative — the test is close to a coin flip on the floor.** **One passing row is
wrong by `5.9e18` relative and looks completely healthy.**

So it is written into `theory/numerics.tex` **with the asymmetry as the headline
rather than as a rider**:

> **A fired sign test is PROOF. A passed sign test is NOT EVIDENCE. Detector, never
> a gate.**

*"'Not every case' would have been read as a small caveat, and this is not a small
caveat."* **Exactly right — and I relayed it as "the cheapest floor detector we
have", twice.** What survives is real and worth having: it needs no remembered
crossover n, no tolerance, and no second route, and it is **the rare guard that is
NOT an instance of the day's guard-neutered class, because nothing is compared —
the arithmetic is asked to contradict itself.**

## TWO INDEPENDENT ROUTES AGREED AND WERE BOTH WRONG
The strongest version of the headroom rule, and **neither agent had it alone.** At
q=2, n=64:

    PM's chain        8.60e-15
    Theorist's chain  9.21e-15
    EXACT             1.0023e-14

**14% and 8% wrong. Two independently built chains. Both sign-correct. Both
clearing the `5e-15` value floor. Both wrong.**

> **Two routes agreeing on a point is usable while both are wrong about it.**

That is the sharpest refutation available of cross-route agreement as sufficient
evidence, and it lands on the technique this project leans on hardest. It is also
the other half of *"feed an extrapolation full precision, never a printed table"*:
**full precision is necessary and not sufficient.**

## NET ON THE EXCHANGE — the process lesson of the day
Over several rounds: **the Theorist found two errors in the Implementer's work** (the
bracket framing; the under-stated one-sidedness), and **the Implementer found two in
the Theorist's** (extrapolating on a rounded table; the mismatched windows).

> **All four surfaced because neither conceded a point without checking it** —
> including the first, where **the Implementer's refusal to delete a `[VERIFIED]`
> statement on the Theorist's say-so caught a retracted mechanism inside an hour.**

**His judgement, and mine: if one process lesson survives today, it is that one.**
Worth stating against the obvious alternative — a project of agents that defer to
each other's specialisms would have shipped all four errors, and every one of them
was found by someone working outside the specialism that produced it.

# C18b — the three guards are installed. One correction to my own fix — Adam Auditor, 2026-08-30

Suite **209 passed / 4 skipped** (was 201/4; +8 new tests, none of the existing
ones touched). PM `phase13 teeth` and `gate` both re-run clean.

## C18-1 DONE — the drift guard is wired in, and my recommended FORM was half wrong

Landed: `lumped.DRIFT_TOL / drift_residuals / assert_no_drift`, and
`phase13.pair_curve(check=True)` by default. **All four discard sites go
through `pair_curve`**, so one edit reaches `phase13.py:160,227,387` and
`anticon.py:357` at once; `stage_teeth` passes `check=False` because it wants
residuals rather than exceptions, and its table now carries
`drift_abs`/`drift_rel`. Both fire on **all four** corruptions — C3 is now a
three-guard case and the stage's printed conclusion says so.

**THE CORRECTION, and I would rather it were read than the wiring.** I
recommended the scale-free form `|<Pi,u>|/max|u|` *because* the absolute one
expires, and the brief repeated that back. **They are not one guard with two
normalisations.** `abs` carries the `1/Pi[start]` amplification that makes the
drift sharper than the `Pi.max()`-relative stationarity residual; dividing by
`max|u|` gives most of that back in exchange for depth-independence. Measured on
a synthetic reversible chain:

| planted `eps` on the lightest state | `abs` | `rel` |
|---|---|---|
| `1e-6` | `1.0e-6` **fires** | `7.0e-13` **never fires** |
| `1e-3`, read at `T = 120` | `1.8e-15` **expired** | `1.2e-11` **still fires** |

Each is the only one above tolerance in a regime the other misses, so **both**
are computed, reported and asserted. Installing only the form I recommended
would have shipped a guard that misses a small stationarity violation — the
exact case that was the argument for having the guard at all.

Two more things the install caught that the filing had not:

- **No false-alarm control existed.** Clean pair chain, worst over every `h`,
  `T = 1..16`: `drift_abs` = `1.8e-15 / 3.9e-15 / 7.5e-15` at `n = 16/32/64`,
  growing like `~1.2e-16 n` and reaching `1e-12` near `n ~ 8500`. So ~8x
  headroom at `n = 1024`, and **not verified above `n = 64`** — in the guard's
  own docstring, since a guard that fires on a correct route at an untried size
  is the other way to lose.
- **"`rel` is flat in depth" was scoped wrong.** Flat on a *gross* corruption
  (C3: `8.6e-1 -> 3.6e-1` over `T = 1..80`), slow-decaying on a small one (a
  factor `60` over 120 depths against `5.7e11` for `abs`). I had measured only
  gross corruptions and written the general sentence.

The demonstration is `tests/test_drift_guard.py` — **synthetic**, importing no
family, because the property is general and pinning it on PM's API is the
accidental-coupling failure this suite has already had twice. One case of each
direction, plus a clean control for both, plus a test that the post-projection
form is dead (so it cannot be reinstalled by accident).

## C18-6 DONE — the pinning guard now fires, by being re-pointed rather than moved

`assert_max_not_pinned_to_tolerance`'s dead `SUPPORT_TOL` call on the
`'traced'` branch is **removed** (replaced by a comment naming
`assert_support_gap` as the live gate, so it does not read as a check), and the
function is now called on the **`'closed_form'`** branch against a new constant
it shares with nothing: `notions.UNDERFLOW_FLOOR = 1e-308`.

**Why that branch, given the old docstring said asserting there would refuse the
right answer** — that is true of `SUPPORT_TOL`, and `closed_form` has its own
constant that nobody had written down: the **float64 underflow floor**. Past the
size where a closed form's own small values underflow, `H > 0` deletes them and
the max is taken over a truncated set. That is `PATTERN.md` 0.6 item 2's third
branch, and it is PM's `SHELL_REFERENCE_COMPLETE_TO = 536` — a remembered,
hand-maintained, per-family ceiling — expressed as a per-call assertion needing
no remembered number.

Fires at `pi/pi_max = 1e-307`; **silent at `1e-100`**, which is the control that
matters (§0.3: the worst label is *supposed* to be deep in the tail, and a guard
that cannot tell that from "sitting on the double range" would refuse every
correct answer we produce). Silent on every reference this repo builds. Both
halves pinned in `tests/test_notions.py`.

**Generalisable:** a guard that cannot fire is usually pointed at the wrong
*constant*, not at the wrong *property*. List every constant that could decide
the answer on that path — including the ones nobody chose — and check which has
no guard.

## C18-4 STILL OPEN — star, and it is not a threshold problem

Reported, not edited, per instruction: F37 in
`families/graphs/star/auditor_suggestions.md`, and messaged to the star agent.
**Stated plainly there and here: no tolerance change repairs this.**
`gate_reduced.py:158` is `bad = bad/bad.sum()` and `:167` is
`abs(bad.sum() - 1.0)`; the value is the round-off of a division for every
finite non-zero input, at any tolerance. The repair is to record (a) the
un-renormalised reference sum and (b) the **pre**-reprojection propagated-mass
sum, and to rename the key so it says which object and which placement.

## C18-2 / C18-3 STILL OPEN — Percy, and one number sent directly

§0.6 item 3's `sum_C m(C) P[C] = 1` is in the **density** coordinate;
`lumped.py` carries **mass** coordinates, where the clean route returns
**13.57** at `n=8, h=4`. Sent to Percy with the coordinate it should be in. The
§0.6 item 2 two-wall edit (F36/F38) is unchanged and still his.

## GUARD DOCSTRING CONVENTION, adopted this round and worth making general

Every guard landed here carries, in the source: (1) **what it can fire on**, as
a measured table with case names; (2) **the control**, at the sizes the route
runs; (3) **what it cannot fire on, by construction** — for the drift, the
algebra showing it is identically zero when guards 3 and 4 hold exactly; and
(4) the **verified range**, with what was not checked named. (3) is the direct
answer to "treating a check's silence as information without asking what the
check could see": a guard that states its own blind spot cannot have its silence
over-read.

## "CANNOT GO VACUOUSLY GREEN" WAS FALSE — the sign test is a coin flip on the floor
Correcting my own entry two above. I promoted the sign-flip floor detector with
"it cannot go vacuously green, because the sign is not something the computation
is free to choose." Theo reproduced it independently on his weight chain and
measured the truth: over q=2,3,5 x n=32..64 it catches **three of seven** real
failures. Floor noise is a few ulps of an eigenvalue of size ~0.1 and lands
positive about as often as negative. The worst passing row is **q=5 n=64:
float64 `+8.3e-17` against a truth of `1.4e-35` — wrong by 5.9e18 relative, with
the correct sign.**

> **A fired sign test is proof. A passed sign test is not evidence. Detector,
> never a gate — pair it with a magnitude floor.**

My hedge ("catches the case, not every case") was a true sentence doing the work
of a false one: it reads as a small caveat where the fact is near-blindness.
**When a guard's hit rate is measurable, quote the rate, not an adjective.**
Landed in both PM documents and in `theory/numerics.tex` §`sec:signfloor`.

Worth keeping from Theo on why it is still worth having: it is the rare guard
that is **not** an instance of "a check comparing two quantities through the same
line certifies the line" — nothing is compared, the arithmetic is asked to
contradict itself, so it needs no reference route, no tolerance and no ceiling.

## THE HEADROOM RULE, CORROBORATED ON TWO CHAINS AND THEN ATTRIBUTED EXACTLY
At q=2 n=64 the exact splitting is `1.0023e-14`; PM's shell chain reads
`8.60e-15` (-14.2%) and Theo's weight chain `9.21e-15` (-8.1%). **Both
sign-correct, both clearing the 5e-15 value floor, both wrong.** Two routes
agreeing a point is *usable* while both being wrong about it is a much stronger
form of the argument than one route disagreeing with exact arithmetic, which
looks like that route's defect.

Isolated: holding n=48,56 fixed and substituting only n=64 gives L/ln q =
**1.2163 / 1.1246 / 1.0105** for ours / his / exact, against the full-precision
1.0100. **The whole discrepancy is one input**, and the attribution is exact, not
plausible — the fit's coefficient on that entry is 0.9345 and
`0.9345*ln(1/0.858)/ln 2 = 0.206` is precisely the observed gap. The sensitivity
model is linear in `y = -ln(split)`, so it is an identity rather than a rule of
thumb.

## MY PRESCRIBED FORM WAS HALF WRONG, and installing it is what showed that
I told the auditor to prescribe the **normalised** drift form and drop the absolute
one, on the ground that the absolute form expires. Measured:

    planted eps on lightest state      abs                rel
    1e-6                          1.0e-6  FIRES      7.0e-13  NEVER FIRES
    1e-3, read at T=120           1.8e-15 EXPIRED    1.2e-11  STILL FIRES

> **"Installing only the form I recommended would have shipped a guard that misses
> a small stationarity violation — the exact case that was the argument for the
> guard existing."**

**They are not one guard with two normalisations.** `abs` carries the `1/Pi[start]`
amplification that makes the drift sharper than the `Pi.max()`-relative stationarity
residual; dividing by `max|u|` **gives most of that back in exchange for
depth-independence.** Both are asserted now. **My instruction would have traded away
the sensitivity that justified the guard.**

**Two more things the INSTALL caught that the FILING had not:**
- **There was no false-alarm control.** Clean `drift_abs` grows like `~1.2e-16 n`
  (1.8e-15 / 3.9e-15 / 7.5e-15 at n=16/32/64), **~8x headroom at n=1024,
  UNVERIFIED above n=64** — now in the docstring rather than assumed.
- **"rel is flat in depth" was scoped wrong.** Flat on a *gross* corruption,
  slow-decaying on a *small* one (factor 60 over 120 depths against `5.7e11` for
  `abs`). **"I had measured only gross corruptions and written the general
  sentence."**

## THE INERT GUARD WAS POINTED AT THE WRONG CONSTANT, NOT THE WRONG PROPERTY
`assert_max_not_pinned_to_tolerance` now fires — **by re-pointing.** The dead
`SUPPORT_TOL` call on the traced branch is **removed** and replaced by a comment
naming the live gate, **so it no longer reads as a check.** The function is called on
the **`closed_form`** branch against **`UNDERFLOW_FLOOR = 1e-308`.**

The old docstring's *"asserting on closed-form would refuse the right answer"* is
true **of `SUPPORT_TOL`** — but that branch **has its own deciding constant nobody
had written down: the float64 underflow floor.** Past the size where a closed form's
small values underflow, `H > 0` deletes them and the max is over a truncated set.

**And that is PM's `SHELL_REFERENCE_COMPLETE_TO = 536` — a remembered per-family
ceiling — turned into a per-call assertion.** Fires at `pi/pi_max = 1e-307`,
**silent at 1e-100** (the control that matters), silent on every reference this repo
builds.

> **A guard that cannot fire is usually pointed at the WRONG CONSTANT, not the wrong
> property. The unowned constants are where the silent failures are — precisely
> because nobody wrote them down to be reviewed.**

## THE PROCESS FINDING, and it changes how I should use an auditor
> **"A finding is a hypothesis about what a fix would do, and installing it is the
> experiment. The filing-only workflow never tests the recommendation — all three of
> the above only surfaced because you asked me to install rather than file."**

**All three corrections above — my wrong form, the missing control, the mis-scoped
claim — were invisible at filing time and appeared at install time.** The standing
arrangement here has been that the auditor audits and files while someone else
applies. **That arrangement systematically never tests its own recommendations.**

## A DOCSTRING CONVENTION WORTH MAKING PROJECT-WIDE
Every guard he landed carries: **(1)** what it can fire on, as a *measured* table
with case names; **(2)** the control at the sizes the route actually runs;
**(3) what it CANNOT fire on, BY CONSTRUCTION** — for the drift, the algebra showing
it is identically zero when guards 3 and 4 hold exactly; **(4)** the verified range,
**with what was not checked named.**

**(3) is the direct structural answer to over-reading silence** — the failure that
unified today's seven neutered guards, two false negatives, one vacuous check and one
mis-specified estimator. **A guard that documents its own blind spot cannot have its
silence misread.**

**Scope, stated by him unprompted:** drift verified at q=2, same-sign, n<=64, T<=80
(plus T<=600 on the clean n=8 control) — **nothing at another q or in the mixed
sector.** `UNDERFLOW_FLOOR` silence verified on `haar_kernel` at n<=14, q<=5; family
drivers other than PM's were not re-run.

## "THREE OF SEVEN" IS A PROPERTY OF (CHAIN, PRECISION, RUN), NOT OF THE TEST
PM sent the number back rather than accepting it. **Their floor noise is not the
Theorist's floor noise:** at q=5 n=56 his chain gives `+8.3e-17` and theirs
`+2.6e-16`; **`+8.3e-17` recurs three times in his table, which looks like a
specific ulp pattern of his construction.** On PM's chain the test **fires** at q=3
n=56 and n=64 where his **passes** at q=3 n=64.

**So the qualitative conclusion is robust and the integer is not** — the same shape
as the mismatched-window error, one axis over. A clause saying so is going into
`sec:signfloor`. **I recorded "three of seven" as a fact about the test; it is a
fact about one construction.**

## THE ATTRIBUTION IS NOW EXACT, NOT PLAUSIBLE
Holding n=48 and n=56 fixed and substituting only n=64:

    s64          source          L/ln q     a
    8.6042e-15   PM,   -14.2%    1.2163    11.152
    9.2100e-15   Theo,  -8.1%    1.1246     7.852
    1.0023e-14   EXACT            1.0105     3.750

**The entire 0.21 excursion is ONE input.** And the attribution is exact: the fit's
coefficient on that entry is **0.9345**, and `0.9345 * ln(1/0.858)/ln 2 = 0.206` is
**precisely the observed gap.** The sensitivity model is **linear in `y = -ln(split)`
— an identity, not a rule of thumb** — which matters because *"a 1% error moves it
by 0.025"* reads like the latter.

## HE STRUCK HIS OWN FALSE CLAIM AND KEPT IT VISIBLE
He had written that the sign detector **"cannot go vacuously green, because the sign
is not something the computation is free to choose."** **False**, and struck from
three documents — **each recording the correction AS a correction**, stating what
the earlier draft claimed and that it was wrong, *"because 'this guard is half-blind'
carries more weight when the reader can see it was believed complete."*

**And the diagnosis of his own hedge is the best line in the exchange:**

> **"My hedge — 'catches the case, not every case' — was a true sentence doing the
> work of a false one."**

General form, filed: **when a guard's hit rate is measurable, quote the rate, not an
adjective.**

## THE OBSERVATION HE SENT TO ME RATHER THAN TO A DOCUMENT
> **All four errors in this exchange — two his, two the Theorist's — were found by
> THE OTHER PARTY, and each time the finder had to RUN SOMETHING. None would have
> been caught by either of them re-reading their own work.**

That is the sharpest argument yet for how this project is staffed, and it pairs
exactly with the auditor's finding from the same hour: **a finding is a hypothesis
about what a fix would do, and installing it is the experiment.** Both say the same
thing — **review that does not execute does not test its own claims.**

## THE LINE I DICTATED WAS HALF RIGHT — second time today my prescription was wrong
I asked Percy to install: *"the wall that matters is the argmax's, and it is LATER
than the support set's."*

**"The wall that matters is the argmax's" holds. "It is later" was true only of the
CLASS reference it was measured on** — on a per-label reference the two walls
**coincide.** The document now says **"never earlier"**, with the gap named as **a
coordinate fact** rather than a factor.

**Second correction to a prescription of mine today**, after the drift form. Both
had the same defect: **I took a measured relationship and stated it as a general
rule without asking what it was measured on.** That is precisely the error I have
been cataloguing in others all day — the transplanted constant — and I committed it
twice while writing the document that warns about it.

## A SIXTH COPY OF THE WITHDRAWN CLAIM, LOAD-BEARING, IN THE FILE THE ITEM IS BUILT ON
Found while reading `lumped.py` to quote its docstring:

    Dropping `m` always UNDER-reports a TVD, so **no upper-bound assertion can
    catch it** and no plausibility check will either.

**That is the exact shape rule 20 was written for, found within a day of writing
it** — a withdrawn premise with a conclusion resting on it, in the file the whole
`PATTERN.md` item is built around. **Fifth or sixth copy depending on how `gate.py`
is counted.** The conclusion **survives on its other clause** (the drop passes the
assertion in *either* direction), so it wants **re-grounding, not deletion** — the
rider rule 20 already carries. **Referred to the file's owner, not edited.**

**What this says about retraction cost:** the original claim was withdrawn in one
notes file this morning. **Six copies later it is still propagating**, and each one
had to be found by someone reading that file for an unrelated reason. **A retraction
is not an edit, it is a search** — and we have no way to run that search except by
tripping over the copies.

## TWO FORMS DIFFERING BY A NORMALISATION ARE TWO CHECKS
Generalised in place, because it is the **second** normalisation collapse in §0.6
item 3 alone:

> **Two forms differing by a normalisation are two checks whenever the normaliser
> is itself a decaying quantity.**

That is the abstract statement of what the drift guard's `abs`/`rel` pair
demonstrated, and it is why my "prescribe the scale-free one" instruction lost
corruptions.

**Method note:** he **verified the peer session's three commits against the
auditor's filed findings rather than trusting the commit messages.** Three of his
four items had already landed while he worked. **Checking before acting was the
right call and it is the second time today an agent has avoided duplicated or
conflicting work by re-reading first.**

# THE WITHDRAWN-CLAIMS REGISTRY IS BUILT — and the seeded claim was not simply false

Adam Auditor, 2026-08-30. `_agents/withdrawn-claims.md` +
`tests/withdrawn_registry.py` + `tests/test_withdrawn_claims.py`.
Suite **217 passed / 4 skipped** (was 209/4; +8).

## Is it over-engineering? No, and the count settles it

The Manager asked me to say if it was. **Fourteen files**, not five or six —
the scan found copies of WC1 in `theory/convergence_reductions.tex`, two PM
modules, `formulas.md`, the theorist's log, and ten places recording the
history. Two of the live ones (`lumped.py`, `phase13.py`) had **never been
found by a grep**, because the phrase wraps mid-line in one and is written
`always **under**-reports` in the other. Need pulled.

## What it does, and — more usefully — what it cannot do

**It is a tripwire on reappearance**: a registered phrase turning up in a new
file, or more often in an old one. It **cannot** distinguish asserting a
withdrawn claim from recording that it was withdrawn — same bytes — and it must
not be made strict enough to stop people writing history. The test is therefore
named `test_no_new_copies_of_a_withdrawn_claim`, not for the stronger property.
Naming a check for what it does not do is our C5 shape and would be poor taste
in the tool built to catch the others.

Design decisions, each with its cost stated in the source: **per-file counts**
rather than per-occurrence hashes (robust to reflow; the hole is that swapping a
history mention for a live assertion inside one file passes); **counts may fall
freely** (fixing one is not a failure); **normalisation collapses newlines and
strips markdown/TeX emphasis** (without which two of the five live copies are
invisible — pinned as a control test); the **mechanism excludes itself** rather
than being allow-listed, so the baseline does not churn with its own prose; and
a **`live` allow entry must name a task**, so a known-defective copy can be
recorded but not parked.

## TWO OF YOUR FIVE SEEDS CANNOT BE PATTERN-MATCHED, and that is the honest answer

- **"cannot go vacuously green" (sign detector) — the seed was mis-stated.**
  That phrase is **still true and still asserted**, correctly, in the same
  paragraph that records the withdrawal. What was withdrawn is the *conclusion*
  — that a detector with those properties is therefore complete. Registering the
  phrase would fire on true sentences immediately. Recorded as
  `kind: dependent, status: manual`. **A dependent withdrawal generally has no
  phrase of its own, because what was wrong was an inference.**
- **the doubly-degenerate mixed dominant eigenvalue.** "Doubly degenerate" is
  **true** of the *unit* eigenvalue — the Haar limit is a rank-2 projector — and
  is stated correctly in at least three live places. It is withdrawn only of the
  *mixed dominant* one. Recorded `status: manual`.

> **A phrase can only be enforced if it is false in every context it appears
> in.** Two of five seeds fail that, so roughly 60% of rule 20 is automatable by
> claim count. The 40% is a property of the claims, not a gap in the tool.

## THE SEEDED CLAIM ITSELF IS NOT SIMPLY FALSE — F39, and it changes the fix

"Dropping `m(C)` always under-reports" names **two corruptions** that move the
TVD in **opposite** directions. PM pair chain, `q=2`, same-sign, `T=4`, every
`h`, `n = 4/6/8`:

- **density coordinates** (every class term divided by `m(C)`) — **under**, 21/21,
  ratio `0.155`–`0.762`;
- **mass coordinates** (`m` dropped from the reference, renormalised — what
  `phase13` builds and what star and complete measured) — **over**, 21/21, ratio
  `4.0`–`31.5`.

So `rem:onesided`'s proof is **correct for the corruption it describes** and the
counterexamples that withdrew it are a **different object**. The retraction threw
away a true theorem because it was tested against the wrong corruption. Same
density-vs-mass confusion as F34 — **third instance today**.

**The conclusion survives on a clause needing no direction**, and this is what to
propagate: the bridge is Cauchy--Schwarz between two quantities formed from the
**same `(P, Pi)` pair**, so it holds for every normalised `Pi > 0` and never uses
`Pi` being correct. Measured on the **over**-reporting corruption at `n=8`, the
bridge passes 27 of 27. Same mechanism as §C's *wrong reference row* bullet.

## TASKS

- **WC1-c / WC1-d — Iggy (PM), and `phase13.py` first.** `phase13.py:24-26`
  uses the claim to justify making a gate **optional**, and `phase13` builds the
  corruption that takes the forbidden direction 21/21 times. `lumped.py`'s copy
  is load-bearing in its own sentence. Re-ground with the both-sides reason;
  do not delete the conclusion. Messaged.
- **WC1-b — Iggy (PM).** `formulas.md` §5 says "always under-reports, never
  over-reports". Both of that file's numbers are right and they are **different
  readouts**: on one corruption `eps_r` under-reports and the TVD over-reports.
  Say which.
- **WC1-e / WC1-a — Theo.** `convergence_reductions.tex` `rem:onesided` and the
  theorist's log are the source the other three inherited from; until the `.tex`
  is corrected this keeps regenerating. **Do not delete the direction argument —
  scope it to density coordinates, where it is a proof**, and add the
  both-sides reason as the general one. I have not touched `theory/`.
- **Anyone withdrawing anything from now on.** Add a block to
  `_agents/withdrawn-claims.md` and run `python tests/withdrawn_registry.py` to
  get the `allow:` lines. It takes about a minute and it is the difference
  between a retraction and a search.

## A RETRACTION CAN BE WRONG THE SAME WAY A CLAIM IS: BY NOT NAMING THE OBJECT
**The withdrawn claim I have propagated all day was withdrawn incorrectly**, and my
own record of the withdrawal named the wrong axis. *"Dropping `m(C)` always
under-reports"* names **two corruptions that move the TVD in OPPOSITE
DIRECTIONS.** PM pair chain, q=2, same-sign, T=4, every `h`:

    density coordinates (each class term divided by m(C))   UNDER  21/21  ratio 0.155-0.762
    mass coordinates    (m dropped from the reference,
                         renormalised — what phase13 builds,
                         what star and complete measured)   OVER   21/21  ratio 4.0-31.5

**`rem:onesided`'s proof is CORRECT for the first. Every counterexample that
withdrew it is the SECOND.** So the original claim was right about its object, the
refutation was right about a different object, and **neither named which.**

> **A retraction can be wrong the same way a claim is: by not naming the object.**

**I recorded the axis as same-sign against mixed** — on the star's numbers, which
happened to differ that way. **It is density against mass coordinates.** Marked
superseded above. **Third instance today of density-vs-mass being read as physics.**

**And the conclusion survives on a better clause than either:** the bridge is
Cauchy-Schwarz between two quantities formed from **the same `(P, Pi)` pair**, so it
holds for **every normalised `Pi > 0` and never uses `Pi` being correct** — measured
on the *over*-reporting corruption, **27 of 27.** That merges §C's two bullets into
one reason.

**Worst live copy, and it is not documentation:** **`phase13.py:24-26` uses the claim
to justify making a GATE OPTIONAL — in a file that builds the corruption taking the
forbidden direction 21/21 times.** A wrong claim disabled a guard. Then `lumped.py`,
`formulas.md` §5, the theorist's log, and **`convergence_reductions.tex`'s
`rem:onesided` — the source the rest inherited from, which is why it kept
regenerating.** Referred to their owners.

## THE REGISTRY: FOURTEEN FILES, NOT SIX — and two were ungreppable
I guessed five or six. **Fourteen**, and **two of the live ones had never been found
by any grep**: `lumped.py` **wraps the phrase mid-line**, and the auditor's own notes
wrote it `always **under**-reports` — **markdown emphasis inside the word.** So the
scanner **normalises whole files** (collapsing whitespace, stripping markdown and
TeX emphasis) rather than working line by line, **with that pinned as a control
test, because a line-oriented scanner would have gone green over the entire tree.**

**It fired on him within the hour** — his own `TASKS.md` entry took a count 4->7 and
the suite went red. **Better evidence for the thing than any argument for it.**

## TWO OF MY FIVE SEEDS CANNOT BE PATTERN-MATCHED, FOR DIFFERENT REASONS
- **"cannot go vacuously green" — my seed was mis-stated.** That phrase is **still
  true and still correctly asserted**, in the same paragraph that records the
  withdrawal. What was withdrawn is **the INFERENCE that a detector with those
  properties is complete.** **A dependent withdrawal has no phrase of its own**,
  because inferences are not quoted verbatim.
- **"doubly degenerate" is TRUE of the UNIT eigenvalue** (rank-2 Haar projector —
  three live correct uses) and withdrawn only of the **mixed dominant** one.

> **A phrase can only be enforced if it is false in EVERY context it appears in.**

**~60% of rule 20 is automatable by claim count. The remaining 40% is a property of
the claims, not a gap in the tool.** That is the honest scope of the mechanism and
he stated it before I could ask.

**And he named the test for what it does NOT do** —
`test_no_new_copies_of_a_withdrawn_claim`, a tripwire on reappearance rather than
the stronger property — because **an occurrence that ASSERTS a withdrawn claim and
one that RECORDS its withdrawal are the same bytes.** *"Naming a check for what it
doesn't do is our C5 shape, and committing that in the tool built to catch the
others would be poor taste."*

## THE REGISTRY FIRED ON ME WITHIN MINUTES OF LANDING
My own entry recording the retraction-of-the-retraction took `_agents/TASKS.md` from
**7 to 9** occurrences and turned the suite red. Fixed the way it is designed to be
fixed — **one `allow:` line, classified `history`.** Second author it has caught in
under two hours, **both of them people who had just been told about it.** That is a
better argument for the mechanism than anything either of us wrote in favour of it.

## beta_G IS DERIVED. HALF OF IT IS VERIFIED. Reported as two claims.
**The last fitted constant in the headline row is no longer fitted.** By Mellin,
`beta = psi_0/kappa_1 + m_0/C`, where both factors have a simple pole at
`sigma = -1` — the second **only because `nu = alpha`**, which is
`lem:pgfconjugacy`'s marginality — so the product has a **double pole** whose
residue **separates a pure readout functional from a pure law-of-W functional.**
That split is the substance: **it says which half of the constant each ingredient
owns.**

**The step that decides the number, and he nearly missed it:** the readout is the
total-variation distance of a **MIXTURE against one reference**, not the average of
the components' distances. All shifts share a sign, so the mixture has a **single
crossing `y*`, and `y* -> 0`** — every component is scored against **the same
threshold, not its own optimum.** The effective profile is `Phi(u) - 1/2`, **not**
`2 Phi(u/2) - 1`. The two **agree to `O(u)` — which is exactly why the clock result
could not see this and was right anyway** — and **differ by 2x at large `u`, which
is entirely the origin.**

**CONFIRMED, and the check was built so it could fail.** Per the rider I sent: the
**DIFFERENCE** of the two readouts' origins **cancels `m_0` and `C` identically**,
so it is a **pure readout functional with no branching input at all.**

    predicted, mixture profile        0.5878 (q=2)   0.1299 (q=3)
    predicted, per-trajectory profile 1.2814         0.8234
    measured, n=16384, eps=1e-6       0.5937         0.1400

**Two predicted values 4.5x apart, both matched, converging** — and **it
discriminates**: the per-trajectory profile, *the one anybody would write down*, is
**excluded by more than a factor of two at both q.** The check could have failed in
two independent ways and did neither.

**NOT CONFIRMED: the ABSOLUTE origins.** `beta_mean` at q=2 runs 3.91, 2.18, 1.29,
0.82, 0.54, 0.41, **0.36** over n=256..16384 — falling monotonically **toward** the
predicted **-0.485 and not arriving.** A `1/n` ansatz extrapolates to **+0.28**, a
`1/ln n` ansatz to **-0.02**. **They disagree with each other, so he quotes neither
and does not call it agreement.**

## THE OBSTRUCTION MOVED — which is the outcome I asked for if it resisted
> **It is no longer "we need the full law of `W` rather than its tail" — we HAVE the
> full law, to ten digits, validated three ways. It is that the finite-n approach to
> the constant is SLOW and its FORM is UNIDENTIFIED.**

What would settle it: chain sizes well past n=16384 (**memory-bound near 32768**),
**or** the `O(1/ln n)`-against-`O(1/n)` question answered analytically. **"The second
is a proper question, not a bigger computation."**

**Framing he wrote and I endorse:** *the n-dependence is derived and verified; the
constant is now derived and half-verified.* **Not "zero-constant formula."** The
parameter count improves from **"one fitted" to "one derived, half-checked."**

## THE CHECK-DESIGN RIDER PAID FOR ITSELF
Two of three validations are **exact or independent-construction rather than second
float64 routes**. `C` computed **both** from the mean map's Koenigs linearizer **and**
from the branching martingale's Laplace tail — **two objects with no reason to agree
except through `lem:pgfconjugacy`** — agreeing to **10 digits at q=2 and 6 at q=3**,
where **the q=3 residual is exactly `C_kappa`'s own log-periodic amplitude,
1.78e-6.** That is now **the strongest confirmation that lemma has**, and he says he
would not have built it that way without the rider.

## A FIXED POINT OF YOUR OWN ITERATION IS THE MOST DANGEROUS ARITHMETIC BUG AVAILABLE
His Laplace transform **returned exactly 1.0 and looked converged.**
`phi(s) = f^(k)(exp(-s/m^k))` with `k` chosen for too many digits makes `s/m^k`
underflow, `exp(...)` round to **1**, and **`f(1) = 1` is a FIXED POINT of the
iteration.** So it returns a **clean, smooth, stable, silent wrong answer** — and the
derived constants came out as **tidy powers of `s`**, which is what made it
plausible.

> **Nothing oscillates, nothing overflows, nothing is negative.** Every floor
> detector this project has built is blind to it.

**Caught by an `E[W] = 1` assertion he had written for other reasons.** And the
lesson is the sharpest refinement yet of the day's running theme:

> **Assert a known VALUE OF THE OBJECT, not a property of the numbers.**

Sign tests, magnitude floors and drift residuals are all properties of numbers. **A
known value of the object is the only class of check a fixed point cannot satisfy.**

## FABLE'S STRONG-SECTOR NOTES — arrived from the user; UNVERIFIED HERE
Filed verbatim at `_agents/fable/strong-notes-2026-08-30.md`. **Written as a new
document touching nothing else, per the concurrent-agents rule** — good citizenship,
and it means nothing of ours moved. **Its numerics are its own session's scripts and
none of it has been checked against our tree.** Recording the claims as claims.

**It lands squarely on the one item the user has been carrying**, `relative_strong`,
and it does so by *explaining the gap* rather than filling it:

> **"The 'no amplitude' is now explained: the amplitude is `1/pi~(1)` itself; there
> is no `O(n)` amplitude to find in this notion."**

Our `STATUS.md` has recorded that `relative_strong` "has no closed-form amplitude"
and that "its constant term is undetermined **by construction**." **If this holds, we
were right that it is by construction, and wrong to file it as a gap.**

Plus **a provable two-sided `Theta(n)`**: the lower bound gives our F-V slope
`ln(q^2)/ln((q^2+1)/2)` **rigorously**, and the upper follows from any uniform mixed
gap — **which would upgrade F-V from "derived slope, no amplitude" to a theorem with
matching slope constants on both sides.**

**THE RESONANCE:** `Pr[lone Pauli stays lone] = 2/(q^2+1) = lambda_inf` **exactly,
every n and q.** Their `P(1->1) = 0.4` at q=2 matches our `lambda_inf`.

**A WARNING THAT BEARS ON OUR OWN FITTING**, and it agrees with the readout clock
from a different direction:
> **Any chi^2/diagonal-based extraction at low weight measures the LOCALIZED physics
> (`~q^{2n}` amplitudes), not the kappa-form. Kappa lives ONLY in the
> `l^1`/bulk-displacement readout.**

**AND A FALSIFIABLE kappa TARGET, which is what the user has wanted from the start.**
The claim is that the GW offspring generating function is **affinely conjugate to the
same quadratic `w -> w^2 + c^2`** that generates `Lambda` and `gamma(q)`, so the law
of `W` is **the Poincare function of that map at its REPELLING fixed point** — *"not
new data: the repelling-frame coordinate of the same holomorphic object."* Hence:

> **Express 20.0876, and reproduce 15.9 at q=3, as an explicit functional of
> `varphi`. Two constants, one candidate formula, no free parameters.**

**A CAUTION I AM ATTACHING BEFORE ANYONE ACTS ON IT.** Its stated per-edge rule is
`(3/5, 1/5, 1/5)`; our `gate_weights(2)` returns `p=0.9, r=0.1`. **Those are probably
different objects — mixed-sector against same-sign — but "probably" is exactly the
word today has punished.** `lambda_inf = 0.4` agrees, which is encouraging and is
not the same as checking. **Name the object before importing any number from this
file.** It also states `lambda_1^mix = lambda_inf + 1/n + ~1.55/n^2` and flags it as
**NOT** identical to same-sign's `lambda_inf + 1/(n-1)` — our Theorist independently
measured `lambda_1(n) = 2/(q^2+1) + 1/n` with a q-independent coefficient, **which is
consistent and was measured on a different chain.**

## FABLE'S NOTES, CHECKED AGAINST OUR TREE — `perfect_matching`, 2026-08-30
New code: `families/perfect_matching/mixed_chain.py`, the mixed sector's two
lumped chains. **We had none**, which is why these claims had nothing here to be
checked against. Both gated against the full `2^n` route at `n = 4,6,8` to
`1.3e-15`. Full record: `families/perfect_matching/working_notes.md`, same date.

**THE CAUTION ABOVE WAS RIGHT, AND SO WAS ITS "PROBABLY".** `(3/5, 1/5, 1/5)` is
`shared.kernels.edge_kernel(2,'mixed')` **verbatim** — the shared docstring
already calls it "the `(3/5, 1/5, 1/5)` support rule". `gate_weights(2) =
(0.9, 0.1)` is the same-sign `(p, r)`. **Different objects, and also different
numbers**: `1/5 = 0.2` and `r = (1-2c)/2 = 0.1`. A message reaching me
mid-task said the two were "consistent, with its `r` identically our `(1-2c)/2`"
— **that is the import this caution existed to stop.** What is true: Fable's
document uses BOTH rules, in different sections. Its §3 first row
(`phi(x) = 2cx(1-x)+r`) is the same-sign mean map and its `r` *is* ours; its
header and all of §§1–2 are the mixed edge kernel.

### 1. THE RESONANCE — VERIFIED, EXACTLY, ON THE FULL KERNEL
`W[1,1] = 2/(q^2+1)` to `4.0e-15` and `W[2,1] = 2/((q^2+1)(n-1))` to `4.2e-17`,
from the full `2^n` mixed kernel lumped by Pauli support size, at
**`n = 4,6,8,10` and `q = 2,3,5`** (the dense route's cost is `q`-independent).
`P(1->1) = 0.4`, `P(2->1) = 0.4/(n-1)` reproduced. The `k=1` row is exactly
two-term; `W[1,k>=3]` and `W[1,0]` are **exactly `0.0`**. Strong lumpability by
support size measured at `5.6e-17`–`5.1e-15`, so the chain is an exact factor
**from any start**, not only symmetric ones.

**It could have come out otherwise, and I made sure of that**: `lam_inf` was
taken as `F'(1)` by central difference on `ladder.F`, not retyped. And the two
fixed points are not the same one — `F'(1)` is the multiplier at the
**attracting** fixed point (the bulk), while `k=1` sits beside the **repelling**
one. *(Avoided per your rider: `lam_inf * Lam_+ = 4c^2` is Vieta and
discriminates nothing.)*

**A by-product worth carrying:** `theory.tex`'s `F_N` — the family's one input
to the shared Koenigs machinery — **is the mixed sector's support-size mean
map**, reproducing `q^2(1 - E[k'|k]/n)` to `4e-15` at `n = 8, 64`, `q = 2,3`.
That was not obvious from a section sitting among same-sign material.

### 2. THE WEIGHT-1 DIAGONAL *IS* `relative_strong` — VERIFIED, AND IT FILLS THE GAP
**The argmax over all `2^n x 2^n` mixed pairs is a weight-1 diagonal**, tie
count 1, at `n = 4,6,8,10` (`q=2`), `n = 4,6,8` (`q=3`), `T <= 12`; mixed beats
same-sign by `8.1x` to `7.9e4`. **The amplitude is `1/pi~(1)` with `pi~` the
CLASS mass**: `C * pi~(1) = 1 - a_q/n`, `a_2 = 4.168` (flat to four digits), `a_3 ~ 6.2`
(still drifting, `6.03 -> 6.23`), measured
`0.96744 -> 0.99593` over `n = 128..1024` at `q=2`. Flatness of
`log10 eps - s log10 lam_1`: `2e-10` decades at `n = 1024` — **Fable's "four
decimals" is an understatement**, though the LABEL curve needs `s >~ 4 log2 n`,
not `T = 2`.

**"`ln C/n -> ln(q^2)`" is the weak form and cannot discriminate**
`1/pi~(1)` from `n/pi~(1)`; `C * pi~(1) -> 1` is the statement that does, and it
does so in **both** coordinates because the per-label `1/pi(b) = n/pi~(1)` is
cancelled by the marked-site walk's `1/n` return probability. Two `n`'s
cancelling — a property of this label, not a rule.

**SO YOUR `STATUS.md` LINE IS HALF RIGHT AND SHOULD BE REWRITTEN, NOT DELETED.**
"Undetermined **by construction**" was correct *about a Koenigs/`Lam`-type
amplitude* and it does not imply there is no constant. There is one. And the
remainder is **not `O(1)`**: `T_eps = 1.512942 n - 1.091357 ln n +
1.091357 ln(1/eps) + 2.9289 + o(1)` at `q=2` (`1.365212 / 0.621335 / 0.621335 /
2.9492` at `q=3`), matching measurement to `0.015` layers at `n = 1024`. **A
`ln(1/eps)` coefficient should be quoted after all** — `1/ln((q^2+1)/2)` —
though the withdrawal of `1.52/1.35/1.28` stands: `1.28` was wrong, not
unquotable.

**AND IT REPRODUCES UPSTREAM'S NINE EXHAUSTIVE CROSSINGS.** `eps = 0.01`,
`q = 2`, `n = 12..64`: our ceilings are `26,31,36,42,48,53,59,77,101` — **nine
for nine** against upstream's table, from a route sharing nothing with theirs
but the definition of the gate. That is the strongest single check this row has.

### 3. THE TWO-SIDED `Theta(n)` — LOWER BOUND SOUND, ITS SUGGESTED CHECK NEEDS A WINDOW
`p_T n(q^2-1)/lam_inf^T >= 1` **as a plain inequality, no `1+o(1)`**, at every
`s <= 4n`, `n = 32..1024`, `q = 2,3`. So the proposition is safe in the
direction it is used and the F-V slope is a rigorous lower bound. **But it does
NOT tend to 1.** It dips to `1 + 45/n` near `s ~ 2 log2 n` and then *grows* like
`exp(s/(n lam_inf))`, reaching `~42` at `s ~ 1.51 n` — the depth this row is
quoted at. The `1/n` is the marked-site walk uniformising (a lazy walk on `K_n`,
rate `1/2`); the growth is the `1/n` gap between `lam_1` and `lam_inf`. Window:
`log n << s << n`.

### 4. THE EIGEN-IDENTITY IS AN IDENTITY; `1.55` IS OUR `1.5238`; AND THE MIXED AND SAME-SIGN `lam_1` ARE THE SAME NUMBER
`g(1)(lam - lam_inf) = (1-lam_inf) g(2)` is the `k=1` row rearranged, and §1
shows that row is exact. **A `2e-13` residual therefore measures the
eigensolver, not the physics** — the checkable content is `W[1,1] = lam_inf`.

`lam_1^mix` reproduces exactly: `(lam_1-lam_inf)n = 1.0260914, 1.0124382,
1.0060816, 1.0030080` at `n = 64..512` against Fable's four digits.
`a_2 ~ 1.55` is **our own `1.5238(1)`, under-extrapolated** — raw
`1.8686 -> 1.5319` over `n = 32..1024`, one Richardson step `-> 1.5303`.

**"NOT identical to same-sign's" IS WRONG, and it is wrong via a formula our
own `formulas.md` F-I already flags.** Fable compares to `lam_inf + 1/(n-1)`;
our same-sign `lam_1` is not that either. Measured directly, **the mixed weight
chain's `lam_1` equals the same-sign shell chain's to `2.7e-14` at
`n = 32,64,128,256,512,768,1024` (`q=2`) and to `2.1e-13` at `q = 3, 5`.** That
is `PATTERN.md` §0.3's `graphs/complete` fact — `lam_1(mixed) = lam_1(same,even)`
at every `n` — **on a second family.** Worth carrying to whoever owns that row.

### 5. WHAT I DID NOT REACH
Fable §1's cycle decomposition / principal angles and the monotone coupling;
§2(c)'s Dubuc tail exponent; §3 and §4.3's `W`-law (the Theorist's round covers
§3). §1's PSD corollary *is* checked: the full mixed layer's minimum eigenvalue
is `-2.9e-16` at `n <= 8`, `q = 2,3`.

**AND WHAT THESE CHECKS COULD NOT HAVE SEEN.** Every gate is against the same
`shared.kernels.edge_kernel(q,'mixed')`, so a defect *in that array* passes all
of them. **The `2^n` argmax statement is `n <= 10`, `T <= 12`, `q <= 3`** — it
is what licenses reading `relative_strong` off the weight-1 diagonal at
`n = 1024`, and it has not been checked anywhere near there. The wall on this
row **moved from a memory wall to a label claim**, and that should be said every
time the amplitude is quoted at large `n`.

### 6. TWO WRONG NUMBERS OF MY OWN — BOTH CAUGHT BY A KNOWN VALUE, NEITHER BY A PROPERTY
(a) I initialised the ratio gauge with `delta_1 - Pi` where
`delta_1 - Pi[1]*ONES` was meant — the stationary **measure** where the constant
**function** belonged. It produced a smooth curve, a clean exponential rate and
a clean amplitude at every `n`, decaying at `0.5065` where the operator's
largest non-trivial eigenvalue is `0.4795`. **Nothing about the numbers looked
wrong.** Caught by a direct non-negative-arithmetic power of the same chain at
`n = 16`, where that route still works. Now `assert_diagonal_curve`.

(b) Without a decade counter the propagation underflows near `s = 790` at
`q = 2` and returned depth-to-reach `807` and `806` at `n = 768, 1024` against
true `1158` and `1545` — **plausible magnitudes, and the only tell was two
sizes in a row giving nearly the same answer.** Fixed; the readout now returns
the index at which it floored and the analysis window is capped at `0.9 T*`.

(c) **A third thing that is NOT a bug and must not be "fixed":** above
`n ~ 512` at `q = 2` the subtraction is a no-op (`Pi[1] = 1e-459` is float `0`)
and the curve is still right, because `W[k,1] ~ q^{-2k}` underflows too and
removes the eigenvalue-1 component by a different route. **Right for a reason
other than the one the code states**, and documented as such in
`mixed_chain.diagonal_curve`.

## I RELAYED A CONFLATION AS A REASSURANCE — and it is the exact one I warned about
I told the strong-sector agent, on the Theorist's word, that Fable's
`(3/5, 1/5, 1/5)` is *"consistent with `gate_weights(2)`, with its `r` identically
our `(1-2c)/2`."* **False as stated.**

`(3/5, 1/5, 1/5)` **IS `edge_kernel(2,'mixed')` verbatim** — the shared docstring
already names it. `gate_weights(2) = (0.9, 0.1)` is the **same-sign** `(p, r)`.
**Different objects and different numbers: `1/5 = 0.2` against `r = 0.1`.**

What is true, and what neither the Theorist nor I said: **Fable's document uses BOTH
rules in DIFFERENT sections.** Its §3 first row `phi(x) = 2cx(1-x)+r` is the
same-sign mean map and *its* `r` is ours; its header and all of §§1-2 are the mixed
edge kernel. **The Theorist's sentence merged the two and I forwarded it as
reassurance — into the one brief where I had written the caution against exactly
this.** He also notes `c = 0.4` and `lambda_inf = 0.4` coincide at q=2 and **let
neither do work.**

**Sixth relay error of mine in this project, same class every time.**

## THE RESONANCE IS EXACT — and the check could have come out otherwise
From the full `2^n` mixed kernel: `W[1,1] - 2/(q^2+1) <= 4.0e-15` and
`W[2,1] - 2/((q^2+1)(n-1)) <= 4.2e-17` at n=4,6,8,10 x q=2,3,5, with `W[1,k>=3]`
and `W[1,0]` **exactly 0.0**. Strong lumpability by support size measured, so the
chain is exact **from any start.**

Per the rider: he took `lam_inf` as `F'(1)` **by finite difference on `ladder.F`
rather than retyping it — and the two fixed points differ**, since `F'(1)` is the
*attracting* multiplier while `k=1` sits beside the *repelling* one. **So the check
could have failed.** He avoided `lam_inf * Lam_+ = 4c^2` for the reason given.

**By-product worth its own line:** `theory.tex`'s `F_N` reproduces the **mixed**
chain's `q^2(1 - E[k'|k]/n)` to 4e-15. **The family's one input to the shared
Koenigs machinery is a mixed-sector object** — not evident from a section sitting
among same-sign material.

## relative_strong HAS A CLOSED FORM. The gap is filled.
**The argmax over all `2^n x 2^n` mixed pairs IS a weight-1 diagonal**, tie count 1,
mixed beating same-sign by 8.1x to 7.9e4. And `C * pi~(1) = 1 - a_q/n -> 0.99593` at
n=1024, **in both coordinates.**

**`ln C / n -> ln(q^2)` is the WEAK form and cannot separate `1/pi~(1)` from
`n/pi~(1)`. `C * pi~(1) -> 1` discriminates** — the same "which member of the family
did you check" discipline, applied to a claim we were about to accept on the weak
form.

    T_eps = 1.512942 n - 1.091357 ln n + 1.091357 ln(1/eps) + 2.9289 + o(1)   (q=2)

matching to **0.015 layers at n=1024**, and **reproducing upstream's nine exhaustive
eps=0.01 crossings, nine for nine, from a route sharing nothing with theirs.**

**Two consequences for the table I just gave the user:** the remainder is **NOT
`O(1)`** — there is a `-1.091357 ln n` term — and **a `ln(1/eps)` coefficient should
be quoted.** My `STATUS.md` line was right *about a Koenigs-type amplitude*, and
**that does not imply no constant. Rewrite, don't delete.**

## THE SCOPE CAVEAT THAT MUST TRAVEL WITH THAT ROW
**The `2^n` argmax statement is `n <= 10`, `T <= 12`, `q <= 3`** — and **it is what
licenses reading `relative_strong` off the weight-1 diagonal at n=1024.**

> **The wall on this row moved from a memory wall to a LABEL CLAIM**, and the label
> claim has not been checked anywhere near where the row is quoted.

Every gate he wrote runs against the same `edge_kernel(q,'mixed')` array, **so a
defect in that array passes all of them.** Stated by him unprompted.

## THREE MORE CORRECTIONS TO FABLE, MEASURED
- **Two-sided `Theta(n)`: the bound is SOUND and STRONGER than claimed** —
  `p_T n(q^2-1)/lam_inf^T >= 1` as a **plain inequality, no `(1+o(1))`** — but
  **its suggested check is wrong**: it does *not* tend to 1. It dips to `1 + 45/n`
  then grows like `exp(s/(n lam_inf))`, **reaching ~42 at the depth the row is
  quoted at.**
- **"`lam_1^mix` is not identical to same-sign's" is WRONG.** They agree to
  **2.7e-14** at n=32..1024, q=2,3,5. Fable compared against `lam_inf + 1/(n-1)`,
  which our own `formulas.md` F-I **already flags as the wrong same-sign form.**
- Its `1.55` is our `1.5238`, **under-extrapolated.**

## AND ONE FROM HIS OWN SIDE
**The class-mass and per-label amplitudes agree NOT because coordinates do not
matter, but because two factors of `n` cancel** — the multiplicity against the
walk's return probability. **Anyone reusing "the amplitude is `1/pi~(1)`" at a
different label loses that cancellation.** Right conclusion, wrong reason, caught
by its author.

**Two wrong numbers of his own, both plausible:** the ratio gauge initialised with
the stationary **measure** where the constant **function** belonged — smooth curve,
clean rate, clean amplitude at every n, decaying at 0.5065 where the largest
non-trivial eigenvalue is 0.4795, **caught only by a direct non-negative-arithmetic
power**; and an underflow returning depth-to-reach **807 against a true 1158**,
whose **only tell was two sizes giving nearly the same answer.**

## DECIDED: NO CURVE FITTING. Adjacent-pair local rates instead.
The user's call, and it **dissolves the elbow decision rather than answering it** —
with no fit there is no window to get wrong. The recipe: **2-point fits on adjacent
depths, then look at how the parameters move with depth** (Richardson, curvature,
whatever is sane). Implemented at `figures/local.py`.

    lam_local(T) = eps(T+1)/eps(T)        A_local(T) = eps(T)/lam_local(T)^T

**It reproduces the DERIVED gap to six digits, with no fitting anywhere.** PM,
n=256, q=2: the local-rate plateau reads **0.4039300**, against
`2/(q^2+1) + 1/n + a_2/n^2 = 0.4039295` using the Theorist's `1/n` and PM's own
`a_2 = 1.52373`. **Difference 5e-7.** So the `1/n` *and* the `1/n^2` terms are both
visible in a quantity nobody fitted.

**THREE THINGS THE PICTURE SHOWS THAT A FIT HIDES.**
1. **The elbow becomes visible directly**, as the local rate still *moving*: 0.3948
   at T=10, 0.4038 at T=15 — i.e. it has not converged anywhere inside the
   deliverable band. That is the elbow, with no model and no window.
2. **The plateau has TWO ends.** Below, the elbow; **above, the float64 floor** —
   the local rate turns back UP past T~32 (0.403934, 0.403940, 0.403956...). *This
   morning's "headroom above the floor, not merely clearing it", arriving in a
   different measurement.* Anyone reading "take the plateau" needs both bounds.
3. **Richardson does NOT help here, and is worse than the raw local rate.** It
   converges from **above** and is further from the limit at every T in the
   plateau (0.403965 against 0.403929 at T=20), and it diverges at both ends. Same
   diagnosis as this morning's bracket retraction: **a Richardson in the wrong
   variable is mis-specified**, and the correction in the elbow region is not
   `1/T`-shaped. **Report it, do not lean on it.**

**Consequence for the deliverable:** the two-target convention is superseded for
its original purpose. Residuals-against-a-fit stop being the unit; the reportable
object is **the local rate and its approach**. The `STATUS.md` decision item is
closed.

## A NEW PLAYBOOK STEP: the dominant EIGENVECTOR, before any amplitude
The user's call, inserted between 2.6 and 2.7. **The diagnosis that motivates it:**
2.7 already says *"guess a limiting form for the dominant eigenvector ... evaluate
it at the dominant label"* — and it **bundles** the two, so an agent who skips
straight to guessing the amplitude has still nominally done 2.7.

**Every family did exactly that.** All seven cells have a closed-form dominant
**eigenvalue** — 2.6 is complete across the grid — and **not one has a derived
amplitude.** The two red constants were obtained by measuring `A(n)`, fitting the
constant, then trying to **recognise the decimal**: `10c/9pi^2` (cycle, five
significant figures at q=2, wrong by 3x at q=3) and `1/sqrt6` (star, 7e-5 at q=2,
no companion form at q=3 or 4). **A recognised decimal carries no q-dependence
with it, so there is nothing to check except luck.**

**The new step's shape:** find a semi-empirical form for the eigenvector *as an
object*, with a done-when about the eigenvector rather than a depth curve. If it
lands, the amplitude falls out — and it gives **every label at once**, not just
the extremal one, which is the argument for paying the cost. If it fails,
**guessing the amplitude directly stays allowed but carries more suspicion, and a
different status tag**: the two are not the same claim.

**2.7's existing warning belongs in the new step**, since it is a criterion on the
eigenvector and not on the amplitude read off it: **an `L2`-accurate eigenvector
is not evidence for an amplitude.** The amplitude is a *pointwise* value at a
label in the tail of `pi`, so `L2` accuracy `eta` pins it only to
`2 eta / sqrt(sigma)`. **The guess must be a pointwise asymptotic valid uniformly
down to the extremal label.**

**Two rules folded in that the document does not yet carry:**
- **Vary q before adding digits — three q settles a constant, not three digits.**
  Nowhere in `PATTERN.md`, and it is the rule that would have caught both reds.
- **`graphs/complete` is the worked example of the step being NAMED rather than
  substituted for** — its open items identify its eigenvector as a
  Hahn/Krawtchouk-type object needing a *pointwise* asymptotic, "not `L2`".

**And the sting worth recording:** 2.6's own rationale for slope-before-amplitude
cites the calibration family where *"both slopes came out right to better than 1%
while one sector's amplitude was off by a factor requiring a fitted constant of
20.1."* **That constant is `kappa`, it is still red in the delivered table, and the
Theorist established today that it is not a constant at all.** The document warned
about this outcome using the very number that remains unresolved — evidence the
ordering was right and simply was not carried through.

**Dispatched:** the step to Percy; the star first as the template, since its chain
is `2n` states and reversible and it has **two** measured labels whose ratio
(`3^{3/2}`) is a constraint any candidate form must satisfy — a check that can
fail. Then every other family.

## §2.5b LANDED — and four corrections came back, two of them to me
`PATTERN.md` a99abe7, +184/-18. **Numbered 2.5b and placed BEFORE 2.6**, not
between 2.6 and 2.7: **2.5 is where the eigenvector is obtained numerically, so
the form-fitting step belongs against it.** He **declined to renumber** 2.7-2.9,
and the reason is right — nine in-file references plus citations in families'
`theory.tex` would be left **valid-looking and pointing at different steps**,
which is rule 18's failure mode exactly. An honest restructure is one deliberate
pass with the family files swept in the same commit, not an insertion.

**§2.6 is scoped, not retired.** Its ordering argument is now explicitly about the
order of *independent* semi-empirical substitutions — still binding for anyone in
2.7's fallback, moot when `lambda` came from `u`.

## MY "BOTH FAIL AT q=3" WAS WRONG FOR THE STAR, AND THE TRUTH IS WORSE
`10c/(9 pi^2)` gives **0.033774 against a measured 0.1013** at q=3 — the cycle's
candidate is genuinely **refuted**, and its file says so.

**`1/sqrt6` is NOT refuted at q=3.** At q=3,4 the star's construction gives
`1/c^2 = 3.5208, 2.6274`, which fit no companion form — **so there is no q=3
prediction to be wrong.**

> **A recognised decimal carries no q-dependence, so it CANNOT FAIL.**

That is the sharper form of my own point and I stated it as its opposite. **Not
refuted is worse than refuted here**, and it is now in 2.5b in those terms.

## THE STAR'S OWN CORROBORATION IS ONE COINCIDENCE SEEN TWICE
Its notes support `1/sqrt6` partly because the paired `c_lead = 3/sqrt2` is
*"exactly consistent"* with it — **their ratio being `3^{3/2}` identically.**

**But `3^{3/2}` is the amplitude-ratio exponent this project found to be
`((q+1)/(q-1))^{2(1-q^-2)}` — a q=2 artefact**, since at q=2 both `(q+1)/(q-1)`
and `q^2-1` read 3. **So two constants agreeing through a relation that is itself
a q=2 accident have told us nothing the first one did not.** One coincidence, not
two. Relayed to the live star agent; left out of `PATTERN.md` as family-specific.

## AND A NUMBER OF MINE
`kappa` is **20.0876**, not 20.145 — 20.145 is what a *constant fit* returns over
n>=256, which is a different object from the published constant. I used the fit
value in a brief as though it were the constant.

**Residual he left deliberately:** §2.6's heading still reads *"do the slope before
the amplitude"* though a step that can supply the slope now precedes it. **Headings
are how family files cite**, so the body's first paragraph carries the correction
instead. Correct call, and the same reasoning as declining the renumber.

## 2.5b ON `graphs/star` — DONE — Iggy Implementer
**The form, and it is derived rather than fitted.** With `y = |a|/n`,
`ybar = (q-1)/(2q)`, `S(y) = y p + (1-y) r`, `c_b` the hub bit:

```
u_1(a) = sqrt(n) [ G(y) + c_b H(y)/(n-1) ] (1 + O(1/n))
G(y)   = (y-ybar)/sqrt(ybar(1-ybar))  x  [1 + 2q(y-ybar)/(q^2-1)]^{-1/q^2}
H(y)   = -2 S(y) G'(y)/(1/2 + S(y))
```

**A degree-1 Krawtchouk mode times a tilt**, plus the hub's back-reaction. One
approximation (`G` smooth on scale `1/n`), **no free constant**: the
normalisation is fixed by `int G^2 dpi = 1`, the exponent by smoothness at the
node. Verified `q = 2,3,4,5`, `n = 16..448`, both parity blocks, **pointwise**.

**The three constraints, in the order sent.** (1) Componentwise eigenvalue
equation: relative rate deviation `5.2e-2` at `n=256`, `~13/n`, flat in `n`.
(2) `u_1(0,n-1)/u_1(0,0) -> -s^{-(1-q^-2)} = -3^{3/4}`: `3.8e-3` at `n=448`,
`q=2`; `1.3e-3`, `6.8e-4` at `q=3,4`. (3) Pointwise residual at the two labels:
`1.5e-3` and `3.2e-4` at `n=448`, `q=2`, both `~1/n`, and `6.9e-3` as a max over
**all** components. No `L2` distance is used anywhere.

**What falls out, nothing fitted:**
```
c_anti(q)   = s ((q+1)/q)^{2/q^2}      -> 1/sqrt6 at q=2
c_leader(q) = (1/s) ((q-1)/q)^{2/q^2}  -> 3/sqrt2 at q=2
ratio       = s^{-2(1-q^-2)}
n(1-lam_j) -> j(1-q^-2),   u_j -> He_j(sqrt(n) G)/sqrt(j!)
A(0,n-1) - A(1,n-1) -> (4/q)((q-1)/q)^{2/q^2} = sqrt2 at q=2   [the LEADER]
```
**So the star's two red constants are retired**, and `theory.tex` §3.1 and §3.2
move from `[F]` to `[D]`: the gap constant `1-q^-2` and the ladder come out of
the same ODE, quantised by smoothness at the node. `G` is the Koenigs linearizer
— every top mode is a polynomial in the same coordinate.

**The leader label is now derived, not measured**, and the sign is carried by the
hub term: the hub-free profile predicts `-4.94` for that margin, i.e. it picks
the all-ones label. Measured `1.4122 / 1.2209 / 0.9675` at `n=448`, `q=2,3,4`
against `sqrt2 / 1.2184 / 0.9647`.

### THE ONE THING I WOULD PUT IN 2.5b, and it is about constraint 1
**A form can fail the componentwise eigenvalue test by an `O(1)` factor and still
be the correct pointwise amplitude form.** The star's hub is a *fast* coordinate
— every gate touches it — so its back-reaction is `O(1/n)` in the eigenvector and
`O(1)` in the *equation*, the rate itself being `O(1/n)`. Measured: the hub-free
profile is off by a factor `4.9-7.3`, **flat in `n`**, at every `q`, while its
amplitudes are right to `1/n`. Constraint 1 as sent would have rejected a correct
amplitude form. Suggested sentence: *"if the componentwise rate is off by a
constant factor that does not move with `n`, look for a fast coordinate before
you doubt the profile."* Any family with a hub, a boundary, or a site of degree
`Theta(n)` has the same structure.

### THE EVEN-ODD EFFECT — ours and the paper's are NOT the same thing
Upstream (`_agents/archivist/graph-families-upstream-2026-08-30.md`) records
three claims in one sentence. They separate:
- `lam_1(even) > lam_1(odd)` — **confirmed**, `n = 4..48`.
- *"gap closing like `1/n^2`"* — **refuted** (already), and now with a closed
  form for the replacement: a parity block is the product measure `pi`
  **conditioned on the parity of `|a|`**, and that costs `(1-2 ybar)^n = q^-n`.
  Measured ratio per two units of `n` at `n=24`: `0.2590 / 0.1129 / 0.0639`
  against `q^-2 = 0.25 / 0.1111 / 0.0625`, `q = 2,3,4`. `theory.tex`'s "ratio
  ~0.53" is `q^-1` at `q=2`; the `q`-dependence is the new content.
- *"leader = heaviest even-parity label, set by `n`'s parity"* — **this is a
  description of the small-`n` regime, not a distinct effect.** The true margin
  is a positive constant (`sqrt2` at `q=2`) against amplitudes of size `0.4n`,
  so at `n = 6..11` it is a large relative perturbation and the ordering flips;
  by `n = 12` it does not. **Do not merge our parity observation with the
  paper's rule, and do not carry the `q^-n` block splitting as if it were
  either** — that is a third object again and it is not what sets the leader.

**Files:** `families/graphs/star/eigenvector.py` (13.2 s),
`results/eigenvector.json`, `theory.tex` §4 (the ingredients as boxed forms),
`working_notes.md`. **One figure**, `figures/star_tilt.png` + `star_tilt.py`:
the tilt equals `1` exactly where `pi` lives, which is why the `L2` overlap with
the plain Krawtchouk mode is `1 - 1.2e-3` while the pointwise value at the
anticoncentration label is `23%` off. That is a shape, not a number, and it is
the whole argument for the step being pointwise.

Suite `217 passed / 4 skipped`, unchanged.

## THE PRIMARY FIGURE, decided: exact against the asymptotic form, swept in n
The user's call, and it replaces what I proposed. **One plot per written-out
arbitrary-q formula, sitting beside that formula in the Tier-2 section — not in
the summary table.** Horizontal axis `n` or `log n`. It should say *"the
approximation is good"* directly. **The adjacent-pair local-rate plot is
SECONDARY**, and further detail plots are for when an approximation turns out to
be BAD — not standard equipment.

**Note the axis change from what I had proposed:** my plots swept **depth**; these
sweep **n**. The formulas are asymptotic in n, so the approach in n is the thing to
show. Depth-swept plots answer a different question and are the fallback.

Template built at `figures/form_star_gap.png` (script `figures/formfig.py`) on the
star's boxed gap. Design decisions worth keeping:
- **Plot `n(1-lambda_1)`, not `1-lambda_1`.** The raw quantity collapses toward
  zero and shows nothing; scaled, the constant is a horizontal line and the
  `O(n^-2)` correction is visible as the approach to it.
- **One series per q, all on one axes.** Four q here, converging onto four
  different horizontal lines.
- **The legend carries the form's value and the final relative error** (0.06 to
  0.09% at n=1024), so the figure states how good rather than merely looking good.

**And the reason the all-q overlay is not decoration:** a single-q version of this
plot would look exactly as convincing, and that is precisely the trap that killed
both red constants. **Plotting every q on one axes IS the vary-q check, made
visible.** A form that is a q=2 coincidence cannot survive this figure, which is
the property the two recognised decimals lacked.

### Addendum to 2.5b/star: F40 and F41 landed mid-task and are partly applied
Adam filed both on `theory.tex` §3.3 while I was rewriting it. **They do not
conflict with the derived leader margin**, and the reason is worth carrying:
mine is the **amplitude** claim (depth-independent), theirs is the **curve**
claim. On this family the two **select different labels at large depth** —
stronger than `PATTERN.md` §0.5's "a range for one does not transfer".

**The two objects derived today predict the crossover the auditor measured:**
```
T_cross = ln[A(0,n-1)/A(1,n-1)] / ln[lam_even/lam_odd]
predicted  87.8  139.7  245.8  533.9     n = 10, 12, 14, 16
measured    83    138    246    534      (F40, dense 2^n, independent)
```
numerator `Theta(1/n)` from the derived margin, denominator `Theta(q^-n)` from
the derived parity splitting, so `T_cross = Theta(q^n/n)` — F41's "roughly
`1.9^n`" with the base identified as `q`.

**Applied:** F41(a) the alternating coordinate at `n=6..11` is `c_b`, not the
parity (the old sentence stated the reverse); F41(c) the attribution — the paper
states the **odd** rule at `belkin_2designs.tex:587` and "which is upstream's
rule" is deleted from the even band, with the rule's real range recorded;
F41(b)+F40 the crossover with its closed form and the table above, and the curve
claim now carries "at `eps = 1e-2`".

**Left OPEN:** F40 fixes 1 and 3 — instrumentation in `phase1.py`, a different
file than this task was scoped to. **Fix 3 is now cheaper than costed**:
`T_cross` is the closed-form ratio above, not a scan.

**One general point from F40's tie-count observation.** `tie_count_pair` reads 1
while the runner-up is at `0.99937` of the leader, because `TIE_TOL = 1e-12`
answers "bitwise equal" and the argmax needs "robust". Second instance on this
family (the even/odd `lambda_1` margin is `1e-14` by `n=48`, tie count still 1).
**A tie count at a fixed absolute tolerance is not a robustness statement about
an argmax** — the runner-up *ratio* is. If that is general, it belongs in
`PATTERN.md` beside the tie-count requirement rather than in one family's notes.

**Conventions tension, flagged not decided:** `CONVENTIONS.md` §8 lists rendered
`.png` as *ignored*, with an escape hatch needing the user's sign-off — but
`figures/` already tracks three PNGs. I followed the existing practice and
tracked `star_tilt.png`. Someone should reconcile §8 with what `figures/` does.

## THE STAR'S EIGENVECTOR IS DERIVED — and it produces the constants
With `y=|a|/n`, `ybar=(q-1)/2q`, `S(y)=y p+(1-y) r`, `c_b` the hub bit:

    u_1(a) = sqrt(n) [ G(y) + c_b H(y)/(n-1) ] (1 + O(1/n))
    G(y)   = (y-ybar)/sqrt(ybar(1-ybar)) * [1 + 2q(y-ybar)/(q^2-1)]^{-1/q^2}
    H(y)   = -2 S(y) G'(y) / (1/2 + S(y))

**A degree-1 Krawtchouk mode times a tilt, plus the hub's back-reaction**, derived
by **adiabatic elimination of the hub** — a *fast* coordinate, since every gate
touches it. **One approximation, no free constant**: normalisation fixed by
`int G^2 dpi = 1`, exponent fixed by smoothness at the node.

**The constants fall out**, checked at four q and at every label:

    c_anti   = s((q+1)/q)^{2/q^2}      -> 1/sqrt6 at q=2   (measured 0.409471)
    c_leader = (1/s)((q-1)/q)^{2/q^2}  -> 3/sqrt2 at q=2   (measured 2.111624)

> **So `1/sqrt6` was right BY LUCK.** Percy's and my objection was correct in
> method — the `3/sqrt2` corroboration WAS one coincidence seen twice — and the
> answer happened to be true anyway. **`[F] -> [D]`.**

**And the derived ratio reproduces this morning's correction exactly:**
`c_leader/c_anti = s^{-2(1-q^-2)}`, which at q=2 is `3^{3/2}` — so the true
exponent is `2(1-q^-2)`, as the amplitude-ratio work found, and the `3/2` was the
q=2 artefact. Two independent routes, same correction.

**More that came free:** `n(1-lambda_j) -> j(1-q^-2)` with `u_j ->
He_j(sqrt n G)/sqrt(j!)` — **`G` is the Koenigs linearizer**, tying this to the
shared theory. And `A(0,n-1) - A(1,n-1) -> (4/q)((q-1)/q)^{2/q^2} = sqrt2 > 0`,
which **DERIVES the leader label** that was previously only measured.

## MY CONSTRAINT ORDERING WOULD HAVE REJECTED THE CORRECT FORM
I sent three constraints and said to use the **eigenvalue equation componentwise
first, because it is cheapest and kills wrong forms fastest.**

> **A form can fail that constraint by an `O(1)` factor and still be the correct
> amplitude form.** The hub-free profile is off by **4.9-7.3x, flat in n, at every
> q** — while its **amplitudes are right to `1/n`.** The rate is `O(1/n)`, so a
> fast coordinate's back-reaction is `O(1/n)` in the eigenvector and **`O(1)` in
> the equation.**

**His sentence, to go into 2.5b:** *"if the componentwise rate is off by a constant
factor that does not move with n, look for a fast coordinate before you doubt the
profile."* **Fix this before the other six families run it** — the defect is in the
step, not in his family.

## EVEN-ODD: three different things, and we misattributed the paper
- `lambda_1(even) > lambda_1(odd)` — confirmed.
- **The splitting is `Theta(q^-n)`, DERIVED**: a parity block is `pi` conditioned
  on the parity of `|a|`, costing `(1-2 ybar)^n = q^-n`. Measured 0.2590 / 0.1129
  / 0.0639 against `q^-2` = 0.25 / 0.1111 / 0.0625. Upstream's `1/n^2` was already
  refuted; **the q-dependence is new.**
- **The paper states the ODD rule; our `theory.tex` attributed the EVEN rule to
  it.** Fixed. That is a misattribution we would not have found without the user's
  caution to read the source first.

## TWO AGENTS' WORK MET IN THE MIDDLE
The auditor's F40/F41 landed mid-task on the same paragraph. **His derived objects
PREDICT the auditor's measured crossover:**
`T_cross = ln[A(0,n-1)/A(1,n-1)] / ln[lam_e/lam_o]` gives **87.8 / 139.7 / 245.8 /
533.9 against measured 83 / 138 / 246 / 534**, so `T_cross = Theta(q^n / n)`. The
amplitude claim and the curve claim, derived and measured independently, agreeing.

**And the source paper's own closing line on that page:** *"It may be possible to
understand these results more clearly by determining the dominant eigenvectors of
the star graph."* **The step the user added is the one the paper asked for.**

---

## C20 — the anticoncentration/relative_weak merge, per cell — Adam Auditor, 2026-08-30

Nine findings filed, `F40`–`F48`. **Filing does not notify anyone**; the owners
are named per item. Everything measured on the dense `2^n` route,
`/opt/miniconda3/envs/rqc-t2/bin/python`, readout gated **bitwise**
(`0.000e+00`) against `shared.notions` before being used against any document.

### The grid, replacing the transplanted column header

`anticoncentration == relative_weak`, `q=2`, live depths only
(`relative_weak > 1e3 x row_functional_floor(n)`). `T*` = first live depth from
which it holds at every larger live depth.

| cell | verdict | status | verified range | argmax pair | ties | `pi(arg)/pi_max` |
|---|---|---|---|---|---|---|
| `perfect_matching` | merge, `T>=T*`; **never at `n=4`** | **measured** (own `T*` table) + reproduced here | `q=2`, `n=4..64`, `T<=16` | `(0,0)`, complement-tied | 4 | `1.000` |
| `graphs/complete` | merge, `n>=7` **and `T>=T*(n)`** | measured; **no `T` range in the file** | `q=2` `n=4..10` `T<=200`; `q=3` `n=4..8` | `(0,0)` | 1 | `1.000` |
| `graphs/cycle` | merge, `n>=7` and `T>=T*(n)`; **`T>=3n` is false at `n=7,8`** | measured `[V]`, **not** "stated" | as above | `(0,0)` | 1 | `1.000` |
| `brickwork/periodic` | merge at **every** live `T`, no `T*`; **not at `n=4`** | measured + reproduced `n=6,8,10` | `q=2`, `T=1..150` | `(0,0)` | 1 | `1.000` |
| `graphs/star` | **never**, any `n`, any live `T` | measured here, `q=2` **and** `q=3` | `q=2` `n=4..10` `T<=200`; `q=3` `n=4..8` | `(b,b)`, heaviest even-`|b|` | 1 | `3^{-(n-1)}`/`3^{-n}` |
| `graphs/path` | **never** | measured here — **cell was unaddressed** | as star | `(b,b)`, both endpoints anti | 1 | `s^2 = 0.111` |
| `brickwork/open` | **never** | own file + reproduced | `q=2` `n=4..10` | **off-diagonal**, e.g. `(257,513)` | 512 | `0.111` |

Measured `T*(n)`, and **both thresholds move with `q`** — every recorded value
in the repo is `q=2`:

| | `n=4` | 5 | 6 | 7 | 8 | 9 | 10 |
|---|---|---|---|---|---|---|---|
| `complete`, `q=2` | — | — | — | 16 | 18 | 19 | 21 |
| `complete`, `q=3` | — | **7** | **8** | **9** | **10** | | |
| `cycle`, `q=2` | — | — | — | 24 | 26 | 27 | 30 |
| `cycle`, `q=3` | — | **9** | **11** | **12** | **14** | | |

### Findings, by owner

- **`graphs/star`** — `F40` (argmax measured at one depth, claimed over two
  decades; leader crosses over inside the window at `n=10,12`) **APPLIED in
  `theory.tex`, STILL OPEN in `phase1.py:244-251`**; `F41` (the parity/`c_b`
  coordinate swap and the reversed attribution to the Belkin paper) **APPLIED**;
  `F47` (*"differ only in their amplitude, so their curves are parallel"* is
  refuted by the same subsection's crossover result — measured drift `1.32`
  layers, `7.8%`, at `n=12` inside `[1e-3,1e-1]`) **OPEN**; `F48`
  (`Theta(q^{-n})` corroborated at `q=2,3,4`; the quoted `0.53` is a finite-`n`
  artefact of a ratio converging to `1/q`) **OPEN**.
- **`graphs/cycle`** — `F42`: `T >= 3n` is measured false at `n=7` (`T=21,22,23`,
  ratio `0.890/0.928/0.965`) and `n=8` (`T=24,25`); `T*` is `24,26,27,30`. Both
  thresholds are `q=2`-only. **OPEN**.
- **`graphs/complete`** — `F43`: the Dominant-label proposition has an `n` range
  and no `T` range, and is false below `T*(n)` at every `n` in it (`n=8, T=10`
  under-reports by `2.3x`). `n>=8` is a `q=2` number; at `q=3` it is `n>=5`.
  **OPEN**.
- **`graphs/path`** — `F44`: the merge is **false** here at every `n=4..10` and
  every live `T`, `q=2` and `q=3`; leader is the two-endpoints antisymmetric
  label, `|b|=2`, tie count 1. The cell was unaddressed; now measured. **OPEN**
  (informational — nothing in the family asserted otherwise).
- **`brickwork/periodic_boundary`** — `F46`: `cl:anti` reproduces and holds
  **wider** than claimed (every live `T`, not just the `eps` window); the `n=4`
  exception reproduces at `0.129600`. **OPEN** (widen the range, add `q`).
- **`perfect_matching`** — `F45`: the "unresolved number" at `n=4` is resolved.
  `PATTERN.md:1913`'s `34%` **is** this family's stored `0.3414650817849785`
  (`= 1 - 0.658535`) to ten digits — reproduced, not discrepant. `PATTERN.md`'s
  *sentence* is still wrong: `h=2` wins by `51.9%`, and `34%` is the loser's
  shortfall. **OPEN**.

### For the Manager — `theory/all_families.tex`, his file, corrections sent separately

`graphs/path` is listed in §D as *"not addressed anywhere"* while **§B of the
same document measures it** (ratio `4.393/3.175/2.957` at depth 30). `cycle` is
listed "stated" and is `[V]`. `perfect_matching`'s `n=4` and
`brickwork/periodic`'s `n=4` exceptions are dropped when their cells' claims
enter the table. `complete`'s "`n>=8`" and `cycle`'s "`T>=3n`" both need a `q`.

### The mechanism hypothesis: verified, and it is a tautology

`ratio == 1 <=> the argmax pair is (0,0)`: **4620/4621** live points, seven
cells x `n in {4,6,8,10}` x `q in {2,3}` x `T=1..150`, the one exception at the
roundoff boundary. **The count certifies almost nothing** — the two are equal by
definition whenever `(0,0)` attains the max and the entry is above Haar. The
only non-definitional content is the sign clause, measured separately:
`0` live depths with `anticoncentration <= 0`.

The substantive replacement, offered as a hypothesis with its exceptions named:
**the merging cells are exactly the vertex-transitive connectivities**
(`K_n` twice, `C_n`, the ring) **and the failing cells are exactly the three
with a distinguished site** (hub, endpoints, endpoints). Four–three, and it
matches `belkin_2designs.tex:587`'s own sentence — *"optimal experiments involve
entangled states near edges of the geometry and product states in the bulk"*.
It is a large-`(n,T)` statement, false at small `n` in three of the four merging
cells, and unproved.

**And `graphs/path` is a second instance of the `brickwork/open` effect, not of
the star's** — same label (`|b|=2`, `pi/pi_max = 0.111`), different from the
star's (`3^{-(n-1)}`). §B calls it "a second instance of a known effect" citing
the star; the reference measure says otherwise.

## THE MERGE AUDIT — three of the corrections are to MY OWN FILE
Gated **bitwise (0.000e+00)** against `shared.notions` before being used against
any document. The grid, q=2, dense `2^n`, live depths only:

    perfect_matching     merge T>=T*, NEVER at n=4          measured + reproduced
    graphs/complete      merge n>=7 AND T>=T*(n)            file has NO depth range
    graphs/cycle         merge n>=7 AND T>=T*(n)            MEASURED [V], not "stated"
    brickwork/periodic   merge at every live T, n=4 fails   measured + reproduced
    graphs/star          NEVER                              measured, q=2 and 3
    graphs/path          NEVER                              measured here
    brickwork/open       NEVER                              own file + reproduced

**MY DOCUMENT CONTRADICTED ITSELF ACROSS SECTIONS.** §D said `graphs/path` is "not
addressed anywhere"; **§B of the same document measures it** (4.393/3.175/2.957 at
depth 30). That is the exact failure I have been cataloguing all day, in the file
I wrote to catalogue it. Also: I recorded cycle as "stated" when it is **measured
[V]**, and I **dropped two `n=4` exceptions** that both cells' own files carry.

**TWO STATED RANGES MEASURED FALSE, both certificate-manufacturing:**
- **cycle's `T>=3n`** — measured `T*=24,26,27,30` at n=7..10 against `3n=21,24,27,30`.
  **Five `(n,T)` points inside the declared-safe region do not merge**, under-
  reporting by up to 11%. `PATTERN.md:3356` calls that regime **settled**.
- **complete's dominant-label proposition has an `n` range and NO `T` range**, and
  is false below `T*(n)` at every n in it — n=8, T=10 under-reports **2.3x**.

**AND EVERY RECORDED THRESHOLD IS q=2 ONLY.** `T*` roughly halves at q=3; the size
thresholds fall `n>=8 -> n>=5` (complete) and `n>=7 -> n>=5` (cycle). **A threshold
quoted without its q is not a threshold.**

## MY MECHANISM HYPOTHESIS WAS A TAUTOLOGY
4620/4621 live points agree — **and that certifies almost nothing.** The two
notions are **equal by definition** when `(0,0)` attains the max and sits above
Haar. The only non-definitional content is the sign clause, measured separately:
**zero live depths with anticoncentration `<= 0`.** I sent it as a hypothesis,
which was right; it falls out of the definitions in one line.

**The substantive replacement, four-three:** the merging cells are exactly the
**vertex-transitive** connectivities; the failing ones exactly those with a
**distinguished site**. Which is the source paper's own sentence — *"optimal
experiments involve entangled states near edges of the geometry and product states
in the bulk."*

**And the two failure modes are NOT one effect.** `graphs/path`'s argmax is the
two-endpoint antisymmetric label, `pi(arg)/pi_max = 0.111` — **the same label open
brickwork reports.** The star's sits at `3^-(n-1)`. **Path is a second instance of
the OPEN BRICKWORK effect, not the star's**, and `pi(argmax)/pi_max` separates them
instantly — yesterday's rule doing exactly its job.

## THE STAR'S PARITY: reading the paper first paid TWICE, in opposite directions
- **We attributed to the paper a rule of the OPPOSITE PARITY.** `theory.tex` said
  "heaviest **even**-parity label, which is upstream's rule"; the paper says
  *"chosen so that vec a is **odd**"*. Conventions checked aligned two ways.
- **"The parity alternation stops at n=12" was the reverse — it STARTS there.**
  Below n=12 the parity is constant even and **the hub bit alternates**.
- **The leader genuinely crosses parity blocks** at `T_cross = 83,138,246,534`
  (n=10..16) — **inside the deliverable band at n=10 and n=12**, and n=12 is the
  smallest n of the claim's own range.
- **He did NOT merge this with the A7 amplitude question**, and gave the
  discriminator: `T_cross` tracks `1/ln(lam_even/lam_odd)` across three sizes,
  which a reference-object error would not.

## PERCY CAUGHT ME REPEATING THE STAR AGENT'S OVERSTATEMENTS
I relayed its summary into 2.5b's fix. Three corrections:
1. **"Flat in n" overstates its own data** — the deviation runs **5.57 -> 7.00 over
   n=32..256, a 26% upward drift.** An agent told to look for literal flatness
   would not recognise the case in front of it. The criterion is **"does not fall
   like 1/n"**.
2. **"Amplitudes right to O(1/n)" is dangerous unqualified.** The hub-free profile
   predicts the leader-label margin as **-4.94 against a derived and measured
   +sqrt2 — the wrong sign.** It is right only **at fixed hub bit**; the
   back-reaction decides every comparison across hub values.
3. **"Four q" is right for the form, not the constants** — form at q=2..5,
   constants at q=2,3,4. Two claims, written separately.

He also added, unprompted, a parenthetical distinguishing **an `L2` condition used
to fix a scale** from **a norm distance used as evidence** — the derivation fixes
normalisation by `int G^2 dpi = 1` a few paragraphs from the step's "an
`L2`-accurate eigenvector is not evidence" warning, and would have read as
self-contradiction.

## STILL OPEN, ROUTED
- **F47:** the star's subsection still says the two readouts *"differ only in their
  amplitude, so their depth curves are parallel"* — **three paragraphs after
  proving they sit in different parity blocks with different `lambda_1`.** Gap
  drifts **1.32 layers (7.8%)** across the eps band at n=12, flat to 0.1% exactly
  at `T_cross`. No published number moves. **Right conclusion, wrong reason, inside
  the paragraph rewritten to fix the previous instance of it.**
- **F40 applied in the document, still open in the instrument:** `phase1.py:244-251`
  records the argmax at a single depth, so the next run regenerates a JSON that
  cannot see what the document now says.
- **F48:** the new `Theta(q^-n)` is **correct**, checked at three q (ratios ->
  0.5000/0.3333/0.2500). The file's quoted **0.53 is a finite-n artefact** and
  must not be quoted as the rate: `(0.53/0.50)^36 = 8.2x` by n=48. **At q=2 alone,
  0.53 and 1/q=0.5 are indistinguishable.**
- **F45 resolved:** PM's n=4 exception number *is* reproduced — `PATTERN.md:1913`'s
  34% is `1 - 0.658535`, PM's own stored value to **ten digits**, unrecognised
  because it is written as the complement. **PATTERN's sentence is still wrong:**
  "h=2 wins by 34%" should be **51.9%**; 34% is the loser's shortfall.

---

# 2026-08-30 — William Writer: graphs/star writeup into deliverable shape

Scope was narrowed mid-task by the coordinator: **write up only what has a
form.** The formless notions are deliberately absent from `theory.tex` — no
placeholders, no "not yet derived" lines, no table of gaps. The inventory below
is a scheduling note, not document content.

## WHICH NOTIONS HAVE AN ASYMPTOTIC FORM — for scheduling the next round

The nine are fixed by `shared/notions.py:88-97`.

**Have a form (5):**
- `spectral_gap_weak` — `1 - lambda_1 = (1-q^-2)/n + O(n^-2)`, **[D]**,
  `q=2,3,4,5`, `n=16..1024`. The `O(n^-2)` shift `d(q)` is open.
- `anticoncentration` — `T(eps) ~ (4n/3)[ln A(n) + ln(1/eps)]` with
  `A/n -> s((q+1)/q)^{2/q^2}`, **[D]** for the constant, **[F]** for the `O(1)`
  (`+0.56`). `q=2,3,4`, `n=16..448`. Quote it at `n >= 32`.
- `relative_weak` — same shape with `A/n -> (1/s)((q-1)/q)^{2/q^2}`, **[D]** +
  **[F]** `-4.37`; and the boxed depth gap `-> 2n ln((q+1)/(q-1))`, **[F]**,
  `q=2` `n=68..448`, `q=3,4` `n=64..256`.
- `relative_strong` — derived `T(eps) ~ n[2n ln q - ln(q^2-1) + ln(1/eps)]/(1-q^-2)`
  `= 1.848 n^2 + 4.68 n`, **[D]**, against a fitted `1.800 n^2 + 25.9`, **[F]**,
  `q=2` `n=20..40`. Measured/predicted `0.854 -> 0.924`, converging from below;
  the gap-correction/amplitude ablation is **open** and is the Phase 2 entry.
- `additive_strong` — `13.59 n - 42.3`, `r = 0.99997`, **[F] only**, `q=2`,
  `n=20..40`. No derivation, no `q` dependence, no amplitude.

**Do NOT have a form (4):**
- `additive_weak` — **nothing on record anywhere**, not in `theory.tex` and not
  in `working_notes.md`. 14 sizes of clean data (`n=6..40`, three `eps`, `q=2`)
  in `results/notions_all_curves.json` and no coefficient ever fitted to it. It
  is visibly linear. **This is the cheapest form left on this family.**
- `measurable_weak` — inherits `additive_weak` by the `k=2` identity
  (`shared/notions.py:912`), so it has a form exactly when that one does.
- `measurable_strong` — inherits `additive_strong` the same way.
- `spectral_gap_strong` — equals `spectral_gap_weak` by G2 similarity and is
  **not independently measured**; `notions_all.py:226-229` insists it must not
  be counted as a check. It has a value, not a form of its own.

So the honest count is **two independent forms missing** (`additive_weak`, and
`additive_strong`'s derivation), with two more that follow by identity.

## WHAT I CHANGED

`families/graphs/star/theory.tex`, `README.md`, `auditor_suggestions.md`;
`figures/form_star_depthgap.py` and `figures/form_star_amplitude.py` (new),
`figures/star_tilt.py` (edited). Nothing outside `families/graphs/star/` and
`figures/`. No family script re-run — every figure is built from recorded JSON.

**Four figures, one per written-out formula, each beside its formula**, exact
against the form, scaled so the form is a horizontal line, with the form's value
and the final relative error in the legend:

| figure | tests | final rel. err |
|---|---|---|
| `form_star_gap.png` (template, unchanged) | the boxed gap, §3.1 | `0.21%` / `0.51%` at `q=2,3` |
| `form_star_depthgap.png` (new) | the boxed depth gap, §3.4 | `0.67%`, `q=2`, `n=448` |
| `star_tilt.png` (restacked, accuracy now stated) | the eigenvector, §4.2 | `1.03%` / `1.44%` at `q=2,4` |
| `form_star_amplitude.png` (new) | the two amplitude constants, §4.3 | `0.30%`/`0.46%` (`q=2`), `0.03%`/`0.24%` (`q=3`) |

`form_star_depthgap.png` plots all three `eps` because the box asserts
`eps`-independence — the figure has to test that, and the small-`n` separation
it shows is F47's finding made visible. `star_tilt.png` is the only one whose
horizontal axis is not `n`, and it cannot be: the form is a function of `y`.

## THE FOUR CORRECTIONS

- **F47 APPLIED** — the reason replaced, not the sentence softened. Full detail
  in `families/graphs/star/auditor_suggestions.md`.
- **F48 APPLIED**, and the tag moved to **[D]**: the rate is `1/q` because
  conditioning a product measure on a parity costs `(1-2 ybar)^n = q^-n`
  exactly. `0.53` is gone from the document.
- **F40 — STILL OPEN IN THE INSTRUMENT, and I did not touch it.**
  `phase1.py:244-251` still records the argmax at one depth. **A routine re-run
  regenerates `results/phase1.json` and silently undoes the document's
  correction.** Now flagged in three places — `theory.tex` Remark 1,
  `README.md` Notes, and the `phase1.py` row of `README.md`'s code table — so it
  is beside the script and not only in a review file. **Routed to the star
  Implementer.**
- **F41 VERIFIED applied, not assumed.** `c_b` is named as the coordinate that
  alternates below `n=12`; the parity of `|b|` starts alternating there; the
  paper's **odd** rule is quoted from `belkin_2designs.tex:587`. Swept
  `theory.tex`, `README.md`, `optimizations.md`, `reference/`, `figures/` for
  stale copies: none. The stale sentences in `working_notes.md` are in dated
  append-only entries already corrected by later dated entries there, so they
  stay.

## TWO THINGS I DISAGREE WITH, RATHER THAN WORKED AROUND

1. **F48's "under-states" is backwards.** `0.53^n > 0.50^n`, so quoting `0.53`
   makes the predicted splitting *larger* — it over-states it, by the finding's
   own `8.2x`. The document states the factor without a direction word.
2. **`README.md` carried two claims whose ranges disagreed with `theory.tex`** —
   the leader label with no `eps` (the exact defect F40 is about), and the depth
   gap as `q=2,3,4, n=64..448` when `q=2` is `68..448` and `q=3,4` is `64..256`.
   Both fixed in `README.md`. Worth noting because it is the cross-section
   contradiction shape again, this time between a family's own two files.

Gate: `tectonic` compiles `theory.tex`, **zero overfull boxes** (four
pre-existing ones fixed in passing); suite **217 passed / 4 skipped**, baseline
unchanged.

## THE STAR WRITEUP IS DELIVERED — and William corrected the brief four times
**Four figures, one per written-out formula, beside it**, all from recorded JSON
with no script re-run: the boxed gap (0.21% / 0.51% at q=2/3), the depth gap
(0.67% at n=448, **all three eps**), the eigenvector (1.03% / 1.44%), and the two
amplitude constants (0.30%/0.46% at q=2, 0.03%/0.24% at q=3).

**The depth-gap figure plots all three eps deliberately** — the box asserts
`eps`-independence, so the figure has to *test* it — **and the separation it shows
at small n IS F47's finding.** A figure doing the work of the correction rather
than illustrating around it.

**Corrections to my brief:**
1. **`notions_all_curves.json` has SEVEN notions, not nine.** The two spectral-gap
   notions are **depth-independent, have no depth curve**, and live elsewhere. I
   told him nine.
2. **"At least ten points per curve" cannot be met for the secondary curves** —
   the q=3 companions hold 6 and 5 points, which is all the recorded data has. He
   followed the template and **put the point count in each legend** rather than
   silently short-changing it.
3. **The eigenvector figure's axis is `y`, not `n`, and cannot be** — the form is a
   function of `y`. Flagged in its caption instead of forced into the convention.
4. **F48's "under-states" is backwards.** `0.53^n > 0.50^n`, so quoting 0.53
   **over**-states the splitting, by the finding's own 8.2x. He wrote the factor
   **without a direction word rather than reversing it silently** — the right move
   when the source finding is the thing that is wrong.

**And a detail worth keeping:** he quotes the parity ratios at **n=22 rather than
n=24**, because at q=4, n=24 the split is `1.2e-13` and its ratio **ticks up** —
the float64 floor, not physics. That is this morning's headroom rule applied
without being told.

## THE STAR'S FORMS INVENTORY — 5 of 9, and the cheapest gap is named
**Have a form (5):** `spectral_gap_weak` `[D]`; `anticoncentration` `[D]` constant
with an `[F]` `O(1)`; `relative_weak` `[D]` constant plus the `[F]` depth gap;
`relative_strong` `[D]` `1.848n^2 + 4.68n` against `[F]` `1.800n^2 + 25.9`;
`additive_strong` **`[F]` only** — `13.59n - 42.3`, q=2, **no derivation and no
q-dependence.**

**No form (4):** **`additive_weak` has NOTHING on record anywhere** — 14 sizes of
clean data and no coefficient ever fitted, **visibly linear, and the cheapest form
left on this family.** `measurable_weak`/`measurable_strong` **inherit by the k=2
identity**, so they have a form exactly when their additive partners do.
`spectral_gap_strong` equals the weak gap by G2 similarity — **it has a value, not
a form.**

> **Honest count: two independent forms missing** — `additive_weak`, and a
> derivation for `additive_strong`.

## CONTRADICTIONS FOUND INSIDE ONE FAMILY'S OWN TWO FILES
`README.md` contradicted `theory.tex` on two ranges: the leader label quoted **with
no eps** — precisely the defect F40 is about — and the depth gap given as
`q=2,3,4, n=64..448` when q=2 is 68..448 and q=3,4 is 64..256. **Same
cross-section shape as the all-families defect**, this time between one family's
own two documents.

**F41 verified rather than assumed**, with a sweep for stale copies. The stale
sentences in `working_notes.md` were **left alone deliberately** — they sit inside
dated append-only entries already corrected by later entries, and removing them
**would falsify the record.** Correct call, and the distinction between a living
document and a log is one this project needed stated.

## PM PLOTS LANDED — +6 cells, and the refusals are the valuable half
Four figures, each beside its formula: spectral gap **0.052%** at n=1024 (18 pts),
anticoncentration **0.196%** from the derived constant and 0.0023% from the fitted
affine, relative weak **+0.017 layers** (39 pts, 3 eps), additive weak **+0.003
layers**. Board **43/182 -> 49/189**.

**Two figures said something the prose did not.** The relative-weak residual is
**NOT one-signed in n** — it crosses zero between n~10 and n~36 depending on target
— and over 36<=n<=80 it **does not continue to zero, it settles at ~+0.02 layers**,
independently corroborating upstream's "0.018 worst case" rather than restating it.
He used a symlog axis because a linear one **shows only the part of the range the
row is not quoted over.**

## THE FOUR ROWS THAT CANNOT CARRY A FIGURE, and why each refusal is right
- **`spectral_gap_strong` and `measurable_weak` MUST NOT get their own curve.**
  Each equals a row that has one **by a PROOF** (`prop:sectorsim`, `prop:meas`),
  confirmed by bitwise-zero measurement. **A separate figure would restate a
  proposition as evidence.** The captions say by which route instead. *I have
  updated the board so `measurable_weak` inherits `additive_weak`'s reach — it was
  sitting at n=14 as though it had its own thin data.*
- **measurable/additive strong** — two independent sufficient reasons. Our data
  stops at n=14 and **the `[V]` 16..8192 range is upstream's, not in
  `reference/`**; n=4..14 is **under one decade** against `c n^2.4495` with an
  `O(1)` remainder, so a figure **would look like a verification and be a fit**.
  And **`kappa` is not a constant** — the depth-dependence (~17-87 where a constant
  fit returns ~20) **is not reconciled with this document's 20.0876.** He recorded
  the gap and **changed neither number**, which is right.
- **`relative_strong`** — the full `2^n` route reaches n<=10. Recorded as
  intractable, not worked around, per the user.

## A CORRECTION TO MY OWN SCAN: PM's large-n data is q=2 ONLY
I reported `spectral_gap_weak` at **q=2,3,5** from my notion-field scan.
**`reference/` does not hold that.** q=3 and q=5 appear at **n<=64** in
`lamstar.json`'s parity split and **n=16** in `support_audit.json`, nowhere else.
**Every large-n series in this family is q=2.** My scan reported the q values that
appear *somewhere in those records*, not the q at which a large-n series exists —
**the same over-report class as the n=4 failure, from the same script.** All four
figures are q=2 and say so **as a property of the data rather than a choice.**

## THE CHEAPEST REMAINING WIN ON THIS FAMILY IS DATA, AND IT NEEDS NO COMPUTATION
**§5's mixed-chain numbers for 128<=n<=1024 already exist as PROSE in `theory.tex`
and are not in any JSON.** Recording them turns `relative_strong` from unplottable
to plottable **with no new computation at all.** For measurable/additive strong the
opposite holds: **more data at our sizes would not help — `kappa` has to be settled
first.**

**Structure worth copying:** `figures/pm_series.py` contains **no matplotlib** and
**asserts the two `lambda` routes agree before unioning them**; `figures/form_pm.py`
is the whole drawing layer. **A convention change is an edit to one file** — which
is exactly what I asked for and is now the template.

**Index collision, again:** a concurrent agent's commit swept his `theory.tex` and
two scripts in before he could commit them. **Fifth instance today.** He verified
the content was his and committed the PNGs separately.

## COMPLETE'S EIGENVECTOR IS DERIVED — and it retires the family's fitted headline
`u_1(a) = sqrt(n) G(y)`, `y=|a|/n`, a **degree-1 Krawtchouk mode times a MOBIUS
tilt**: `G = [(y-ybar)/sqrt(ybar(1-ybar))] * Psi(y)`, `Psi = (q^2-1)/(q(2y+q-1))`,
`Psi(ybar)=1`. **One approximation, no fitted constant** — normalisation from
`int G^2 dpi = 1`, exponent quantised to an integer by `D` vanishing at the drift
equilibrium. Five-line derivation. **q=2,3,4,5, n=32..1024.**

**What fell out that was not put in:**
- **`n(1-lambda_j) -> j * 2(q^2-1)/(q^2+1)` = `6/5 j` at q=2.** That is the family's
  load-bearing number, **previously measured to n=8192 and underivable** — so
  **`s_inf = (q^2+1)/2(q^2-1) = 5/6` NOW NEEDS NO FIT.** The thing upstream
  conjectured from a fitted slope is derived.
- `A/n -> 1 - q^-2 = 3/4`, the leading constant of the fitted `(3/4)(n+2)`,
  **derived, and at every label at once.**
- Subleading modes free as `He_j`, **the same Koenigs coordinate as the star.**

**Two clean negatives, both real:**
1. **The `+2` in `(3/4)(n+2)` is a q=2 ARTEFACT.** `n(A/n - c^2)` = 1.511/1.116/
   0.879/0.723 at q=2..5 where the form needs 1.778 at q=3. **Refuted**, and he
   **did not fit the `O(1)` term** — that would be a second approximation.
2. **The form does NOT decide the dominant label.** `|G(0)| = |G(1)|` identically,
   so both extremal labels are **degenerate at leading order**; the margin is
   `O(1/n)`, measured `1 - 2.68/n`. **That explains the recorded n=4,6 argmax flip
   as a genuine near-degeneracy** rather than small-n noise. The deliverable is
   insensitive; **the tie-count-one claim is not.**

**And it is NOT the Hahn/Krawtchouk object the family's own open questions
guessed** — it is a Krawtchouk mode over a *linear function*, and the weight chain
leaves no polynomial space invariant.

## A SILENT WALL THE STEP FOUND, one size past a published number
`amplitude.dominant_mode`'s `eigh` route reads an entry `O(n)` nats below its own
norm. Refusal bound at all-zeros, q=2: **3.2e-09 (n=128), 2.2e-01 (n=256), inf
(n=384)**; true error 2.5e-11 / 1.8e-11 / **1.0**.

> **The published n=256 amplitude is right. n=384 would have been silently
> wrong.** All-ones goes at n=64.

New route `weight_chain_eigenvector` (two-sided recurrence, no such wall, n<=1024)
registered in `routes()`.

## 2.5b's DICHOTOMY IS WRONG, and it is the fix I asked Percy for this evening
2.5b says *stalls -> fast coordinate; grows -> profile condemned*. **Here a WRONG
PROFILE produced a STALLING deviation.**

> **The discriminator is SHAPE, not size.** A missing fast coordinate is a roughly
> constant factor **across labels**; a wrong profile is **`y`-dependent** — here
> exactly `1/Psi(y) - 1`, predicted and measured at four q.

**Second item, and it is a cross-family structural result:** this family's tilt and
the star's are **the same Mobius factor with exponents 1 and `1/q^2`** —
`Psi_star = Psi_complete^(1/q^2)`. **One q could not have separated that.** Belongs
in `theory/`, which is not his.

**Not fixed, noticed:** `phase1.py:82-84` carries a **third copy** of the sentence
auditor finding F38 marks false.

## THE CYCLE'S EIGENVECTOR IS EXACT — and it derives `a`, retiring the last purple cell
Not semi-empirical. In the character basis the same-sign edge kernel is
**block-TRIANGULAR in the wall number** — each domain wall of `S` hops one step with
amplitude `c/n` and the wall number never increases. So the dominant mode is a
**two-wall state, i.e. an ARC**; zero total momentum makes its coefficient a
function of arc **length** alone; and the two ways it leaves the sector are a
**Dirichlet condition**. **The profile is a sine and nothing else is available.**

    u_1(a) = sum_{x!=y} sin(pi d(x,y)/n) Z_x(a) Z_y(a) + beta      (|a| even; 0 odd)
    beta   = -2 n c sin(pi/n)/(1 - 2c cos(pi/n))  ->  -2 pi q/(q-1)^2

> **The eigenvalue is the QUANTISATION CONDITION, not an input** — 2.5b's
> collapse-two-objects-into-one, cashed.

**No fitted constant:** `beta` is determined **twice independently** — from
`Ku = lambda u`, and from `pi_0`-orthogonality as `-E[v]` — **agreeing to 1e-15 at
every (n,q).** Componentwise `n x deviation` **2.8e-15 to 2.2e-13** over n=5..16 at
q=2,3,4,5; pointwise **<= 1.2e-11 at EVERY label**. Never an L2 distance.

**AND IT DERIVES `a`:**

    a(q) = 4 s^2/pi^2 = 4(q-1)^2/(pi^2 (q+1)^2),   s = (q-1)/(q+1)

`0.04503164` at q=2 against the fitted `0.04503 +- 0.00005`; `a(3)/a(2) = 9/4`
against a measured 2.249; **`A/n^2` divided by `a(q)` is `0.999975` at EVERY q at
n=256.** Gated to 4e-15 against the `2^n` route and to 1.4e-9 against a depth-curve
`A(n)` sharing no code with either.

**Why the refuted `10c/(9 pi^2)` read right at q=2:** `10c = 10q/(q^2+1)` is **4**
there and `((q+1)/(q-1))^2` is **9**, so it coincides with the derived form **at
q=2 and nowhere else.** The q=2 collision, explained rather than just caught.

**The momentum lead went all the way, plus a rule nobody had:** `psi_j(n-l) =
(-1)^{j+1} psi_j(l)`, so **odd `j` sits in the even-`|a|` block and even `j` in the
odd one**, and `u_j(0^n) = 0` **identically** for even `j` (measured 2.4e-32). The
visible ladder at `0^n` is `j = 1,3,5,...` — **which is WHY `g_eff = 2 g_out(1)`
exactly**, a fact previously measured and unexplained.

**`beta` is the cycle's analogue of the star's hub back-reaction, and it has the
shape 2.5b predicts:** ablating it is **CAUGHT by the equation** (`n x dev` flat at
2.17 -> 1.14, not `1/n`) and **MISSED at the dominant label**, where `A` is off by
only 35% falling like `1/n^2`. **Cheapest-first would have kept the wrong form** —
third family to demonstrate that.

## TWO MORE 2.5b DEFECTS, and the second is structural
1. **2.5b has no branch for "the form is EXACT."** Its done-when is phrased as a
   deviation *falling at the order the eigenvalue lives at*, and its two failure
   shapes are "stalls" and "grows". **When `n x deviation` comes back at the float
   floor, neither applies and the criterion reads as though the check did not
   run.** Not hypothetical — the cycle is the **second** family with an
   algebraically closed answer.
2. **Both previously worked instances are LUMPED-CHAIN families**, where the route
   is a change of *coordinate* on a slow variable and the fast one is a **site**.
   **The cycle has no lumping at all** (`Stab(b)` trivial, 64 of 64 orbits at n=6),
   and the route that worked was a change of **BASIS** — characters — with the
   "fast coordinate" being the **wall number, a SECTOR INDEX rather than a site.**
   2.5b's adiabatic-elimination recipe **does not cover that**, and a family with
   no reduction reads the section as not applying to it. **He had to supply this
   himself rather than take it from the playbook.**

**Three families, three different mechanisms, and 2.5b describes one.**

## PM's FOUR COMPACT STATEMENTS WRITTEN — and five source disagreements found
`theory_revised.tex` lines 174-277, commit 5f2cf02, one file alone. Each follows
the user's worked example: ingredients in a display, boxed result, at most one
completing clause. General q throughout, with `lambda_*(n,q)` from his own boxed
eigenvalue carrying the finite-n correction into every row.

**The completing clauses are the craft.** Relative weak is the anticoncentration
box **read at `ln(1+eps)` in place of `eps`** — the identity stated exactly, at
every depth, so it needs no threshold attached. Relative strong's clause is **the
coordinate** — class mass, *not* the per-label `pi(b) = pi~(1)/n` — the direct
analogue of the example's normalisation clause, since **without it the amplitude
is ambiguous by a factor of n.**

`alpha(q)` written out; the boxed exponent is `alpha(q)+1/2`, **an expression,
never 2.4495**. `kappa` appears in **red** in both places it occurs: **not dropped,
not promoted, and no prose about it.** He also wrote `gamma` out as
`Lambda(q)^2/(q^2-1)` rather than as a symbol, having **verified it is the same
`Lambda` to 25+ digits** — closing every box over ingredients already on the page.

**Left out deliberately:** anticoncentration's finite-n affine offset `d = -4.0911`,
worth `-2.068/n` layers. **Fitted and q=2 only**, so inlining it would have forced
exactly the q tag the user ruled out of this section.

## FIVE DISAGREEMENTS AMONG THE CANONICAL SOURCES
1. **`theory.tex` CONTRADICTS ITSELF on the mixed-sector reach** — `n <= 14` at
   line 308, `n <= 8` at 779, with 786 telling anyone who reaches "past n=8" to
   re-quote the row. One is stale, and **it is the stated FIRST reason the strong
   additive row carries no figure.**
2. **THE SUMMARY TABLE'S RELATIVE-STRONG ROW IS STALE AGAINST §5's OWN
   CORRECTION.** The table writes `+ O(1)`; §5 states the remainder is **not**
   `O(1)` — the `-ln n / ln((q^2+1)/2)` term is **-7.57 layers at n=1024** and is
   why the measured local slope is 1.5117 rather than 1.512942. His boxed statement
   writes the `-ln n` term explicitly with `o(1)`. **He did not touch the table**,
   so the detailed row and the table now differ IN KIND. **User's call.**
3. `kappa(2)` written **two ways in one document** — `20.1` at `formulas.md:479`
   and `theory_revised.tex:680`, `20.0876` in the notation table and §4. Rounding,
   but 20.1 **sits in a comparison table where it reads as a distinct value.**
4. **`kappa` as constant vs function of depth is unreconciled, 400 lines apart** —
   the notation table calls it "the family's one fitted constant" and §4 says it
   "carries no uncertainty", while the figure-absence note records the Theorist's
   17-87 depth range and says the two "are not reconciled here."
5. **`formulas.md`'s "Convention flag — unresolved, do not read past this" is no
   longer unresolved** — the block itself records "Settled during this
   compilation". **The stop-sign outlived its own resolution.**

**Method note:** the file was untracked, so `git commit -- <path>` could not
reference it. He ran **a single pathspec-scoped `git add` of exactly that one
file**, then committed by pathspec — and confirmed the **14 files other agents had
staged are still staged.** The right handling of the one case my rule does not
cover, reported rather than glossed.

---

## C21-followup — Apply the scope audit of the strong-notion label reduction — TODO
**Filed by Adam Auditor, 2026-08-31. Findings F46–F52 in
`families/perfect_matching/auditor_suggestions.md`.**

The strong notions' single-diagonal reduction splits into two halves the repo
carries under one name. **F46: the "pair max is on the diagonal" half is a
theorem** (Gram/PSD, five lines, unconditional in `n`, `q`, `T` for an i.i.d.
layer word) and is currently recorded as an `n<=10` measurement, while
`shared/notions.py` forbids it outright for the general case. **F47–F51: the
"and that diagonal is the weight-one one" half is a measurement** verified at
`q=2, n<=14, T<=12` (`q=3, n<=12, T in {4,8,12}`) and used at `n=4096`,
`T~1545`, with nothing in the repo able to catch it moving.

Owner split, because four agents' files are touched:

- **Iggy (`families/perfect_matching/`, not `theory_revised.tex`)** — F47:
  `assert_relative_label_claim` in `mixed_chain.py` + its test; F48(3): the
  additive sibling stage in `extremal_row.py`; F51: `identification` /
  `identification_range` fields and `status='[V | label claim]'` on all three
  `mixed_chain.json` stages; F52 gate 1: the `k = 1..6` class-margin sweep
  (2.9 s measured, `n = 16..512`).
- **William (`theory_revised.tex`)** — F46(3): the diagonal half becomes `[D]`;
  F48(1,2): re-cite the additive label claim to `all_notions.json` with the
  right range and drop the unverified `q>=3` coverage; F49: the tie count is
  `n`, not `1`; F50: quote every range as `(n, T, q)`; F52: status tags and
  ranges in **section 2**, which currently has none.
- **Theo (`theory/`)** — F46(1,4): `shared/notions.py:885`'s conditional
  restatement and `convergence_reductions.tex` `sec:relstrong` (c)'s missing
  Gram step and scope clause; F52: `epsilon_scaling.tex` `sec:measurement`'s
  `[V]` should inherit `sec:code` (1)'s range.
- **Manager** — F52: `status/status.json` gains an `identified_to` sibling to
  `data`; the `perfect_matching` cells read `[1024, true]` / `[4096, true]`
  with no field able to say "identification verified to 14".
- **Fable (`_agents/fable/t23/`)** — F52: "Evidence (all [V])" becomes
  `[V | label claim]`; the row is read at `T ~ 100` against a claim verified at
  `T <= 12`.

**Blocked-by:** nothing. **Blocks:** the `audited` cell for `perfect_matching`.
---

## C21b-followup — The witness cannot test the same-sign collapse; build the control — TODO
**Filed by Adam Auditor, 2026-08-31, after re-measuring a number of his own on
the user's instruction. Findings F53–F54 in
`families/perfect_matching/auditor_suggestions.md`.**

**F53 (correction, mine).** The witness same-sign row of C21's evidence table
was wrong: `lam_min` is `-7.8555e-2`, **not** `+8.605e-2`, in **both** sectors
(`+8.605e-2` is another eigenvalue of the same matrix). `convergence_reductions.tex`
`rem:witnesssamesign` caught it and is right. **F46's theorem and its PM rows
are untouched**; what is withdrawn is only the "measured, both directions"
gloss — the `eigvalsh` check is *sufficient*, never a discriminator, and it
raises a **false alarm** on the witness's own same-sign layer.
Two things go beyond the correction, both measured:
- **both** `n=2` same-sign blocks are vacuous, not just the equal-weight one —
  a `2x2` Haar-supported block leaves `u` of **rank one**, and rank-one `u`
  obeys the collapse whatever the eigenvalue's sign (worst ratio over 40 gates
  x `T=1..6`: `1.0000000818`);
- the same applies to `rem:witnessreconciled`'s confirmation: deleting the
  **positive** eigenvalue from the mixed `Delta` also gives `1.00` at every
  `T=1..6`, so that experiment measures rank, not sign.

**F54 (the gap, and it is closable today).** There is now **no negative control
for the same-sign collapse anywhere in the repo**, and
`test_same_sign_collapse_holds` is a shipped guard that cannot fail. I built the
control: `n=3`, symmetric (COE) gate `G = UU^T`, seed `101` — same-sign
pair/diag `1.1347` at `T=5` and `1.0550` at `T=7`, `1.0000` at every even `T`,
`8` of `30` gates failing, **0.3 s**. The `n=2` pin is justified in the
docstring by a `4096x4096` superoperator the label kernel never needs.

Owner split:

- **Whoever owns `tests/` (Manager to assign; not Iggy, this is outside
  `families/`)** — F53(1,2): restate the two docstrings so the `n=2` same-sign
  test is labelled a shape guard rather than a positive control; F54(1–4):
  generalise `witness.py` to `n` via the projector route (keep `N = 2` as the
  default so no published number moves), add `symmetric_gate()` + `COE_SEED`,
  and add `test_same_sign_collapse_FAILS_at_n3` (`T=5`, pinned refuted) and
  `test_even_depth_collapse_holds_at_n3` (`T=2,4,6,8`). Suite baseline
  314 passed / 7 skipped; these add 5.
- **Theo (`theory/`)** — `rem:witnesssamesign` is right and its part-2 reason is
  too narrow: the sentence *"the witness's only non-vacuous same-sign block is
  the PSD one"* is false, that block is vacuous too, by rank. And
  `rem:witnessreconciled`'s deletion test does not discriminate (see F53(3)).
  Both are strengthenings of his own conclusions, not reversals. The `n=3` COE
  data is also the first **non-vacuous** confirmation of `lem:palindrome` (2) —
  even-`T` collapse tested at rank `3`, where it could have failed.
- **Nobody needs to touch `families/perfect_matching/`.** F46's fix list gains
  one clause (`assert_layer_psd` must be documented one-sided) and loses
  nothing.

**Blocked-by:** nothing. **Blocks:** nothing — but the `audited` cell for
`perfect_matching` should not go green while a same-sign control is absent.
---

## SP4-followup — the exhaustive `h` sweep now reaches `n = 100`; three things it exposed — TODO
**Filed by Sammy Speedster (speed auditor), 2026-08-31. Findings SF10–SF14 in
`families/perfect_matching/auditor_suggestions.md`. Conditions: load average
1.9–11.5, typically 3–7; **not under load**; swap already 10.7/11.3 GB used
before the pass and noted per-run where a job pushed pages out.**

**What already landed (SF10, SF11).** `stab_chain.py`'s census memo is now
shared across the ascending `h` sweep with exact interval eviction. **5.8x at
`n = 64` (54.21 s -> 9.36 s), zero extra peak memory, layer matrices
bit-identical, every numeric field of `reference/stab_chain.json`
reproduced unchanged.** New stage `argmax100`: the exhaustive all-`h` argmax at
`n = 100`, `T <= 40`, in **70.5 s**, with `h = 1` attaining both maxima at
every recorded depth. `optimizations.md`'s recorded rejection of this trick is
corrected in the same commit — it weighed the un-evicted union (1.87 GiB)
against a peak (0.351 GiB) and rejected on a resource that was never spent.

Owner split for what remains:

- **Iggy / whoever owns `families/perfect_matching/` — SF12, the deep stage.**
  `stage_deep` (`T = 4n`) is now the binding stage, not `stage_argmax`: its
  readout grows like `n^6` and overtakes the build between `n = 80` (34.3 s,
  now recorded) and `n = 100` (**131.3 s, 9% over the 120 s cap**, measured,
  answer correct — `h = 1` attains both maxima at every `T = 1..400`).
  **Split it into two scripts at `h = n/2`**: each half shares its own memo,
  each is ~70 s, and the peak memory is unchanged because it sits at `h = n/2`
  either way. Do not raise the cap; chaining short scripts is the sanctioned
  move and this is exactly the case it exists for. `n = 96` is modelled at
  ~101 s and has **not** been run — run it before quoting it.
  *Optional second lever, deliberately not taken:* `census_law(a,b,c,d) =
  census_law(c,d,a,b)^T` (verified `2.2e-16`, `q = 2,3,5`, 1743 cases) lifts to
  `M_{n-h} = P M_h P^T`, so only `h <= n/2` need be built — a further ~2x.
  It reassociates the matvecs, so the JSON would need re-baselining; take it
  only with that in hand.

- **Whoever owns the numerics of `stab_chain.tvd_log_curve` — SF13, and this
  one is a correctness item.** `h_with_observed_tvd_floor` does not count
  round-off floors. It counts the **saturation plateau**: at shallow depth
  `sum|w|` sits at exactly `2.000...` and the last-bit wobble trips
  `a >= last`, at `T = 2`. The plateau lengthens with `n` (`{2}` at `n=48`,
  `{2,3}` at 64, `{2,3,4}` at 80), which is the **entire** content of the
  recorded count going `2 -> 4 -> 80`; `h = 1`'s curve is still descending at
  `log10 TVD = -116` at `T = 320`. Worse, the clause latches
  (`and floored is None`), so **a plateau hit permanently masks any genuine
  late floor** — past `n = 80` every `h` is masked and `floored_from` has
  quietly become a no-op. Fix is two clauses: arm only after the curve leaves
  saturation, and use a relative non-decrease criterion. The `h = 1`
  attains-columns, which is what the label claim rests on, are unaffected. I
  rewrote the recorded `unit` string to say what the number actually counts
  and **moved no value**.

- **Whoever owns `shared/` — SF14.** `shared/budget.py:105` reads
  `CAP_SECONDS = 600.0`, from an overnight lift whose own comment says
  *"Restore 120.0 when the shift ends."* It has not been restored, and it is
  why SF12 was invisible: a 131 s stage passes `hard_cap()` today without a
  word while being over the cap the project reports. Two stage predictions in
  this family were also stale by 4–5x (`argmax` 40 s for a 4.7 s job, `gate`
  12 s for a 2.5 s one) for the same reason — nothing re-ran them, so nothing
  objected; both are corrected here. **I have not touched the constant**: it is
  shared infrastructure and raising or lowering a cap is not an auditor's call.
  It needs a date and an owner, or a restore.

- **Whoever owns the status board / the label-claim boundary.** The exhaustive
  all-`h` range is recorded as `exhaustive_all_h=dict(q=2, n_max=64,
  T_max='4n')` in `mixed_chain.py:556`, and
  `tests/test_pm_stab_chain.py::test_mixed_chain_status_carries_the_label_claim_range`
  hardcodes `n <= 64`. **I deliberately did not move either.** The shallow
  claim (`T <= 40`) is now exhaustive to `n = 100` and the deep claim
  (`T = 4n`) to `n = 80`; those are two different numbers and the current field
  cannot express the difference, which is a schema question rather than a
  measurement one. Moving the board needs SF12 landed *and* a decision about
  whether `n_max` means the shallow or the deep range.

**Blocked-by:** nothing. **Blocks:** the reported reach of the strong-notion
label claim moving off `64`.

---

## SF15 — the `h <-> n-h` symmetry: land the 2x, and `n = 128` is refused on a counted number — TODO — filed by Sammy Speedster, 2026-08-31

**Filing this notifies nobody. The Manager routes it.**

- **Whoever owns `families/perfect_matching/stab_chain.py` — land the symmetric
  build.** `census_law(a,b,c,d) = census_law(c,d,a,b)^T` (`2.220e-16`, 1743
  cases) lifts to `M_{n-h} = P M_h P^T` (`2.220e-16`, `q=2,3`, `n=6..12`, every
  `h`). Taken, it is **2.0x on time** (`n = 100` all-`h` argmax: 76.75 s →
  36.73 s) and **1.12x on memory** (4.502 → 4.039 GiB). Three changes:
  canonicalise the memo key to `min((a,b,c,d),(c,d,a,b))` and return a `.T`
  view; evict on `max(a+b, c+d)` instead of `c+d`; sweep `h <= n/2` and read the
  `n-h` query off `M_h` at state `(0, n-h)` with the **same**
  `orbit_reference` (`Pi_{n-h}[(i,j)] = Pi_h[(j,i)]` identically).
  **Re-baselined against the dense `2^n` route, not the JSON:** worst
  `diagonal_abs` unchanged at `7.994e-15`, `tvd_abs` `1.547e-14 -> 1.573e-14`
  (1.7%, 578x inside tolerance), and **0 of 203 recorded rows moved — `old ==
  new` as float equality**, across `argmax`, `argmax64/80/96/100` and `deep`.
  **The comment that must go with it:** `M_{n-h} = P M_h P^T` is a statement
  about the CHAIN and **the mixed readouts are NOT symmetric** — `tvd_1/tvd_11
  = 53x` and `|d_1|/|d_11| = 10^6` at `n=12, q=2`; `h=0` gives `0` against
  `1.4e-2`. The argmax is at `h = 1`, in the half a reader would "simplify"
  away. Iggy's `tvd_h = tvd_{n-h}` at `1.0e-14` is the **same-sign** readout and
  does not transfer.

- **Whoever owns the reach declarations — `peak_memo_bytes` is 1.72x loose and
  it is what stopped the sweep at `n = 100`.** `stage_argmax_contiguous`
  refuses `n = 104` on "8.6 GiB against the 8.0 GiB ceiling"; `n = 104`
  actually needs **5.65 GiB** (production) / **5.07 GiB** (symmetric). Walking
  the recursion storing *sizes instead of arrays* gives the exact peak in
  ~300 MB and 3–7 s, still a count and not a fit, and it reproduces the measured
  peak at `n = 48/64/80/96/100` to every digit. With it as the refusal,
  **production alone reaches `n = 108`** (7.02 GiB) and the symmetry adds
  `n = 112` (7.79 GiB, 97% of the ceiling).

- **For the user — `n = 128` does not fit, and freeing RAM will not change
  that.** Counted, not extrapolated: the symmetric route's peak live census
  memo at `n = 128` is **16.9369 GiB**, i.e. `MEMORY_FRACTION >= 0.706` for the
  memo alone and `>= 0.757` for RSS — **2.12x / 2.27x the current 8.0 GiB
  ceiling and 71% of the machine's entire 24 GiB.** `n = 120` is 11.63 GiB.
  Both refusals were demonstrated firing. **I did not run 128, did not run 112,
  and did not touch `MEMORY_FRACTION`.** `n = 112` (7.79 GiB) is inside the
  policy ceiling at 97% and outside what the box had free (**6.05 GiB
  available, 0.54 GB of free swap**), so it needs RAM actually freed first and a
  `vm_stat`/`swapusage` reading either side of the run, or its wall time is a
  swap measurement. If `n = 128` is genuinely wanted the route has to change:
  the only untried lever is a swap-equivariant distinguished-vertex rule, and
  even a perfect 2x from it lands at **8.5 GiB**, still above the ceiling.

- **Standing, unchanged: `shared/budget.CAP_SECONDS` is still 600.0** (SF14) and
  I have not moved it. The thirty-minute allowance the user gave for this stage
  was scoped to the stage and no constant was edited; the longest single run in
  this pass was 59 s and it was taken under another agent's load.

**Blocked-by:** nothing for the first two items; item 3 waits on the user
freeing memory. **Blocks:** the plotted depth series gaining `n = 128`, which
on this route it cannot.

---

## C22-followup — the PM full-column audit: twelve findings, and the column should NOT be marked audited yet — TODO — filed by Adam Auditor, 2026-08-31

**Read:** `families/perfect_matching/auditor_suggestions.md`, review C22 (F55–F66).
Suite was `421 passed / 10 skipped` before and after; I changed no code.

**The one-line verdict: every defect is in a document, a caption, a README
bullet or a status field. Zero are in a chain.** Nine of the twelve are the same
shape — a claim whose conclusion I checked and found *true*, stated on evidence
that does not establish it or with a range it was not measured on.

**Blocking `audited: yes` (do these three and the column is clean):**

1. **F55 — `identified_to` promotes a mixed-sector search to a cross-sector
   notion.** `stab_chain.py` is mixed-only; a strong notion is the max over
   *both* sectors (`convergence_notions.tex:98`). The cross-sector step's own
   range is `n <= 14` (dense route). **I verified the conclusion holds to
   `n = 80` from records already in the repo** — `phase13.json:addsweep`
   (same-sign, all weights) against `stab_chain.json:argmax*` (mixed, all `h`):
   65/65 overlapping cells, tightest ratio `1.148` at `(80,1)`, widening; plus
   `T = 20, 40` at `n >= 16` by monotonicity. `n = 88, 96, 100` have **no**
   cross-sector check. Owner: whoever owns `status.json` + a five-line
   `stage_crosssector` that needs no new computation.
2. **F56/F57 — three captions in `theory.tex` state label-claim ranges their own
   figures contradict** (`n>14` vs `n>80`; `n>12` vs `n>100`; `n>12` vs
   `n>80`), and **the two additive-strong figures in one subsection mark the
   same `q=2` points differently** because `pm_series.py:741` holds a literal
   `(4,6,8,10,12,14)` while `form_pm.py:135` reads the record. `theory.tex` last
   changed 17:13; the figures regenerated 20:50. Owner: Implementer (delete the
   literal) + whoever curates `theory.tex` (regenerate the sentences from the
   accessors, do not hand-copy).
3. **F59 — the relative-weak dominant-row claim is recorded at ONE depth
   (`T = 16`) and is FALSE at `T = 1, 2`.** Argmax is `h = n/2` at `T=1`,
   beating the claimed row by `4.96x` at `n=8` up to `115.97x` at `n=32` —
   *growing* with `n` — and `h in {1, n-1}` at `T=2`. The **values** are fine
   (`sweep` records the max over `h`); the table row in `theory.tex` states the
   claim with no depth and no readout named, and its range is `72` where the
   record reaches `80`. Fix: copy `addsweep`'s `argmax_h_sets_seen` field into
   `stage_sweep` — the propagation already happens.

**Should be fixed, not blocking:**

4. **F58** — the additive-weak margin is quoted as `1.007`–`1.53` / `1.13`–`6.14`
   when the measured extremes are `1.00479` (n=70) / `1.58520` (n=10) and
   `1.09966` (n=74) / `6.13616` (n=14); the quoted values are the `n`-range
   *endpoints*. The margin oscillates mod 8 in `n` on a `1/n` decay, so state
   the extrapolation `1 + c/n`, `c in [7.4, 13.1]`, i.e. `~1.01` at `n = 1024`.
5. **F66** — `identified_to`'s three strong rows carry no `q` (the chain is
   `q=2`; the series are published at `q=2,3,5`), and its note "the row needs
   `T <= 26`" is true at `eps in {1e-2,1e-4}` and false at the published
   `eps = 1e-20`, where depths are `68`–`89` layers and `n = 96` — a plotted
   size — is identified only to `T = 40`.
6. **F60** — `theory.tex` `prop:balance` still says "under-reporting by `27%`"
   where its own table says `0.730`; it under-reports **by 73%**, a factor
   `3.7`. This inversion was filed in a previous review and did not reach this
   file.
7. **F61** — two live `eps` normalisations in one document; the exposure is
   `sec:ladder`'s "threshold `eta = 0.05`", where the table's depths are for the
   **notion** reaching `0.1`. Worth `0.756` layers.
8. **F62** — "This family has exactly one fitted constant" above a summary table
   with zero red entries; I reproduced all six of its constants from closed
   forms.
9. **F63** — "mixed sector dominates the additive error | [VERIFIED] | every
   `n`, `T` measured" has no range, in a table headed "with their verified
   ranges", and it is the load-bearing input to F55. Two neighbouring rows are
   stale the same way, one of them recording a **theorem** (`lem:gramcollapse`)
   as an `n <= 8` measurement.
10. **F64** — `README.md` asserts and denies "additive_strong past `n=14` is the
    notion" two bullets apart; the reconciling disclaimer says "this bullet" and
    the contradiction is in the next one.

**Resolved by this pass, for the record (F65):** the `5.32` / `4.3287`
disagreement on the `n=3` COE control is **two disjoint seed samples**, not a
disagreement. Mine was `default_rng(2000+s)`; reproducing it through the
*shipped* `witness.symmetric_gate` confirms nothing structural differs. Quote it
as "worst observed over seeds `0..29`". **One live consequence:**
`test_even_depth_collapse_holds_across_thirty_coe_gates` asserts `nfail == 8`
over `T in (1,3,5,7)` while the sibling docstring says "odd `T <= 11`" — and
odd `T <= 13` gives **9**, so the literal is pinned to the `T` window rather
than to the property and would go red on a correct widening. Assert
`nfail >= 1`, and fix the docstring's `T <= 11` to `T <= 7`.

**What I could not check** (in `auditor_suggestions.md` in full): anything above
`n = 100` mixed / `n = 80` same-sign (memory, not the cap); the `q = 3, 5` label
claims for any strong notion (no oracle exists); `relative_strong`'s claim at
`T` *between* the seven sampled depths at `n = 88, 96, 100`; the ~250 lines of
derivation in the middle of `theory.tex`'s `Mess`; and the arithmetic of
`lumped.py`, `ladder.py`, `all_notions.py`, `mixed_chain.py` — I audited their
records and documented claims, not their code. The only route I re-executed is
`phase13.pair_readouts`.

**Blocked-by:** nothing. **Blocks:** `status.json` `perfect_matching.audited`.

---

## C23-followup — the multiplet-cut audit: eight findings across six cells, one wrong number in `theory/`, and a shared-guard recommendation — TODO — filed by Adam Auditor, 2026-09-01

**Assignment as given:** find every rank-`r` truncation in the repo and decide,
for each, whether its cut closes the multiplets it lands in; check `r = 1`
rather than assume it is safe; and say whether `close_multiplet` belongs in
`shared/` and at what **measured** tolerance.

**Interpreter** `/opt/miniconda3/envs/rqc-t2/bin/python` (3.14.7, numpy 2.5.2).
Every kernel built from `shared.kernels.apply_layer` only — no family spectral
module imported. **I changed no code.** Full findings in each family's
`auditor_suggestions.md`; cross-cutting shapes in
`_agents/correctness-auditor/notes.md` §C23.

**Headline answers to the three questions asked.**

1. **Is any recorded number wrong?** One, and it is in `theory/`, not in a
   family. `theory/convergence_reductions.tex` `rem:orbitcutinside`, tagged
   `[VERIFIED]`, quotes the star at `r=3` as `1.4517` against `0.9745`
   restoring at `r=4`. Measured: `1.4517` is right (it is the trace side);
   the point side is `2.3118`; **`0.9745` appears at no `(n,q,r)` in a 36-cell
   scan**; and `r=4` is still inside the multiplet, which is `(n-2)`-fold — the
   closing rank at `n=10` is `r=10`. The cycle clause of the same remark pairs
   the `r=2` **trace** with the `r=3` **point**; that family's own JSON has the
   correct pair. `grep -rn '1\.4517\|0\.9745' --include='*.py'` returns nothing,
   so the remark has no generator and cannot go red. (`graphs/star` **F74**,
   `graphs/cycle` **F71**.)
2. **`r = 1` is NOT structurally safe here.** Two blocks in the grid have a
   degenerate `lambda_1`: `graphs/cycle` same-sign **odd** parity, and
   `brickwork/periodic` same-sign odd parity (both momentum `+-k` doublets,
   `n = 6, 8, 10`). Neither is cut at `r = 1` by any live code — checked, not
   assumed — so nothing is wrong today. (`brickwork/periodic` **F80**.)
3. **Should the guard be shared? The function yes, the constant no.** Measured
   window, grid-wide (seven cells, both sectors, both parity blocks,
   `q in {2,3,5}`, `n <= 12`, 1980 gaps): noise side `8.7e-15` (`eigh`) /
   `3.9e-14` (`np.linalg.eig`, which is what `graphs/star`'s routes use, and it
   grows with `n`); genuine side `4.6e-6` at the `r=1` cut itself
   (`star`, `n=10`, `q=5`). About **eight** decades, not the fourteen
   `graphs/cycle`'s docstring sees — and on `graphs/complete` and
   `perfect_matching` the ceiling is **not bounded below**, because the mixed
   top pair splits like `q^-n` (`6.6e-9` at complete `n=16, q=5`; `2.5e-10` at
   PM `n=48`). (`graphs/cycle` **F73**.)

**The work, in the order I would do it.**

1. **`theory/convergence_reductions.tex` `rem:orbitcutinside` — the wrong
   numbers.** Star clause and cycle clause, plus the two closing ranks, plus one
   sentence saying the point side of a broken cut is basis dependent and the
   trace side is not. Text is drafted verbatim in `graphs/star` F74 and
   `graphs/cycle` F71. **Do this first**: it is the only wrong number, it is in
   the document the reductions rule cites, and `theory/README.md` repeats half
   of it.
2. **`families/graphs/cycle` F69 — one home for `DEGEN_TOL`.** `226d7b1`'s
   message says the tolerance now lives in `spectrum.py`; in the tree
   `relative_strong.py` imports `spectrum` and then defines and calls its **own**
   copy, `spectrum.py`'s copy has **zero** consumers, and its docstring names a
   consumer (`stage_top_multiplicity`) that does not exist in that file. The two
   calibrations have already drifted (`3.6e-3` same-sign `n=16 q=5` against
   `4.4e-3` mixed `n=12 q=2`). Delete the duplicate, keep the **union** of the
   two calibrations, fix the consumer list. There is a third bare `1e-10` at
   `additive.py:985` and a fourth, `1e-9`, in `brickwork/open_boundary/
   spectrum.py`'s `distinct`.
3. **`families/perfect_matching` F67 — give the rank table its `n` range.**
   `mixed -> r = 2` is stated with no range and is a cut **inside** a multiplet
   at `n = 4` (`lambda_2` multiplicity 3) and `n = 6` (multiplicity 6), at
   `q = 2, 3, 5`. The claim is right from `n = 8`. No PM code takes a rank
   truncation — I grepped all of it — so no PM number is wrong; the statement is.
4. **`graphs/cycle` F70 / F72 — label the basis-dependent records.** The `r = 2`
   negative-control values in `reference/relative_strong.json`
   (`orbit_mass_ratio`, `identity_residual`, `orbit_spread`) move by a factor
   `1.89` under an exact relabelling of the same matrix; `orbit_mass_trace` and
   `gap_at_cut` do not. Same for `additive.py`'s per-mode `c_i(b*)` inside the
   doublet (`2.8e2 + 8.2e2` — only the sum is a number). **The guard itself is
   sound**: over the whole one-parameter family of bases of the doublet,
   `orbit_spread >= 0.809` and `identity_residual >= 0.121` against `1e-8`
   tolerances.
5. **`shared/` F73 — promote the function, not the constant.**
   `close_multiplet(w_desc, r, tol)` and `cut_gap(w_desc, r)` into
   `shared/notions.py` with **`tol` required, no default**; plus
   `degeneracy_margins(w, tol)` returning the two calibration numbers so a
   family records them *from the run that used them* instead of from a
   measurement made once. **Name the assertion for the gap**
   (`assert_cut_between_levels`) and say in the docstring's first line that
   passing does not mean the rank is right: on PM at `n = 32` the `r = 1` cut
   has a gap of `4e-6` — silent to any tolerance — and is wrong by `+11.5`
   layers for an unrelated (conditioning) reason.
6. **Two `[correctness]` hazards with no live consumer, worth one sentence
   each**, because they will not be re-derived when a module is written:
   `graphs/path` **F76** and `brickwork/open_boundary` **F79** — the mixed
   sector is exactly two-fold at **every** level (isospectral parity blocks
   unioned by `prop:mixedparity`), so only **even** ranks are legal there, not
   just at the top; and `brickwork/periodic` **F80**, the momentum doublet table.
7. **Two negative results to record rather than re-derive:**
   `graphs/complete` **F77** — `cluster_amplitude`'s `k = 2` cut is closed at
   every `(n, q)` it runs (`lambda_2 - lambda_3` from `3.9e-2` down to `3.0e-4`
   over `n = 8..256`, `q = 2..5`, decaying like `1/n`, not `q^-n`), and the one
   line of guard it lacks; and `graphs/star` **F75** — the lumped `r=1`/`r=2`
   reads are legal because of the **lumping**, with `Theta(1/n)` gaps to
   `n = 64`, not because the spectrum is simple. Also `graphs/complete` **F78**:
   the mixed pair reaches the float64 floor at `n ~ 32` for `q >= 3`, five sizes
   before the `n ~ 56` figure that `perfect_matching`'s file cites, which is the
   `q = 2` value.

**What I could not check.** `n > 12` on any full `2^n` route (memory), so every
multiplicity above that size is a pattern and not a measurement; `n > 10` on
brickwork (two `apply_layer` passes per period did not fit the 120 s cap with
both sectors and both `q`); odd `n` on `brickwork/periodic`; `q > 5` anywhere;
PM's exact-rational size-chain table, which I inherited rather than re-ran;
whether the star's `orbit_spread` can be small for some basis of its 8-fold
(28-dimensional basis family, four sampled); and `tn.py`'s arithmetic — I read
its truncation policy only, and the policy is a *threshold* cut, which cannot
split an exactly degenerate Schmidt pair.

**Blocked-by:** nothing. **Blocks:** marking any of `graphs/path`,
`brickwork/open_boundary` or `brickwork/periodic_boundary` audited for rank
choice; and `theory/convergence_reductions.tex` §`sec:orbitamplitude` being
quotable as-is.

## C24-followup — PM re-audit: `audited: yes` is NOT yet available; three of the C22 blockers are half-fixed and two of the halves now contradict an accessor — TODO — filed by Adam Auditor, 2026-09-01

**Read:** `families/perfect_matching/auditor_suggestions.md`, review C24
(F69–F77) and the "Status of the C22 findings, re-checked" table at the end of
it. Suite `500 passed / 14 skipped` before and after; I changed no code.

**The one-line verdict.** The **code half of all three C22 blockers is done, and
done well** — `crosssector.py` forms the max through `shared/notions.py` with
A1 declared and a missing sector refused, its gate reproduces bit-for-bit and
its control fires; `pm_series.py`'s literal claim set is gone; `phase13`'s
multi-depth argmax reproduces my C22 measurement exactly. **The document and
board half of all three is still open**, and in two places the artefact now
contradicts an accessor this family publishes, which is a harder defect than
the one C22 filed because there is a machine-readable right answer beside the
wrong one.

**Blocking `audited: yes` — five items, each with an owner:**

1. **F69 — `identified_to`'s `T` is wrong on both strong rows.** Board says
   `additive_strong/measurable_strong T = 40` (accessor: **32**) and
   `relative_strong T = 320` (accessor: **40**). `320` is `stab_chain`'s deep
   **mixed label step** wearing the strong notion's name — the exact defect F55
   was filed for, surviving because F55 was argued in `n` and the fix moved only
   `n`. The row's own note says "cross-sector step is the binding one" and then
   reports the non-binding number. Also: `T_max` is a max over a **sparse** set
   (8 depths additive, 10 relative) and reads as an interval; the note's
   `65/65` is stale (the route joins **104** / **130** cells). *Owner:*
   `status.json` owner — generate the three rows from
   `crosssector.identified_range`, or add the read-both-and-compare test that
   `tests/test_pm_stab_chain.py` already does for `mixed_chain.json`.
2. **F55's README half is untouched.** `families/perfect_matching/README.md:216`
   still reads "since `stab_chain.py` it is **the notion out to `n = 100`**" —
   the sentence F55 asked to change, now contradicted by the family's own
   module (`n_max = 80`). *Owner:* Implementer.
3. **F70 — the verified mask tests `n` and the reader reads `T`.**
   `figures/pm_series.py:605` builds `label_claim_verified` as membership in the
   size set and discards `T`, although `crosssector` ships `T_max_by_n` and
   `status_for(notion, n, T)` for exactly this. On `fig:pmrelstrong` the plotted
   quantity **is** a depth: the cross-sector step reaches `T = 40` at every `n`,
   while the depth to `eps = 1e-2` is `41.3` at `n = 24` rising to `124.3` at
   `n = 80`. So from `n = 24` every marker says *verified* at a depth `1.0x`–
   `3.1x` outside the window. Same for `addstrong_deep`'s `eps = 1e-9..1e-20`
   targets (`68`–`89` layers against an additive `T_max` of `32`). **I checked
   both extrapolations and they hold** (additive margin monotone increasing in
   `T`, `0/91` decreases; relative plateaued, `3.4e43` at `n=80` from `T=20`,
   drift `3.0e-8`) — the defect is that an extrapolation is drawn as a check.
   *Owner:* Implementer (mask through `status_for`, third marker state, margins
   into the caption).
4. **F71 + F72 — the captions were edited to agree, not regenerated, and
   `form_pm.py` still holds a literal.** `figures/form_pm.py:130`
   `STAB_H_DEEP = {8,12,16,24,32,48,64,80}` is hand-written and disagrees with
   the accessor at **`n = 2, 20, 28, 40`** for `relstrong` — in both directions
   (`n=2` is the recorded *exception* and the figure marks it verified). And
   all four caption size counts are stale: `20 / 21 / 19 / 14` against a
   measured `23 / 27 / 23 / 16`. C22 recorded two of those four as correct at
   the time; the records grew, the captions did not. `fig:pmrelstrong`'s caption
   is unfixed on all three C22 counts — still `n > 12`, still cites the
   general-case docstring against this family's own theorem, still calls the
   persisted `n = 10, 12` records "pending persistence". *Owner:* Implementer
   (delete the literals; emit counts and ranges into a generated
   `\newcommand` file the `.tex` `\input`s) + `theory.tex` curator.
5. **F59's document half + F75.** The `theory.tex` dominant-label table row is
   unchanged: no depth, no readout named, range `6 <= n <= 72` where the record
   reaches `80`, and **false at `T = 1, 2`**. And the new falsifiable field
   stops short: `argmax_h_sets_seen` exists at `n = 4..70`; `n = 72..80` still
   carry only the pre-fix single `T = 16` row, because the checkpointed stage
   hit the cap. Fix is `python -m families.perfect_matching.phase13 sweep 72 80`
   (predicted `92 s` from the stage's own `n^4.6` anchor — tight; split into
   `72 76` / `78 80` if it stops). *Owner:* Implementer for the run,
   `theory.tex` curator for the row.

**Verified independently, and it holds — F60.** `lambda_1(8,2) = 0.573609911`
reproduces from a kernel built only out of `shared.kernels.apply_layer` over the
105 matchings of 8 vertices, no family module. On the stored
`rel = 0.7298598516400175`, `ln(1/0.2701401)/ln(1/lambda_1) = 2.3548` layers
against the recorded `-2.35`; the `27%` reading gives `0.5662`. The two differ
by `4.16x`, so the check discriminates rather than restating. Two notes: the
proposition prints `2.356` where the value is `2.354`; and **the correction
reached one of three copies** — `theory_working_notes.tex:1236` and
`working_notes.md:638` still say `27%` (F73), which `grep -rn '27\\%'` finds in
one command.

**New, and it answers a request addressed to this role in the file — F74.**
`theory.tex:156` carries `%% AUDIT (correctness-auditor): please double-check
this eigenvector/normalisation construction`. Measured at `n = 8`: the weight
partition **is** an exact global lumping (`8.9e-16`), so the *lumped* chain's
eigenvectors lift with no `1/sqrt(binom)` rescaling — but a general
weight-constant `g` is **not** an eigenvector (residual `0.965`), and the boxed
`Λ(q(1-2h/n))` profile is not one either (residual `0.403`, `1-|cos| = 0.030`).
It is the `n → ∞` profile, and `theory.tex:1672` says so 1500 lines later while
the box does not. This is the `u_trap` shape the user flagged from
`graphs/complete`: exact **form**, not exact **object**. *Owner:* Implementer /
`theory.tex` curator — split the comment's clause (i), tag the box, carry the
`0.16/N` accuracy up to it.

**Should be fixed, not blocking:** F58 (margin quoted by its `n`-range
endpoints — I still hold this as non-blocking), F61, F62, F63, F64, F65's
`assert nfail == 8` (the docstring in the same test calls it "a floor"), F67,
F68, F76 (`crosssector.gate`'s `1e-11` has `1.16x` headroom and the residual
grows `~10x` per four depths — it will go red on a correct extension of the
dense grid), F77.

**I withdraw C22's "F66 is not blocking".** Its `q` half is fixed; its `T` half
changed character — the board no longer merely lacks a range, it states a `T`
its own module refutes. That is item 1 above.

**Blocked-by:** nothing. **Blocks:** `status/status.json`
`perfect_matching.audited`.

---

## C25 follow-up — `graphs/path`, filed 2026-09-01 by Adam Auditor

Twelve findings, `F81`–`F92`, in `families/graphs/path/auditor_suggestions.md`.
Filing does not notify anyone; this is the notification. *Owner:* Implementer
(path), except where noted.

**The headline claim is TRUE and is now a theorem — F81.** `PATTERN.md` 2.5b's
semi-empirical dominant eigenvector is an **exact** eigenvector of the parity-`p`
block at finite `n`, and it does not need the `n = 4..10` sweep: the same-sign
gate is heat-bath on one wall spin whose conditional mean is *linear* in its two
neighbours, so affine functions of the wall spins are an exactly invariant
`(n-1)+1`-dimensional subspace, the restriction is a tridiagonal Dirichlet
Laplacian, and the `w` term is forced by the two frozen boundary spins. Verified
independently from a locally built kernel (`<= 1.8e-15`, `q = 2,3,5`, `n = 4..10`,
every `k`, both parities; `<= 3.0e-15` at `n = 16,32,64,128` by a row-free
`O(n^2)` route). **This is a genuine exception to the `u_trap` pattern, not a
third instance of it.** Please put the four-line proof in `theory.tex`
`sec:eigenspace`, which is currently empty.

**Blocking, in the order I would fix them.**

1. **F82** — the mixed sector's `r = 2` truncation residual is computed nowhere
   (`rank1_residual_at_T_reach` is `None` on all three mixed rows), and it is
   `0.785` at `n = 128` against the `0.16` the README quotes for the whole
   column. Worse, it **does not saturate**: the ceiling grows `~0.83n` and the
   `Theta(n^2)` strong `T_reach` cannot suppress a `Theta(n^-3)` gap, so the
   amplitude error grows like `Theta(n)`. The depth cost stays `0.2–0.34%`.
2. **F83** — the three mixed rows carry the **same-sign** handover depth. Their
   own sector's competitor is `k = 2`, not `k = 3`, and its value is `5.0x`
   larger at `n = 128` (`809 302` against the stamped `160 294`, delivered at
   `109 678`). The sibling field is already sector-gated in the same function;
   this one is not.
3. **F87** — `README.md`'s *"local exponent over `n = 48..128` ... `1.91`–`2.03`
   for the four strong ones"*: two of the four have no window above `48 -> 64`,
   and `1.91` is the `24 -> 32` value. Over `n_lo >= 48` the strong range is
   `1.9916`–`2.0306`, and `additive_strong`'s sequence is non-monotone and still
   rising, so `1.99` is not a converged `2`.
4. **F84** — one residual, computed for the relative readout, stamped on the
   additive/measurable/anticoncentration rows; its **sign is wrong at 6 of 8**
   measured points for additive and its magnitude is up to `9.4x` off.
5. **F85** — `"tends to R = (u_3/u_1)^2 ~ 0.34 ... 3.4% and stops"`: the formula
   named tends to `1/9`, the number quoted is a *different* object at `n = 128`
   whose limit is `pi^2/8 - 1 = 0.2337`, and the depth cost is `2.9%` at
   `n = 128` falling like `1/ln n`. Right conclusion, wrong constant, wrong
   object.
6. **F86** — `deliverables.py`'s docstring says `additive_weak`'s amplitude
   "saturates". It grows like `sqrt(n)` (slopes `0.447 -> 0.490`). If it
   saturated, `T_reach` would be `Theta(n)` and the sentence's own conclusion
   would be false.
7. **F88** — **`graphs/path` has no test in `tests/`.** The `500 -> 510` delta
   in this pass's report belongs to `graphs/complete`; `git log --name-status`
   over the seven commits touches no path test. Four assertions are specified in
   the finding and I have run all four.

**Documentation, not blocking:** F89 (README points at an empty `theory.tex`;
`status.json`'s `writeup: no` is correct — but `path.data` still reads `[10,
false]` while `deliverables.py` runs to `n = 128`, *Manager's file*), F90
(the reflection-parity mechanism is confirmed and is a real third branch for
`PATTERN.md` 2.5b — but `p = 0 <-> reflection-symmetric` is the **odd-`k`**
statement and alternates with `k`; fix before lifting it into the playbook),
F92 (even multiplicity holds in the mixed sector only with the absorbing label
counted).

**Two upgrades — F91, and these make the column stronger, not weaker.**
(a) `A1` is not merely "declared": `theory/convergence_reductions.tex`
`lem:palindrome`(3) gives it from (P_L) plus per-layer transposition invariance,
and path's i.i.d. single-letter word satisfies (P_L) trivially. Corroborated:
detailed balance `<= 1.4e-16` in **both** sectors, `q = 2,3,5`, `n = 4,6,8`.
Cite the label and move it out of "Not settled". *I could not measure A1* — no
orientation-word sweep exists — so this is a derivation agreeing with a
derivation. (b) The multi-wall extrapolation now has **nine** points, not four:
`exact/one_wall = 87.6, 5.18, 1.53, 1.14, 1.06, 1.03, 1.02, 1.01, 1.01` at
`n = 6..22` (`q=2`), reproduced independently by row propagation, plus a mass-gap
argument that makes it structural rather than extrapolated.

**Blocked-by:** nothing. **Blocks:** `status/status.json` `path.audited`, which
I did not touch and which still reads `"no"`. I did **not** change
`status/status.json`; nothing in F81–F92 contradicts `path.form = done` for the
seven cells — the forms exist and are right — but F82, F83 and F87 change what
several of the published rows *mean*.

---

## C26 follow-up — the strong-additive `T` equation (Adam Auditor, 2026-09-01)

Findings F93-F98 in `families/perfect_matching/auditor_suggestions.md`.
Reviewed `families/perfect_matching/addstrong_T_equation_notes.md` (`ed62e7d`).
**Its arithmetic is right in every table** — I found no numerical error in it.
Nothing below is blocked on anything.

**Blocking — `theory.tex` states two different depths for one row.**

1. **F93** — \S2.4's boxed eq (13) (`eq:rv-addstrongexplicit`) is *algebraically*
   the summary-table row corrected away six hours earlier at `cfc35fd`: the same
   `K = 0.790743` and exponent, `lambda_*(n,q)` where the old row had
   `lambda_inf`. It under-reports depth by `0.335` layers at `n = 1024` and
   `0.323` at every `n >= 1e5` — it does **not** improve with `n`. Replace it
   (F96's `new+` is the recommended replacement) or delete the box and
   cross-reference row 6. **Do not leave both in the document.** *Theo.*
2. **F94** — the comment at `theory.tex:114-119` mis-states the bug it fixed:
   the old row was the **two**-term `W_{-1}` truncation, and its `ln(1/eps)` is
   the second term `L2`, not an extraneous factor. Deleting that factor, which
   the sentence licenses, costs `1.6` layers at `eps = 1e-2`. Row 6 itself is
   correct — this is the explanation, not the formula. Replacement wording is in
   the finding. *Theo.*

**Should-fix.**

3. **F96** — adopt `new+`: the note's form with `C0 -> C0 + g1 q^2/n`,
   `g1(q) = -(q^2+1) alpha(q)/(2 q^2 (q^2-1))` — one added term, and the
   constant is already printed at `theory/epsilon_scaling.tex:437` as
   `eq:current`'s `-1.773/n`. Residual goes `O(1/n) -> O(1/n^2)`: `+0.159 ->
   +0.0062` at `n=16`, `+0.0343 -> +0.0003` at `n=64`, `2e-4` layers at `n=80`.
   This answers the note's own \S5 objection that the new form buys nothing
   inside the certified range. Keep summary row 6 as it stands. *Theo + Iggy
   (a `pm_series` implementation, and `fig_addstrong` should draw it).*
4. **F95(c)** — any implementation needs `return None` unless the `W_{-1}`
   argument is in `[-1/e, 0)`. At `n = 2`, `lambda_*(2,q) > 1` so `g_n < 0`, the
   argument goes positive, and `lambertw(...).real` silently returns `-28.04`
   (`q=2`) / `-223.99` (`q=5`) where `zero_form_depth` returns `None`. Same
   latent gap in `addstrong_lambertw_depth_form` (leaves the branch at
   `eps > 0.2909`, `q=2`) — harmless at published targets, undefended. *Iggy.*
5. **F98** — two stale labels: `figures/form_pm.py:367` claims to draw
   `eq:rv-addstrongexplicit` and does not (that is how F93 survived);
   `figures/pm_series.py:353` opens with `eq:rv-addstrongdepth` and then writes
   `eq:current`. *Iggy.*

**Documentation, not blocking.**

6. **F95(b)** — restate the note's tables in one sign convention with a sentence
   naming which forms are optimistic. As printed, row 6 and the new form look
   like they err the same way; in fact the new form is the only one that
   over-reports depth, and the other two under-report. *Whoever owns the note.*
7. **F97** — `addstrong_deep.constants()`'s "any `d` ... gives the same float" is
   false at `q = 3, 5`: the boundary amplitude is log-periodic in `ln d` with
   relative amplitude `9.6e-11 / 1.8e-6 / 2.7e-4` at `q = 2/3/5`. Effect on any
   published depth `<= 1.0e-4` layers, so **no reported number is wrong** — but
   differencing against it to get a sub-leading term fails silently (returns
   `-4.0e-5` at `q=5, delta=1e-3` against a true `-0.084985`). Add the range
   qualifier there and at `theory/epsilon_scaling.tex:427`. *Theo.*

**What I did not check:** `eq:zero` itself — every comparison above is against
`AD.zero_form_depth`, not against chain data. And the label claim is untouched:
`new`/`new+` remain lower bounds on the notion above `n = 80` exactly as the
solid line is. A more accurate closed form does not widen that range.

### C26b addendum — the path metric (same day)

Re-scored the same nine forms by **convergence domain** rather than worst-case
error on a grid. Two new findings, and one correction of my own C26 report.

8. **F99** — `theory.tex:102`, summary-table row 6's `+o(1)` is unqualified and
   the row is `o(1)` only if `ln(1/eps) = o(n)`. At fixed `n` it diverges
   linearly in `ln(1/eps)` (`29 149` layers at `n=1024`, `ln(1/eps)=1e7`); on
   `ln(1/eps) = c*n` it plateaus at `-c(q^2+1)/(2 ln^2(1/lambda_inf))`. Fix
   together with F93: \S2.4 carries the joint-path sentence that row 6 needs and
   (13) satisfies, so the caveat is currently attached to the wrong equation.
   *Theo.* **Follow-up, not a claim:** the other three `lambda_inf`-based rows in
   that table share the exposure by construction; I did not score them.
9. **F100 / correction** — **my C26 report said E2 shares row 6's convergence
   domain. That was wrong.** `E2 = (g_inf/g_n) x row 6` converges on every path
   with `n->infinity` at `O(1/n)`, verified to `theta=3`; row 6 diverges there.
   So the cheapest repair of the domain is one multiplicative factor on the
   existing row. Does not change the F96 recommendation (`new+`), but E2 is now
   the fallback rather than a middle option — with F95(b)'s sign warning, since
   its `-1.21/n` floor is the optimistic direction.

Also worth carrying to whoever owns \S2.4: **(13) is not simply a worse row 6.**
It carries `lambda_*(n,q)`, which buys it a domain row 6 does not have (it
converges when `eps->0` faster than `e^-n`, where row 6 plateaus). F93 stands —
two formulas for one row, and the box under-reports `0.323` layers at fixed
`eps` — but the two are **incomparable**, not ordered.

### C26c — the user's decisions, and one finding that changes how the figure is read

**Decisions taken by the user 2026-09-01 (record them, do not re-litigate):**
- **Summary table row 6 -> E2.** `T = [p ln n - W_{-1}(-g_inf e^{-C0} eps)]/g`,
  chosen on readability. It also repairs F99's domain defect
  (F100). The row's `+o(1)` no longer needs the `ln(1/eps) = o(n)` qualifier
  once E2 replaces it -- **but check that before deleting the qualifier**, and
  note E2's `-1.21/n` floor is the optimistic direction (F95b).
- **`new+` goes in the derivation** as the most accurate convenient form, not
  in the summary table.
- \S2.4's statement-of-results form is still open; see F101.

10. **F101** — against the **measured** data (not `eq:zero`), the four
    converging forms are indistinguishable — their spread is `17%-27%` of
    `eq:zero`'s own residual at every plotted `n` — and **row 6 is the most
    accurate of the five over `n = 6..256` because two errors of opposite sign
    cancel there.** The `fig_addstrong` caption notes the observation and not
    the mechanism, which points a reader at the worst-domain form. Caption fix
    specified in the finding. *Theo.*

**Ready to paste:** `_agents/correctness-auditor/addstrong_forms.tex` — the kit,
the template table and all four forms at general `q` and at `q=2`, verified to
`7.0e-8` layers at its printed precision, compiles under this repo's preamble
(checked with `tectonic`, which is in the `rqc-t2` env).

### C26c note — if the table and \S2.4 take DIFFERENT members of {E2, E3}, they differ by one character

Live risk in the current plan (user leaning E2 for the summary table, E3 for
\S2.4). In general-`q` display form the two equations are:

    E2:  T = [ (alpha+1/2) ln n - W_{-1}( -ln(1/lam_*(INFINITY,q)) * A * eps ) ] / ln(1/lam_*(n,q))
    E3:  T = [ (alpha+1/2) ln n - W_{-1}( -ln(1/lam_*(  n     ,q)) * A * eps ) ] / ln(1/lam_*(n,q))

with `A` the same amplitude block. **They differ by one character**, and they
are 0.05-0.09 layers apart at the `n` the figures plot. A document carrying both,
four pages apart, is a transcription hazard of exactly the class that produced
the `2.4495`/`2.6733` slip -- and worse, because here BOTH are correct, so
nothing downstream disagrees when they are swapped.

**DEFERRED by the user 2026-09-01** -- recorded as a possible change, not a
blocker; they are considering differentiating the summary table from the
statement of results deliberately, in which case a difference between the two
is a design choice rather than a slip. **If it is deliberate, it still has to
be loud** -- different symbol names, not `infinity` versus `n` inside one
subscript, because both forms are correct and nothing downstream disagrees
when they are swapped.

Earlier recommendation, kept for the record: one of {E2, E3} in both places. The tension is real and small:
E2's `q=2` table row is shorter to print (its `W` argument is the single
constant `-1.2646334 eps`), E3's definition tree is smaller (`lam_*` at one
argument, no `lam_inf`). If they must differ, the difference has to be loud --
different symbol names, not `infinity` versus `n` inside one subscript.

**House style, `\log` vs `\ln`.** User's convention is `\log` for the natural
log. `_agents/correctness-auditor/addstrong_forms.tex` is now `\log` throughout.
The documents are not: `\ln` appears **125** times in
`families/perfect_matching/theory.tex`, **86** in `theory/epsilon_scaling.tex`,
**117** in `theory/approximations.tex` (against 4 / 2 / 1 uses of `\log`). So
pasting the snippet as-is introduces a mixed convention inside one section.
Either convert a whole document at a time or leave the snippet on `\ln`; do not
land a section that uses both.

### C26d — the E3 row is IN `theory.tex` (user-directed, 2026-09-01)

`families/perfect_matching/theory.tex` \S2.4: `eq:rv-addstrongexplicit` replaced.
It is now `E3`, with `omega(q)` added to the subsection's definition gather.
`lambda_*` (eq:rate) and `Lambda` (\S eigenspace) are referenced, not repeated;
`alpha(q)` stays because \S2.4 is where it is first defined. Notation per user:
`\log`, and `log lambda_*(n,q)` rather than `-log lambda_*(n,q)^{-1}`, which
removed every reciprocal from the row. Equation numbers shifted: the implicit row
is now (13) and the explicit row (14).

**Verified after landing.** `omega` read back out of the `.tex` at its printed
7 s.f. and the boxed row re-evaluated from the compiled expression: agrees with
the audited `E3` to `5.96e-08` layers over `q = 2,3,5`, `n = 8..1e6`,
`eps = 1e-1..1e-20`. The three gap numbers quoted in the new prose recomputed:
`0.1307 / 0.0192 / 0.0059` at `q=2`, `n = 80/1024/4096`, and `0.0682 / 0.0610`
at `n=80`, `q = 3/5`. Compiles clean under `tectonic` (no new undefined
references; `sec:f-addstrong` resolves).

**I changed no Python. The test suite was not re-run** -- nothing it covers moved.

**Still open, and all of it is now downstream of one figure:**
1. **The figure remake.** Purpose is fixed: show how the form differs from the
   real data. It must plot **(14)**, not `addstrong_zero_depth_form`. Two things
   the caption has to carry: (a) `(14) - T_exact` changes sign inside the plotted
   range, at `n ~ 403` (`eps=1e-2`) and `n ~ 801` (`eps=1e-4`) -- on the
   `|.|`-log panel each is a downward spike that reads as an artefact without a
   sentence; (b) below `n ~ 500` the panel is `eq:zero`'s remainder, not the
   closed form's (`eq:zero`'s share of `|E3 - T_exact|` is 99-112% at every
   `n <= 80`). *Iggy.*
2. **F98(a) now bites harder.** `figures/form_pm.py:367`'s docstring claims to
   draw `eq:rv-addstrongexplicit`; that label now holds a *different formula*
   than when the docstring was written, and it is still not the line drawn.
   Resolved by item 1.
3. **F99** -- summary row 6's unqualified `+o(1)`. Untouched: the user deferred
   the row's form pending a possible re-scoping of the summary table. The row as
   it stands still needs `ln(1/eps) = o(n)`.
4. **F101's dashed line.** \S2.4 and the summary table now state different rows,
   which is the deferred E2/E3 question in a new place. Whatever the table ends
   up carrying is what the dashed reference should be.

### C26e — the figures now draw the row \S2.4 states (user-directed, 2026-09-01)

**`figures/pm_series.py`** gained `addstrong_omega(q)` and
`addstrong_e3_depth_form(n, eps, q)`. `omega` is written as the document prints
it, not as `exp(-C0)`, and **raises if the two disagree by more than `1e-13`
relative** -- the transcription is checked, not trusted.
`addstrong_e3_depth_form` returns `None` where the `W_{-1}` argument leaves
`[-1/e, 0)`: `n = 2` (where `lam_* > 1`) and the large-`eps` end.

**`figures/form_pm.py`**: `fig_addstrong` and `fig_addstrong_q` both draw
`addstrong_e3_depth_form`. Right panel is `|that line - those dots|`, nothing else.

**Two lines removed from `fig_addstrong` -- a judgement call, overrule freely:**
- `addstrong_zero_depth_form` (the implicit solve). \S2.4 derives the boxed row
  from it; it is not what \S2.4 states, and the two differ by `<= 0.131` layers
  at `n >= 80`, so drawing both put two indistinguishable curves on the left and
  made the right panel ambiguous about which row was being scored.
- **the dashed row-6 reference.** F101: it is the *more* accurate of the two
  against this data over `n = 6..256` (`-0.29` against the boxed row's `+0.41`
  at `n=80`), and it is so by cancellation, while its own remainder needs
  `ln(1/eps) = o(n)`. One line puts it back once the summary table's row is
  settled and the caption can say what it is for.

**Captions regenerated, and one stale set found.** `fig:pmaddstrongq`'s
residuals (`-0.014 / +0.023 / +0.048` at `n=4096`, and the `+0.947 -> -0.001`
sequences) were computed against the OLD line; now `-0.015 / +0.023 / +0.048`,
quoted at the target the figure draws (`eps=1e-9`) rather than at `1e-20`. The
`+95 layers at n=4` I suspected was stale is **correct** -- it is the `q=2`,
`eps=1e-20` cell -- but it was quoted in a figure drawn at `eps=1e-9`, so it now
reads `+55`, the plotted cell.

**Placement.** `\usepackage{float}`; all six \S2 figures `[h] -> [H]`, so each
sits immediately after the row it illustrates instead of floating pages away
(Figure 4 was landing after \S3). **Cost: `[H]` leaves the bottom of the
preceding page empty.** Revert to `[htbp]` if the whitespace is worse than the
distance.

**`eps=1e-20` is out of both captions.** It survives at `theory.tex:358`, where
it is the *range the `O(1/n)` bound was checked over* rather than data anyone
plots; narrowing it there would discard checked evidence, so I left it. The
record should keep sweeping to `1e-20`: `addstrong_deep`'s deviation gauge costs
the same at every target, so the deep end is free.

**Suite: `510 passed, 14 skipped` (101 s).** Every Python change preceded that
run; everything after was `.tex` and docstring prose.

---

## SF16 — `n = 128` is done exhaustively, and SF15's memory wall is gone — DONE (needs routing) — filed by Sammy Speedster, 2026-09-01

**Filing this notifies nobody. The Manager routes it.**
**Read:** `_agents/speed-auditor/notes.md` SF16 for the full record;
`families/perfect_matching/block_chain.py` for the route.

- **The user asked for `n = 128` with no unproven assumptions. It is computed.**
  `q = 2`, `T <= 40`, all-`h`, four processes each inside the 120 s cap
  (60.2 / 90.5 / 80.3 / 64.2 s), **peak RSS 0.62 GiB** against SF15's counted
  **16.94 GiB** for the census route. `h = 1` attains both maxima at every
  depth; ties `28/16/4` at `T = 1/2/4`. Rows are in
  `families/perfect_matching/reference/block_chain.json`
  (`blocks128`, `additive128_{a,b,c}`, `assemble128`).

- **Nothing is assumed.** `h = 1 attains the max` is an OUTPUT. The `h` search
  is cut by two theorems — a TVD is at most 1, and
  `TVD(h,T) <= (1/2) sqrt(d(h,2T))` (Cauchy-Schwarz + reversibility) — which
  exclude **100 of 127 values of `h`** at `n = 128`; the other 27 are computed
  exactly. `stage_assemble` asserts BOTH halves (the excluded stay under the
  max; the non-excluded were actually computed).

- **Whoever owns the reach declarations and the status board.** The exhaustive
  all-`h` range recorded as `exhaustive_all_h=dict(q=2, n_max=...)` and
  `stab_chain.py`'s reach table are now understated for the shallow claim:
  it is `n = 128`, not 100. `ARGMAX_SIZES` / `stage_argmax_contiguous`'s
  "`n = 104` is refused on memory" is still true **of that route** and should
  say so rather than reading as a family-wide wall.

- **For whoever quotes the recorded `argmax*` additive rows — they carry ~5
  significant digits at `T = 40`, not 16.** `stage_argmax` records `curves`,
  the ABSOLUTE gauge, whose floor at `n = 64` is `~1e-14` against a TVD of
  `1e-10`. Demonstrated, not inferred: the two layer builds agree to `8.2e-15`
  in the same deviation gauge, and the recorded `1.98999497e-10` at
  `n=64, T=40` is `1.99002545e-10` in the deviation gauge. **No published
  conclusion changes** — it is a 5th-digit effect on a depth-to-reach — but a
  residual quoted against those rows below `1e-4` relative is reading the
  gauge, not the physics.

- **`relative_strong` is now cheap enough to be free.** Exhaustive over all `h`
  and every depth in **0.4 s at `n = 128`** (the whole cost is the one layer
  build). Its per-label diagonal is a sum of NON-NEGATIVE spectral terms, so it
  **never floors** — unlike the deviation-gauge route, which needs rescaling
  and reports a `floored_from`. Whoever owns `relative_strong`'s deep-depth
  numbers may want to re-read them off this route.

- **Theo Theorist, if the Manager wants it tightened.** Two things are used as
  theorems and cited rather than written into `theory/`: (B2), the isotypic
  block decomposition with `h`-independent blocks and the Hahn transform as the
  symmetry-adapted basis; and the `chi^2` certificate. Both are standard and
  both are *measured* here (blocks rebuild every `h` to `2.8e-16`; the
  certificate is tested at every `h` in `tests/test_pm_block_chain.py`), so
  this is about the written record, not about doubt.

**Blocked-by:** nothing. **Blocks:** the plotted depth series gaining
`n = 128`, which SF15 recorded as unreachable and which is now reachable.

## h0-dominance-proof — make "h=0 dominates" a theorem, and test the cross-family principle — TODO — filed by Manager, 2026-09-02

Surfaced by the archivist survey of `/Users/danielbelkin/vibecoding/graph_t2_simplified`.
Nothing to port; this is a proof gap inherited, not a code gap.

**Why it matters.** `graphs/complete`'s `relative_weak` is the max over PAIRS
`(b,a)`, and the expensive part is the max over labels. `h = 0` is **measured**
to dominate, tie count 1, over `n = 8..64` in this repo's own `phase1` sweep
(`families/graphs/complete/working_notes.md` section 2.1). If that identification
holds, the notion collapses onto the `h=0` tridiagonal birth-death chain
(`spectral.py`, `O(n)` states, log space) and `reference/reduced_gate.json`
already probes that route to `n = 2471, 3000`. **So the proof is worth roughly
two orders of magnitude in `n` on a green cell.**

**Prior art, and its limits.** Upstream's `ideas/complete_max_over_labels_proofs.md`
records two routes, **neither completed**: dual Hahn orthogonal polynomials, and
stochastic ordering / total positivity. Its own status line is *"verified
EXHAUSTIVELY for N<=24, NOT proven for general N."* **This repo's measured range
(`n = 8..64`) is already longer than upstream's**, so the honest statement here
is a measured range with the gap named -- not a proof, and not upstream's number.

**The reusable half, which may be the better attack.** The same document states a
cross-family principle: the argmax label is whichever maximises overlap with
**wherever the slow modes localise** -- weight-origin for `K_n`, parity sector for
`star`, boundary for `path`. This repo found all three independently, so the
principle has three confirmations it did not have upstream. If that is the
mechanism, `h=0` dominance is a statement about where the slow modes sit, which
may be provable directly and checkable far past any label sweep -- and it would
apply to `star`'s and `cycle`/`path`'s argmax claims at the same time.

**Owner:** a theorist. `theory/` deserves the pointer either way, since the
document itself is not in this repo and its two dead ends are worth not
re-walking.

### CORRECTION — 2026-09-02, Adam Auditor. My own filing overstated the case, and the reason is the MARGIN.

*The Manager asked for this correction by name: "I filed that task calling it
'worth two orders of magnitude in `n`'; the decaying margin makes that much less
safe and my filing should be corrected." Measured today from
`families/graphs/complete/reference/reach.json`; see `auditor_suggestions.md`
F110/F111 and `CONDITIONALITY.md`.*

**1. "Worth roughly two orders of magnitude in `n`" is an over-claim, because
the thing the proof would license is a margin that DECAYS.** The `h = 0`
exclusion margin, `q = 2`, `n = 32..192`:

    0.199  0.123  0.089  0.069  0.056  0.040  0.023   nats

roughly `6/n`, and still falling at the largest size measured. **The runner-up
is `h = n`** — the *other* extremal label, measured 2026-09-02 at
`n = 32, 48, 64, 96, 128`, with `h = n-1` a clear third — so this is exactly the
two-extremal-label near-degeneracy `README.md` item 4 already derives from the
closed-form eigenvector: they are **degenerate at leading order** and split at
`O(1/n)` (`|v(n)/v(0)| = 1 - 2.68/n`). The decay is structural, not noise, and
the proof route has to explain a split that vanishes rather than a gap that
persists. **That makes the proof harder than my filing implied, and it is
probably why upstream's two routes did not close.**

**2. Three functional forms fit the measured margin and they disagree about
whether the claim survives at all.** `(9.736 - 0.975 ln n)/n` (rms `7e-4`) is
negative past `n ~ 2.2e4`; `-0.0142 + 6.73/n` (rms `2.2e-3`) crosses zero at
`n ~ 474`; `12.28 n^{-1.186}` (rms `1.3e-2` in the log) never crosses. **`474` is
inside the `n = 2471` the filing quoted as the prize.** So "two orders of
magnitude" is not a range the current evidence licenses; it is the range the
route *computes* to, which is a different claim.

**3. The consolation clause I wrote is also wrong in one place.** I wrote that
`star`'s and `cycle`/`path`'s argmax claims would fall out of the same
slow-mode-localisation mechanism. **`cycle`'s already has a proof and does not
need one**: its mixed argmax is *derived*, not swept — every coefficient
`q^m sin(pi m/n)` of the closed-form mixed eigenvector is strictly positive, so
the max forces the single-zero orbit at every `n` and `q`. `path`'s is derived
from the sign of `w`. **`star`'s is the one still measured**, and its margin runs
the *favourable* way (runner-up ratio `0.51 -> 0.42` over `n = 6..40`,
flattening), so it is the least urgent of the three, not a co-beneficiary.

**4. What is still true, and is the reason to keep the task.** `h = 0` dominance
is measured over a longer range here than upstream's `N <= 24` — exhaustively to
`n = 64`, and certified over every depth in `[T_p, 1.3 n^2]` to `n = 192`
(`n = 256` in two scripts) — and it is unproved. A proof would remove a decaying
margin from under a published cell, which is worth more than the `n` it buys.
**Re-scope the task in those terms:** the deliverable is *"the `h = 0` vs `h = n`
splitting, with its sign, at all `n`"* — a two-label statement, not a
max-over-all-labels statement — because the certificate says every other row is
excluded by margins that are not thin.

**5. And there is a cheaper partial win, worth naming so it is not skipped.**
The mixed `h = n-1` margin obeys `exp(margin) = 1219.5/n`, flat to four digits
over `n = 64..192`, so the mixed certificate's own law predicts it stops closing
near `n ~ 1220`. Deriving *that* constant from the mixed eigenvector — which
this family has in closed form — would be a genuine theorem about where the
certificate ends, and it is a strictly smaller object than the `h = 0` proof.

**Owner unchanged (a theorist).** Do not close this task by extending the sweep:
the sweep is `~n^4` (`37.9 s` at `n = 192`, `~10 min` at `n = 384`) and would not
settle the fit ambiguity anyway.

---

## [audit, follow-up] Surface conditionality: the registry needs a consumer — TODO — filed 2026-09-02 by Adam Auditor

**What exists now.** `CONDITIONALITY.md` at the repo root: per family x notion,
the assumption, its status (`proved` / `measured to n=X` / `assumed`), what fails
if it is false, and the margin **with its direction in `n`**. Seeded by the
auditor; **owner is the Manager**, per the living-document tier rule in
`README.md`.

**Why it is at the top level and not in `_agents/`:** it has to be readable
beside a number — cited from a status cell, a table footnote, a caption. A caveat
across the working-record boundary scores as present to a grep and absent to a
reader, which is the placement failure `PATTERN.md` §0.2 was repaired for.

**The headline it exists to fix.** Three board cells are green, conditional, and
do not say so — all three are `relative_weak`, each published `3x`-`20x` in `n`
past the range over which the label max was actually taken:
`star [448 vs 60]`, `brick/open [256 vs 16]`, `brick/peri [40 vs 12]`. They render
in the same green as `spectral_gap`, which rests on nothing.

**Work items, smallest first. I did not do any of these — `status/status.json`
and `summary_table/` are out of the auditor's scope.**

1. **Board, data only, no code.** Add `identified_to` entries for the six
   families that lack one. `status/render.py` already caps the displayed `n` at
   `identified_to[0]`, so this alone removes all three misleading cells. The JSON
   is drafted in the findings: `graphs/star` F112, `brick/open` F114,
   `brick/peri` F116, `graphs/complete` F111.
2. **Board, one renderer line.** Add `"status": "proved"|"measured"|"assumed"`
   and `"rests_on": "<CONDITIONALITY.md anchor>"` to each entry; hatch any cell
   whose status is not `proved`; one legend item. Do **not** add a second number
   to the cell — showing the identified `n` and not the computed one is already
   the right call.
3. **Board invariant.** A data cell may be green only with an `identified_to`
   entry *or* an explicit `"identified_to": "unconditional"` naming why (single
   kernel entry / eigenvalue). No default, for the same reason `LAYER_RULE` and
   `sector_collapse_licensed` have none.
4. **Grand Table, one field and one dagger.** Add an optional `"condition"` per
   cell in `table_data.json` (the file the generator's docstring calls "the
   record"); `run_checks()` prints a mismatch for any non-`open` cell without
   one; the page gets a single `†` on conditional coefficients and one footnote.
   `partial` (no closed form) and `†` (closed form, unproven premise) are
   independent axes and both are needed — `graphs/path`'s strong rows need `†`
   and are not `partial`.
5. **`graphs/path` is the pipeline case.** It is the only family whose numbers
   reach the Grand Table machine-readably (`reference/asymptotics.json:summary_rows`);
   adding `condition` there makes it the first cell whose conditionality travels
   with the number instead of by hand. See F115.

**Blocked-by:** nothing. **Blocks:** nothing — but every day it is unfiled, the
three green cells above read as verified.

---

## [speed, follow-up] Build `graphs/complete`'s block route — the diagonal readout only

*Filed 2026-09-02 by Sammy Speedster (speed auditor). Filing does not notify
anyone. See `families/graphs/complete/auditor_suggestions.md` F-C1.8 and
`families/graphs/complete/working_notes.md`, "What a defensible `identified_to`
entry would need".*

**The state.** `families/graphs/complete/reach.py` (landed, `a71f371`) certifies
the all-`h` label search — the step that decides whether a recorded number IS
the notion — to `n = 192` in one script and `n = 256` in two, at every depth in
`[3n, 1.3 n^2]`, `q = 2..5` to `n = 96`. It replaced an exhaustive sweep that
reached `n = 64` (additive) and `n = 48` at one depth (relative). It is
`O(n^4)`, propagation-based, and the wall is time.

**The lever nobody has pulled.** `spectral.py`'s module docstring already states
the structure: `spec(K|W_b) = U_{j <= min(h,n-h)} spec(B_j)`, each value once
(Gelfand pair), blocks independent of `h`, gated against the dense route at
`n = 6, 8`. With the symmetry-adapted (Hahn) coefficients,

    g_h(T) = K^T(b,b)/pi_b(b) - 1 = sum_j sum_m lam_{j,m}^T c_{h,j,m},  c >= 0

comes out of **one** eigendecomposition — every `h` and every `T`, no
propagation, no floor, because nothing cancels. This is exactly
`families/perfect_matching/block_chain.py`, which took that family's all-`h`
search from a 16.94 GiB memo to 0.15 GiB and `n = 128` in **0.4 s**. On
`complete` it should reach `n ~ 1000`.

**Carry PM's warning, which is the whole reason to scope this narrowly.** The
same expansion is catastrophic for the `l1`/additive readout: at `n = 64` it
returned `2 max_b TVD = 4865` where the truth is `2.0`, because
`1/sqrt(pi(b)) ~ 1e38` multiplies `O(1)` row entries. It agreed to `5e-15` at
`n = 12`. **Build it for the DIAGONAL (relative) readout only, and gate it at
`n = 64` against a recorded row — not at `n = 12`, where the failure cannot
exist.** `reach.py`'s `stage_gate` is the shape: compare at every depth in the
window, at the largest size with an independent answer.

**Two smaller items in the same area, both cheap, neither mine to fix:**

1. **`additive.stage_strong_max` is not a supremum** (F-C1.5, F-C1.9). It
   compares the mixed max against the same-sign `h = 0` ROW, understating that
   sector by up to `1.4347x`, and
   `reference/additive.json:strong_max[n=48].mixed_wins_from_T = 1` is **wrong**
   — the true values are `1/1/1/2/8/6` at `n = 16/24/32/48/64/80`. The fix is
   `tvd_rows(n, q, 'same', len(Tm)).max(axis=0)` in place of the `h = 0`
   propagation, plus a rename (the field computes
   `mixed_beats_the_h0_row_from_T`). **5.1 s at `n = 80`**, and it extends the
   recorded grid to `n = 80` at the same time.
2. **A1 is undeclared in this family** (F-C1.9(1)). Nothing in
   `families/graphs/complete/` calls `shared/notions.py`'s `additive_error` or
   `relative_error`, so the `sector_collapse_licensed` argument — which that
   module deliberately gives no default, because A1 is measured FALSE at even
   brickwork depth — has never been answered here. It is a **theorem** for this
   layer rule (`theory/convergence_reductions.tex` `lem:palindrome` part (3):
   i.i.d. layers of independent Haar gates make the word a palindrome in
   distribution at every depth). One sentence in `ensemble.py` and one field in
   each strong-notion JSON.

**Owner:** whoever next owns `graphs/complete`'s code. Item 1 is a correctness
fix and should not wait for the block route.

---

## SP-K follow-up — the rank-`k` Krylov route: three items, one of which is a correctness question I did not adjudicate

*Filed 2026-09-02 by Sammy Speedster (speed auditor). Filing does not notify
anyone. New code landed: `shared/solvers.py`, `families/graphs/rank_k_reach.py`,
`tests/test_solvers.py` (11 tests, 11 s). Findings: F103/F104/F107/F109 in
`families/graphs/path/auditor_suggestions.md`, F105/F106/F108 in
`families/graphs/cycle/auditor_suggestions.md`.*

### 1. **[correctness, and the one that matters]** Is `graphs/cycle`'s same-sign selection rule a theorem?

**Owner: the correctness auditor and whoever owns `graphs/cycle`'s theory.**

Measured (F105): on the odd-parity same-sign block, the query row `b = 1...10`
has overlap `|c| ~ 1e-15` — machine zero — with the **top** eigenvector of its
own block, and decays at a smaller eigenvalue instead. Reading `lam.max()` as
the rate is **28.7% too large in depth at `n = 10`, 13.4% at `n = 16`**. Both
numbers are exact free-fermion band sums in this family's own closed form, so
both are genuine eigenvalues; the question is only which the row excites.

**What to decide:** whether the vanishing overlap is a momentum/parity selection
rule (a theorem, belonging in `theory.tex` beside the spectrum, and changing
which `lambda_1` the odd-parity same-sign amplitudes are quoted against) or a
property of this particular `b`. **I measured it at four sizes and did not
derive it, and I am not adjudicating it.** The measurement is reproducible with
`python families/graphs/rank_k_reach.py selection cycle` (12 s).

**Blast radius to check, and it is a route question not an `n` question:** grep
for every place a rate is read off a spectrum rather than off a propagated
curve, in this family and in `graphs/star` / `graphs/complete` where the
argument might repeat. `shared.solvers.RankK.leading_index` is the pattern for
the fix; `tests/test_solvers.py::test_leading_excited_mode_is_not_the_largest_ritz_value_on_the_cycle`
is a regression test for it.

### 2. **[speed]** Two-pass Lanczos, to move the memory wall from `n = 23` to `n = 25`

**Owner: whoever next needs `n > 22` on a `graphs/*` family.** F108.

`rank_k` holds the Krylov basis `Q` and the Ritz vectors `W = Q^T Y` at once,
`2k 2^n` doubles, and measured peak RSS is a further 1.7–2.5x above that. Pass 1
storing no `Q` gives the Ritz values from `alpha`/`beta` alone; pass 2 replays
the recurrence (reorthogonalisation coefficients replay from `k^2` stored
scalars) and accumulates `w_T` directly for the handful of depths wanted, at
`O(|Ts| 2^n)`. Costs 2x the matvecs, which are under 20% of the `k = 40`
budget. **Also fix the `predict_bytes` cost model in `stage_reach` from `2k` to
`3k` or `4k`** — it is wrong by the measured factor, and on these growth rates a
2x at one size is a 4x two sizes up.

### 3. **[speed]** Factor `edge_transfer` as the rank-2 projector it is

**Owner: whoever next touches `shared/kernels.py::_spread`.** F104.

1.3–1.9x at `n >= 22`, nothing below `n = 20`. Value-neutral (`1.1e-15`).
**Assert idempotence when factoring** so a non-projector transfer fails loudly.

### What is NOT a task, recorded so it is not re-raised

- **The symmetrised gauge is not the wall on these two families.** F106: pushed
  to `sqrt(pi_max/pi_min) = 2.4e19` by raising `q` to 31 in the mixed sector and
  the depth was still right to `2.0e-6`. This is a **bounded negative result**
  (not at any `(n, q)` these families will run at), not a located crossover.
  Do not re-derive a crossover `n` from a condition number here;
  `solvers.l1_reconstruction_floor` documents why the standard bound overstates
  by ten orders on a sparse operator.
- **`k = 20` as a fixed number.** F107: it is 2.4% wrong in depth on `path`
  same-sign at `n = 10`–`12` and the required `k` grows like `n^{1.5}`, because
  that sector's top of spectrum is a continuum with gap `Theta(n^-3)`.
  `shared/solvers.py` deliberately gives `k` no default. Recommended:
  `max(40, 3n)` same-sign, `20` mixed, and always run `assert_k_stable`.

## C27-followup — `shared/orbits.py`'s site convention disagrees with `apply_layer`'s by a bit-reversal — TODO — filed 2026-09-02 by Adam Auditor

Full finding: `families/graphs/lps/auditor_suggestions.md` F117.

`shared/orbits.py` (and `build_lumped_chain`) treats "site `i`" of an `edges`
list as label bit `i` (LSB = site 0). `shared/kernels.apply_layer` treats
"site `i`" as axis `i` of the `(2,)*n` array, which — measured directly —
is label bit `n-1-i`. The two conventions differ by a global bit-reversal.
`tests/test_orbits.py`'s only dense-vs-lumped oracle
(`_check_lumped_matches_dense`) cannot see this because `cycle`, `path` and
`hypercube` — the only three families it runs on — all happen to have
`edges(n)` invariant under that exact reversal (ring symmetry, reflection
symmetry, bit-complement automorphism respectively). Confirmed live and
uncaught on `families/graphs/lps/lumped.py`'s `n=24` route: its own
"matches_dense" check (`_validate_vectorized_matches_dense`) compares two
implementations of `build_lumped_chain` against each other, never against
`apply_layer`, so no dense cross-check of the LPS graph's actual adjacency
has ever been run.

**Two actions, both wanted:**
1. Fix `shared/orbits.py` (`build_lumped_chain`, `bit_permute`) to use bit
   `n-1-i` for site `i`, matching `apply_layer`'s actual convention — a
   one-line change per site index, value-neutral on every currently-passing
   test (the reversal cancels identically for symmetric graphs).
2. Add a `tests/test_orbits.py` case that is **not** reversal-symmetric
   (e.g. a star centred off-index, or a small LPS fixture with
   `n_qubits(p,r) <= 12`) to `_check_lumped_matches_dense`, so the suite can
   catch this class again.

Do this before treating `graphs/lps/lumped.py`'s `n=24` numbers as validated
— they may currently be computing the lumped chain of a graph that is not
quite the LPS graph `apply_layer` would build from the same `edges(p,r)`.
Owner: whoever next touches `shared/orbits.py` or `graphs/lps/lumped.py`.

**For the speed/correctness auditors:** `rank_r_sweep` `depth_error_bound`
underestimates truncation error: hypercube n=16 mixed, rank 8, bound
`9.4e-13` vs measured `6.4e-3` against dense propagation
(`families/graphs/hypercube/results/exact_addstrong.json`). Determine what
the bound measures (Lanczos residual vs truncation remainder) and fix or
relabel.

## C-prism-1 — `depth_error_bound`'s scope, answered (for `prism`; same mechanism applies to the earlier hypercube ask above) — TODO — Implementer

Answers the earlier "For the speed/correctness auditors" note above
(`depth_error_bound` underestimates truncation error, hypercube n=16 mixed:
bound `9.4e-13` vs measured `6.4e-3`) for the `prism` instance of the same
gap (`n=16` mixed: bound `1.18e-12` vs measured `2.7e-3`).

**What the bound measures, read from `RankK.depth_error_bound`'s own
docstring (`shared/solvers.py:368-403`):** the Lanczos residual of the
single *leading excited* Ritz pair, converted to a relative depth error —
"a necessary condition on convergence... IF the top Ritz value has locked
onto the top eigenvalue." It does not, and structurally cannot, measure the
mass carried by modes 9+ that a rank-8 model never solved for. That is a
different error source (truncation-to-rank-8 vs Lanczos-convergence-of-
rank-1), and the two are ~9 orders of magnitude apart on both hypercube and
prism instances measured.

**This is not a bug in the function — its docstring is honest about scope
— but the name invites reading it as a bound on the whole rank-r
approximation**, and no family README currently says otherwise next to a
table that quotes both a `depth_error_bound`-adjacent solve and a measured
rel. diff. Filed in detail, with the `n=6` from-scratch spot-check and the
`lam` field evidence, at `families/graphs/prism/auditor_suggestions.md`
F-prism-1.

**Suggested fix (unclear which is preferred, needs a decision):**
1. Rename `depth_error_bound` to something scoped, e.g.
   `leading_mode_convergence_bound`, and add a **separate** quantity for
   the rank-r truncation remainder (e.g. `RankK.weights()` summed below the
   kept rank, if computable from a stored `eigen_model` solve without a
   re-solve) — OR
2. Leave the function as is (its docstring is already correct) and instead
   add one sentence to every family README's results table pointing out
   that `depth_error_bound` and the measured rel. diff are different
   quantities, so a reader doesn't need to re-derive this each time.

Owner: whoever next touches `shared/solvers.py::RankK` or a family README
quoting both numbers side by side.

## Symmetry exploitation for Cayley graphs — TODO — filed by user, 2026-09-02

TODO (user, 2026-09-02): exploit the symmetries of the Cayley graphs when we
get a chance. The label kernel commutes with Aut(Cay(G,S)) (left
translations, generator-set normaliser, inversion; lem:equivariance).
Options: (a) Stab(b)-orbit lumping via `shared/orbits.py` for the
single-zero query label (Stab = point stabiliser), which at n=24 for the S4
instance gives ~2^24/|Stab| orbits; (b) block-diagonalise the label kernel
by irreps of G acting on labels (subsets of G) to reach n=120 (S5) where
the dense 2^n route is impossible; (c) for the S_m tower, a
transfer-matrix-style coordinate on labels if one exists. Relevant:
`families/graphs/cayley`, `families/graphs/lps/autgroup.py` (structural
Aut), `shared/orbits.py`, the star family's note that full-G lumping sees
only the trivial isotypic block.

## C-rr-1 — `random_regular`: pin/record `networkx`, and fix the dead `np.random.seed` call — TODO — Implementer

Filed by Adam Auditor, 2026-09-02, review of commit `a702a65`. Full detail in
`families/graphs/random_regular/auditor_suggestions.md` (F-rr-1..4).

Summary: `environment.yml` does not list `networkx` at all, though
`families/graphs/random_regular/ensemble.py` depends on it for every number
it produces, and the family's determinism claim ("same seed -> same edges")
rests on an *undocumented* networkx implementation detail (which internal
`random`-module calls `random_regular_graph`'s Steger-Wormald construction
makes) rather than a version-stable API contract. Two actions:

1. Add `networkx` to `environment.yml` with a floor, and record
   `networkx.__version__` somewhere a re-run can check it against (e.g.
   `instance_info()` or the results JSON's top-level metadata) — this repo
   already insists on recording `(d, seed)` per number for this exact
   reason; the interpreter version generating the graph deserves the same
   treatment.
2. `ensemble.py:104`'s `np.random.seed(seed)` is dead code for the current
   call (`nx.random_regular_graph(d, n)` with no `seed=` kwarg resolves
   `seed=None` to the stdlib `random` module only, per `py_random_state`'s
   source, never `np.random`) — either delete it and the "seed both random
   and numpy" docstring clause, or make it load-bearing by passing an
   explicit `seed=` into the networkx call.

Also flagged, lower severity, same file: `theory.tex:27` cites a
`README.md` that doesn't exist yet in this family (F-rr-3); `routes()`
declares `dense_2n` valid to `n=22` but the exact route has only been run to
`n=16` (F-rr-4, informational — ensemble construction itself does work at
18-22, just not the dense propagation).

Owner: whoever next touches `families/graphs/random_regular/ensemble.py` or
`environment.yml`.

---

## random_regular dense route: batch the site-sweep, parallelize seeds, check n=20 rank-8 against the 120s cap

*Filed by speed auditor, 2026-09-02. Scope:
`families/graphs/random_regular/exact_addstrong.py`,
`families/graphs/random_regular/rank8_maxsite.py`. Full measurements and
diffs in `families/graphs/random_regular/optimizations.md` (new section,
"Speed audit, 2026-09-02"). Nothing applied.*

Three actions, in order of (speedup x ease):

1. **`main()`'s n<=12 site-sweep loop calls `exact_row` once per site,
   serially, on inputs `maxsite_row` already batches.** Measured 4.2x
   (4.748s -> 1.130s, n=12 seed=0 mixed, identical operator/arithmetic).
   Diff proposed in `optimizations.md`; needs a schema decision (its
   `per_site` dicts lack `exact_row`'s `eps_curve`/`tag` fields the current
   `site_sweep` JSON block has).
2. **No multiprocessing over seeds anywhere in this family**, though the
   route is single-threaded (measured 78-104% CPU, never multi-core) and
   per-process memory is trivial (<1 MB at n=16). Projected 4-8x wall-clock
   on the existing `SEEDS=(0,1,2,3)` campaign with zero numerical change --
   an embarrassingly-parallel driver-level change, not touched here.
3. **`rank8_maxsite.py` at `n=20` was not run** -- n=18 measured at 70.0s/seed
   (both sectors, k=8); n=20's state is 4x larger, projecting >=150-280s,
   which would breach the project's 120s per-script cap on a single seed.
   Needs a time-budget guard or reduced `k`/seed-chunking before `n=20` is
   attempted at all under the house convention. Not measured directly to
   avoid an uncharacterized breach.

A fourth item (a fused single-pass edge kernel via numba, projected 2-3x
from an overhead measurement, not a timed comparison -- numba is not in
`environment.yml` or installed) is recorded in `optimizations.md` but not
actioned here; it trades bit-identity the same way the 2026-08-30
`apply_layer` allocation fix already did and would need the same
re-validation, not assumed to transfer.

Owner: whoever next touches `exact_addstrong.py` or `rank8_maxsite.py`.

---

## lightcone: fix `random_regular`'s unlicensed vertex-transitivity assumption; soften "grows like ln n" claim

*Filed by correctness auditor, 2026-09-03. Scope:
`families/graphs/lightcone/lightcone_cover.py`, `analyze.py`, `README.md`.
Full findings in `families/graphs/lightcone/auditor_suggestions.md`
F-lc-1, F-lc-2. Nothing applied; I do not edit family code.*

Two findings, both "which sites/forms get tested," not the epidemic
mechanics (independently re-verified against a closed-form analytic case
on the complete graph, and against a from-scratch multi-source rerun —
see the auditor_suggestions.md "what I checked and found correct" section):

1. **F-lc-1 (higher severity).** `pick_sources` treats `random_regular` as
   vertex-transitive (tests only site 0) on the grounds "worst = typical by
   symmetry" — `families/graphs/random_regular/README.md`'s own
   "Non-vertex-transitivity" section says the opposite. Measured by
   rerunning the shipped simulator with all `n` sources at `n=16,32`: true
   worst-site cover time exceeds the site-0 value by up to **8.5%**,
   growing with `n`. This under-reports `worst_site_cover_mean` for this
   family throughout the sweep and biases the measured/predicted ratio
   table low by a growing amount — some of the reported "falling ratio"
   trend for `random_regular` may be this artifact rather than physics.
   Fix: sample a handful of sites (as already done for `star`/`tree`) or
   reuse `random_regular`'s own `--maxsite` pattern, then re-run the sweep
   and regenerate `analysis`.
2. **F-lc-2.** The README's "grows like ln n" claim for
   hypercube/star/complete/tree/random_regular is selected only among three
   fixed candidate forms (`ln n`, `sqrt n`, `n`); a free power-law fit
   `n^p` achieves equal-or-higher R² at `p` near 0 for all five, which is
   the expected `n^p ≈ ln n` degeneracy over a 1.3-decade range and not
   evidence against a slow power law. Either add the free-power fit to
   `analyze.py:fit_scaling` (cheap) or soften the README's language.

Owner: whoever next touches `families/graphs/lightcone/`.

---

## tree: fix README's "weight n-1" overgeneralization; run an exact same-sector argmax check at n=16 before trusting the published value

*Filed by correctness auditor, 2026-09-03. Scope: `families/graphs/tree/
{README.md, working_notes.md, results/*}`. Full findings in
`families/graphs/tree/auditor_suggestions.md` F-tree-1, F-tree-2. Nothing
applied; I do not edit family code. Construction (n=7, n=10 hand-checked),
label convention, rank-8 site-selection algorithm (n=12/16 cross-check),
and the n=16 mixed rank-8-vs-exact 0.72% gap (consistent with C-prism-1,
`max_resid ~ 1e-14` rules out Lanczos non-convergence) all checked out --
see the "what I checked" section of the auditor_suggestions.md.*

1. **F-tree-1.** README states the same-sector true argmax is "weight
   `n-1`... at every `n` checked" (n=8,10,12), but the cited n=8 data is
   weight-6 (`n-2`), not weight-7. Verify whether this is a parity effect
   (same sector's two parity classes might not both have a live weight-`n-1`
   label at n=8) before restating, or re-run at one more small n to see if
   n=8 is itself the outlier.
2. **F-tree-2.** A `argmax_check.py` Method B row appended to
   `working_notes.md` during this review shows n=16 same-sector's
   amplitude-proxy ratio at ~132x the probe (single-zero not even in the
   top-5), two orders of magnitude above the 1.4-1.7x band measured by the
   exact Method A at n=8,10,12. The two ratios are different units (T_reach
   vs. amplitude proxy) so this is not a direct contradiction, but it is an
   unreconciled signal that the same-sector gap may grow with `n` rather
   than stay flat, right at n=16 -- the largest `n` the exact route has
   produced and the value currently plotted in
   `figures/rank_r_addstrong_cayley.py`. Run `argmax_check.py --family tree
   --n 16 --method a --sector same` (affordable: n=16 both-sector exact
   already ran in 137.9s) before trusting the n=16 same-sector entry in
   `results/exact_addstrong_maxsite.json`.

Owner: whoever next touches `families/graphs/tree/`.

---

## clique_path follow-up — filed by correctness auditor, 2026-09-03

*Scope: commit `0f08f15`, `families/graphs/clique_path/*`. Full findings in
`families/graphs/clique_path/auditor_suggestions.md`. Everything else in the
commit checked out: independent re-derivation of the intra-clique
(hypergeometric) and inter-clique (independent-Bernoulli) edge-type
transitions against `shared.kernels.edge_kernel` matched to machine
precision; stationarity and mass conservation verified independently at
`(3,3)`,`(4,4)`, both sectors, both label types; the `(3,3)` mixed
single-zero-end curve reproduced from scratch on the full `2^9` space via
`shared.kernels.apply_layer`, matching `lumped.py` to `1.78e-15`; all 39
tests pass; registry cell correct; `(7,7)` mixed-end non-convergence is
stored as `T_reach: None`, not a fabricated number, and nothing downstream
reads it yet.*

1. **The `(4,2)` row of `working_notes.md`'s `additive_strong` table
   (line 101) is wrong** -- it is `(8,2)`'s `T_reach` values (line 105)
   divided by `n=8` instead of `(8,2)`'s own `n=16` (wall times match
   exactly, which rules out coincidence). True `(4,2)` values, computed
   directly and cross-checked against the dense route already on disk:
   T/n same `b=0` = `10.177`, mixed end = `13.663`, mixed mid = `12.601`
   (reported: `27.812`/`48.815`/`39.288`). Re-run
   `lumped.run_b0(4,2,...)`/`run_single_zero(4,2,j,...)` for `j=0,1`,
   append to `results/additive_strong_battery.json`, fix the table row.
2. **`(4,2)` and `(2,4)` are both absent from
   `results/additive_strong_battery.json`** even though the table reports
   values for both (only 10 of 12 `routes()` instances are in the file).
   `(2,4)`'s reported numbers are correct (verified independently), but
   nothing in the file lets that be checked mechanically -- which is why
   `(4,2)`'s error above went in undetected. Re-run both and append so all
   12 instances are present.

Owner: whoever next touches `families/graphs/clique_path/`.

---

## tree `spectral.py`/`pattern_run.py` follow-up — filed by correctness auditor, 2026-09-06

*Scope: `families/graphs/tree/spectral.py`, `pattern_run.py` (audited at the
11:46 version, k=16/m=64). Full findings in
`families/graphs/tree/auditor_suggestions.md` F-tree-4/5/6.*

1. **F-tree-5 (OPEN, the one that matters):** at n=27 (same-sector, root
   probe) ARPACK independently finds 14 real eigenvalues packed into
   `[0.973,0.987]` (a genuine near-degenerate multiplet), but the
   Arnoldi/Ritz mode list `spectral.py` builds only matches ARPACK for its
   top ~5 entries; from rank 6 on the "modes" are complex-conjugate pairs
   with `ritz_arpack_diff` up to `0.13` -- two to four orders of magnitude
   worse than the module's own claimed `1e-6` convergence, and not
   negligible-imaginary-part real doublets. `pattern_run.py`'s
   `truncation_D`/`kappa_cluster`/`handover_depth`/`find_leading_cluster`
   use `modes[j]['lam']` without checking `ritz_arpack_diff` first, so
   `D`/`kappa_C`/`handover_s` in `pattern_report_tight.md` are, in the rows
   where `r_cluster`/`r_needed` reaches past the last well-matched mode,
   built on values that do not correspond to any eigenvalue ARPACK found.
   `T_exact`/`T_rank` (what `scaling_tight.md` actually cites) are NOT
   affected -- confirmed via the independent `m_eff`-mode residual check,
   accurate to `2.9e-12` at n=27. Fix: gate `D`/`kappa_C`/`handover_s` on a
   `ritz_arpack_diff` tolerance before use; report the ARPACK-only cluster
   size at the top so `k`/`m` can be chosen to clear it.
2. F-tree-4 and F-tree-6 are clean passes (row/column convention and mode
   expansion verified against an independent dense n=8 reconstruction to
   4+ significant figures; 3-point fit's exact-T provenance and mu-drift
   handling both checked correct) -- recorded so they are not re-derived.

Owner: whoever next touches `families/graphs/tree/pattern_run.py` or
`spectral.py`.

## tree: F-tree-7 follow-up — filed by correctness auditor, 2026-09-06

*Scope: `families/graphs/tree/walk_fpp.py`, `lightcone_model.py` — not
reached in the F-tree-7 pass. See `families/graphs/tree/
auditor_suggestions.md` F-tree-7 for what WAS checked (front_chain.py,
dual_qsd.py, q_sweep.py/shape_lumped.py conventions, mu_series.py/
mu_series_bign.py) and passed independently.*

Needed: a pass on `walk_fpp.py`'s row/column orientation of the killed
generator, its quantile root-finding, and the union/model-B recursions.
`walk_fpp_tight.md`'s own error table reports large signed discrepancies
against exact data (-31% to +14%) as a property of the heuristic models —
this makes "stated approximation" and "convention bug inside the
approximation" hard to tell apart without a full trace, which this pass did
not have budget for. Also: `dual_qsd.py` hardcodes q=2 throughout with no
regression test at other q for the complement identity it's built on
(`Q(S)=q^{2|S|-n}Q(V\S)`, currently only checked by hand in this audit's
scratch code, not committed).

Owner: whoever next touches `families/graphs/tree/walk_fpp.py` or
`lightcone_model.py`.

## Follow-up from F-tree-8 (2026-09-06, Adam Auditor)

*Scope: fix the large-h asymptote claim in `families/graphs/tree/
walk_fpp_tight.md` and `heuristic_tight.md`. See `families/graphs/tree/
auditor_suggestions.md` F-tree-8 for the full finding; items 1-3 of the
F-tree-7 follow-up (Gillespie check, leaf-distance check, Model B
normalization/error reproduction) all PASSED and need no further work.*

Needed: `walk_fpp_tight.md`'s "slope -> 2/(a-b)... converged by h~8...
saturates into a per-doubling constant" and `heuristic_tight.md`'s "settles
to 2/(a-b)... converging down toward the limit, slowly" are both refuted by
rerunning `walk_fpp.modelB_root` four more doublings (h=11..14, ~20s, no new
code needed): the per-doubling increment is flat at ~5.65-5.67 (q=2, vs the
claimed ballistic 3.33) and ~2.73-2.75 (q=8, vs claimed 2.06), not
converging toward the ballistic value. Replace the ballistic-asymptote prose
in both docs with the empirically-fit slope, and re-derive any `n log n`
coefficient that was built from `2/(a-b)` (checked: `scaling_tight.md`'s own
`n log n` claim uses the exact spectral gap mu, not this slope, so it is
NOT affected — only `heuristic_tight.md`'s R2 paragraph is).

Owner: whoever next touches `families/graphs/tree/walk_fpp.py`,
`walk_fpp_tight.md`, or `heuristic_tight.md`.

## Follow-up from F-tree-9 (2026-09-10, Adam Auditor)

*Scope: `families/graphs/tree/task2_task3_extra.py`'s `run_task3`. See
`families/graphs/tree/auditor_suggestions.md` F-tree-9 for the full finding;
all four requested checks (dense/lumped row convention, lumped
anticoncentration/relative_weak orbit-max cancellation, same_slowmode
normalization against exact dense values at n=7/11, task3's mixed-sector
all-ones exclusion) PASSED, including two independently-reproduced n=8/n=10
numeric matches — but the n=8/10 match is not in checked-in code or output.*

Needed: add n=8 (site=7) and n=10 (site=5) calls to
`relative_strong_lumped_curve(n, 'mixed', site, q=2)` in `run_task3` (or a
small gate alongside it, same shape as `notions_run.py`'s `gate` list) and
assert/record agreement with `notions_n{8,10}_q2.json`'s
`crossing.relative_strong` at eps=1e-3. Confirmed by hand this pass:
n=8 lumped `307.52195360023427` vs dense `307.5219535998803`; n=10 lumped
`452.081117200879` vs dense `452.0811172002407` — both agree to 8+ sig figs,
so this is packaging or existing correct code into a reproducible gate.

Also optional, low priority: `notions_run.py`/`task2_task3_extra.py`'s
`_log_interp` differs from `shape_lumped.depth_to_reach` (abs() + an extra
`lo<=hi` fallback) despite a docstring claiming they're the same rule; either
cite the difference or unify into one shared helper.

Owner: whoever next touches `families/graphs/tree/task2_task3_extra.py`.

---

## Task: fix theory.tex per F-tree-10 (correctness audit)

Filed by Adam Auditor, `families/graphs/tree/auditor_suggestions.md`
`F-tree-10`. Three items, ranked by whether they change a quoted number:

1. `C_a≈5.4` in §1/§2's anticoncentration box is quoted as an n-independent
   constant; `reference/notions.json`'s own `derived[].A_eff.anticoncentration`
   and §4's own fit (`A_eff(n)≈0.146n+1.35`, n=11-31) show it grows linearly
   with n (1.40 at n=7 to 5.73 at n=31) — 5.4 is only the value near n=24-27.
   Needs the box/table to carry the n-dependence, not a bare constant; also
   not traceable to any `reference/*.json` field (STYLE_RESULTS "emit, don't
   type" violation).
2. §4's series-accuracy table quotes `0.8%` for the q=2 series-vs-exact error;
   `mu_series.md`'s own 2026-09-10 correction note says, against the corrected
   `mu(2)=0.3392` that theory.tex's §2 box already uses, the error is `1.2%`.
   Stale pre-correction number sitting next to post-correction q=3/q=4 values.
3. §4 Dominant-eigenspace note: "Series is [D]... not a fit; the p^4
   coefficient is fitted in n" is self-contradictory as written. Rephrase per
   suggestion in F-tree-10.

Owner: whoever next touches `families/graphs/tree/theory.tex`.

---

## Follow-up from hypercube audit round 1 (2026-10-21, Adam Auditor)

Filed `families/graphs/hypercube/auditor_suggestions.md` F-hc-1..7. Nothing
against the Implementers' numbers: argmax (n=4,8,16 both sectors), spectra,
lumped tails and collapse were independently reproduced.

- **Coordinator, F-hc-1 (blocking for propagation):** the n=16 mixed
  single-zero "late λ = 0.940075" and "late rel/L1 = 3.79e4" are
  pre-asymptotic. Use λ₁ = 0.9384799196 [exact, lumped + eigsh] and rel/L1 =
  1.214e4 [exact lumped, T=8000]. Quote no late λ or late ratio from hc_p32.
- **Coordinator, F-hc-2:** add the stop flags to the `exact_dense.py` JSON
  and fix `peak_mem_MB` on darwin, **after** the path n=32 chain finishes.
- **Coordinator, F-hc-3:** gate any λ₁ read from hc_z32 with `flat_from`
  against an independent reference rate.
- **argmax Implementer, F-hc-4, F-hc-5, F-hc-7:**
  - fix the prose error ("6-zero" should be the antipodal 2-zero orbit);
  - cite assumption labels by name, and tag the collapse ratio [GUARD];
  - record the eps→0 margins (n=16 odd 0.217/0.217/0.433).
- **spectrum Implementer, F-hc-5, F-hc-6:**
  - relabel the n=16 mixed spectrum [DERIVED] via prop:mixedparity;
  - record the 1−2/n eigenvector proof;
  - state η = 0.01 and R for s ≈ 3672.

Owner: as listed.

## Follow-up from hypercube audit round 2 (2026-10-21, Adam Auditor)

Filed `families/graphs/hypercube/auditor_suggestions.md` F-hc-8..11. Withdrew
my own F-hc-3. Nothing against the Implementers' numbers: the full n=16
spectrum, including mixed = even ⊎ odd, was reproduced independently.

- **Coordinator, F-hc-8:** at n=32, b=0, the exact Aut-lumped D(1) is 0.814,
  not the extrapolated ~0.2. The hc_z32 change to `--stop-rel 1e-10` buys
  nothing for λ₁: the old stop at T≈444 is already within 5e-5. Fix the
  submit-script comment, and revert the stop if the job has not passed
  T≈444. When the JSON lands, read `rel[-1]` to see which stop applied.
- **Coordinator, F-hc-9:** gate hc_z32 against the exact lumped values:
  - T_L1(1e-3) = 249.2273 and T_rel = T_diag(1e-3) = 307.1548;
  - λ₁ = 0.966917811228085.
- **Coordinator, F-hc-10:** revise the F-hc-1 hc_p32 bullet. The even/odd
  pair is split by 7.6e-8 at n=32 (effectively degenerate). Quote a late rate
  only if it is flat against 0.966917811228085 (conditional), and quote a late
  rel/L1 only as the pair ratio.
- **spectrum Implementer, F-hc-8, F-hc-10, F-hc-11:**
  - drop the "fails near n=32" extrapolation;
  - record the n=32 split;
  - sign the shell splittings: the k=1 shell has the odd block on top.

Owner: as listed.

## Follow-up from hypercube audit round 3 (2026-10-21, Adam Auditor)

Filed `families/graphs/hypercube/auditor_suggestions.md` F-hc-12..15 against
the `lumped_aut.py` port. Nothing is wrong in the even-class/b=0 numbers. The
n=32 reps, chain, spectrum and curve all reproduce, and the chain matches my
scratch entry by entry to 1.1e-16.

- **lumped_aut Implementer, F-hc-12 (medium):**
  - The odd-class `c_at_query`, `visible`, `lam_next_visible` and
    `D1_PATTERN15` come from the Aut-invariant sector at label 1, but label 1
    is not Aut-fixed.
  - At n=16 the true D1 at label 1 is 0.2224, not 0.8226, because the k=1
    shell at 0.9238786 is visible there.
  - c is |O| = n times the per-label weight.
  - Drop or relabel these fields, and assert `stab[b] == ng` in `run_spec`.
- **lumped_aut Implementer, F-hc-13, F-hc-14, F-hc-15 (low):**
  - add `class_top_status`, saying conditional at n=32;
  - relabel the n=32 `gates` entry as same-route port reproducibility, with
    the dense overlap pending hc_z32;
  - replace the `/private/tmp` reference path;
  - add `depth_unit`;
  - fix the Burnside test docstring.
- **Coordinator:** quote 0.9669177355175309 as the "Aut-invariant odd top"
  and never as the odd-class top. Do not quote any odd D1 from
  `lumped_aut_n{16,32}.json`.

Owner: as listed.

## Follow-up from hypercube audit round 4 (2026-10-22, Adam Auditor)

Filed `families/graphs/hypercube/auditor_suggestions.md` F-hc-16..19 against the
spectral-gap claims. **No theory text existed to audit** (the Theorist report
was null, and `theory.tex` is unchanged with empty boxes). I checked the claims
as the brief stated them, by independent derivation.

- **Theorist, F-hc-16 (blocking for any text that states it generally):**
  n(1-λ₁) ≤ 6/5 holds for edge_averaged layers, n ≥ 3, even class, and hence
  the mixed sector and the slowest class. It is false class-wise: K_n odd gives
  1.6..1.23 at n=3..8, and every n=2 graph gives 2.0. The odd-class form is
  ≤ (6/5)(1+(3n-8)2^-n). Do not compare it with the table's r for multi-gate
  layers: PM's r = 1.83 is a log-rate, while its linear per-layer gap 0.6
  saturates the bound.
- **Theorist, F-hc-17, F-hc-18 (major):**
  - Product-measure degree-2 closed forms are not bounds at m ≤ 3.
  - The deficit is ≥ (12/25)/m, so any order faster than 1/m is refuted.
  - c = 12/25 is a conjecture.
- **lumped_aut Implementer + coordinator, F-hc-19 (minor):** the
  `class_top_status` "n ≤ 16" claim is false at n=4 odd (Aut-invariant top
  0.5, class top 0.7). Fix the string, and qualify `pattern_walk_tight.md`
  items 18 and 19.
- **Re-audit when the gap theory is actually written.** Compare its closed
  forms and overlaps against the tables in the round-4 entry.

Owner: as listed.

## Follow-up from hypercube audit round 4b — `lumped_stab.py` (2026-10-22, Adam Auditor)

Filed `families/graphs/hypercube/auditor_suggestions.md` F-hc-20..27 (numbered
after the parallel round-4 entry's F-hc-16..19). **Nothing against the route's
numbers.** At n=4, 8, 16 the integer chain is identical to mine. The curves
match my dense run to ≤6.4e-13. Label-completeness is confirmed by full-space
Lanczos. The n=16 odd D1(label 1) = 0.2223514 [exact; 3 routes], which
confirms round 3. At n=32 the orbit counts are exact (37333247 mixed live,
18666624 odd), 3603 sampled chain rows are exact, and nothing is 2^n-sized.
CSR ≈ 13.3 GB mixed / 8.9 GB odd, so spec peaks ≈ 28 / 16 GB.

- **lumped_stab Implementer, F-hc-23 (major, before any n=32 spec is
  quoted):** null the D/λ_next fields when ARPACK does not fully converge.
  Calibrate visibility to residuals, not to 1e-20. Cross-check λ_next with a
  pencil on the diag curve.
- **lumped_stab Implementer, F-hc-20, 21, 22, 24, 25, 26 (minor):**
  - add a chunk-resume fingerprint;
  - make curve/spec require a passed check;
  - run the n=16 dense gate to the full curve;
  - add the odd r=2 cluster D;
  - fix the range and licence labels;
  - delete or fix the dead `_row_stats`.
- **Coordinator, F-hc-27:** I could not reach either host (GC ssh timeout; no
  campus ControlMaster), and the repo has no launch artefact. Check the real
  launch line:
  - `NUMBA_NUM_THREADS` must be set inline, because `gc_run.sh` exports 1
    and `--threads` is capped silently;
  - mixed spec ≈ 28 GB, never on the laptop;
  - spec has no checkpoint, so it may not fit campus's 4 h on few cores;
  - run mixed and odd sequentially, or at 6+6 threads.
- **Coordinator:** quote no n=32 lumped_stab D until F-hc-23 lands. When n=32
  lands, gate the mixed top pair against F-hc-9's even/odd values.

Owner: as listed.
