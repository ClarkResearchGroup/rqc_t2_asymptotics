# `eight_notions_plan.md` — finding aid

Upstream working document: `../graph_t2_simplified/ideas/eight_notions_plan.md`
(~1039 lines). Daniel Belkin with Claude. Not third-party — the same authorship
as our own work.

**The single most valuable document in the source repo.** It establishes that
every notion of 2-design-ness is a functional of one label kernel, proves the
three propositions that make them computable, and carries a phased execution
plan with per-phase status.

> **Unlike the Belkin and Mele summaries, the source of this one is not in
> `theory/sources/` and is not stable.** It lives in the read-only sibling repo,
> it was amended three times in the eight days before our survey, and the most
> recent of those amendments was a numerical correction. Section numbers below
> are as of **2026-08-29** and may drift. See "Handling" at the bottom — there
> is a decision to make here.

---

## Most of this is already imported. Read that first.

This document's core is **already in our shared theory**, restated in our own
notation. Go there rather than upstream:

| Upstream content | Where it now lives with us |
|---|---|
| The label kernel as the one shared object | `convergence_notions.tex` §1 |
| The enumeration of the notions | `convergence_notions.tex` §2 |
| Prop. 1 — additive error = diamond distance | `convergence_notions.tex` §3, Prop. `prop:add` |
| Prop. 2 — relative error is a max over pairs | §3, Prop. `prop:rel` |
| Prop. 3 — measurable = additive at `k=2` | §3, Prop. `prop:meas` |
| The `k=2` accident, with the dimension table | §3, remark following Prop. `prop:meas` |
| `eps_a <= eps_r` within a sector, false across | §3, and Remark `rem:disagreement` |
| `PT_2` conjugacy of the two sectors | §3 |
| What licenses "max over two sectors" | `convergence_reductions.tex` A1 |
| The `L1`-vs-`L2` readout distinction | `convergence_notions.tex` §3, closing |

**Open this document for what is listed below, not for the propositions.**

---

## What is in it that we have *not* imported

### 1. The verification table — which script proves what (top of the document)

Its most reusable feature, and worth copying as a *practice*: every proposition
is paired with the script that verifies it, plus a runtime.

| claim | verified by | runtime |
|---|---|---|
| Props. 1 and 2, from scratch on a **non-PCG** ensemble | `verify_identities.py` | seconds |
| Prop. 3, by solving the tester SDP | `tester_sdp.py` | ~9 min, opt-in |
| All notions from the definitions at small `n` (the oracle) | `eight_notions_reference.py` | seconds |
| The one kernel API, both sectors | `sector_kernels.py` | seconds |
| All notions for any architecture on the full `2^n` | `eight_notions.py` | seconds |
| The same, lumped, to `n ~ 40` | `reduced_notions.py` | seconds |

Full suite: 420 tests in 53 s. **Everything is inside our 120 s cap except the
tester SDP**, which is a one-time validation oracle rather than a production
path.

### 2. The traps (§4) — operational, and the highest-value unimported content

Fourteen numbered traps, of which these are not yet recorded anywhere in our
repo. They are cheap to carry and expensive to rediscover:

- **Trap 11 — the two sectors are structurally different.** The mixed sector has
  an **absorbing state** (the identity Pauli); the same-sign sector has a
  **conserved parity**. Neither route's reference row is the other's. Getting
  this wrong is silent.
- **Trap 12 — class multiplicities.** Any lumped route reports a TVD that is
  wrong by the multiplicities if you forget them, **and wrong plausibly**. This
  is why the lumping is a late phase upstream, not an early one. The most
  dangerous trap in the list for us, since symmetry-reduced routes are exactly
  what family code does.
- **Trap 13 — `K^T != (K)^T` without inter-layer local invariance.** Our
  assumption A5. Fine for every Haar-gate architecture; "a silent disaster for a
  fixed gate set".
- **Trap 14 — `t > 2` is out of scope**, structurally: every reduction rests on
  the per-site commutant being two-dimensional. At `t > 2` the irreps stop being
  one-dimensional and the Choi matrix is only block-diagonal.
- **Traps 9 and 10** are already reflected in our theory (do not port
  `relative_error` across sectors; Prop. 3 is `k=2` only), but the upstream
  phrasing is blunter and worth reading.

Eight further traps live in `pcg_measurable_workplan.md` and are stated there
as still applying; we have not enumerated those.

### 3. The open theory (Phase G) — genuinely open questions

Worth knowing before anyone spends time on them:

- **Is the adaptive gap non-zero at `k = 3`, and how big?** The mechanism by
  which Prop. 3 fails is identified (the memory operator's commutant becomes
  `span{I,S}`), and `tester_sdp.py` extends to `k=3` at `n=2`. A non-zero gap
  would be "the first quantitative statement about how much adaptivity is worth
  against a design". Out of scope for us at `t = 2`, but it is the natural
  sequel and someone may ask.
- **A mixed-sector anticoncentration has no canonical definition.** The proposal
  is the weight-one Pauli row — the mixed sector's own worst case. The document
  is careful to say this would be *a definition, not an import*. Relevant to us:
  our notion \#1 is a same-sign object, and there is no agreed mixed analogue.
- **The gap-to-TVD conversion costs `sqrt(1/pi_min) ~ 2^n`.** So a constant
  spectral gap only certifies `T = O(n)`; **the `O(log n)` truth lives in the
  amplitude, not the gap.** This is the sharpest available statement of why this
  project computes amplitudes, and it was reached independently three times
  (here, in `findings.md`, and in Mele's appendix). **Strong candidate for
  promotion into our `convergence_notions.tex` §3** as a relation between the
  spectral-gap notion and the others — flagged, not yet done.

### 4. The cost model (§6) — for the Speed Auditor

A per-route table of state space, per-layer cost, storage and reach: the full
`2^n` route reaches `n ~ 12` (2.1 GB at `n = 14`) and exists "to be obviously
correct, not fast"; the lumped `(i,j)` route reaches `n ~ 40`; the `O(n)` shell
route reaches `n >~ 10^3`. Plus a "what not to bother with" section: large `T`
is pure `lambda_*^T` in every notion, so the informative depths sit near the
crossing and scanning deeper buys nothing.

**Nothing in §6 is implemented upstream.** It is a plan, explicitly marked as
such. Useful input to our shared profiling work; not a description of code that
exists.

### 5. The phased plan (Part 3) — process, largely executed

Phases A–F are done and gated upstream; G (open theory) and H (write-up)
remain. Of interest to us mainly as a **template for sequencing this kind of
work**: correctness first against a brute-force oracle on the full state space,
symmetry reductions only afterwards, with each phase gated before the next
starts. That ordering is the reason the upstream results are trustworthy, and it
is worth imitating.

---

## What it does **not** cover

- **Family-specific asymptotics.** No closed forms, no `kappa`, no Koenigs
  machinery — those are in the PCG documents, collated into
  `families/perfect_matching/docs/theory/theory.tex` and
  `families/perfect_matching/docs/theory_working_notes/theory_working_notes.tex`.
- **Anything at `t > 2`** beyond identifying why the reductions fail there.
- **The construction results** of Mele et al.; it consumes them.

## Known defects in the source, so they are not mistaken for content

- **Two sections are both numbered "4".** The traps section appears twice in the
  heading sequence (once at its own position, once after §5). A numbering bug,
  not two different sections.
- **§6 was appended rather than merged**, deliberately, because Parts 1–5 were
  being edited concurrently — so the document is internally out of order by
  design.
- **It supersedes `theory/claude/additive_vs_measurable_2026-08-29.tex` in three
  specifics** and that file was never updated to say so. See
  `convergence_notions.tex` Remark `rem:disagreement`. **When the two disagree,
  this document wins.**

## Handling — a decision for the Manager

The Belkin and Mele summaries point at stable artifacts (a finished paper; a
third-party draft we deliberately do not copy). **This one points at a live
working document in a repo we do not control and that was being edited during
our survey.** A finding aid whose source moves underneath it degrades silently,
which is precisely the failure this convention exists to prevent.

Two options, and this is not the Archivist's call:

1. **Snapshot it into `theory/sources/`** with the survey date in the filename.
   Provenance is clean — it is the user's own work — and it makes this summary
   as reliable as the other two. Cost: a frozen copy that will diverge from
   upstream.
2. **Accept the drift**, and treat this summary as a pointer of decaying
   accuracy. Cheaper, but the section numbers above are then guesses after the
   next upstream edit.

Recommendation: **option 1**, because the propositions are load-bearing for our
shared theory and we will want to cite something fixed. Not done unilaterally —
`theory/sources/` and its table are the Manager's.

*Finding aid maintained by the Archivist. No summary of this document existed
upstream (checked 2026-08-29).*
