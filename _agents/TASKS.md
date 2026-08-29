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

## T1 — Fill the two theory documents — READY, awaiting Anna's clearance — Theo Theorist
Split since first written: `convergence_notions.tex` (definitions and relations)
and `convergence_reductions.tex` (computed forms + the assumption audit).
Theo's role definition is at `.claude/agents/theo-theorist.md`.
**Gate:** Anna reports when enough theory has landed that Theo won't duplicate
her import. She owns that call.
