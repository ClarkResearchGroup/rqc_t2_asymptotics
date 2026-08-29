# Shared task list

Manager owns this file. Agents read it and report back; they don't silently
rewrite it. Nothing here unblocks automatically — the Manager moves items.

Status: `TODO` / `ACTIVE` / `BLOCKED` / `DONE`

---

## A1 — Survey `graph_t2_simplified` (no porting) — ACTIVE — Anna Archivist
Produce `SOURCE_INVENTORY.md`: what's there, per-file verdict, what we'd take,
what we'd deliberately leave. **Read-only. Copy nothing.**
Blocked-by: nothing. Blocks: A2, P1.

## A2 — Real import/port pass — BLOCKED — Anna Archivist
Waits on: (a) A1 complete, (b) the four live `graph_t2_simplified` sessions
landing their work, (c) a target structure existing (`PATTERN.md`, task P1).
Porting from a moving target into an undecided structure wastes the effort twice.

## P1 — First-pass `PATTERN.md` — TODO — Percy Planner
Deferred by user decision: archivist-only for now. Will be informed by A1.

## I1 — Formalize "strong measurable error approximation" for PCG — TODO — Iggy Implementer
Brief §9 lists this as undefined. The source repo's git log suggests it may
already be pinned down there (`strong_pcg: Koenigs asymptotics for the strong
measurable error`). A1 should establish whether that's so before this is scoped.

## T1 — Fill `theory/convergence_notions.tex` — TODO — Theorist
Skeleton exists; structure is fixed, content is not written. Blocked until A1
returns the notion enumeration — the source repo appears to have one already
("eight-notions plan"), and inventing a parallel list would be worse than none.
Section 3 (relations between notions) is the part that earns the document.

## Naming note for all agents
Canonical architecture names live in `families/README.md`, with an alias table
(`path` = `linear`, `cycle` = `circle`, `perfect_matching` = `PM`/`PCG`).
Translate on import; don't propagate source-repo names.
