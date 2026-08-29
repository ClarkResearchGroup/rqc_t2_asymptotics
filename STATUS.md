# Project status

*Manager-maintained. Written for the user; no agent writes to this file. Digests
are given on request rather than on a schedule — keep this file current, but
don't build reporting infrastructure around it. Updated
whenever an agent reports back or a decision lands. Living document — rewritten
in place, not appended to. History is in `git log -p STATUS.md`.*

**Last updated:** 2026-08-29, after scaffolding `theory/` and `families/`.

*Resolved since last update: `PM` and `PCG` are synonyms for the
perfect-matching ensemble, so `perfect_matching/` and `graphs/complete/` are
siblings. Perfect Matching is the preferred literature name.*

---

## Needs you

The running list of decisions waiting on you. This section is the contract: if
it's empty, nothing is blocked on you. Answered items move out.

| # | Decision | Blocking |
|---|---|---|
| 1 | **Spawn Percy Planner now?** A1 raised several structure questions he'd own (below). | shared tooling layout, A2 port |
| 2 | **Import `belkin_2designs.tex` into our `theory/`?** It's your own paper, so unlike the third-party Mele draft there's no reason to only cite it — but confirm. | Anna's theory import |
| 3 | **Star vs. bipartite.** Anna found the star's real implementation is a degenerate complete bipartite graph `K(1,n-1)`. We have no `bipartite` folder. Add one, or keep star as a leaf? | taxonomy |
| 4 | **Taxonomy has three axes at one level** — connectivity, boundary condition, layer structure. This is why the PM/complete question arose and it will recur. Restructure, or accept and document? | taxonomy |
| 5 | **Reference values for the test harness.** Shared harness, but family-specific exact values. `families/<f>/reference/`? | correctness harness |
| 6 | **Permuted brickwork (PB)** is outside your closed list, but it's the known counterexample to i.i.d. layers — the case that reveals which shared assumptions are load-bearing. Worth a folder despite being out of scope? | taxonomy |
| 7 | **Results naming**, for up to ~60 (family × notion) plots. Not urgent — no results yet. | first results |
| 8 | **Binary artifact policy.** Upstream tracks 52 MB deliberately. Set ours consciously. | `PATTERN.md` |

*Settled: PCG phase is a workflow test (not a pivot). TRS holds for PCG, proved
in the Belkin paper; the label tie is not its instance. Theo spawns once Anna
has imported enough theory to avoid duplicating work.*

---

## Where things are

Phase 0: **PM (PCG) ensemble bootstrap** — one family, one convergence notion,
doubling as the first live test of the team structure.

No physics code exists yet, by design. The sequencing is survey → decide
structure → port → implement, because the source material
(`../graph_t2_simplified`) is organizationally messy and the point of this repo
is to redo it cleanly rather than inherit its shape.

The folder skeleton now exists — `theory/` and the seven-architecture taxonomy
under `families/` (see `families/README.md`). Set by user decision rather than
waiting on the Planner, so the Archivist has somewhere to place findings as she
finds them. Contents are stubs; the structure is the deliverable.

## Agents

| Agent | State | Doing |
|---|---|---|
| Manfred Manager | alive | this session |
| Anna Archivist | **running** | Task A1 — read-only survey of `graph_t2_simplified` |
| Percy Planner | not spawned | deferred by user; will be informed by A1 |
| Iggy Implementer | not spawned | waits on structure + port |
| Adam Auditor / Sammy Speedster / Theo Theorist | not spawned | deliberately deferred until there's real code or a real claim to review |

Agents live only as long as this session. If the session ends, the roster is
respawned from `.claude/agents/` definitions — that's what those files are for.

## Task board

Condensed from `_agents/TASKS.md` (the operational version).

- **A1** Survey source repo, no porting — *active*, Anna
- **A2** Real import/port pass — *blocked* on A1, on the source repo's live
  sessions landing, and on a target structure existing
- **P1** First-pass `PATTERN.md` — *todo*, Percy
- **I1** Formalize "strong measurable error approximation" for PCG — *todo*,
  scope depends on what A1 finds
- **T1** Fill `theory/convergence_notions.tex` — *todo*, needs the notion
  enumeration from A1 before it can start

## Open questions

Live version of brief §9. Items resolve as they're answered.

1. **What "strong measurable error approximation" means** — undefined in the
   brief. The source repo's git log suggests it may already be formalized there
   (`strong_pcg: Koenigs asymptotics for the strong measurable error`). A1 is
   checking. Resolving this changes the shape of task I1.
2. **The convergence notions are unenumerated** — the goal names "several" but
   lists none. The source repo mentions an "eight-notions plan," so they may
   already exist. A1 is checking.
3. **How much of the source repo is genuinely shared vs. incidentally shared** —
   the central input to the shared/family-specific split. A1's core question.
4. **Eight notions or nine?** The count isn't settled. The source repo's
   "eight-notions plan" should decide it.

## Watch items

- **`graph_t2_simplified` is a moving target.** Four live Claude sessions, 15
  uncommitted files at survey time, baseline HEAD `67ab9b8`. Anything hot gets
  re-surveyed at port time rather than trusted from A1.
- **120s script cap** is project-wide and not negotiable; it's also the forcing
  function for the Speed Auditor later. Watch for it being quietly worked around
  rather than treated as a design constraint.
