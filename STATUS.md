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
| 7 | **Results naming** for ~60 (family × notion) plots. Not urgent. | first results |
| 9 | *(partly answered — item 4 corrected by you; the rest now sits in the auditor's notes as claims to check.)* **Percy says your brief is wrong in two places; I accepted his fixes.** Confirm or override: (a) §4's "bake TRS into shared code" invites a construction-time assumption that fails *silently* on the first non-reversible family — better as a checked precondition, which also stops the shared layer depending on T2's answer; (b) §6 over-assigns the asymptotic guess to the family — the Koenigs finding makes the search *space* shared, leaving only the mean map and closure approximation family-specific. | nothing yet |
| 10 | **Brickwork has a proved-region restriction you should know about.** Belkin's `app:psd_circuits` proves the Hermiticity property architecture by architecture, and brickwork gets it **only at odd depths**. That constrains two of our seven family folders before any code is written. Not a decision — but if it's wrong or you know a stronger result, it changes what the shared layer may assume. | brickwork families |
| 11 | **Two unverified inheritances.** (a) Upstream finds two mis-transcriptions in Belkin's `app:dalzell_bounds` making a restated bound ~2× too strong, and judges it changes no conclusion — **we've checked neither the erratum nor that judgement** (task T5). (b) Nobody has compiled the three `.tex` files; there's no LaTeX on this machine (task T4). Both are recorded as unverified rather than assumed fine. | nothing yet |

*Settled: PCG phase is a workflow test, not a pivot. TRS holds for PCG (proved
in the Belkin paper); the label tie is not its instance. Theo spawns once Anna
has imported enough theory. Percy spawned. Belkin paper goes to `theory/sources/`
with a findings-aid summary one level up, not as a first-class doc. PB gets no
folder — it stays in the assumption audit trail as the standing counterexample.*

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
| Anna Archivist | done (A1, A2a) | next: A2b code port, once `PATTERN.md` and the volatile dir allow |
| Percy Planner | **running** | P2 — rewriting `PATTERN.md` as a per-notion agent playbook |
| Iggy Implementer | not spawned | waits on structure + port |
| Theo Theorist | **running** | T1 — the reductions (§1, §2, §4); Anna cleared and narrowed it |
| Adam Auditor | not spawned | notes seeded ahead of him at `_agents/correctness-auditor/notes.md` |
| Sammy Speedster | not spawned | deferred until there's real code to review |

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
