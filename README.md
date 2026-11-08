# RQC 2nd-Moment Convergence-Rate Asymptotics

Semi-empirical asymptotic formulas for how fast random quantum circuit ensembles'
2nd moments converge to Haar, broken out by circuit family and by notion of
convergence. See `Planning/lead-agent-brief.md` for goal, scope, and phase.

Current phase: **PM (PCG) ensemble bootstrap** — one family, one convergence
notion, deliberately also serving as the first test of the multi-agent workflow.

## Two tiers of file

This repo keeps a hard line between curated documents and working record. Every
agent is told which tier it is writing into before it writes anything.

**Living documents** — curated, maintained, rewritten in place as understanding
improves. Meant to be read by someone new. Anything at the repo root or in
`theory/` / `families/` is this tier.

| Path | Status | Owner |
|---|---|---|
| `README.md` | this file — the map | Manager |
| `SOURCE_INVENTORY.md` | what exists in `graph_t2_simplified` and what we'd take from it | Archivist |
| `PATTERN.md` | **the playbook** — how to work a (family, notion) cell, step by step | Planner |
| `ORDERING.md` | which notions to compute in what order, and which edges are real | Planner |
| `CONVENTIONS.md` | layout, naming, data formats, harness, binary policy, the Python pin | Planner |
| `environment.yml` | the pinned interpreter and floor dependencies | Archivist |
| `theory/` | shared theory `.tex`/notes, family-independent | Theorist / Archivist |
| `families/README.md` | the architecture taxonomy + naming-alias table | Manager |
| `OPTIMIZATIONS.md` | cross-family speed tricks; family-specific ones live per family | Speed Auditor |
| `families/<family>/` | per-family code + its own theory/assumptions/algebra doc | Implementer |
| `Planning/` | the human-authored briefs this project runs on | user |

**Working record** — append-only, timestamped, never cleaned up. Raw findings,
dead ends, per-agent notes, the shared task list. Durable so it can be re-read
later, but explicitly *not* something anyone should have to read to understand
the project.

The tier is a property of the **file**, not the folder. Working-record files
live in two places, on two different axes: `_agents/<role>/` scoped by who is
writing, and `families/<f>/working_notes.md` scoped by which family it concerns.
Both follow the same discipline — see `_agents/README.md`.

The distinction matters because a living document that accumulates changelog
residue stops being readable. Findings go in `_agents/`; conclusions get
promoted up into a living document.

## Standing constraints

- **No script runs longer than 600s wall.** Project-wide, every agent, every phase.
  If an experiment would blow it, make the instance cheaper — don't raise the
  cap. Anything structurally heavier waits for cluster time.
- **All families under study have time-reversal-symmetric moment operators.**
  Bake this into shared theory and shared code from the start.
