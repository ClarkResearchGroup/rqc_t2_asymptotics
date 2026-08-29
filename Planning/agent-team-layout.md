# Agent Team Layout — Quantum Circuit Ensemble Property Suite

## Scope

~10 subprojects total, not necessarily run concurrently. First family: 8 subprojects, each computing a different property of the same random quantum circuit ensemble, in a fresh repo. Maximize shared structure across this family — most of the leverage in this whole setup comes from how much of the 8 subprojects' work is common infrastructure vs. per-property logic.

## Roles

### Manager — *Manfred Manager* (the lead session — fixed for the project's lifetime)
- Decides which subprojects are active at any time.
- Owns the shared task list: creates implementation tasks, lets review tasks unblock automatically on completion, reprioritizes across subprojects.
- Spawns/retires implementers as subprojects start/finish; spawns short-lived roles (Planner, Archivist, Theorist) on demand.
- Absorbs what would otherwise be a separate "manager" role — no dedicated teammate needed for this.

### Correctness Auditor — *Adam Auditor* (persistent, shared across all active subprojects)
- Spun up once, stays alive for the project's duration.
- Claims correctness-review tasks that unblock when an implementer marks an implementation task complete — doesn't scan continuously, only reviews code once it's in a reviewable state.
- Two outputs:
  - `<subproject>/auditor_suggestions.md` — actionable, subproject-specific findings, tagged `[correctness]`.
  - Own private notes folder (e.g. `_agents/correctness-auditor/notes.md`) — cross-subproject patterns (recurring bug classes, derivation-to-code mismatches). Reads this first thing on every review to carry learning forward across subprojects.
- On logging suggestions, creates a follow-up task ("apply suggestions from auditor_suggestions.md") for the implementer, rather than relying on it to poll the file.
- Checklist beyond generic code review: known limiting cases, symmetries, conservation laws, dimensional consistency — catches more in physics code than logic review alone.

### Speed/Efficiency Auditor — *Sammy Speedster* (persistent, shared)
- Same structure as the Correctness Auditor: task-list-triggered reviews, own private notes folder, per-subproject suggestions tagged `[speed]`, follow-up tasks for implementers.
- Also watches for numerical stability (precision, conditioning), not just runtime.

### Implementer — *Iggy Implementer* (one per active subproject)
- Owns its subproject's code exclusively — no other agent edits its files directly.
- Works its subproject's task list, including self-claiming auditor-suggested follow-ups.
- Spun up when its subproject goes active, retired when it reaches a stopping point, freeing a slot for the Manager to activate another of the ~10.
- When more than one Implementer is active at once (multiple families in flight), each needs a distinct name — e.g. suffix the family: *Iggy Implementer (PCG)*, *Iggy Implementer (\<next family\>)*.

### Planner — *Percy Planner* (short-lived, spun up at kickoff)
- Runs first, before any implementer starts.
- Writes the shared-structure design doc (`PATTERN.md`): what's common infrastructure for the 8 properties (ensemble generation, shared numerics utilities, testing/benchmark harness, data formats, naming conventions) vs. what's genuinely per-property.
- This is the single biggest shared-structure lever available — the more it front-loads into common code, the smaller and more comparable each implementer's actual work becomes, and the more the auditors' cross-subproject notes stay relevant across all 8.
- Re-invoked (fresh short session) if a later family of subprojects doesn't fit the existing pattern.

### Archivist — *Anna Archivist* (short-lived, spun up early)
- Runs after (or alongside, informed by) the Planner, since imports need to match the intended shared structure.
- Surveys existing repositories for reusable code — circuit-generation routines, prior spectral-gap/mixing-time utilities, etc. — and ports what's appropriate into the fresh repo, adapted to the Planner's structure.
- Flags anything that doesn't cleanly fit rather than forcing it in.
- Re-invoked if a later subproject needs more code pulled in.

### Theorist — *Theo Theorist* (short-lived, invoked periodically/on demand — not continuously active)
- Spun up at kickoff to justify the Planner's shared approach, and afterward whenever an auditor suggestion (especially a Speed one) looks like it rests on a real theoretical claim rather than just an implementation trick.
- Maintains `.tex` files in a `theory/` folder justifying/proving correctness of the approaches used, cross-referenced to which subproject(s) each proof covers — worth checking whether a single proof covers several of the 8, given the shared-structure goal.
- Doesn't persist between invocations, so `theory/` itself is its memory: reads existing files first on every spawn to pick up where it left off.

## Kickoff sequence

1. Planner writes `PATTERN.md`.
2. Archivist imports/ports existing code into the structure the plan defines.
3. Theorist writes initial justification for the shared approach.
4. Correctness + Speed Auditors spin up, stay alive.
5. Manager activates the first batch of implementers and starts issuing tasks.

## Ongoing loop (per subproject, per auditor)

1. Implementer completes an implementation task, marks it done.
2. Completion unblocks a correctness-review and speed-review task for that chunk.
3. Auditor claims its task, reviews, logs findings in `auditor_suggestions.md` + its own notes, creates a follow-up task for the implementer.
4. Implementer applies suggestions via normal self-claim.
5. If a suggestion looks theoretically nontrivial, Manager or the auditor spawns the Theorist to investigate and update `theory/`.
