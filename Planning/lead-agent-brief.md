# Lead Agent Brief — RQC 2nd-Moment Convergence-Rate Asymptotics

This brief is for the lead session (Manager) of this project. It supersedes nothing in
`Planning/agent-team-layout.md` — that file still defines the full role roster and the
eventual multi-family operating loop. This brief scopes and sequences those roles for the
project's actual starting point: one circuit family, bootstrapped deliberately as a test of
the workflow itself.

## 1. Project goal

We study random quantum circuits and want semi-empirical asymptotic formulas for how fast
their 2nd moments converge to Haar, broken out by:

- **circuit family** (several will eventually be studied), and
- **notion of convergence** (several will eventually be used — not yet enumerated; see
  Open Questions).

End product, per (family, convergence-notion) pair: a graph showing the semi-empirical
formula converging to an exact calculation as system size grows. The formulas are expected
to come mainly from two known techniques — **dominant-eigenvector approximation** and
**dominant-label approximation** — both of which already have worked examples in
`graph_t2_simplified` (see §3).

This repo's place in the broader research program: `Planning/agent-team-layout.md`
describes the overall program as roughly ten subprojects, of which the first batch is
eight — each subproject a different *property* of the same circuit ensemble, each getting
its own repo. This repo is the "2nd-moment convergence rate" property-subproject. Circuit
family (ensemble) is a separate axis *inside* it: **8 properties × ~10 circuit ensembles**,
so up to ~80 (property, ensemble) cells across the whole program — this repo, across its
~10 ensembles, is one property's worth of that grid.

## 2. Current phase: PM (PCG) ensemble bootstrap

**Only current priority: get the PM (aka PCG) ensemble's strong measurable error
approximation working.** No other circuit family and no other convergence notion is in
scope right now.

This phase is deliberately doing double duty: producing a real result for PCG, *and* being
the first live test of this team structure, so what's learned here (role split, task
handoffs, shared/family-specific boundary) carries forward to the other families instead of
being re-derived each time.

The precise meaning of "strong measurable error approximation" has **not** been pinned down
yet — that's explicitly deferred to the team, not defined in this brief. First substantive
task: formalize it from what `graph_t2_simplified` already computes for PCG.

## 3. Existing resource: `graph_t2_simplified` — read this first

Sibling directory: `vibecoding/graph_t2_simplified/`. A lot of the PCG work is already
mostly done there, including working examples of both the dominant-eigenvector and
dominant-label approximations — but the organization is messy and not written for reuse
across circuit families.

**Timing note, don't skip this:** three other Claude Code sessions are *currently* working
in that directory, on exactly this PCG problem, in the same unstructured way. They're
expected to wrap up before this project's basics are ready. Practical implication: the
Archivist should check whether that work has landed before doing a real import/port pass —
porting from a moving target wastes effort. Non-blocking prep (shared repo skeleton, test
harness scaffold, profiling scaffold — see §6) doesn't need to wait and can happen in
parallel.

Once ready, the import job is:
- **Code:** figure out what's genuinely reusable vs. PCG-specific, and port it into the
  structure below rather than as-is — this is the "redo it in a structured way" the whole
  bootstrap is for.
- **Theory:** pull the relevant `.tex`/notes into a `theory/` folder here as a first pass.
  Worth having the Archivist attach a rough topic tag per file while porting (which
  approximation it justifies, which assumptions it uses) rather than a totally undifferentiated
  dump — cheap now, and it's the difference between a collation pass that's tractable and one
  that has to re-discover structure from scratch. Once there's enough there, dispatch an
  agent to collate it into a usable summary. Genuinely shared theory (the two approximation
  techniques in general, time-reversal symmetry, etc.) stays in this shared `theory/`
  folder; anything PCG-specific gets forwarded instead to `families/pm_pcg/`'s own
  theory/assumptions/algebra doc (§6) — the topic tag from the step above is what makes
  that split possible during collation.

## 4. Standing technical facts (apply to every family, not just PCG)

- **All circuit families under study have time-reversal-symmetric moment operators.** This
  is a project-wide simplification — bake it into the shared theory and shared code from the
  start rather than rediscovering it per family.
- **Dominant-eigenvector approximation** and **dominant-label approximation** are the two
  known approximation techniques expected to generalize across families. Both already have
  worked examples in `graph_t2_simplified` for PCG — study those as the template before
  attempting to generalize either one.

## 5. Compute budget: local machine constraints

Everything right now runs on your laptop, not a cluster. **Project-wide cap: no script
runs longer than 120s.** Applies to every agent (Implementer, Auditors, ad hoc exploration)
and every phase, not just PCG — this isn't a PCG-specific rule.

- If an experiment would blow the budget, the fix is a cheaper instance (fewer samples,
  smaller system size, coarser sweep) — not a longer-running script. A rough result now
  beats a precise one that ties up the machine for hours.
- This doubles as a forcing function for the Speed Auditor once it's spun up (§7): if code
  can't produce a useful data point within budget, that's a speed problem to fix, not a
  reason to raise the cap.
- Anything that structurally needs more than 120s — large system sizes, dense sweeps,
  whatever "heavy" ends up meaning — is out of scope until cluster time is available. Don't
  work around the cap; wait for the resource that fits the job.
- The cap is per script/process, not per task — a task can still chain many short scripts,
  each under the cap.

## 6. Division of labor: shared vs. family-specific

**Shared (build once against PCG, reuse for every later family):**
- theory `.tex` establishing correctness of each approximation strategy and where its
  assumptions enter
- the core shared codebase
- profiling / speed-improvement tooling
- a correctness-testing harness: unit tests against small-system exact/static reference
  implementations
- a written pattern for the order of numerical experiments and for introducing
  approximations

**Family-specific (redone per circuit family):**
- code exploiting that family's symmetries to reach larger system sizes
- guessing the actual asymptotic functional form — the hardest, most cognitively intensive
  part, inherently manual and family-specific
- family-specific speed and correctness auditing on top of the shared harness

**Repo layout:** each circuit family gets its own subfolder in this repo from the start
(e.g. `families/pm_pcg/`) — not a separate repo; the 8 properties are the repo-level split
(§1), family is a subfolder-level split within each property-repo. Code inside a family's
subfolder is often light (maybe 1-2 python files for a given family, more only if that
family's code genuinely grows heavy — e.g. substantial symmetry-exploiting code), but the
subfolder itself is the default regardless of code volume: **every family also needs its
own theory/assumptions/algebra doc** — what's specific to that family's derivations,
distinct from the shared theory in §3/§4 — and the subfolder is where a family's code and
its own theory doc live together. Family-independent implementations stay in shared
tooling, never duplicated per family.

## 7. Team roster for this phase — deliberately lean

Full role definitions are in `Planning/agent-team-layout.md`; this is the phase-0 subset
and why.

- **Manager** (*Manfred Manager*) — this session, for the project's lifetime.
- **Implementer** (*Iggy Implementer*) — one, scoped to PM/PCG only.
- **Archivist** (*Anna Archivist*) — digs through `graph_t2_simplified` once its current
  work has landed (§3), ports code and theory into this repo's structure.
- **Planner** (*Percy Planner*) — short-lived, but run it *now*, even though the rest of the
  roster is lean. Reasoning: the whole point of this bootstrap is getting a shared-friendly
  structure before writing real code, not after. A first-pass `PATTERN.md` (shared vs.
  family-specific split, repo layout) should exist before the Implementer starts, informed
  by whatever of `graph_t2_simplified` is visible early plus §4's standing facts. Re-run
  once `graph_t2_simplified` is fully ported, since the Archivist's findings may revise it.
- **Correctness Auditor** (*Adam Auditor*), **Speed Auditor** (*Sammy Speedster*),
  **Theorist** (*Theo Theorist*) — deliberately deferred. Spin up once there's real code or
  a real asymptotic-form claim to review, per the ongoing loop already defined in
  `agent-team-layout.md`. Don't pre-spawn these for PCG.

## 8. Kickoff sequence

1. Archivist checks status of the `graph_t2_simplified` PCG work; if still active, monitors
   rather than porting.
2. In parallel, Planner drafts a first-pass `PATTERN.md`.
3. Once the `graph_t2_simplified` PCG work has landed, Archivist does the real import/port:
   PCG-specific code and its own theory/assumptions/algebra doc into `families/pm_pcg/`,
   reusable pieces into shared tooling per `PATTERN.md`, genuinely shared theory into
   `theory/`.
4. Implementer picks up from there. First implementation task: formalize precisely what
   "strong measurable error approximation" means for PCG, using what the Archivist found.
5. Once there's real code and/or an asymptotic-form claim on the table, Manager spins up
   Correctness Auditor + Speed Auditor (+ Theorist, if a claim looks theoretically
   nontrivial), following the ongoing loop in `agent-team-layout.md`.
6. Only after PCG has round-tripped through this whole loop once should the team consider
   scaling to additional circuit families or restoring the full roster.

## 9. Open questions / risks

- **Definition of "strong measurable error approximation"** — not yet pinned down; first
  formalization task once the Archivist reports back (§2, §8 step 4).
- **The convergence notions themselves are unenumerated** — the goal names "several notions
  of convergence" but none are listed yet. Not blocking for PCG specifically, but worth
  naming explicitly once a second family or a second convergence notion enters scope, so the
  shared theory/code isn't built implicitly assuming there's only one.
- **Multi-family scaling** (parallel Implementers, persistent Auditors/Theorist across
  families) is explicitly out of scope for now — revisit after step 6 above.
