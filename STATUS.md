# Project status

*Manager-maintained. Written for the user; no agent writes to this file. Digests
are given on request rather than on a schedule — keep this file current, but
don't build reporting infrastructure around it. Updated
whenever an agent reports back or a decision lands. Living document — rewritten
in place, not appended to. History is in `git log -p STATUS.md`.*

**Last updated:** 2026-08-29 ~18:40 ET.

*The bootstrap has reached its point: **the first Implementer is running.**
`PATTERN.md` promised that an Implementer could follow it without opening
`theory/`. Nobody had tested that. Iggy is the test, and he's been asked to
record every place the playbook came up short — that feedback is worth as much
as the code.*

*Headline since you left: the near-degenerate-pair claim has been **retracted**
upstream, and we were downstream of it. The mixed sector's dominant eigenvalue
is simple at every finite n, with a gap closing like `q^{-N}` — exact rational
arithmetic, 40 digits. What looked like independent confirmation was a float64
measurement: right as a number, wrong as a description. Corrected everywhere and
relayed to Theo mid-document.*

*Resolved since last update: `PM` and `PCG` are synonyms for the
perfect-matching ensemble, so `perfect_matching/` and `graphs/complete/` are
siblings. Perfect Matching is the preferred literature name.*

---

## Needs you

The running list of decisions waiting on you. This section is the contract: if
it's empty, nothing is blocked on you.

**Nothing is blocking.** Two agents are running and neither needs a decision to
finish.

| # | Decision | When it goes live |
|---|---|---|
| 7 | **Results naming**, for up to ~60 (family x notion) plots. Deferred twice as not urgent — **it becomes live tomorrow**, since plots are the next thing and a naming convention decided after the first batch is decided too late. | tomorrow |
| — | **Tier 3's contents.** You've scoped it as assumptions, approximations, family-specific justification, ablation studies, detailed plots. Worth pinning down whether the ablation study lives in Tier 3 or gets its own tier, since it is the thing the figure already shows. | after Tier 2 lands |

*Recently settled and moved out: the conda env exists (`rqc-t2`, and a TeX
toolchain is in it); the `pip3` boundary incident is closed — disclosed,
reverted, re-run bit-identical; brickwork at even depth is settled and went the
bad way, with `additive_strong`/`measurable_strong` outside the licence there;
both notion equivalences are proved generally; the summary table is agreed,
written and compiling.*

---|---|---|
| 13 | **Create the conda env?** *Now load-bearing: it does not exist, so the Implementer is running under `qaravan-env` and has recorded that no number is attributable to the pinned environment.* `environment.yml` is being written with the pins. Creating the env is yours — it changes your machine, not the repo. Current interpreter is `qaravan-env` by accident, not choice. | reproducible runs |
| 14 | **An agent ran `pip3 install --user numpy pytest`**, which the environment spec forbids, then **caught it, reverted it, and re-ran every number** — bit-identical, and disclosed unprompted. System interpreter is back to no numpy; the conda env was untouched. Flagging because an agent changed machine state, which I'd said was yours alone. No action needed unless you want the boundary enforced harder than by instruction. | nothing |
| 7 | **Results naming** for ~60 (family × notion) plots. Not urgent. | first results |
| 9 | Percy's two brief criticisms — TRS as a checked precondition, and the asymptotic guess being less family-specific than §6 implies. Accepted. | nothing yet |
| 10 | **SETTLED, and it went the bad way.** Brickwork at even depth is no longer "unestablished" — `convergence_reductions.tex` now carries a proposition showing **A1 is false** there, for both boundary conditions, computed at n=4 and 6. Concrete consequence: `additive_strong` and `measurable_strong` **must not be computed at even depth** in `brickwork/open_boundary` — and the error under-reports, i.e. it points in the direction that **certifies a design which has not been certified**. Recorded because it constrains two of seven folders before either has code. | brickwork families |

*Settled: PCG phase is a workflow test, not a pivot. TRS holds for PCG (proved
in the Belkin paper); the label tie is not its instance. Theo spawns once Anna
has imported enough theory. Percy spawned. Belkin paper goes to `theory/sources/`
with a findings-aid summary one level up, not as a first-class doc. PB gets no
folder — it stays in the assumption audit trail as the standing counterexample.*

---

## Where this stands, 2026-08-30 overnight

**PCG is the only active family.** Path is paused by decision; its findings are
on disk and legible cold.

**The summary table is written, TeXed, and compiles.** Nine notions in five
rows, every entry readable without decoding a symbol, red on the one fitted
constant. `families/perfect_matching/theory.tex` leads with it.

**A TeX toolchain now exists** (`tectonic`, in the `rqc-t2` env). All five
documents compile. Before today **nothing in this project had ever been
compiled**, and "structurally checked" had been standing in for "renders"
across four documents.

### Running overnight

- **Deriving `kappa`** — the family's *one* fitted constant, and the only red
  ink in the table. The user's method: small-eps limit first, then large-n. The
  suspicion is that `kappa` absorbs a **non-commutation of limits**, since the
  mixed sector's extremal label rides into the repelling fixed point as N grows
  while the same-sign label — which needs no fitted constant — reads the
  linearizer in the interior. Falsifiable target: **derive 20.0876**, and
  reproduce `kappa(3) = 15.9`.
- **Tier 2 of the writeup** — one subsection per formula, general `q`, finite-n
  corrections. Symbol rule: *anything with a closed form is written out*, so only
  `gamma(q)` and `kappa(q)` should survive as symbols. A candidate closed form
  for `alpha` turned up while briefing it and is being verified.

### Tomorrow, per the user

**Plots.** And before any work on the graph families, **ask the Archivist first**
— they are expected to be PCG modulo a depth normalisation (one gate per layer
rather than ~n/2), so that is gathering rather than deriving.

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
| Anna Archivist | done (A1, A2a–A2f, port stages 1–2) | `shared/` is four modules; 124 tests |
| Percy Planner | **running** | P4 — per-notion playbook; unblocked by the theory pass |
| Iggy Implementer | **running** | I1a (make the registry live), then PATTERN Phase 0 |
| Theo Theorist | done (T8–T11) | `theory/` now ~4,100 lines across four documents |
| Adam Auditor | **running** | C5 — auditing the port, now that it's stable |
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
