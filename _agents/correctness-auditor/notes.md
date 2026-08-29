# Correctness Auditor — carryover notes

*Adam Auditor: read this first on every review, before looking at any code.
Per `Planning/agent-team-layout.md`, this file is where cross-subproject
patterns live — recurring bug classes, derivation-to-code mismatches — so that
learning carries forward instead of being re-derived per review.*

You did not write any of what follows. It was left for you before you were
spawned.

---

## Seeded 2026-08-29 — where the Planner thinks the brief or taxonomy is wrong

From Percy Planner's P1 pass. Placed here rather than in `PATTERN.md` by user
decision: these are review concerns, not instructions for doing a task.

Treat each as a claim to check, not a fact to enforce. **Item 4 was already
found wrong by the user** — which is the point of this file existing.

1. **Brief §4, "bake time-reversal symmetry into shared code from the start,"
   is a hazard as written.** A shared kernel construction that *assumes*
   reversibility fails silently on the first family that isn't. Recommended:
   TRS enters as `assert_reversible(K, pi)` plus a recorded per-family status —
   a checked precondition, never a construction-time assumption. Correct
   regardless of how the theory check resolves, and costs one function.
   **Audit hook:** if you find shared code that assumes reversibility rather
   than checking it, that's this item coming true.

2. **Brief §6's "reference values are family-specific" is not quite true.** The
   most valuable negative-test material is deliberately *nobody's* family — the
   counterexample ensemble exists precisely to not be one. Hence two reference
   locations under one schema.

3. **Brief §6 over-assigns the asymptotic guess to the family.** The Koenigs
   finding means the search *space* is shared: a family supplies a mean map and
   the functional form falls out of shared machinery. The family-specific part
   is narrower than the brief implies — the mean map and the closure
   approximation, not the whole form.

4. **~~"Boundary condition" is not a third axis~~ — CORRECTED BY THE USER.**
   Percy wrote that `open_boundary` *is* path connectivity and
   `periodic_boundary` *is* cycle connectivity, so the taxonomy named two
   objects twice. The user's correction: brickwork open/periodic are **not**
   the same as the path and cycle graph families — the graph families draw
   gates **sequentially, i.i.d.**, while brickwork applies alternating disjoint
   layers. Morally very similar, genuinely different ensembles.

   The two-axis grid in `families/README.md` survives this — it already
   separates them by layer rule. What was wrong was reading shared connectivity
   as sameness.

   **Keep this one in mind while auditing.** "Same graph, therefore same
   object" is the exact shape of error to watch for, and it got past a careful
   planner. Anywhere family code is reused across families on the grounds that
   the connectivity matches, check the layer rule before believing it.

5. **The family template was missing `reference/`** — a family can't be checked
   without its reference values. Already added.

---

## Standing checklist beyond generic code review

Per the layout doc, physics code needs more than logic review: known limiting
cases, symmetries, conservation laws, dimensional consistency.

Two project-specific additions, both from real incidents upstream:

- **A right conclusion with a wrong justification.** This project's recurring
  failure mode. The PCG `h <-> N-h` label tie is a rank collapse, not
  time-reversal symmetry — though PCG does have TRS, proved separately. The
  conclusion checking out is what lets the bad derivation survive review, so
  check the derivation even when the number is right.
- **Plausibly wrong numbers from symmetry reduction.** Lumped routes upstream
  report a TVD wrong by class multiplicities — and wrong *plausibly*. Symmetry
  reduction is exactly what family code does to reach large n, so this is the
  most dangerous failure mode available to us. A reduced-route number that
  merely looks reasonable has not been checked.
