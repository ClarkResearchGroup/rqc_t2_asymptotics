# ORDERING — what depends on what among the nine notions, and the order that follows

*Planner-owned. `PATTERN.md` says **how** to work a (family, notion) cell; this
says **which cell to work next and why**. It is a dependency statement, not a
third rules section — nothing here is a convention, and nothing here should be
obeyed without the reasoning attached.*

Notion numbering is `theory/convergence_notions.tex` §2.2 throughout: #1
anticoncentration, #2/#2′ spectral gap weak/strong, #3/#4 relative weak/strong,
#5/#6 additive weak/strong, #7/#8 measurable weak/strong.

---

## 0. The finding that reorganises the question

**Nine notions are not nine computations. They are two computations and nine
readouts.**

Every notion is a functional of one object — the label kernel
`K(b,a)` of `convergence_notions.tex` eq. (1). That framing is what makes a
dependency graph exist at all. Pushed one step further, it says something
sharper about work:

| computation | object | notions read off it |
|---|---|---|
| **E** — eigensolve `K`, per sector, **per ergodic class** | spectrum + eigenvectors | #2, #2′ |
| **R** — propagate rows of `K^T`, per sector, per depth | the array `K^T` | #1, #3, #4, #5, #6, and #7/#8 by identity |

E and R are different code paths on the same matrix. Neither consumes the
other's output at the exact rung. **Everything downstream of them is a
reduction**, and reductions do not have an order.

The consequence for the deliverable in flight: the Implementer's exact curves
for all nine at small `n` are **not nine tasks**. They are one eigensolve and
one array per sector, plus seven `argmax`/`sum` reductions. Handing him an
ordering for that rung would serialise work that is one pass.

**The real dependency chain lives entirely in the approximation rungs** — the
ablation plot's second rung onward — and it runs through the spectral gap.
That is why the user's instinct to put the gap first is right, and it is also
why the gap being first does not block anything from starting.

---

## 1. Edge types

The brief asked for "needs X's number" to be distinguished from "needs X's
machinery". Two more kinds turned up that license different orderings again, so
there are five:

| type | meaning | licenses |
|---|---|---|
| **N** | Y consumes X's **output value**. | Nothing else. Genuinely serial. |
| **M** | Y runs on X's **code path**. | Adjacency saves the build. Either may go first. |
| **C** | Y's object **contains** X's output as a sub-read. | X is free *after* Y, not before. Often runs opposite to cost order. |
| **I** | Y **equals** X. | Not an edge. Emit together. |
| **Q** | Y's route depends on a **question**, not a number. | Y waits on theory, not on compute. |

A **C** edge is the one that gets read backwards. `#3 →C #1` means *computing #3
gives #1 for free* — it does **not** mean #1 must precede #3. Most of the
apparent ordering among #1/#3/#4/#5/#6 is C edges, which is exactly why it is
free.

---

## 2. The edges, one at a time

### E1. `K` → everything **[N]**
Phase 0 and 0b of `PATTERN.md`. A kernel bug corrupts all nine notions
*correlatedly*, so no later cross-check catches it. Nothing here reorders this.

### E2. `#2` → the DEV rung of `#1, #3, #5, #7` **[N]**
The dominant-eigenvector step truncates `Σ c_i λ_i^s` at rank `r`. It needs two
numbers, both from the same eigensolve:

- **`λ₁`** — the rate every extrapolation uses.
- **`λ₂/λ₁`**, i.e. `g_out(1) = 1 − λ₂/λ₁` — the number that decides whether
  rank one is legal at all.

`approximations.tex` §sec:othernotions states this as flatly as it can:
`λ₂/λ₁` "is the input that decides whether **every other notion's** DEV step may
be taken at rank one. A gap deliverable that omits it has withheld the only
quantity the rest of the pipeline needs from it."

This is the clearest edge in the set and the only one that is serial by nature
rather than by convenience.

**It settles the open gap-deliverable decision as a side effect.** Whether we
want a per-family gap *deliverable* is a presentation question; `λ₂/λ₁` must be
computed regardless, because four other notions' amplitude rungs are downstream
of it.

### E3. `#2′` → the DEV rung of `#4, #6, #8` **[N]** — and it is *not* inherited from `#2`
Same eigensolve, mixed kernel, restricted to the class (delete the absorbing
all-ones row and column, take the subdominant eigenvalue of the complement).

**The available mistake is skipping this edge.** The two sectors are similar
(`Φ_mixed = PT₂ ∘ Φ_same ∘ PT₂`) and their *full* spectra coincide — verified as
a full multiset match at `n = 4, 6, 8`. It is tempting to conclude `#2′ = #2`.
The inference is invalid: the gap is the spectrum *minus the unit eigenspace*,
and the two sectors have structurally different unit eigenspaces (same-sign, one
per parity block; mixed, the support measure plus an absorbing state). **Equal
spectra with unequal unit multiplicities give unequal gaps.**
(`convergence_reductions.tex` §2.2(c), which flags the inference as unproven
rather than merely unmade.)

So `#2′` is **M** to `#2` and **N** to four notions. It costs one eigensolve on a
kernel that has to exist anyway, and it unblocks every strong notion's
amplitude. Delaying it delays four notions to save nothing.

### E4. `#2`'s per-block output → the rank rule **[N]**, and the schema needs a third field
The gap step's output must be **per ergodic class**, and must carry
**`mult(λ₁)`** alongside `λ₁` and `λ₂/λ₁`. That third field is free from the same
eigensolve and prevents a class of downstream garbage that no precision repairs.

Why: `approximations.tex` `rem:exactdegen` records that the same-sign **odd**
parity block of `perfect_matching` has `λ₁ = λ₂ = λ₃` at `n = 4` and `n = 6` —
an *exact* degeneracy, by symmetry, not a closing cluster. There, `g_out(1) = 0`
exactly, `r = 1` is excluded outright, every DEV bound is vacuous **exactly**
rather than nearly, and the individual eigenvectors are genuinely undefined —
any quantity read off one member is a property of an arbitrary rotation. Only
`P_r`-measurable quantities are well posed. The signature tests do not flag this
as slow decay; they see no decay at all.

It does not currently bite because the odd block never dominates for that
family. **The multiplicity field is what makes that a statement about which
block is read, rather than a lucky escape.**

### E5. `#3` →C `#1`, and the reach runs the other way
`#1` is one entry of the same array `#3` maxes over — the diagonal at `b = a = 0̄`,
same sector. So an exhaustive `#3` yields `#1` at zero marginal cost, and `#1` is
a **lower bound on `#3`, unconditionally, never an upper one**.

**`#1` before `#3` is therefore justified by reach and by machinery, not by
dependency.** #1 is a single-row propagation reaching `n ≈ 20`; #3 needs all
`2^n` rows and reaches `n ≈ 12`. Those are the two real reasons to do it first,
and both are good ones — it exercises the row machinery #3–#8 all need, at
`2^n`-free cost, at sizes where a wrong answer is still visible by hand.

### E6. `#3`'s argmax table → `#1`'s **regime statement** **[N, backwards in time]**
`#1`'s number ships early; `#1`'s *interpretation* is fixed later. The gap
between #1 and #3 is exactly the question of whether `0̄` is the dominant label,
and **it is not, in general**: the argmax is `0̄` only for `T ≥ 3`, and at depth
`0` the optimal label is `1̄`, with error `~3^n` times the collisional error at
`q = 2`.

So the shallow depths where `#1` is *not* a proxy for `#3` are exactly the
depths where the notion crossovers live. Two live consequences already recorded:
a squeeze argument fed by an anticoncentration curve is wrong precisely there,
and the §B two-regime question (`T ≥ 3` versus `n ≥ 7` with 2 gates per site) is
settled by #3's argmax table for less than the cost of reconciling the two
conditions on paper.

**Rule that follows: ship `#1` early, quote it as `ε_r`'s lower bound only, and
do not attach a regime claim to it until `#3`'s argmax table exists.**

### E7. `#5` →C `#3`, **conditional on a route decision made inside `#3`**
This is the one edge whose cost depends on an implementation choice rather than
on the physics, and it is worth the most.

- Compute `#3` by the **whole-row** route → `#5` costs *one extra `O(2^n)`
  reduction per depth* on a step already costing `O(|E| 2^n)`. Effectively free.
- Compute `#3` by the **diagonal-only** route — which is what the legacy
  machinery does — → `#5` is a full recomputation.

`convergence_notions.tex` §2.2 ("Nearly free") and `convergence_reductions.tex`
#5/#6(e) both say the whole cost is in *keeping the row at all*.

**Recommendation: at the exact rung, always keep the whole row.** The diagonal
route is an optimisation for a notion that is not the only consumer of the array.

### E8. `#4` →C `#3, #5, #6` — but it cannot be the base
An exhaustive `#4` materialises the full `2^n × 2^n` array per sector, which
contains every other row-branch notion. Tempting as a base. It is not one:
`#4` dies earliest. The binding constraint is **time, not memory** — every row
must be propagated, `2^n` of them, at `O(|E| 2^n)` per layer, so the route is
`O(|E| 4^n T)` against the single-label route's `O(|E| 2^n T)`. That one factor
of `2^n` is the entire difference between `n ≈ 20` and `n ≈ 12`.

(The recorded "2 GB at `n = 12`" was arithmetically wrong —
`2^12 × 2^12 × 8 B = 134 MB`; the 2.1 GB point is `n = 14`. Corrected in
`convergence_reductions.tex` §2 #4(e). **The reach figure survived its own
justification**, which is why it is worth restating that the cause is the time
cap.)

So: **read `#4` off the array wherever the array exists; never wait for `#4` to
produce the array.**

### E9. `#5 →I #7`, `#6 →I #8`
Not edges and not computations. `ε_m = ε_a` at `k = 2`, proved by twirling the
tester and confirmed against the tester SDP. Emit them together with `#5`/`#6`.

**The caveat travels with the statement, always.** It is a `k = 2` accident
turning on the tester memory carrying `k − 1 = 1` copy of the output leg. At
`k ≥ 3` the adaptive cone is `2^n` times larger and additive ≠ measurable again.
And it is **not** a vacuity — on a generic objective the adaptive cone beats the
parallel one by 33–48%, so the collapse is a theorem about this objective, not
an artefact of the definitions.

### E10. `#2`'s spectrum **and** `#3`'s diagonal at `2T` → `#5`'s **certified** rung **[N, two parents]**
`approximations.tex` `prop:l1computable` gives the additive scheme's error term
from three ingredients: the projector `P_r`, the retained eigenvalues, and one
`χ²` value — and that `χ²` value *is* the diagonal ratio read at **doubled
depth**, `K^{2T}(b,b)/π(b) − 1`.

Two consequences, both concrete enough to check against measurement:

1. **Certifying `#5` at depth `T` costs the diagonal route out to depth `2T`.**
   So `#5`'s *certified* depth reach is roughly half `#3`'s raw depth reach. The
   depth doubling is not a convention — it is the `χ²` identity of
   `lem:chi2`, and getting the argument wrong changes the asymptotic *form*, not
   a constant.
2. **The corrected error term only bites at `r ≥ 2`.** At `r = 1` the corrected
   and superseded forms are identical (`μ₁ = μ_r`, `s₁ = 0`). Since `r = 1` is
   the only rank licensed so far, the correction is invisible on every weak
   notion and shows up first on the **mixed** sector, where PM's rank is 2 —
   i.e. on `#6`/`#8`. When it does bite it bites hard: on the near-degenerate
   test configuration the superseded form understated a `5.4e-1` residual as
   `6.3e-3`.

### E11. A1″-in-the-mixed-sector → `#4`'s route **[Q]** — a theory question, and measurement is a trap
- **If A1″ holds in the mixed sector**, `prop:collapse` applies and `#4` becomes
  `#3` with a sector max. The label step, the sign rule and the free correctness
  check all return **together**.
- **If not**, `#4` is a `4^n` **signed** pair max with no approximation
  available — there is no dominant-pair theorem for any family, proved or
  conjectured.

So the useful question for a new family is **not** "is there a dominant-pair
theorem" but "does A1″ hold in the mixed sector" — already in the shared
assumption audit, and far cheaper.

**And it is not answerable by measuring at small `n`.** The pair-max/diag-max
ratio is `1.000` at every depth for `brickwork/open_boundary`,
`brickwork/periodic_boundary` and `perfect_matching` — *including at even
brickwork depth where the licence is absent*. An implementer who checks the
collapse at small `n` will find it holds and conclude the restriction is
pedantry. This edge waits on Theo, not on Iggy.

One thing that *is* measurable and should be, since the array is there anyway:
**a tie count alongside any diagonal-collapse argmax.** The max is attained by a
tie, not by the diagonal dominating — at open-brickwork depth 2 the pair max is
attained at `(0101, 1111)` *and* on the diagonal; at PM `n = 4`, `T = 4`, at
`(1001, 0110)`. A route reporting a bare argmax reports index order as a
finding.

### E12. Weak ↔ strong, every base notion **[~ correlated only]**
Never an inference, in either direction. Two non-inferences are already on
record — `#2 ↛ #2′` (E3) and `#3`'s collapse `↛ #4`'s — and both were reached by
the same plausible-sounding route. The general form: **the two sectors share
structure and share code; they do not share numbers.**

Related and independently true: whether the mixed sector is always the dominant
one is **open**. It dominates for `linear`, `circle`, `complete`, `star` and
`perfect_matching` at every depth tested, but a constructed locally invariant
ensemble has the same-sign sector dominating at every depth. Anything that
assumes "mixed wins" is assuming.

### E13. Even-depth brickwork — an availability filter, not an ordering edge
It changes what the ordering *delivers* per family, and it does so
non-uniformly, so it belongs on the graph even though it reorders nothing:

| notion | even depth, `brickwork/open_boundary` |
|---|---|
| `#5`, `#7` | **available** — the central identity needs **A3 alone** |
| `#2′`, `#4` | **available** — survive A1's failure (spectrum / pair multiset are adjoint-invariant) |
| `#3` | **unlicensed** — needs A1″; output is a lower bound of unknown tightness |
| `#6`, `#8` | **forbidden** — A1 is false; `ε_a = 0.8235` vs `1.2706` at `n = 4`, depth 2, and the under-report certifies a design that has not been certified |

**This makes `#5`/`#7` the most robust notions in the set, not the least.** Their
central identity is an *equality with no slack anywhere* — the diamond norm
equals `max_b TVD`, Hölder one way and achievability exhibited at
`ρ = Π_{b*}/Tr Π_{b*}` — resting on A3 alone. That is a stronger footing than
`#3` has, and it argues against putting the additive notions late merely because
they are numbered after the relative ones.

---

## 3. The recommended order

The user's first three stand. One insertion, and one reframing that matters more
than the order itself.

**Stage 0 — the sector kernel, both sectors, gated.** `PATTERN.md` Phase 0/0b.
Not a notion. Nothing starts before it.

| # | notion | why here | what it makes free |
|---|---|---|---|
| 1 | `#2` **spectral_gap_weak** | Root of every weak approximation rung. No label step, no amplitude step — the shortest path to a number the rest of the pipeline consumes. | `λ₁`, `g_out(1)`, `mult(λ₁)` per parity block → the DEV rung of #1, #3, #5, #7 |
| 2 | `#2′` **spectral_gap_strong** | **Inserted.** Same eigensolve, mixed kernel. Not inheritable from #2 (E3). | The DEV rung of #4, #6, #8 — four notions, for one solve on a kernel that must exist anyway |
| 3 | `#1` **anticoncentration** | Cheapest row route (`n ≈ 20`), and a warm-up for the row machinery every later notion needs, at sizes where errors are still visible by hand. | Nothing downstream — its value is diagnostic and its number is a lower bound (E5, E6) |
| 4 | `#3` **relative_weak** | The fully worked playbook. **Run it by the whole-row route** (E7). | #1 free; #5 free; the argmax table that fixes #1's regime and settles §B |
| 5 | `#5` **additive_weak** | One reduction on step 4's rows. Shortest assumption list in the set; available where #3 is not. | #7 identically |
| 6 | `#7` **measurable_weak** | Identity. Emit with #5, caveat attached. | — |
| 7 | `#6` **additive_strong** | Mixed rows. Needs #2′ for its rank (`r = 2` for PM). Excluded at even depth in `brickwork/open_boundary`. | #8 identically |
| 8 | `#8` **measurable_strong** | Identity. Emit with #6. | — |
| 9 | `#4` **relative_strong** | **Exact rung is free alongside 4–7** — same array. Only its *scheme* is last, and it is gated on a theory question (E11), not on compute. | Its array contains #3, #5, #6 wherever it reaches |

### The reframing, which is the part worth keeping

**That table is an ordering for the approximation rungs. The exact rung has a
different graph, and it is almost entirely free.**

At the exact rung, steps 3–9 are one array and seven reductions (§0). Steps 1–2
are a separate code path that consumes nothing from them. So for the exact
curves now in flight, the honest statement is:

- **Two parallel branches, E and R.** No edge between them at this rung.
- **Within R, no order at all** — materialise `K^T`, then reduce seven ways.
- **Within E, `#2` then `#2′`**, adjacent, neither inferred from the other.

The ordering above starts binding at the **second** rung of the ablation plot,
where DEV enters and every amplitude needs a number from E.

---

## 4. Where the order is genuinely free

Stated positively, because a false dependency serialises work that could be
parallel and costs exactly as much as a missed one.

1. **E versus R at the exact rung.** Different machinery, no shared value. The
   gap can be computed by one worker while rows are propagated by another.
2. **`#3`, `#4`, `#5`, `#6` among themselves at the exact rung.** One array, four
   reductions. There is no first.
3. **Weak versus strong within any base notion.** Different sector kernels,
   parallel, and *neither may be inferred from the other* (E12) — which makes
   them independent in both senses at once.
4. **`#7`/`#8` are not schedulable.** They are relabels of `#5`/`#6`.
5. **`#1` versus `#3` at the exact rung.** The containment (E5) means either
   order works; the reach argument is what picks one, and it is an argument
   about `n`, not about dependency.

**The complete list of genuinely serial edges is short:**

- `K` → everything (E1)
- `#2` → the weak DEV rungs (E2)
- `#2′` → the strong DEV rungs (E3)
- `#2` spectrum + `#3` diagonal at `2T` → `#5`'s certified rung (E10)
- A1″-in-mixed → `#4`'s scheme (E11) — and this one waits on theory, not compute

Five edges. Everything else in the graph is containment, identity, or
correlation.

---

## 5. Two things this raises upward

**1. The graph's root edge sits on the live eigenvalue-convention ambiguity
(P14), which raises its priority.** Every serial edge in §4 except E1 passes
through `g_out(1) = 1 − λ₂/λ₁`. That formula is exactly the one with two live
readings in `PATTERN.md` — the textbook convention in its prose and the
`theory/` convention in its formulas — giving `0.585` (intended) and `0.453`
(textbook reading) at PM same-sign `n = 4`, **with neither erroring**. So the
single most-depended-upon number in the project is the one whose convention is
unsettled. P14 was already queued as important; this makes it a prerequisite for
the second rung of the ablation plot rather than a tidy-up.

`theory/README.md` records `theory/` and `families/perfect_matching/` as swept
and `PATTERN.md` as not. The sweep is mine to do and it wants one pass, not a
patch on either side.

**2. `rem:gapwindow` constrains what step 1 may claim, and the constraint is not
about accuracy.** No large-`n` statement is visible at `n ≤ 10` for PM:
same-sign `λ₁` is **non-monotone** (`0.5467, 0.5840, 0.5736, 0.5492` at
`n = 4,6,8,10`) and still moving, against an upstream `λ* ≈ 0.400`. So a
depth-to-reach slope taken there is a pre-asymptotic slope, and the gap step must
say so.

What *is* established at those sizes is the **dimensionless** statement:
`g_out(1)` is `0.585, 0.658, 0.592` — flat near `0.6`, nowhere near `0` — and the
local rate is constant to seven digits from `T = 14`. **Those two license `r = 1`
without appeal to the inherited `0.20–0.24` window**, which is the form the
licence should be recorded in — and it is also the form that is safe, since the
window can be matched at small `n` by the *wrong object* (`λ₂` alone reads
`0.227, 0.200, 0.234`, inside a window that is a large-`n` measurement of
`λ₁ − λ₂`).

This is the same shape as the recurring provenance failure: a near-right number
under a wrong label. It bears on the ordering because `g_out(1)` is step 1's
primary output and four notions consume it.

---

## 6. What would change this

Predictions from the graph that the Implementer's cost-and-reach numbers can
falsify. If one fails, the edge above it is wrong.

| edge | prediction | what a miss means |
|---|---|---|
| E7 | `#5` costs `#3` plus one `O(2^n)` reduction per depth, **if** rows were kept | the row-keeping decision is not where the cost is; re-derive E7 |
| E8 | `#4` dies ~one size before `#3`, and it is a **time** wall, not memory | the `n ≈ 12` figure has a different cause again |
| E5 | `#1` reaches ~`n ≈ 20`, `#3` ~`n ≈ 12` — a factor `2^n` apart | the single-row route is not actually single-row |
| E10 | certifying `#5` at `T` needs the diagonal to `2T` | the `χ²` bridge is not being used where prop:l1computable says it is |
| E9 | `#7`/`#8` cost **zero** | someone is recomputing an identity |

The reach figures are inherited from upstream and unverified by us. **A
dependency that does not show up in his costs is worth knowing about**, and this
table is the form in which to find out.
