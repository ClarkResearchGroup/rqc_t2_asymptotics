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

**Measured, and more sharply than stated.** `perfect_matching`, dense `2^n`,
both sectors, `n = 4, 6, 8`:

| n | build both kernels | one-period eigensolve | all nine × 12 depths |
|---|---|---|---|
| 4 | 0.05 s | 0.00 s | 0.07 s |
| 6 | 0.97 s | 0.01 s | 0.57 s |
| 8 | **30.35 s** | 0.83 s | 9.39 s |

**Cost is per-kernel, not per-notion. No notion dies before any other — all nine
live and die with the kernel, at `n = 8` together.** The E-branch (eigensolve)
is under 3% of the kernel build and the whole R-branch is under a third of it.

Two things follow, and the second is a correction to this document rather than a
confirmation of it:

1. **The reduction framing is stronger than a conceptual claim; it is the cost
   model.** Anything that treats a notion as a schedulable unit of work is
   mispricing it by the cost of the kernel.
2. **Reach is therefore a property of the *route*, not of the notion**, and
   several per-notion reach figures inherited into §2 were not well-formed
   objects. See E5 and E8, both of which I had wrong for this reason.

*Live and unconfirmed:* the Speed Auditor has an unreproduced `n = 14` in
`4.5 s / 2.5 GB`, against this table's `n = 8` in `30 s`. If it holds, every
reach figure in this document moves at once — which is exactly what "cost is
per-kernel" predicts, and is the cheapest available test of that claim.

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

**The edge is stronger than I wrote it, and `graphs/path` is why.** I framed
`λ₂/λ₁` as an *input* to the DEV rung — the number that picks `r`. It is more
than that: it is the **go/no-go on whether the approximation rung has a valid
functional form for this family at all**, and it is the cheapest object that can
tell you.

On `perfect_matching` same-sign, `g_out(1)` is `0.585, 0.658, 0.592` — flat, and
the answer is "`r = 1`, proceed". On `graphs/path` same-sign it **decays like
`n⁻³`**, `2.21e-1` at `n = 4` to `1.30e-2` at `n = 10`, and `λ₃` is as far from
`λ₂` as `λ₂` is from `λ₁` — a continuum with no cluster boundary. The answer
there is not a different `r`. It is **no legal `r`**, and therefore that `#3`,
`#5` and `#7`'s scheme rung does not have the shape `amplitude × λ₁^T` for this
family (`PATTERN.md` §0.3 third case, §2.7). Path's mixed sector is separately
*exactly* two-fold degenerate (`g_out(1) ≤ 1.8e-14` at every `n = 4..10`), which
is a different object again from PM's near-degeneracy at `O(q⁻ⁿ)`: exact
degeneracy is the easy case for truncation and the impossible case for reading
an eigenvector.

**So the practical content of position 1 is not "supply a constant to step 4".
It is "find out whether steps 4 onward are the right steps".** One eigensolve,
three sizes, and a family learns that its Phase 2 needs a functional form nobody
has written — *before* building the row machinery for it. That is the largest
single saving available anywhere in this graph, and it is only available if the
gap goes first.

**Read `g_out(1)` as a function of `n`, never at one `n`.** At `n = 4` alone,
PM's `0.585` and the path's `0.221` are both `O(1)` numbers that look like
healthy gaps. The whole finding is in the trend.

### E3. `#2′` **equals** `#2` — a theorem — and what survives is an *amplitude* edge, not a gap edge

**The gap half is settled and the edge is gone.** The two sectors' label kernels
are similar, exactly and symbolically, for every `q`:

```
m(q) = [[1, −1], [q+1, q−1]],    M = m^{⊗n}
(m ⊗ m) · edge_kernel(q,'same')  =  edge_kernel(q,'mixed') · (m ⊗ m)
```

`M` factorises site-wise, so it conjugates **every edge operator** — hence every
gate set, every mixture over gates, every depth, every `n`, and **every family
in the grid**, `graphs/path` included. Spectra coincide *with multiplicities*,
unit eigenvalues included: both sectors have unit multiplicity `2`. So
`#2′ = #2` for every family we will ever run, and `#2′` costs nothing.

The measurement was on the Implementer's table before the proof arrived —
`spectral_gap_weak == spectral_gap_strong` to `4.2e-15` at `n = 4, 6, 8`, filed
under notions that carry no independent information. **The theorem is what turns
"this family, three sizes" into "every family, every `n`",** which is the
difference between a coincidence to re-check per family and a fact to quote.

**What stood here before, and the shape of the error.** This step asserted the
inference *invalid*, on the grounds that the two sectors have structurally
different unit eigenspaces — same-sign one unit mode per parity block; mixed the
support measure plus an absorbing state, `128/128` against `1/255` at `n = 8`.
**That structural half is true and is not what was wrong.** The invalid step was
the implication from *structurally different unit eigenspaces* to *different
unit multiplicity*. Both are 2, and different subspaces of equal dimension is
the ordinary case rather than a discrepancy. The refutation sat inside the
evidence cited in the same sentence: a full **multiset** match counts the unit
eigenvalues too, so "equal spectra with unequal unit multiplicities" contradicted
its own citation one clause later.

**The edge that survives, and it is the one easy to lose along with the gap.**
`#4`, `#6` and `#8` still need a **mixed-sector eigensolve** — for the
eigen*vector*, not the eigen*value*. The similarity does not transport vectors
usably: `cond(m^{⊗n}) = 2.618^n` at `q = 2`, which is `2.2e3` at `n = 8` and
`5.6e26` at `n = 64`. Transporting a mixed eigenvector through `M` from a
same-sign solve is accurate at every size measured so far and worthless at the
sizes this project exists to reach. **The eigenvalue is free from one solve; the
eigenvector is not.**

So the surviving edge is **[N]: a mixed-sector eigenvector → the DEV rung of
`#4, #6, #8`** — and no *notion* supplies it any more, because `#2` already
supplied the only number `#2′` had.

> **`gap_by_sector`'s two entries can now never disagree.** Anything comparing
> them is comparing a number with itself: it will agree at every `n`, in every
> family, forever. Keep it as an assertion of the theorem if you like, but do
> not count it in a coverage table and do not let its green tick stand in for a
> cross-sector check — this is a check that cannot fail, arriving through the
> front door (`PATTERN.md` §0.8 rule 4).

### E4. `#2`'s per-block output → the rank rule **[N]**, and the schema needs a third field
The gap step's output must be **per ergodic class**, and must carry
**`mult(λ₁)`** alongside `λ₁` and `λ₂/λ₁`. That third field is free from the same
eigensolve and prevents a class of downstream garbage that no precision repairs.

Why: `perfect_matching`'s same-sign **odd** parity block has an *exact*
top-level degeneracy — `g_out(1) = 0` exactly, `r = 1` excluded outright, every
DEV bound vacuous **exactly** rather than nearly, and the individual
eigenvectors genuinely undefined, since any quantity read off one member is a
property of an arbitrary rotation within the eigenspace. Only `P_r`-measurable
quantities are well posed there. The signature tests do not flag this as slow
decay; they see no decay at all.

**Correction to the reason, which changes what travels.** I had this as a
standing symmetry fact — "`λ₁ = λ₂ = λ₃` at `n = 4` and `n = 6`". Measured, the
top multiplicities are **3, 6, 1** at `n = 4, 6, 8`, so it is **`n`-dependent,
not standing**, and at `n = 8` the *second* level is **seven**-fold (stable
across tolerances `1e-12` to `1e-6`). They are **`q`-independent** — `3, 6,
{1,7}` at `q = 2, 3, 5` — hence structural rather than numerical.

And they are **exchangeability degeneracies**: break `S_n` with a generic
non-uniform matching distribution, changing nothing else, and the `n = 6`
six-fold top splits into six simple eigenvalues.

> **Exact degeneracy is what a large symmetry group buys, and it is not
> generic.** A non-exchangeable family reverts to the **cluster** arm — the
> harder one, since a cluster has to be located rather than read off a character
> table. **No rank floor travels from `perfect_matching` to `graphs/path`**, and
> the path's own numbers bear that out in both directions at once (§E2):
> same-sign a continuum, mixed an *exact* two-fold degeneracy arriving through
> the sector similarity rather than through `S_n`.

(Left open honestly: `6` is not an `S_6` irrep dimension, so the `n = 6` top is
an unexplained merger of isotypic levels.)

**The conclusion is unchanged and better founded: carry `mult(λ₁)` as a third
field.** It was already the right call when the degeneracy looked like a fixed
exception; it is more clearly right now that the multiplicity is `n`-dependent,
because a field that varies with `n` is one nobody can carry in their head. This
is also the general form the Theorist has now settled in
`convergence_notions.tex` §1 — **an index is not a place to put a multiplicity;
report `(value, multiplicity)` pairs** — so E4's third field and that convention
are the same instruction reached from two directions.

### E5. `#3` →C `#1` — containment holds and is *tighter* than stated; the reach argument that used to pick the order is gone

**Containment, unchanged.** `#1` is one entry of the same array `#3` maxes over —
the diagonal at `b = a = 0̄`, same sector. An exhaustive `#3` yields `#1` at zero
marginal cost, and `#1` is a **lower bound on `#3`, unconditionally, never an
upper one**.

**The bound is tight more often than I said.** Measured:
`anticoncentration == relative_weak` **exactly, for `T ≥ 3`, at `n = 6` and
`n = 8`** — and at **no depth at all** at `n = 4`. Past the crossover `#1` is not
a loose lower bound on `#3`; it *is* `#3`. This is the same crossover as E6 seen
from the value side rather than the argmax side, and the two agree on `T ≥ 3`,
which is the first independent confirmation either has.

**What I got wrong: I justified `#1` before `#3` by reach, and the reach numbers
described a route nobody has.** I wrote `n ≈ 20` for `#1` against `n ≈ 12` for
`#3` — inherited from upstream — on a picture of `#1` as a single-row
propagation that never materialises `K`. **There is no single-row route in the
measured code.** Everything in the nine-notion table goes through one shared
full-kernel build; `#1` is an `O(1)` read of the all-zeros diagonal entry *given*
that kernel; all nine reach `n = 8` together. So there is no reach advantage at
that rung, and no machinery warm-up either — it is literally the same code path.

**The correction is a category, not a number: reach is a property of the
*route*, not of the notion.** Per-notion reach figures are not well-formed
objects, and asking "which notion reaches further" invites exactly the mistake I
made. The measured routes for `perfect_matching`:

| route | reach | what it computes |
|---|---|---|
| dense `2^n`, all nine, both sectors | `n = 8` | everything, together |
| dense `2^n`, one notion, weight-reduced columns | `n = 10` | one notion — a *column-count* reduction, not a lumping |
| pair chain, every row | `n = 40` | exact `ε_r` → `#3` |
| shell chain, extremal row only | `n = 200` tested | the extremal row → `#1` |

**The `#1`-before-`#3` reach argument survives, but only at the reduced rung and
at a fraction of its claimed size**: `200` against `40` on two different pieces
of machinery, not `20` against `12` by one being cheaper than the other. At the
exact rung there is no argument left and the two are simultaneous.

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
contains every other row-branch notion. Tempting as a base.

**Correction, from the same measurement that broke E5: `#4` does not die
earliest.** The exact route materialises every row for *every* notion, so `#4`
costs what the others cost and all nine cap at `n = 8` together. I had `#4`
dying one size early on the strength of a `2^n`-times-cheaper single-label route
for the others; that route is not in the code, so there is nothing for `#4` to
be expensive *relative to*. This is the same category error as E5 — a cost
attributed to a notion when it belongs to a route.

The conclusion survives with a different reason under it. **`#4` cannot be the
base not because it dies first, but because it supplies nothing** — at the exact
rung it is one more reduction on an array the kernel build already paid for, and
waiting for it gates seven notions behind a scheme that is itself gated on an
open theory question (E11).

(The recorded "2 GB at `n = 12`" was arithmetically wrong —
`2^12 × 2^12 × 8 B = 134 MB`; the 2.1 GB point is `n = 14`. Corrected in
`convergence_reductions.tex` §2 #4(e). **The reach figure survived its own
justification** — and has now outlived its replacement too, which is the second
time that number has been right for a wrong reason. Treat any inherited reach
figure as unowned until someone measures it here.)

So: **read `#4` off the array wherever the array exists; never wait for `#4` to
produce the array.**

### E9. `#5 →I #7`, `#6 →I #8` — **measured, and the cost is exactly zero**
Not edges and not computations. `ε_m = ε_a` at `k = 2`, proved by twirling the
tester and confirmed against the tester SDP. Emit them together with `#5`/`#6`.

**Confirmed:** `measurable_weak ≡ additive_weak` and
`measurable_strong ≡ additive_strong` at **exactly `0.0` difference**, because
the conversion is the identity at `k = 2`. Not a measurement that came out
small — a relabel. This is the one prediction in §6 that came back clean, and
the reason it is worth having confirmed rather than assumed is the next clause.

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

### E12. Weak ↔ strong, every base notion — **one quantity transfers, by theorem; nothing else does**

This step used to say "never an inference, in either direction", on two
examples. **One of them has been proved in the affirmative** (E3: the gaps are
equal, for every family and every `n`), so the rule as stated was false and the
example I led with was the counterexample.

The repair is not to weaken the rule to a hedge. It is that the rule was never
about sectors sharing numbers — it was about **which** numbers, and the answer
turns out to be sharp:

- **The spectrum transfers.** Similar kernels, `M = m^{⊗n}` (E3). Eigenvalues
  and multiplicities, exactly, for all `q`, all depths, all families.
- **Nothing built on an eigenvector transfers.** `cond(M) = 2.618^n`. The same
  similarity that makes the eigenvalue free makes the eigenvector unusable, and
  it degrades with exactly the `n` we are trying to increase.
- **Nothing built on the *measure* transfers.** The stationary measures differ
  between sectors, the ergodic classes are different objects (`A7`), and `#3`'s
  diagonal collapse `↛ #4`'s — still open, still not to be assumed.

So: **the two sectors share a spectrum. They do not share amplitudes, measures
or labels.** That is a stronger statement than the one it replaces and it is the
one to carry to `graphs/path`, where the similarity holds and nothing else about
the family is exchangeable.

Worth naming the failure, because it is cheap to repeat: I had a *correct*
general caution and I illustrated it with the one instance that was about to
become a theorem. **A rule demonstrated on its hardest-looking example is a rule
resting on that example.** Both of my illustrations came from the same
plausible-sounding route, which felt like two witnesses and was one.

Related and independently true: whether the mixed sector is always the dominant
one is **open**. It dominates for `linear`, `circle`, `complete`, `star` and
`perfect_matching` at every depth tested, but a constructed locally invariant
ensemble has the same-sign sector dominating at every depth. Anything that
assumes "mixed wins" is assuming — and note this is *not* rescued by E3, since
equal spectra say nothing about which sector's amplitude is larger.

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

### E14. The reduction route is an availability filter on **ratio** readouts — and it is per-family, not per-notion

Like E13, this reorders nothing and changes what the order *delivers*. Unlike
E13 it is decided by the family's symmetry rather than by its layer rule.

Reaching large `n` means leaving the dense `2^n` route, and there are three
kinds of exit. **They do not all support the same notions.**

| route | what it needs | supports |
|---|---|---|
| **aggregation** — exchangeability, lumpability | kernel lumpable | `l1` readouts (`#5`–`#8`) |
| same, for a **ratio** readout | lumpable **and `π` constant on classes** | additionally `#1`, `#3`, `#4` |
| **similarity transform** — a graded basis with a small top block | nothing aggregated | all nine; the hazard is elsewhere |

**The second row is the finding.** Kernel lumpability alone gives you the class
*masses*: `TVD` is still computable from the lumped chain and `ε_r` is not,
because the ratio needs a per-label `π` the lumped state does not determine.
`perfect_matching` has both conditions. **A family with only the first gets the
additive notions and not the relative ones** — which would flip positions 4 and
5 of the order below, since `#3` is what `#5` is currently a free reduction *on*
(E7). Worth checking early: it is a property of `π`, not a measurement, and
costs nothing.

**A lumped ratio route also loses its cheap check.** `Σ_C P[C]/Π[C] ≠ 1`, so the
normalisation guard that covers the `l1` route has no analogue and the full-space
gate is the only one available. The notion that is harder to make available is
also the one that is harder to verify once available.

**On the third row, the question does not arise rather than being passed.**
`graphs/path`'s route is a similarity transform — character basis, block
lower-triangular in domain-wall number — so nothing is aggregated, every label's
value stays individually recoverable, and the `π`-on-classes test has no subject.
I had this queued as "check whether path passes it"; that was the wrong question,
and *not applicable* is a different answer from *yes* in a way that matters,
because the guard that comes with the test is also not applicable. Its hazard is
the **conditioning of the transform** instead (Hadamard and free on the path,
which is luck).

**And its factor is small where it exists.** The path's only aggregation —
reflection, `Aut(path) = ℤ₂` — does satisfy both lumping conditions and buys a
factor of **2**. Reach is not going to come from a lumping there. Do not read
"the family has a symmetry" as "the family has a route".

---

## 3. The recommended order

**The user's first three stand, and now stand unmodified.** My one insertion has
been removed: `#2′` went in at position 2 on the strength of an inference I had
marked invalid, and it is a theorem the other way — `#2′ = #2`, one eigensolve
for both (E3). Eight positions, not nine, and the sequence is `#2`, `#1`, `#3`
exactly as proposed.

**Stage 0 — the sector kernel, both sectors, gated.** `PATTERN.md` Phase 0/0b.
Not a notion. Nothing starts before it.

What changed underneath the order matters more than the order did. Position 1's
job is no longer "supply a constant to the amplitude steps" but "decide whether
the amplitude steps apply at all" (E2), and that is the difference between a
cheap prerequisite and the step that can save a family its entire Phase 2.

| # | notion | why here | what it makes free |
|---|---|---|---|
| 1 | `#2` **and** `#2′` — **spectral_gap_weak/strong, one computation** | Root of every approximation rung, and the **go/no-go on whether Phase 2 has a valid functional form at all** (E2). No label step, no amplitude step. One eigensolve; the sectors are similar, so it serves both. | `λ₁`, `g_out(1)` *as a function of `n`*, `mult(λ₁)` per class → the rank decision for all seven other notions |
| 2 | `#1` **anticoncentration** | Free with the kernel — an `O(1)` read of the all-zeros diagonal entry. Its reach advantage is real only at the **reduced** rung and on different machinery (E5). | Nothing downstream — its value is diagnostic and its number is a lower bound, tight for `T ≥ 3` (E5, E6) |
| 3 | `#3` **relative_weak** | The fully worked playbook. **Run it by the whole-row route** (E7). Needs the family to satisfy both lumping conditions if it is on an aggregation route (E14). | #1 free; #5 free; the argmax table that fixes #1's regime and settles §B |
| 4 | `#5` **additive_weak** | One reduction on step 3's rows. Shortest assumption list in the set; available where #3 is not — at even brickwork depth (E13) and on a lumping without constant `π` (E14). | #7 identically |
| 5 | `#7` **measurable_weak** | Identity, measured at **exactly `0.0`** (E9). Emit with #5, caveat attached. | — |
| 6 | `#6` **additive_strong** | Mixed rows. Needs a **mixed-sector eigenvector** for its rank and amplitude — not inheritable from position 1's, whatever the gap does (E3). Excluded at even depth in `brickwork/open_boundary`. | #8 identically |
| 7 | `#8` **measurable_strong** | Identity, exactly `0.0`. Emit with #6. | — |
| 8 | `#4` **relative_strong** | **Exact rung is free alongside 3–7** — same array, and it does *not* die earlier (E8). Only its *scheme* is last, gated on a theory question (E11), not on compute. | Its array contains #3, #5, #6 wherever it reaches |

### The reframing, which is the part worth keeping

**That table is an ordering for the approximation rungs. The exact rung has a
different graph, and it is almost entirely free.**

At the exact rung, steps 2–8 are one array and seven reductions (§0). Step 1 is
a separate code path that consumes nothing from them. So for the exact curves
now in flight, the honest statement is:

- **Two parallel branches, E and R.** No edge between them at this rung.
- **Within R, no order at all** — materialise `K^T`, then reduce seven ways.
- **E is one solve**, not two. `#2` and `#2′` are the same number (E3).

The ordering above starts binding at the **second** rung of the ablation plot,
where DEV enters and every amplitude needs a number from E.

**One qualification the measurement forces.** "E and R are parallel" is true of
the *dependency* and slightly misleading about the *schedule*: both sit behind
the kernel build, which is 30 s of the 40 s at `n = 8`, and E is 0.83 s of what
remains. Parallelising a 2% branch against a 23% one buys nothing. The reason to
run E first is not throughput — it is E2's go/no-go, which can tell a family its
Phase 2 has the wrong shape before R's machinery is built.

---

## 4. Where the order is genuinely free

Stated positively, because a false dependency serialises work that could be
parallel and costs exactly as much as a missed one.

1. **E versus R at the exact rung.** Different machinery, no shared value. The
   gap can be computed by one worker while rows are propagated by another.
2. **`#3`, `#4`, `#5`, `#6` among themselves at the exact rung.** One array, four
   reductions. There is no first.
3. **Weak versus strong within any base notion**, for everything except the
   spectrum. The gaps are one number (E3); the amplitudes, measures and labels
   are independent and *may not be inferred from one another* (E12).
4. **`#7`/`#8` are not schedulable.** They are relabels of `#5`/`#6`, at exactly
   `0.0` cost (E9).
5. **`#1` versus `#3` at the exact rung.** Containment (E5) means either order
   works, and the reach argument that used to pick one does not exist at this
   rung — they are simultaneous reads of the same array.
6. **`#2` and `#2′`.** Not "parallel": the same computation. Nothing to
   schedule.

**The complete list of genuinely serial edges is short:**

- `K` → everything (E1)
- `#2` → the rank decision for all seven other notions (E2) — and, where
  `g_out(1)` decays in `n`, the finding that there is no rank
- a **mixed-sector eigenvector** → the amplitude rungs of `#4, #6, #8` (E3).
  Note this is no longer an edge from a *notion*: `#2′` supplies nothing, and
  what the strong amplitudes need is a solve, not a number
- `#2` spectrum + `#3` diagonal at `2T` → `#5`'s certified rung (E10)
- A1″-in-mixed → `#4`'s scheme (E11) — and this one waits on theory, not compute

Still five, but one of them changed what it is an edge *from*. That is the
revision's main structural effect: the gap edge to the strong notions became an
**eigenvector** edge, and an eigenvector edge is satisfied by machinery rather
than by a published number — so it cannot be discharged by reading someone
else's deliverable.

---

## 5. Three things this raises upward

**1. `PATTERN.md` has no functional form for a continuum, and that now blocks a
family rather than being hypothetical.** Every serial edge in §4 except E1 runs
through `g_out(1)`, and on `graphs/path` `g_out(1) → 0` like `n⁻³` with no
cluster boundary at any rank. So the root edge fires correctly and its verdict
is *the scheme below you does not apply*. `#3`, `#5`, `#7` for that family need
a **scaling collapse** in the continuum's natural variable rather than an
amplitude and a rate, and nobody has written that step. It is recorded as
`PATTERN.md`'s largest known gap and as open question 3 there.

**This is a Theorist item, and it is upstream of the second family's Phase 2 in
the way E2 is upstream of everything.** Until it exists, `graphs/path` can
deliver its exact rung and its gap and cannot deliver a scheme.

*(The eigenvalue-convention ambiguity that stood here as item 1 is resolved —
P14 swept `PATTERN.md` to `theory/`'s indexing, with the worked `0.5854`/`0.4533`
pair recorded in §0.6 item 7 and §A G3 so a future drift is visible. The
remaining unswept consumer is `families/perfect_matching/docs/working_notes.md`,
which names the same number `λ₂` in its §1.1 and `λ₁` in its §2.4.)*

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
primary output and seven notions consume it.

**3. `PATTERN.md` rule 14 needed a third branch, and a second family found it
the same way the first would have.** The prerequisite that "exists but in a
place you may not take it from" — `cap.py` in another family's folder — closes
import, copy and do-without with three individually correct rules. The
Implementer reported rather than choosing; that report is the promotion signal.
Fixed in `PATTERN.md`; noted here because it is the second time an ordering
question turned out to be an infrastructure question wearing a schedule's
clothes, and both times the tell was a step naming an artifact it did not own.

---

## 6. What would change this

### The previous round, scored

| # | prediction | outcome |
|---|---|---|
| E9 | `#7`/`#8` cost **zero** | **CONFIRMED**, and stronger than predicted — *exactly* `0.0`, a relabel rather than a small measurement |
| E8 | `#4` dies ~one size before `#3`; a time wall | **MISSED.** Cost is per-kernel; all nine cap at `n = 8` together |
| E5 | `#1` at `n ≈ 20` against `#3` at `n ≈ 12`, a factor `2^n` apart | **MISSED.** The single-row route those figures describe does not exist in the code |
| E7 | `#5` = `#3` + one `O(2^n)` reduction per depth, if rows kept | **not isolated.** Consistent with the cost table (all reductions together are a third of the kernel build), but nobody measured the whole-row/diagonal-only fork |
| E10 | certifying `#5` at `T` needs the diagonal to `2T` | **untested** |
| — | `#2′` **cannot** be inherited from `#2` | **REFUTED — and it was not on this list** |

**The miss that mattered was not in the prediction table, and that is the
finding about the table.** My stated rule for choosing these five was *the edges
whose failure would change the order* — and E3's failure collapsed a position,
so it met the rule exactly. I left it out because I had written it up as
**settled** ("the inference is not valid as stated") rather than as a claim.

> **A claim you have marked settled stops being a candidate for your own
> prediction list.** The list silently became "open questions I am tracking"
> instead of "load-bearing claims that could be wrong", and those two sets differ
> precisely on the claims most worth checking — the ones confident enough to have
> been written as conclusions. Both of this round's refuted or corrected items
> (E3, and E5/E8's reach figures) were stated as settled fact in the prose.
>
> **The rule for the list below: include every claim whose failure moves a
> position, whether or not I currently believe it.** Three of the eight below are
> things I expect to hold; they are there because if they did not, the order
> changes.

Two of the three misses have a common cause worth naming beyond the individual
corrections: **an inherited figure keeps its authority and loses its
provenance.** `n ≈ 20` / `n ≈ 12` and the "2 GB at `n = 12`" both came from
upstream, were quoted here without an owner, and were each wrong in a way that
left the conclusion standing — which is exactly why neither got re-checked.
Treat any reach figure this document did not measure as unowned.

### The revised graph's predictions

Sharper than the last set, and each names the cheapest thing that would falsify
it. `[gap]` items need one eigensolve; `[cost]` items ride on runs already
scheduled.

| # | edge | prediction | what a miss means |
|---|---|---|---|
| P1 | E3 `[gap]` | `gap_same == gap_mixed` to machine precision on **both brickwork cells at every depth**, *including even depth where `A1` fails* — the similarity conjugates mixtures, so it should not care | `M` does not conjugate a *mixture* over gate sets, only a single one. The theorem is narrower than E3 states and every family must re-check |
| P2 | E3 `[gap]` | Transporting a same-sign eigenvector to mixed through `M` and comparing to a direct mixed solve gives relative error growing like `2.618ⁿ · ε_mach` — around `5e-13` at `n = 8`, visible by `n = 12` | the conditioning argument is wrong, transport is usable, and the surviving amplitude edge should be dropped along with the gap edge |
| P3 | E2, D4 `[gap]` | `graphs/cycle` same-sign in-class `g_out(1)` **decays with `n`**, not flat — the continuum is a property of 1D connectivity, not of the path's boundary | the mechanism is boundary-specific, `PATTERN.md` §2.4's mechanism (i) is misattributed, and the brickwork prediction goes with it |
| P4 | E2, D4 | `graphs/path`'s Phase 2 fails §2.3's residual criterion with a residual **growing in `n`**, and no ablation in §2.8 removes it | a single exponential does fit a continuum well enough in the quoted range; D4 is a caveat rather than a blocker, and the functional-form gap is not urgent |
| P5 | §0 `[cost]` | If Sammy's `n = 14` reproduces, **all nine notions reach `n = 14`** — not a subset | cost is not purely per-kernel; there is a per-notion term the table did not resolve, and §0's central framing needs a cost caveat |
| P6 | E5 | `#1 == #3` exactly for `T ≥ 3` **fails on `graphs/path`** — the identity is a consequence of PM's exchangeability, not of the containment | the tightness is general, `#1` is a proxy for `#3` past the crossover everywhere, and position 2 becomes genuinely free rather than merely cheap |
| P7 | E14 | Reach in every `graphs/*` family comes from a **similarity transform**, not an aggregation; no aggregation there buys more than a constant factor | aggregations do generalise off the exchangeable families, and E14's third row is not the important one |
| P8 | E7 | On the *reduced* routes, `#5` from `#3`'s kept rows still costs one `O(2ⁿ)` reduction per depth — the whole-row/diagonal-only fork survives leaving the dense route | the fork is an artifact of the dense route and E7's recommendation has no force where it matters |

**P1 and P2 are the two halves of the same theorem and should be run together.**
If P1 holds and P2 misses, the strong notions get much cheaper than this document
says. If P1 misses, E3 is not a theorem about the grid and position 1 splits
back into two.

**P3 is the cheapest and the most consequential.** One eigensolve on
`graphs/cycle`, three sizes, and it decides whether the continuum is a general
fact about low-dimensional connectivity — in which case half the grid needs a
functional form nobody has written — or a path-specific finding.


## Why anticoncentration goes before weak relative — the user's reason

Recorded because it is cleaner than the two arguments already in this document
and it is the one to give an Implementer.

**It is an easier warm-up for weak relative.** Same machinery, same readout, same
row functionals — with the label step deleted, because the label is known to be
all-zeros. So it exercises the whole route on a problem where the hardest step is
absent, and a failure there is unambiguous.

The two arguments this document already gives are both true and both weaker as
guidance:

- **Reach** — it never needs the full row, so it goes further.
- **Certification** — it coincides with weak relative exactly when the extremal-
  label claim holds, so it is a free `O(1)` check on the assumption weak relative
  rests on.

The certification argument is the one that makes the ordering *load-bearing*
rather than merely convenient: doing the cheap notion first checks the expensive
one's central assumption for almost nothing. But "easier warm-up" is what tells
someone why to start there, and it is what a reader will act on.
