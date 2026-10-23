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

## Incident: the corrected sentence outlived its correction

Worth knowing, because it is a process failure rather than a physics one.

When the user corrected item 4 above, the Manager edited `families/README.md`
to match — but the edit silently failed to apply, and the superseded wording
stayed live for two commits *while the corrected wording sat two sections below
it in the same file*. It was caught by the Planner re-reading the file, not by
the Manager who made the edit.

Two things to carry from it:
- **A file can contradict itself across sections and read fine locally.** Both
  sentences were defensible in isolation; only together were they wrong.
- **An edit that reports success is not a verified edit.** Check the resulting
  text, not the exit status.

## Pattern: getting the Haar reference wrong — three instances

Adam's own first C2 attempt disagreed with Theo's numbers. The cause was his
method, not Theo's result: he used the **stationary measure** as the Haar
reference, where the Haar limit is a **rank-2 projector** onto
`span{I^⊗n, S^⊗n}`. He caught it himself and was cut off before re-running, so
**C2's verdict on `lem:chi2` is still unknown.**

Two upstream instances of the same class:
- `sector_kernels.haar_row` returned `pi_supp` at the identity Pauli, where the
  truth is `delta_b`. Wrong "by exactly 1.0, and invisible behind `valid_rows`."
- A bare `H > 0` support mask admitted numerical zeros and manufactured a
  spurious `eps_r = 1.078` on an ensemble whose true value is exactly 0.

Three instances is a class, not a coincidence. **Whenever a quantity is defined
as a distance to Haar, check what object is standing in for Haar before
believing any disagreement.** The failure is always quiet — a plausible number,
not an exception.

## Pattern: a licence stated below the step it licenses has not been stated

From the Planner, on fixing `PATTERN.md` §0.2. The licence for the diagonal
collapse *was* present — two paragraphs below the procedure. His diagnosis:

> "That is correct as prose and useless as a playbook, because the reader stops
> at the procedure."

**This is a placement failure, not a wording one**, and it will recur in any
document organised as procedures. The repair was to move the licence into the
sentence the reader stops at — the bolded lead now says "Where it is licensed",
the code block carries `[licensed: A1'' + A6 + A7]` inline, and the next line is
the instruction to check it.

**When auditing a procedural document, check where a caveat sits relative to the
step it qualifies, not merely whether it is present.** A caveat below its step
scores as present to a grep and as absent to a reader.

## Pattern: an unlabelled assumption lets two statements contradict each other forever

Also the Planner's, and the sharper half of the A7 finding. `PATTERN.md` §0.1
said the mixed sector has **one** stationary measure; §0.6 item 5, three hundred
lines below, said it has two closed classes. Both had been in the document since
it was written. Neither the author nor a dedicated fact-checking pass caught it.

His explanation:

> "The missing label is precisely why neither I nor the fact-checker caught it:
> with no shared name, the two statements never had to meet on a page. That is
> an argument for labelling assumptions that I had not appreciated — the label
> is what forces the collision."

So the value of a label is not only citation. **A label is a collision detector:
two statements about one assumption, given one name, must eventually be read
together; given none, they never have to be.** When auditing, look for content
that is *about* a labelled assumption without naming it — those are the
statements that have never been checked against their siblings.

## A constant that equals a tolerance is a bug

The sharpest near-miss this project has produced, and the agent caught it
himself. A **relative** support tolerance `Pi > 1e-12*Pi.max()` deletes genuine
support once `pi_min/pi_max = 3^-n` drops below `1e-12` — n > ~25 at q=2. At n=40
it kept **363 of 414** same-parity orbits.

**What it produced, all three fake:** a leader-label crossover; a breakdown of the
same-sign diagonal collapse at n~52; and a **refutation of the very upstream claim
he had been sent to test** — the gap peaking near n=30 then falling.

> **Nothing raised. The numbers moved smoothly. Every shape was one `PATTERN.md`
> documents as real.**

**What caught it:** reading *where* the max was attained. The winning orbit's
`Pi/Pi_max` was **2.4e-12, 2.6e-12, 3.2e-12** at three different n — pinned to his
tolerance rather than to anything physical.

**The rule, and it generalises past support masks:**

> **When a max is reported, report where it was attained in the reference measure
> — `pi(argmax)/pi_max` — not only the label. A constant that equals a tolerance
> is a bug.**

**And the misreading underneath it is worth its own line.** §0.6 item 2 prescribes
a relative test *because a reference row computed from traces has inexact zeros*,
and says in the same paragraph that **closed-form references have exact zeros and
are safe.** His was a closed form. He took the right rule from the wrong half of
the paragraph — which is the placement failure class again, inside a single item.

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

---

## C1 — the three "plausibly wrong number" classes, and a standing check for each

*Written 2026-08-29 after C2/C3/C4. Everything here is stated as a general
shape first and an incident second, because the incidents are the cheap part.
Where I validated a check against a real instance I say so; where I did not, I
say that too.*

### What the three classes have in common

All three are errors **in an object the computation is measured against or
re-coordinatised into**, never in the propagation itself. That is why they are
silent: every structural oracle we own — row-stochasticity, non-negativity,
detailed balance, decay with depth, positivity, the right order of magnitude —
tests the *propagation*, and none of them touches the reference or the
coordinates. A wrong reference passes all of them and always will.

**The generative question**, which is worth asking before trusting any check:
*what set of wrong inputs does this check also accept?* Two of the three classes
below survive a check that was written specifically to catch them, and in both
cases for the same reason — the check is an identity that holds for a whole
family of objects, so passing it cannot tell you which member you used.

Concretely (C2, verified): the chi-squared identity
`chi^2_b(T) = K^{2T}(b,b)/pi(b) - 1` holds for **every** reversing measure, and
each sector has a two-parameter family of them because the kernel has two
ergodic classes. So the identity certifies "you used *a* reversing measure",
which is not what anyone reads it as. Same with `eps_a <= sqrt(eps_r^diag(2T))`:
computed against a wrong-but-reversing reference, both sides are wrong and the
inequality still passes.

### Class 3 — the wrong object standing in for Haar

**Shape.** A quantity defined as a distance to Haar is computed against
something that is *nearly* the Haar object: a stationary measure instead of the
Haar row, the support measure instead of `delta_b`, a numerically-fuzzy support
mask instead of an exact one. All three recorded instances leave the value
**finite, positive, plausible and non-decaying**.

**Why the Haar object is easy to get wrong here, stated once so nobody
re-derives it.** The Haar limit is a **rank-2 projector**, in both sectors, for
a structural reason: the moment operator fixes both `I^ox n` and `S^ox n`, so
each sector's label chain is reducible into exactly **two closed classes** —
same-sign by the parity of `|a|` (verified: `Pi_b` is purely symmetric or purely
antisymmetric on every pair, so a gate twirl cannot change parity), mixed into
the absorbing all-ones label (the identity Pauli) and its complement. The trace
measure `mu(a) ~ Tr Pi_a` is stationary and reversible, but it is the *mixture*
of the two class limits, so no row ever converges to it. At `q = 2` it differs
from the true reference by a factor `~2`.

**The standing check, and it is one line: every distance-to-Haar must go to
zero as `T -> infinity`, at a small `n` where that is affordable.**

```
def assert_decays_to_haar(K, KH, n, floor=1e-12):
    R = matrix_power(K, 64)                 # T >> mixing time at n <= 6
    assert abs(R - KH).max() < floor
```

I validated that this catches all three recorded instances (the fourth row is
the easy case, included only to show the check is not vacuous):

| instance | what the check sees |
|---|---|
| stationary measure as reference (mine, C2) | `eps_a` pinned at `1.0625` same-sign / `1.9922` mixed, all `T` |
| `haar_row` returning `pi_supp` at the identity Pauli | `eps_a ~ 2` at that row, all `T` |
| bare `H > 0` support mask | `eps_r = 1.078` at all `T` on an ensemble whose truth is `0` |
| an arbitrary wrong row | fails immediately |

Three cheap companions, all `O(4^n)` or less, worth asserting next to it:

1. **`rank(K_Haar) == 2`**, with `K_Haar @ K_Haar == K_Haar` and
   `K @ K_Haar == K_Haar == K_Haar @ K`. A stationary-measure stand-in is
   **rank 1** — this is the single sharpest discriminator, it costs one `svd`
   on a `2^n x 2^n` matrix at small `n`, and it is a *positive* statement about
   the structure rather than a tolerance.
2. **Support agreement:** `supp(K^T(b, .)) == supp(pi_b)` at every depth, tested
   with a *relative* tolerance. `mu` fails this — its support is the whole
   sector — and so does the fuzzy-mask incident.
3. **Reference-row normalisation:** `pi_b` sums to 1 and is non-negative. Free,
   and it is the only one of the four that a closed form gets right by accident.

**What does not work, so nobody tries it again:** row-stochasticity,
non-negativity, detailed balance, the decay *rate*, the chi-squared identity,
and the chi-squared bound. I tested all of them; every one passes on the wrong
reference.

### Class 1 — lumped/symmetry-reduced routes wrong by class multiplicities

**Shape.** A reduced route carries per-representative values and sums over
classes without reweighting. The result is positive, decays, has the right order
of magnitude and fits an exponential.

**Direction — I wrote this as a proof and it is a proof about *one of two*
corruptions. Corrected 2026-08-30 (WC1); do not re-derive the original.** The
phrase "dropping `m(C)`" names two different things and they move the TVD in
**opposite** directions:

| | what is dropped | measured, PM, `T=4`, `n=4/6/8`, every `h` |
|---|---|---|
| **A. density coordinates** | per-representative values summed with no reweighting, i.e. every class term divided by `m(C)` | **always under-reports**, 21/21, ratio `0.155`–`0.762` |
| **B. mass coordinates** | `m` dropped from the **reference** only, renormalised (`phase13`'s C1/C3; what star and complete measured) | **always over-reports**, 21/21, ratio `4.0`–`31.5` |

A is what I proved and it is correct *for A*: `|P-Pi|/m <= |P-Pi|` termwise
since `m >= 1`. The counterexamples that got the claim withdrawn — star's
`0.645` against `0.609`, complete's under-reports — are **B**, a different
object. So the right statement is neither "always under-reports" nor "the
direction is not a guard": it is *which corruption are you talking about*, and
the two differ by exactly `m(C)` — the same density-vs-mass coordinate
confusion as F34. Third instance in one day.

**The conclusion survives on a clause that needs no direction at all**, and this
is what to keep: the one-sided bridge `TVD <= 0.5*sqrt(chi^2)` is
Cauchy--Schwarz between two quantities formed from **the same `(P, Pi)` pair**,
so it holds for *every* normalised `Pi > 0` whatsoever and never uses the fact
that `Pi` is the correct reference. Measured: on corruption B at `n = 8`, which
over-reports by up to `31x`, the bridge passes at every `h` and every
`T in {2,4,8}` — 27 of 27. **No upper-bound assertion can catch a wrong
reference in either direction, because the wrong reference is on both sides of
the inequality.** That is the same mechanism §C already states for the wrong
reference row, so the two bullets are one reason.

**The standing check** is the one already in the theory doc, and I confirmed it
fires: **assert `sum_C P[C] == 1` and `sum_C Pi[C] == 1` at every depth** (not
once during development). Measured with multiplicities dropped: `0.768` at
`T = 2`, drifting to `0.672` by `T = 8` — never close to 1, and it breaks at the
first depth.

Two things it does **not** cover, and both need a different gate:

- **Ratio routes** (`#3`, `#4`): the multiplicities cancel in `P[C]/Pi[C]`, so
  there is no normalisation to break and no cheap check exists. These need the
  full-space gate on a non-empty overlap of `n`, asserted non-empty in code.
- **`sum_C m(C) == 2^n`** — assert the class decomposition covers the space
  before trusting anything computed on it. A dropped or double-counted orbit is
  a different bug from a dropped multiplicity and this is the check for it.

### Class 2 — the symmetrised gauge returning plausible noise in the tails

**Shape.** `S = D^{1/2} K D^{-1/2}` is a legitimate and faster route below a
size ceiling of `e^Theta(n)` conditioning; above it, a dense solve does not
error, it returns noise in the eigenvector tails — and the tails are exactly
where label amplitudes are read. Measured crossover `N ~ 200` for the PM shell
chain.

**I could not validate a check for this class**, because the object it happens
on — the PM lumped shell chain — does not exist in this repo yet. What follows
is a proposal, and it should be treated as unvalidated until someone runs it
against a case where the noise is known to appear.

The theory doc's own answer is "assert a *measured* `n` ceiling on any route
that symmetrises, do not compute it from `kappa`". That is right and it is a
gate rather than a memory, but it is a **negative** check: it needs the ceiling
known in advance, per family, and it is exactly the kind of thing that gets
stale when the readout changes.

**Proposed positive companion, needing no ceiling:** after solving in the
symmetrised gauge, map back to the stochastic gauge and assert on the
*reconstructed row*, which is a probability vector and therefore has properties
that noise does not:

1. `min(row) >= -tol * max(row)` — tail noise is sign-indefinite, and this is
   what breaks first;
2. `abs(row.sum() - 1) <= tol`;
3. the value actually read (the tail amplitude) is above the induced floor
   `eps_mach * kappa(D^{1/2}) * ||row||`, computed from the *measured* dynamic
   range of the lumped measure rather than the label measure — the two differ by
   the class multiplicities, per `numerics.tex` §2.5.

(3) is the one that turns the ceiling from a remembered number into a per-call
assertion, and it fails in the right direction: it refuses to report an
amplitude it cannot certify, rather than reporting one it cannot.

### A fourth shape, promoted from item 4 of the seeded list

**The layer rule read off the edge list.** Found live in shared code this
review (`apply_row_transfer`, F3 in the PM suggestions): a function that
*mixes* over the edges it is given, called with a perfect matching's edge list,
where the family means a *product* over those edges. `||dK||_max = 0.81`; the
`eps_a` curves differ by a factor growing from `2.6` to `64` over `T = 2..12`;
and the wrong kernel is row-stochastic, non-negative, and converges to the
**same Haar rows**, so every oracle passes.

This is the same class as the other three — an error in the object, invisible to
every check on the propagation — and it now has an instance in our own code
rather than upstream's. **Standing check:** a layer must be specified as a list
of simultaneous gate sets, never as a flat edge list, and any function taking a
flat edge list should refuse a set of pairwise-disjoint edges covering more than
two sites, because that is a matching and nobody means it as a mixture.

### The one habit that would have caught all four

Every one of these is a **known limiting case** that was never asserted:
`T -> infinity` gives Haar; total mass is 1; a probability vector is
non-negative; a layer applied to the whole register moves every site. None
needs the physics to be understood — they need the limit to be written down as
an assert next to the code that assumes it. That is the difference between a
checklist a reviewer carries and a harness that carries it for them, and it is
what the C1 brief was asking for.

---

## C5 — the port. A fifth shape, and the one that unifies this pass

*Written 2026-08-29 after reviewing `shared/` and `tests/`. Same discipline as
C1: general shape first, incident second, and where I validated a check against
a real instance I say so.*

### The unifying shape of this pass: the check is named for a stronger property than it tests

C1's four classes were all errors **in the object measured against**. This pass
found three findings that are not that, and they are one shape:

| the check | what it tests | what its name (and docstring) claims |
|---|---|---|
| `symmetrise_reversible`'s guard (F16) | the sparsity pattern is symmetric | "reversibility is checked, not assumed" |
| `assert_haar_reference` (F13) | shape, row-stochasticity, one row | "`H` really is the Haar reference" |
| `assert_sectors_complete` in `notions.py` (F15) | A4 (conjugation invariance) | that the sector max is a supremum (needs A4 **and** A1) |

Each tests a **necessary** condition and is named for the **sufficient** one.
That is worse than an absent check, because the name is what the next reader
uses to decide the property is handled — and in all three cases the name is
accurate enough that nobody re-reads the body. F13 is the sharpest instance
available: the function's own docstring lists the C2 stationary-measure
incident as its reason for existing, and **that incident passes it** (rank 1
instead of 2, `eps_a` pinned at exactly `2.0` at every depth).

**Standing question to ask of every assert-oracle, next to "what wrong inputs
does this also accept?":** *is the name of this function a necessary condition
or a sufficient one, and which did I just verify?* Where they differ, either
strengthen the check or rename it. A name is a licence.

### A fifth shape — the check whose clauses are identities on the route that calls it

**Shape.** A guard is written from the right physical intuition, and then the
reconstruction route that calls it makes each clause **true by construction**,
so the guard cannot fail on any input at all.

**The instance, and it is my own proposal coming back (F17).** I proposed for
Class 2 that a row reconstructed out of the symmetrised gauge be checked for
(1) non-negativity and (2) summing to 1, with (3) an induced-floor check on the
entry actually read. (1) and (2) landed; (3) was omitted as "needs family
data". But the natural reconstruction of `pi` from the symmetrised gauge is
`u^2` for the top eigenvector `u` of `S`, and:

- `u^2 >= 0` **by construction** — clause (1) can never fire;
- `eigh` returns `u` `l2`-normalised, so `sum(u^2) = 1` **by construction** —
  clause (2) can never fire.

Measured on a surrogate shell chain at `N = 400`: the reconstructed amplitude
at the extreme label is wrong by `3.4e17`, 172 of 401 states are wrong by more
than 1%, and the guard passes. Of the three clauses, the two that landed are
the two that cannot bind, and the one dropped is the one that works.

**Standing check for this shape:** before trusting a guard, **write down the
input the calling route actually produces and ask whether each clause is an
identity on it.** Cheaper version: a guard that has never been seen to fire is
not evidence of correctness — construct the failure and watch it fire, or mark
the guard unvalidated in the same commit that adds it.

### Class 2 is now validated, and it did not need the family data

Recorded because my C1 notes say the opposite. Class 2 was marked *unvalidated,
blocked on the PM lumped shell chain*. It is not blocked: a **reversible
birth--death chain** with `pi_h ~ C(N,h) r^{N-h}` reproduces the phenomenon at
`N = 60..400` with no family data at all, and yields a gate that needs no
remembered ceiling:

```
rel_bound(u, i) = 2*eps_mach*norm(u)/abs(u[i])
```

which tracked the true relative error to within a factor `2--5` at `N = 60`,
`200` and `300`. Two corrections to what I wrote in C1:

- **The failure is in the *spectral* route, not in the gauge.** Propagating a
  row `K^T(b, .)` through the same symmetrised gauge is accurate to `5.6e-17`
  at every size tested, at a bulk `b` and at the extreme `b = 0`. Only the
  eigenvector route reads entries `O(N)` nats below the vector's own norm, and
  that is the whole disease. "The symmetrised gauge is dangerous past `N ~ 200`"
  is too broad and mis-locates the risk.
- **`N ~ 200` is a property of the readout, not of the size.** Degradation is
  smooth and predicted entirely by `sqrt(pi_a)` against `eps*||u||`; which `N`
  it bites at depends on which entry you read.

**And a gate is not an estimate.** The same bound reports `7.4` at `N = 400`
where the truth is `3.4e17` — because it divides by a `u_i` that is itself
noise. As a *refusal* that is harmless (anything above tolerance means refuse);
as an *error bar* it is catastrophically wrong. Record which of the two any
bound is, always.

### A counterexample can be structurally incapable of failing

Methodological, and it cost me a whole run. To show `symmetrise_reversible`
accepts a non-reversible chain I first built a non-reversible **birth--death**
chain — and got no spectral discrepancy, because any tridiagonal `K` with
`K[i,i+1]K[i+1,i] > 0` is diagonally similar to `sqrt(K.K^T)` **whether or not
it is reversible**. The property I wanted to violate was automatic in the
structure I chose. The counterexample needed a cycle of length `>= 3`; a 4-state
chain with a cyclic bias shows it immediately (`eig K = {1, -0.6, +-0.4i}`
against `eig S = {0.893, -0.493, 0, 0}`).

**Standing check:** after building a counterexample, verify it actually violates
the hypothesis — and verify the *conclusion* can differ in the structure chosen.
A counterexample that passes is ambiguous between "the claim is true" and "this
object could never have refuted it".

### The same lemma at opposite parity in two families

`A1''` is proved for brickwork at **odd** depth only. The witness ensemble gets
`A1''` for free at **even** depth only. Both are the same lemma — the depth-`T`
word is a mirror-square — with a period-2 alternating word in one case and a
period-1 i.i.d. word in the other, and the two parities come out **opposite**.
Anyone carrying "A1'' holds at odd depth" off the brickwork row onto an i.i.d.
family gets exactly the wrong half of the depths, and every check they run at
those depths will pass.

This is item 4 of the seeded list ("same graph, therefore same object") in a new
disguise: *same lemma, therefore same conclusion*. The lemma is shared; the
parity is not.

### A false alarm is a failure mode too (C7)

`test_declared_but_unimplemented_raises_its_own_error` pinned its property on
`perfect_matching` — the one family the registry's own docstring names as the
first to be activated. It went red the moment the project made progress. The
behaviour was right and the assertion was right; the **fixture** was the thing
most likely to change.

Not a wrong number, so not one of the four classes — but the same underlying
question, *what is this check actually pinned to?*, and the cost is real: a
suite that cries wolf when the project advances is a suite people learn to
ignore. Fixed by deriving the fixture from the registry and asserting loudly if
the derived set is ever empty, so it can neither false-alarm nor go vacuously
green.

### One thing that went right and is worth repeating

The independent kernel construction is now `tests/test_independent_kernel.py`
rather than a scratchpad. Its value is entirely that it **shares nothing** —
no Weingarten, no closed form, no Haar reference, no `K^T = (K)^T`
factorisation. Two consequences worth remembering next time someone proposes a
tidy-up: comparing it at **depth 2** is what tests A5, and its F3 regression is
pinned with *both* kernels built independently, so it survives `apply_layer`
being rewritten. Any refactor that lets it import a helper from `shared/`
destroys the only property it has.

---

## C14/C17 — the shape that survived the pass that was written to remove it

*Written 2026-08-29, at the wind-down of the audit. Same discipline: general
shape first, incident second, and where a check was validated against a real
instance I say so.*

### The sixth shape: a check whose arguments cannot express the property

C5 gave the fifth shape — a guard whose *clauses* are identities on the route
that calls it. This pass found a strictly stronger version, and it survived the
C5 fix because C5 asked the wrong question of it.

**Shape.** The check's **signature** does not admit the object the property is
about. Not "the clauses can't fire on this caller" but "no argument value can
make it fire, for any caller, ever."

**The instance (F21), and it is my own recommendation coming back for the second
time.** `shared/kernels.assert_reversible(q, sector, parity)` was added
*because* reversibility was relied on and nowhere checked. Its body builds a
`4x4` edge kernel that is a function of `(q, sector)` and compares it to a
2-site stationary measure. There is no `n`, no layer word, no depth, no family.
It is a **constant-function check**: its value is the same number for every
family in the grid and for every family not yet written. Measured, `n=4`, `q=2`,
same-sign, open brickwork: detailed balance residual `3.3e-2` (parity 0) /
`4.1e-2` (parity 1) at depth 2, `<7e-18` at depths 1 and 3 — and
`assert_reversible` returns `2.8e-17` and `0.0`, passing, at the depth where the
property is false. The odd/even split is exactly `Lemma:period`.

**Why C5's question missed it.** C5's standing question is *"is the name a
necessary condition or a sufficient one?"* Applied to F21 the honest answer is
"necessary" — edge-kernel reversibility genuinely is necessary for layer
reversibility — so the check scores as *correctly named for what it tests*, and
the pass moved on. The gap is that a necessary condition can be necessary and
**constant**, and a constant carries no information about the caller at all.

**The new standing question, to ask alongside the other two:** *what does this
check's answer depend on — and is the thing the property is about in that list?*
Concretely: read the signature, list what varies, and ask whether the object
named in the docstring appears. If the docstring says "every layer, and hence
every depth" and the signature has neither a layer nor a depth in it, the
docstring is describing a theorem and the body is checking its hypothesis. Both
are fine; conflating them is not. **Split them into two functions and give the
stronger name to the one that takes the stronger object.**

The three questions now, in the order they are cheapest to ask:
1. What wrong inputs does this check also accept? (C1)
2. Is its name a necessary or a sufficient condition, and which does the body
   check? (C5)
3. What does its answer vary with, and is the property's own object in that
   list? (C14, this one)

### `shared/` is not PM-shaped in its objects. It is PM-shaped in its bookkeeping.

The C17 verdict, stated as a general pattern because I expect it to recur in any
project with a shared/specific split.

The **objects** generalised well: kernel, sector structure, Haar reference,
row functionals, and an applier whose two-level mixture-of-simultaneous-gate-sets
structure *is* the taxonomy's second axis. None of them mentions a family. The
one genuinely PM-shaped thing found is an *absence* — nothing supports
depth-dependent layers, so `alternating_disjoint` needs a signature change
everywhere, not an extension.

What did not generalise is the **record of which assumption holds for which
family at which depth**. Three separate live defects (F21, F22, F23) are all
that record being absent, held in a docstring, or delegated to the caller.

**The diagnostic that separates them, and it is reusable:** `LAYER_RULE` is
family-varying data that has (a) a required slot in the family contract,
(b) no default, and (c) a **cross-check against an independent statement of the
same fact** — `registry.load` compares the module's declaration against the
grid coordinates. A1, A6, A1'' and layers-per-period have none of the three.
When auditing a shared layer, list every fact that varies across the things it
is shared over, and check each against (a)/(b)/(c). The facts that have all
three will not break; the facts held only in prose will.

### A required argument is better than a default and is not a check

F15's fix made A1 a required argument with no default rather than an implicit
assumption, and that is a real improvement. But it moves the failure from
"silently wrong" to "whatever the caller asserts", and the caller is family
code. The residual risk is not hypothetical: for `brickwork/periodic_boundary`
the honest value at even depth is `True` *via a rescue argument about the
functional rather than the ensemble*, and a boolean cannot record the difference
between that and "true unconditionally". **A required boolean records that
someone thought about it once. A per-family predicate cross-checked against an
independent statement records what is true.**

### Label namespaces collide, and the collision breaks the audit grep

`grep A2 shared/` returns two hits and both are false positives — references to
Anna's *task* `A2` in `TASKS.md`, not to assumption A2. The assumption labels
`A1`..`A7` and the task labels `A1`, `A2`, `T1`.. share a namespace. This
matters more than it looks, because `convergence_reductions.tex` §3 makes the
grep load-bearing: "an assumption live in code but absent from this list is a
bug in the list". That audit is only as good as the grep, and the grep is
unsound in both directions right now. The C1 note says a label is a collision
detector; the corollary is that **two labelling schemes sharing a namespace
destroy the detector**, and it is worth one convention line to keep them apart.

### The verification ceiling is `n = 6`, it is a memory wall, and one function is the wall

C1 said "`n = 6` is reachable and was not run". It is now run: PM layer, depth 1,
`q = 2`, one row, **51.6 s same-sign / 40.0 s mixed**, agreeing with
`shared.kernels.apply_layer` to `1.1e-16` and `1.4e-17`.

The blocker was never time. `test_independent_kernel.kernel` materialises all
`2^n` projectors, each `q^{4n}` reals — 8.6 GB at `n = 6`. Replacing the readout
with a site-wise contraction (`O(q^{4n} * n * 2)`, no `2^n` projectors) removes
it; validated against `IK.kernel` at `n = 4` to `5.6e-16` in both sectors.
Above that the wall is real and is not a budget choice: `q^{4n}` is 2.1 GB per
operator at `n = 7` and 34 GB at `n = 8`.

**The general lesson, which cost me two reviews:** I recorded the ceiling as
`q^{4n}`-limited and stopped. That was the *asymptotic* cost of the route and it
was right, and it was not the binding constraint — a `2^n` prefactor in the
readout was, and it was removable. **When recording a reach limit, record which
term binds and at what size, not the leading asymptotic.** This is the same
error the Implementer found in `PATTERN.md` §1.1, where the stated `2^n` reach
of `n ~ 12` is `n = 8` for PM because `(n-1)!!` binds first. Twice in one
project, in opposite directions.

### For whenever the audit resumes

The Manager's note that the Implementer is now assembling a rung-by-rung
ablation — exact, then one approximation added at a time — changes what the next
pass should look for, and I agree with his read. **The unit of audit becomes the
rung, not the number.** Two questions per rung, and they are the two this
project's failure history says are load-bearing:

1. **Is it regenerable from committed code today?** The upstream precedent is
   exact: a tracked store that predated its solver became an oracle through
   `test_routes_agree.py`. Our reference JSONs are not oracles *yet* — nothing
   reads them, `write()` replaces a stage silently, and `CODE_VERSION` is a
   literal `1` that has never moved — which means the trajectory is available
   and the brake is not installed.
2. **Does it name the approximation *and* the assumption it adds, by label?**
   The reductions doc's own rule, one level down. A rung that says "lumped" and
   not "lumped, licensed by exchangeability [A7 + the site-permutation
   invariance of the PM mixture], verified at `n <= 8`" is where Class 1 gets
   in. And a rung's *conclusion* being right does not check the rung: that is
   the project's most-repeated failure and the reason the label tie survived.

The highest-value unaudited file in the repo is
`families/perfect_matching/lumped.py` (419 lines, unread). It is the `n ~ 40`
route, so C1 Class 1 (multiplicities) and Class 2 (symmetrised gauge) both live
there, and it is presumably a rung. Resume there.

---

## The adjudication pass — 2026-08-29. Two shapes, and one correction to my own C1

*Interpreter note, which now matters: everything in this section ran on
`/opt/miniconda3/envs/rqc-t2/bin/python` (3.14.7, numpy 2.5.2). Everything in
the sections above ran on `qaravan-env`, borrowed from another project. When I
re-check an old number I say which interpreter produced it.*

### The seventh shape: the sentence whose premise its own evidence refutes

**Shape.** A claim states a general rule, cites a measurement as support, and
the measurement is *inconsistent with the rule's premise*. Not "the evidence is
weak" — the evidence, read carefully, says the opposite.

**Instance (F26).** `convergence_reductions.tex` §2.2 and `ORDERING.md` E3:

> "The two sectors are similar (`Φ_mixed = PT₂ ∘ Φ_same ∘ PT₂`), so their full
> spectra coincide — verified as a full multiset match at `n = 4,6,8`. […] the
> two sectors have structurally different unit eigenspaces […] Equal spectra
> with unequal unit multiplicities give unequal gaps."

Three sentences apart: **similar**, then **full multiset match**, then **unequal
multiplicities**. Similar matrices have identical multiplicities; a multiset
match *includes* the unit eigenvalues. The cited evidence refutes the conclusion
it is cited for. Both a careful Planner and a careful Theorist wrote and read
this, and it became a serial edge at position 2 of the recommended order.

**Why it survived, and this is the transferable part.** The paragraph is
*correct about the structure*: same-sign really does have one unit mode per
parity block and mixed really does have the support measure plus an absorbing
state, and those really are different-looking decompositions (`128/128` against
`1/255` at `n=8`). The false step is a single implication —
*structurally different unit eigenspaces ⟹ different unit multiplicity* — and it
is invisible because both flanking statements are true. This is the project's
signature failure (right conclusion, wrong reasoning) with the polarity flipped:
**right reasoning about the structure, wrong conclusion drawn from it.**

**Standing check, and it is cheap.** When a document says two objects are
*similar*, *conjugate*, *isospectral* or *related by a transform*, and then
says they *differ* in any spectral quantity — multiplicity, gap, rank,
determinant, trace — **stop and count.** Those two sentences cannot both be
true, and the one that is wrong is almost always the second, because the first
is usually inherited from a source and the second is usually the author's own
inference.

**And: prove the similarity down to the object you actually compute.** The doc's
`PT₂` argument is about superoperators; the number is read off the *label*
kernel, which is a compression, and a similarity upstairs does not automatically
descend. Here it does, and the proof is four lines: `m(q) = [[1,-1],[q+1,q-1]]`,
`det m = 2q`, `(m⊗m) k_same = k_mixed (m⊗m)` as an identity in `q` (checked
symbolically), and `m^{⊗n}` factorises site-wise so it conjugates every edge
operator, hence every simultaneous gate set, every mixture, every depth, every
family. That last clause is the payoff: **the fact is not PM's.** I had it filed
as a candidate family-specific accident and it is a grid-wide identity.

### A false negative from my own counterexample search, and how to notice

Methodological, and it nearly cost me the finding. I first looked for the
per-site conjugator by `scipy.optimize.least_squares` on `‖(m⊗m)k_s −
k_m(m⊗m)‖`, from 400 random starts, and concluded **no product solution
exists** (best residual `6.3e-2`, and the returned `m` was near-singular). The
solution does exist and is exact. The optimiser was walking into `m → 0`, which
is a global minimum of the residual and a useless one.

The fix that worked in one step: **the intertwining condition is *linear* in the
unknown.** `M k_s − k_m M = 0` is a nullspace problem; compute the nullspace
first (`nullity = 8` for the edge kernels, `6` for the `n = 4,5` layer algebra),
*then* look inside it for the structure you want. C5's note says a counterexample
that passes is ambiguous between "the claim is true" and "this object could never
have refuted it". The dual, learned here: **a search that fails is ambiguous
between "no solution" and "my search was the wrong shape".** Before recording a
negative from an optimiser, check whether the constraint is linear — and if it
is, never use an optimiser at all.

### C1 Class 1, corrected: ratio routes *do* have a cheap guard, and it is not the one in the file

My C1 note said, of lumped ratio routes: "the multiplicities cancel in
`P[C]/Pi[C]`, so there is no normalisation to break and **no cheap check
exists**. These need the full-space gate." The first clause is right and the
Implementer's C3 corruption proves it live. **The last clause is wrong**, and
the correction is the useful part.

There are **two** normalisation checks and I wrote them as one line, which is
how they got collapsed into one guard:

- `Σ_C Π[C] = 1` — on the **reference**. Defeated by construction if the author
  drops `m` and renormalises. Measured on C3: `4.4e-16`, passing.
- `Σ_C P[C] = 1` — on the **propagated mass**, taken **before** any
  reprojection. Measured on C3: `8.0e-1`. It fires on all four corruptions
  built (`4.4e-1`, `8.5e-1`, `8.0e-1`, `4.9e-1`) and is `7.8e-16` on the clean
  route.

So on a ratio route the surviving cheap guards are **detailed balance** and
**propagated-mass normalisation**, and they are *complementary, not ranked*:
detailed balance is blind to a dropped orbit (`1.3e-16` on C4), and
cover/rowsum/pisum are blind to a renormalised dropped multiplicity. Neither
family alone covers the ratio route; the union does. What still stands unchanged
from C1: **no upper bound can catch a dropped multiplicity** — but *not*
because of the direction, which is corruption-dependent (see the Class 1 entry,
corrected 2026-08-30). The reason is that the corrupted reference sits on both
sides of the inequality. On the `eps_r` readout C3 reports `0.270–0.286` of the
truth at every depth and reaches `1e-2` **2.35 layers early**, which is the
certificate-manufacturing direction *for that readout*; the TVD on the same
corruption moves the other way.

**The general lesson, which is why this belongs here and not only in the family
file:** *"normalisation" is not one guard.* Every conserved quantity has a copy
on the reference and a copy on the propagated state, and a corruption of the
reference is invisible to the reference's own check the moment the author
renormalises. **Write conservation checks on the object that moves, not on the
object it is measured against** — the object that moves cannot be renormalised
into agreement without destroying the dynamics that produced it.

### The mirror case: a readout blind to an error the guards catch loudly

C4 (an entire orbit dropped from the class list) moves `eps_r` by **0.69%** and
the depth-to-reach at `1e-2` by **0.0000 layers**, while four of five guards fire
between `2.2e-1` and `7.4e-1`. My catalogue had only the other polarity — guards
that miss a real error. Both matter and they argue in opposite directions:

- guards missing a readout error (C3) is the argument for *more* guards;
- a readout missing a guard-visible error (C4) is the argument for *keeping*
  guards that no current readout justifies — and, less comfortably, it is a
  warning that **agreement of a readout across two routes is weak evidence that
  the routes are the same object.** A dropped orbit would have shown up as
  `6.9e-3` in a route-agreement gate with a `1e-2` tolerance and been called a
  pass.

Corollary for the rung-by-rung ablation: **an ablation that only reports the
readout cannot distinguish "this approximation is harmless" from "this readout
cannot see this approximation".** Report the guard residuals next to the readout
delta on every rung, always, even on rungs where both are zero.

### A number described by its complement is a wrong number

Small, recurring, and it is the brief's "a clean factor is convention, not
physics" in miniature. C3's error was reported as "under-reports `eps_r` by
27%". Measured, `got/truth ∈ [0.2701, 0.2861]`: it reports 27% *of* the truth,
i.e. under-reports **by 73%**, a factor `3.7`. The stored `rel = 7.2986e-01` is
correct and is the shortfall; the sentence describing it inverted it. Nobody's
arithmetic was wrong and the conclusion ("caught only by detailed balance") did
not depend on it — which is exactly why it would have travelled. **When a
finding quotes a percentage, say whether it is the ratio or the shortfall, and
prefer the factor.** `3.7x low` cannot be misread; `27%` was.

---

## Incident, 2026-08-30: I committed the "edit that reports success" error myself

Recorded because it is already in this file as someone else's incident, two
sections up, and I walked into it anyway.

Filing one finding, I used `s.replace(anchor, block+anchor)` with no count. The
anchor — a `## What I could not check, and why` heading — occurred **twice**,
because the file had grown three review sections since I last read it. The block
landed twice. The `print` at the end reported success and a finding count, and
the count was wrong in a way I nearly did not look at (it said 32 where the file
had 31, because it was also counting the entry-format template). Caught by
grepping the file, not by the exit status. Same shape, and the same fix: **check
the resulting text, not the return value.**

Two additions to that older entry, both from this instance:

- **An anchor you remember is not an anchor you have.** After any long task,
  re-read a shared file before appending to it. Three other agents had written
  into this one while I worked; my mental model of it was hours stale.
- **Check for ID collisions before assigning one.** My "F13" was already taken
  by an earlier review. `grep -o '^### \[correctness\] F[0-9]*' | sort -V |
  uniq -d` is the whole check, it costs nothing, and a duplicate ID makes every
  later cross-reference ambiguous — which is worse than the duplicate text,
  because the text is obvious and the ambiguity is not.

The general form, and it is the same one this whole file is about: **a
write-then-report is not a verification, in code or in prose.** I have been
applying that to other people's numerics all week and not to my own edits.

---

## SH5 — the mirror-pair, and the eighth shape: a fix that installs its own mirror

*Written 2026-08-30 after wiring `reference=` through `shared/notions.py`.
Interpreter: `/opt/miniconda3/envs/rqc-t2/bin/python` (3.14.7, numpy 2.5.2).*

### The eighth shape: two failures that are each other's fix

**Shape.** Two defects `A` and `B` are *inverses*. The repair for `A` is the
installation of `B`, and the repair for `B` is the reinstallation of `A`. Every
individual repair is correct, well-motivated and locally checkable; the system
oscillates.

**The instance, and it is now on its third swing.**

| | the mask | what it deletes | what it admits | measured cost |
|---|---|---|---|---|
| `A` | `H > 0` | nothing | traced roundoff zeros at `1e-17` | spurious `eps_r = 1.078` on an ensemble whose truth is `0` |
| `B` | `H > 1e-12*rowmax` | genuine support once `pi_min/pi_max < 1e-12` | nothing | 363 of 414 orbits kept at `n=40`; three fake star results |

`PATTERN.md` §0.6 item 2 contains **both halves in one paragraph** and the
project has now taken the rule off the wrong half twice, in opposite
directions. The paragraph is not wrong; it is a *conditional* rule written as a
flat one, and a flat reading of a conditional rule is right half the time.

**The general repair, and it is the transferable part.** When two failures are
inverses, no single default is correct — the *condition* is data the callee does
not have. Three options, in increasing strength:

1. **A default.** Records a coincidence. It was right here, and right *by
   coincidence of default rather than by declaration*, which is the thing being
   fixed.
2. **A required argument.** Records that someone thought about it once. Better,
   and my own C14 note already says so.
3. **An undeclared value that is *verified immaterial*.** What I landed:
   `reference=None` computes **both** masks and proceeds only if they agree,
   refusing with both options named when they differ. This records that the
   answer is *right*, not that someone chose. Measured: the two masks agree at
   every undeclared call site in the repo and differ on the traced witness —
   so the check is neither vacuous nor noisy.

> **Where two candidate rules exist and the caller knows which applies, do not
> pick — compute both and assert they agree. Where they agree the choice is
> immaterial and no declaration is needed; where they differ, refuse.** This is
> strictly stronger than a required argument and it can be landed without
> editing every call site in the same commit, which is usually what blocks (2).

### A guard calibrated to the same constant as the thing it guards is one check, not two

New instance of C5's fifth shape, and the sharpest yet because it is arithmetic
rather than circumstance. `assert_no_leakage_off_support` sat directly above
`row_functionals`, was written *specifically* to catch "the mask hides the
largest error", and could not:

- the mask deletes entries with `H <= 1e-12*rowmax`, and `rowmax <= 1`, so every
  deleted entry has `H <= 1e-12` **by construction**;
- the guard's own threshold is an *absolute* `1e-12` on `K`;
- so it is blind to any relative error up to `1e-12/H[b,a]`, which on a deep
  tail entry is unbounded.

Measured, `n=10`, `q=5`, mixed, at an entry with `H = 2.5e-13`: planted
`K/H = 3` -> `pair` reports **`0.0`** and the guard is **silent**; `K/H = 10` is
the first value it catches, because that is where the absolute mass crosses
`1e-12`. Two clauses calibrated to the same constant do not compose into two
checks.

> **Standing question, fourth in the list: does this guard's threshold share a
> constant with the thing it guards? If so, subtract the two and see what range
> of error is structurally invisible.** The other three are C1's "what wrong
> inputs does it also accept", C5's "necessary or sufficient", C14's "what does
> its answer vary with".

### The crossover is `q`-dependent, and "n ~ 25" is the `q = 2` number only

I measured the first `n` at which the relative mask deletes genuine support from
`kernels.haar_kernel`, directly, rather than inheriting the star's figure. The
dynamic range is `((q+1)/(q-1))^n` same-sign and `(q^2-1)^n` mixed:

| q | 2 | 3 | 4 | 5 | 7 |
|---|---|---|---|---|---|
| same-sign | 26 | 40 | 55 | 69 | — |
| **mixed** | 26 | **15** | **12** | **10** | **9** |

**The mixed sector at `q >= 3` is a different problem from the one that was
reported.** At `q = 3` the crossover is `n = 15` and the dense/row routes in
this repo already run at `n = 14`: one step, not fifteen. A "safe margin"
computed at `q = 2` and carried to `q = 5` is off by a factor of three in `n`.

> **When a threshold is compared against a quantity that is exponential in two
> parameters, quote the crossover as a table over both. A single number is the
> value at whichever parameter the finder happened to be using**, and it will be
> read as the value everywhere. Same class as C1's "record which term binds",
> one level up.

### Blast radius: how to bound one, and why "which route" beats "which n"

The question "has anything been computed above the crossover" is not answered by
scanning stored `n` values, because a large `n` in a JSON says nothing about
which code produced it. What answers it is **the set of code paths that reach
the defect**, enumerated statically, each with its own maximal `(n, q, sector)`
taken from the driver that calls it. Four steps, reusable:

1. `grep` every call site of the defective function, **including transitive
   ones** (here `notions_at_depth` and a family's `notions_from_rows` wrapper);
2. for each, read the driver's size loop — not the file's largest `n`;
3. **`grep` for re-implementations of the same expression outside the shared
   layer.** This is the step that pays: I found four independent copies of the
   relative mask in family code, and one of them (`graphs/complete/chains.py`)
   is on the lumped route that reaches `n = 256`. It is safe — the production
   readout uses an absolute `Pi > 1e-300` floor and the relative copy runs only
   at `n = 6, 8` — but nothing about the shared-layer fix would have touched it;
4. only then check the stored values, and use them to *corroborate*, not to
   decide.

**A shared-layer fix does not shrink a blast radius that has copies.** Enumerate
the copies before quoting a radius, and say which copies the fix does not reach.

---

## tree `spectral.py` review, 2026-09-06 — a ninth shape: a residual check that certifies the whole but is read as certifying the parts

*Scope: `families/graphs/tree/{spectral.py,pattern_run.py}`. Full findings
`families/graphs/tree/auditor_suggestions.md` F-tree-4/5/6.*

**The independent-dense-reconstruction check (item 1 of the brief) passed
cleanly** — built the full `2^n` label transfer straight from
`shared.kernels.edge_kernel`/`stationary`, bypassing `shape_lumped.py`
entirely, and the rank-12 Ritz reconstruction matched dense `eps(T)` to 4+
significant figures at n=8, T=50/100/200, both sectors. Worth recording as
a clean instance: the row/column convention here is airtight *because*
`make_matvec` hands ARPACK and Arnoldi the literal same Python closure —
there is no separately-derived transpose for the two routes to disagree
about, which is a stronger guarantee than "we checked they agree" (C1's
`assert_reversible`-style constant-check risk does not apply here; the two
callers share one function object, not two independently-written ones that
happen to agree on tested inputs).

**The real finding is a new shape, adjacent to C5/C14 but distinct: a check
that only certifies a SUM certifies each of its SUMMANDS to a careless
reader.** `spectral.py`'s own residual check compares the FULL `m_eff`-mode
(here 64) Arnoldi reconstruction against exact propagation, at
`T_check <= m_eff`, and passes to `2.9e-12` at n=27. That is a real,
strong, correctly-scoped certificate — it says "the 64-dimensional Krylov
space this run built reconstructs the true dynamics essentially exactly at
depths within that space." It says nothing about whether any *individual*
one of those 64 Ritz pairs is close to an actual eigenpair of the operator.
At n=27 same-sector, ARPACK (run independently, on the same operator)
finds 14 real eigenvalues packed into `[0.973,0.987]`; the Arnoldi/Ritz
decomposition used for the mode list matches ARPACK only for its top ~5
entries, then returns complex-conjugate pairs with `ritz_arpack_diff` up to
`0.13` (vs. a docstring-claimed `1e-6`) for the rest — a textbook
under-resolved-cluster artifact (14 real eigenvalues, `m=60` Krylov steps,
`k=12` requested inside the multiplet). `pattern_run.py`'s
`truncation_D`/`kappa_cluster`/`handover_depth` read `modes[j]['lam']`
directly, with no check against `ritz_arpack_diff`, so wherever the
auto-chosen truncation rank (`r_cluster`/`r_needed`) reaches past the last
well-matched mode, the reported `D`/`kappa_C`/`handover_s` are built from
an eigenvalue that doesn't correspond to anything ARPACK found — while the
`T_reach` numbers that actually get cited in `scaling_tight.md` stay
correct, because *those* are read off the full-`m_eff` sum the residual
check actually certifies, not off any individual truncated mode.

**Generalisable version, worth adding to the standing list next to C5's
"necessary vs. sufficient" and C14's "what does it vary with": when a
residual/convergence check operates on a SUM or a SUBSPACE (a truncated
reconstruction, a merged cluster, a lumped class), ask separately whether
any downstream consumer reads out one TERM of that sum individually — the
check's pass does not transfer to the term, and nothing about the check
being strong (`2.9e-12` is about as strong as a numerical certificate
gets) implies otherwise.** The failure mode is not the check being wrong;
it is the same object — "this converged" — being asked to answer two
different questions, one about the aggregate and one about a piece, and
only the first one being true.

### On contradicting another agent's finding

A parallel finding (`F30`) had the mechanism exactly right — including the
`8^-(n-1)` mixed-`q=3` form, which my independent measurement reproduces to the
same `n = 15` — and the **reach** wrong: it reported the defect as firing
"inside PM's stated fitted box". PM's fitted box is `q = 2` (`n = 64..1024`),
PM's lumped and pair-chain routes call no support mask at all, and every
recorded PM value at `q != 2` is `phase0` at `n <= 6`.

Two things to carry:

- **A hazard is not a blast radius.** "This would be wrong if run at `q=3`,
  `n>=15`" is true and important; "this is wrong in numbers we have published"
  is a different claim needing a different check, and only the second one
  invalidates work. Say which one you have.
- **The uncomfortable answer is not automatically the checked one.** My brief
  told me not to let a comfortable answer through unchecked. The symmetric rule
  is worth stating because I nearly skipped it: an *alarming* answer arriving
  from a credible source is also unchecked until you check it, and it is harder
  to check because doing so looks like complacency.

### A test that goes red when the project advances: two kinds, opposite responses

Both look identical from a distance. The question that separates them is **"when
it breaks, will it be telling us something we do not already know?"**

- **Designed tripwire.** `test_declared_but_unimplemented_raises_its_own_error`
  asserted the inactive-cell list was non-empty *on purpose*, so the terminal
  case would fail loudly rather than pass vacuously. It fired on 2026-08-30 when
  brickwork's activation put all seven cells in `ACTIVE`. It worked. **But
  deriving a fixture from project state only moves the failure from "the named
  cell came online" to "the LAST cell came online" — it does not remove it.** A
  test pinning contingent state has a lifetime equal to the project's, by
  construction, because the project is trying to falsify that state. Repair:
  make the coordinate **synthetic**, which changes *what is pinned* from state
  to the permanent property.
- **Accidental coupling.** `test_every_argmax_is_reported_with_a_tie_count`
  asserted `len(args) == 4` and went red on an addition that **obeyed** the rule
  it enforces. The property (every `arg_*` has a `ties_*`) is permanent; the
  count was a coupling to output shape. Repair: assert the property, in both
  directions, plus non-emptiness — strictly stronger, and it cannot rot.

> **Deriving a fixture buys time. Making it synthetic is what changes what is
> pinned.** And a test that fires on a *correct* change is the accidental kind
> however deliberate its docstring sounds.

### Method note, adopted: gate against the shared implementation before the document

From the complete-graph agent, and it is now in my checklist. He got agreement
to `8e-15` against `shared.notions.row_functionals` **before** asserting that
`PATTERN.md` §0.7 is off by a factor of two. That turns the finding from "one
agent and the document disagree" into "the code and the document disagree",
which is a different and much stronger claim — and it is cheap.

### Standing checklist additions from this pass

- **Report `pi(argmax)/pi_max` beside every max, always.** Now free:
  `shared.notions.reference_mass_ratio(H, rows, labels)`, and
  `notions_at_depth` emits `pi_at_arg_relative_*` and `pi_at_arg_additive_*`
  without being asked. Assert on it only where a tolerance exists (the traced
  branch) — on a closed-form reference the worst label is *supposed* to be in
  the tail (`PATTERN.md` §0.3), so asserting there refuses the right answer.
- **Does this guard share a constant with the thing it guards?**
- **Quote a crossover as a table over every parameter it depends on.**
- **Enumerate re-implementations before quoting a blast radius.**
- **Gate against the shared implementation before contradicting a document.**

---

## C18 — the ninth shape, and it is now the most common one in this repo

*Written 2026-08-30 after settling `PATTERN.md` §C's self-contradiction and the
`q=3` mixed support wall. Interpreter `/opt/miniconda3/envs/rqc-t2/bin/python`
(3.14.7, numpy 2.5.2). Everything below was measured; where I only argued, I
say so.*

### The ninth shape: a check is only a check if nothing upstream has already guaranteed its result

The Manager named it before I confirmed it, and he was right that it is a class:
three instances in one day (`assert_no_leakage_off_support` sharing its constant
with the mask it guards; `gate.py` applying one mask to both sides of its own
comparison; and §C's normalisation check). This pass found **three more**, which
makes six, and they are not variants of C5's fifth shape — that one is *"the
caller's input makes each clause an identity"*. This one is *"an earlier line, in
the same call or the same file, has already forced the answer"*. The difference
matters because the fix is different: C5's fix is to change the clause, this
one's fix is to **move the check** or **remove the guarantee**.

| instance | what guarantees the result | measured |
|---|---|---|
| `sum_C P[C] = 1` **after** the reprojection (F32) | `u -= <Pi,u>` forces `<Pi,u> = 0` whenever `sum_C Pi[C] = 1` | C3 reads `8.0e-1` pre, `1.0000000000000000` post, every depth |
| star's `normalisation_bad` (F37) | `bad = bad/bad.sum()` **one line above** | `3.3e-16`, and it cannot be anything else |
| `assert_max_not_pinned_to_tolerance` (F35) | `assert_support_gap` refuses the whole band it fires on, earlier in the same call | 0 of 20 000 random rows reach it; 9 781 refused upstream |
| `test_stationary_is_normalised_and_invariant`, mixed clause | `stationary` returns `row/row.sum()` | plant the recorded `row[N-1]=0` bug: old clause `0.0`, new clause `6.25e-2` |
| `assert_no_leakage_off_support` (SH5) | shares `1e-12` with the mask | planted `K/H = 3` invisible |
| `gate.py` (upstream) | same mask on both sides | agreed with itself |

**The diagnostic, and it is a fifth standing question to ask of every guard:**

> **Write down the line that produces this check's input. Then ask what values
> that line can produce.** If the guard's predicate is true for all of them, the
> guard is inert — whatever its threshold, whatever its name, however many
> incidents its docstring cites.

Three refinements that cost me time and are worth carrying:

1. **Inertness is usually conditional, and the condition is another guard.**
   F32's post-projection check is not unconditionally dead: it is dead exactly
   when `sum_C Pi[C] = 1`, i.e. exactly when guard 3 passes. So the two guards
   are fine *individually* and the system oscillates between them — the eighth
   shape (a fix that installs its own mirror) and this one are the same animal
   seen from two ends. **State the condition, not the verdict:** "inert whenever
   guard 3 passes" is actionable; "inert" invites someone to delete it.
2. **Get the algebra, not the table.** The five-row measurement table was worth
   an hour; the one line
   `sum_C P[C] - 1 = (sum_C Pi[C] - 1)(1 - <Pi,u>)` (post-projection, verified
   `3.3e-16`) is worth more, because it says *why* and it covers corruptions
   nobody has built. Where a guard looks inert, try to derive the identity that
   makes it so — it is usually two lines and it converts a suspicion into a
   theorem.
3. **A guard being implied by another does not make it redundant — check the
   NORM.** I nearly filed the pre-projection drift as subsumed by
   `Pi L = Pi`, and it is subsumed *as a property*: `<Pi, L^t u_0> = <Pi L^t,
   u_0>`, so it cannot fire where guards 3 and 4 hold exactly. But
   `lumping_residuals['stationary']` divides the residual by `Pi.max()` and the
   drift divides it by `Pi[start]`. Planted `eps = 1e-9` on the start class at
   `n=8, h=8`: stationarity `4.9e-14` and detailed balance `6.7e-14` **both pass
   the `1e-12` tolerance** while the drift reads `1.0e-9` and fires — a factor
   `Pi.max/Pi[start] = 2.0e4`, growing with the reference's dynamic range.
   **Two guards on the same property in different norms are two guards.** The
   question is never "is this implied" but "is this implied *at this
   tolerance*".

### A guard on a decaying quantity expires, and the doc that says "at every depth" is wrong twice over

Absolute `|sum_C P[C] - 1|` on the corrupted route decays with the deviation:
`8.0e-1` at `T=1`, `6.7e-3` at `T=8`, `9.2e-7` at `T=24`, **under `1e-12` from
`T = 49`**. So "run it at every depth" is the right instruction and the wrong
implementation — past the expiry depth a corrupted route passes it at every
remaining depth, which is worse than not running it, because the pass is
recorded.

The fix generalises past this case: **divide a guard by the scale of the thing
it is watching.** `|<Pi,u>|/max|u|` is `4.5e-16` clean and `1.8e-1 .. 8.6e-1`
corrupted, **flat over `T = 1..80`** — fifteen orders of separation with no
expiry. Same move as SH5's `rel_bound`, and the same warning applies: it is a
**refusal**, not an error estimate.

> **Before writing a tolerance, ask whether the quantity it bounds decays. If it
> does, the tolerance encodes a depth you did not mean to choose.**

### Two walls, and the ratio between them belongs to the COORDINATES

The Planner asked whether `graphs/complete`'s `24 -> 105` support-to-answer
ratio transfers to another family's reference. It does not, and the reason is
sharper than "different tail":

- On a **per-label** reference the pair functional's argmax is the row's own
  **home label** `a = b`, and the mask cuts on `pi(a)/pi_max` — *the same
  quantity*. So the first `n` at which any genuine label is deleted is the first
  `n` at which some row's argmax is deleted. Measured: mixed sector, the two
  walls are **equal** at every `(q, tol)` tried; same-sign they differ by
  **exactly one** (the parity restriction). `q=3` mixed, `SUPPORT_TOL`:
  **answer wall `= 15 =` support wall**, `9.08x`–`57.8x` under-report at
  `T = 1..16`.
- On a **class-mass** reference `Pi[C] = m(C) pi(C)` the multiplicity moves the
  argmax's class off the bottom of the spectrum, and the walls separate. On
  `graphs/complete` the home class sits at `10^(-0.125n)` while the row's
  lightest class is at `10^(-0.57n)` — measured `-2.266` against `-13.717` at
  `n=24`. That file's docstring says the home class is *"the smallest in the
  row"*, which would force the walls to coincide; its own two numbers refute it.

**So the ratio is a fact about whether the readout's argmax lives at the extreme
of the reference — which is a property of the coordinates the route carries, not
of the family.** Same content as C1 Class 1 (`m(C)` is the whole difference
between two coordinate systems) arriving on a completely different question, and
this is the second time this project has compared a quantity computed on class
masses with one computed on label masses and read the difference as physics.

> **When two numbers about "the reference" disagree, first ask whether they are
> about the per-label measure or the per-class mass. They differ by `m(C)`, and
> `m(C)` is exactly the object §0.6 item 3 exists to protect.**

### And the formula in the playbook was in the other coordinate all along

`PATTERN.md` §0.6 item 3 says to run `sum_C m(C) P[C] = 1`. Applied literally to
`lumped.py`, which carries **mass** coordinates on purpose, the **clean** route
returns `13.57` at `n=8, h=4`. A reader who trusts the doc sees a red guard on a
correct route, divides `m` back out to fix it — and has just built the C3
corruption from the front. A missing coordinate name in a formula is worth the
same as a missing assumption label, and for the same reason.

### Method notes from this pass

- **Reproducing the disputed number is the cheapest way to find out what it was
  a number *of*.** `3.3e-16` turned out to be `graphs/star`'s *reference* sum on
  a vector normalised one line above; `0.768` was PM's *propagated* mass
  pre-projection. Two families, two objects, two placements — and `PATTERN.md`
  said "on the same case". **Grep the constant before arguing about the claim;**
  `grep -rn '3\.3e-16'` answered in one command what the prose could not.
- **A returned diagnostic that no call site consumes is not installed.** PM's
  `lumped.run` returns the pre-projection drift *and says in its docstring why*;
  all four call sites unpack it as `_`. The guard existed, was correct, was
  documented, and had no effect on anything. **After finding a guard, grep its
  return value, not only its definition.**
- **A null result from a degenerate object is not a counterexample.** Testing
  layer-independence at `n = 15` I used seven disjoint pairs, which leaves one
  site untouched — the answer wall vanished, because the row never mixes there.
  That is not a legal layer at odd `n`. Same trap as C5's non-reversible
  birth--death chain: *verify the object could have exhibited the effect.*

## C18b — installing the three guards, and the correction I had to make to my own fix

*2026-08-30, same interpreter. Written because the install found something the
audit did not, which is the argument for the auditor doing the install.*

### Two normalisations of one guard are two guards, not one guard done better

The finding I filed said: the propagated-mass drift expires with depth
(`8.0e-1` at `T=1`, under `1e-12` from `T=49`), so install the scale-free form
`|<Pi,u>|/max|u|`, which is flat. The Manager repeated it back as the
instruction. **Both of us were treating the choice as a normalisation detail,
and it is not.** Building the synthetic witness refuted it in one run:

| planted `eps` on the lightest state | `abs` | `rel` |
|---|---|---|
| `1e-6` | `1.0e-6` **fires** | `7.0e-13` **never fires** |
| `1e-3`, read at `T=120` | `1.8e-15` **expired** | `1.2e-11` **still fires** |

The reason is structural and generalises past this guard: **`abs` carries the
`1/pi[start]` amplification that makes the drift sharper than the
`pi.max()`-relative stationarity residual; dividing by `max|u|` gives most of
that amplification back in exchange for depth-independence.** You cannot have
both in one number, because the amplification *is* the initial deviation's size
and the depth-independence is exactly the removal of it.

> **When a guard's tolerance seems wrong, check whether the repair trades away
> the sensitivity that justified the guard.** A normalisation that fixes a
> guard's behaviour in one variable almost always costs it sensitivity in
> another, and the cost is invisible if you only re-run the case that motivated
> the change. Re-run the case that motivated the *guard*.

Same shape as SH5's eighth (a fix that installs its own mirror), one level down:
there the two failures were inverses, here the two *fixes* are. The resolution
is the same — do not choose, compute both — and it cost two extra lines.

### The install is where the audit gets checked

I found this only because the Manager asked me to install rather than to file.
Three things the filing missed and the install caught:

- **the two forms are not interchangeable** (above);
- **no false-alarm control existed.** My finding quoted the separation on
  corrupted routes and never asked what the guard reads on a *correct* route at
  the sizes the family actually runs. Measured: `drift_abs` grows like
  `1.2e-16 n` (`1.8e-15 / 3.9e-15 / 7.5e-15` at `n = 16/32/64`), so the `1e-12`
  tolerance has ~8x headroom at `n=1024` and is unverified past `n=64`. A guard
  filed without that number is a guard filed without knowing when it starts
  lying;
- **the "flat in depth" claim was scoped wrong.** `rel` is flat on a *gross*
  corruption (C3: `8.6e-1 -> 3.6e-1` over `T=1..80`) and merely slow-decaying on
  a small one (a factor `60` over 120 depths, against `5.7e11` for `abs`). I had
  measured only gross corruptions and written the general sentence.

> **A finding is a hypothesis about what a fix would do. Installing it is the
> experiment.** Where an audit can land its own fix cheaply, it should, because
> the filing-only workflow never tests the recommendation.

### Making a dead guard live: re-point it at a constant nothing else owns

`assert_max_not_pinned_to_tolerance` could not fire because `assert_support_gap`
refuses its whole band first. The repair that worked was neither "delete it" nor
"call it earlier": it was to notice that the guard's *content* — a max attained
where a constant rather than the physics decides it — is true of **more than one
constant**, and that the branch where it was dead (`traced`, cut at
`SUPPORT_TOL`) is not the branch where the content is unguarded.

On the `closed_form` branch the mask is `H > 0` and there is no tolerance at all
— which is why the original docstring said asserting there would refuse the
right answer, and that is correct *for `SUPPORT_TOL`*. But that branch has its
own constant, unnamed and unchecked: **the float64 underflow floor.** Past the
size where a closed form's own small values underflow, `H > 0` deletes them, and
the max is over a truncated set. That is `PATTERN.md` 0.6 item 2's third branch,
and it is PM's `SHELL_REFERENCE_COMPLETE_TO = 536` — a remembered, hand-
maintained, per-family ceiling — expressed as a per-call assertion instead.

> **A guard that cannot fire is usually pointed at the wrong constant, not at
> the wrong property.** List every constant that could decide the answer on the
> path in question — including the ones nobody chose, like the double range —
> and check which of them has no guard. The unowned constants are where the
> silent failures are, precisely because nobody wrote them down to be reviewed.

And the control is half the work: it fires at `pi/pi_max = 1e-307` and is
**silent at `1e-100`**, which it must be, because §0.3 says the worst label is
*supposed* to be deep in the tail. A guard for "pinned to a constant" that
cannot tell that from "deep in the tail" would refuse every correct answer this
project produces.

### Routine, not exceptional: every guard landed this round carries its own witness

The Manager's framing — *treating a check's silence as information without
asking what the check could see* — is now implemented as a docstring convention
rather than a habit. Each guard installed here carries, in the source:

1. **WHAT THIS CAN FIRE ON**, as a measured table with the case names;
2. **THE CONTROL** — the clean case, at the sizes the route actually runs;
3. **WHAT IT CANNOT FIRE ON, by construction** — for the drift, the algebraic
   statement that it is identically zero when guards 3 and 4 hold exactly, so
   its silence is never read as an independent confirmation;
4. **the verified range**, with what was *not* checked named explicitly.

(3) is the one that is new and is the direct answer to the Manager's point. A
guard that states its own blind spot cannot have its silence over-read, and it
is the cheapest possible protection against the seven-instance class — because
the next reader does not have to re-derive what the check could see.

## C18c — the registry, and what building it taught that auditing had not

*2026-08-30. Built at the Manager's request after the withdrawn direction claim
turned up in fourteen files. `_agents/withdrawn-claims.md`,
`tests/withdrawn_registry.py`, `tests/test_withdrawn_claims.py`.*

### A retraction is a search, and the search has a shape

Rule 20 ("withdraw what rests on a withdrawn fact") is an obligation with no
mechanism, and the cost of that is measurable: one retraction, fourteen copies,
every one found by accident. **Two of the live copies had never been found by a
grep** — one wraps mid-phrase, one is written `always **under**-reports` — which
is why the scanner normalises the *whole file* (collapse all whitespace, strip
markdown/TeX emphasis) rather than working line by line. That is pinned as a
control test, because a scanner that missed them would have gone green over the
whole tree.

### The thing I got wrong, and it is the same shape as everything else this week

I set out to *enforce* "this withdrawn claim must not appear". That is not
checkable. **An occurrence that asserts a withdrawn claim and one that records
its withdrawal are the same bytes**, and several agents deliberately keep the
history because "this was believed, and here is why it was wrong" carries
weight. So the check is a tripwire on *reappearance* and is named for that.

> **Before naming a check, write the two inputs it must separate and confirm
> they differ in the bytes it can see.** If they do not, the check is a
> tripwire, and calling it a verifier is the C5 shape — in the tool built to
> catch the C5 shape.

### Two of five seeded claims could not be pattern-matched, for two different reasons

Worth separating, because they generalise differently:

- **`dependent` withdrawals have no phrase.** "Cannot go vacuously green" is
  *still true* and still correctly asserted; what was withdrawn was the
  inference that a detector with that property is complete. **Inferences are not
  quoted verbatim the way claims are**, so there is nothing to grep. Record them
  for the reader and stop.
- **`unqualified` claims are true somewhere.** "Doubly degenerate" is true of
  the *unit* eigenvalue and withdrawn of the *mixed dominant* one, and both
  appear in live text. **A phrase can only be enforced if it is false in every
  context it appears in.**

About 60% of rule 20 is automatable by claim count. Saying so is more useful
than a pattern that fires on true sentences — and the Manager explicitly asked
to be told if the honest answer was "cannot be automated cleanly", which for two
of his own five seeds it was.

### The retraction was itself wrong, and that is the sharpest finding of the day

"Dropping `m(C)` always under-reports" was withdrawn on the strength of star and
complete measuring the *other* direction. But the phrase names **two
corruptions**: density coordinates (every class term divided by `m(C)`) —
**under**, 21/21 — and mass coordinates (`m` dropped from the reference, then
renormalised) — **over**, 21/21, by `4.0`–`31.5x`. The theory document's proof is
correct for the first; the counterexamples are the second.

> **A retraction can be as wrong as the claim, and in the same way: by not
> naming the object.** The original claim did not say which corruption, so the
> refutation did not have to either, and both sides were locally right. Before
> withdrawing a claim, check that the counterexample is about the same object
> the claim was — otherwise you delete a theorem and keep the confusion.

This is the third instance today of density-vs-mass coordinates being read as
physics (F34, F39, and my own C1 note). **`m(C)` is the single most productive
source of wrong numbers in this project**, and it is productive precisely
because both coordinate systems are internally consistent.

### And the conclusion survived on a better clause than the one it lost

"No upper-bound assertion can catch a dropped multiplicity" is still true. The
direction argument is replaced by: the bridge is Cauchy--Schwarz between two
quantities formed from **the same `(P, Pi)` pair**, so it holds for every
normalised `Pi > 0` and never uses `Pi` being correct — measured on the
*over*-reporting corruption, 27 of 27. This is the same mechanism §C already
gives for a wrong reference row, so two bullets become one reason.

> **When re-grounding, prefer the reason that makes two findings one.** A repair
> that merges cases is more likely to be the real mechanism than one that adds a
> special case — and it halves what the next reader has to carry.

### The tripwire fired on me within the hour

Writing this round's TASKS.md entry pushed `_agents/TASKS.md` from 4 mentions to
7 and the suite went red. That is the design working: a new mention of a
withdrawn claim should be a deliberate act, and the fix is one line. Recorded
because a tool whose first red is on its author is better evidence than any
argument I could make for it.

---

## C20 — the merge audit. A tenth shape, and the mechanism hypothesis that was a tautology

*2026-08-30, `/opt/miniconda3/envs/rqc-t2/bin/python` (3.14.7, numpy 2.5.2).
Assignment: establish per cell whether `anticoncentration == relative_weak` is
measured, derived, asserted or inherited. Everything below was measured on the
dense `2^n` route, gated bitwise against `shared.notions` before being used
against any document.*

### The tenth shape: a claim whose stated range is wider than the range it was measured on — and the excess is where it is false

Not "an unstated range" (that shape is already in this file, and it is the
cheap one). This is a range that **is** stated, is wider than the measurement,
and looks fully specified.

**The instance (F40).** `graphs/star`'s `phase1.py:244-251` records the argmax at
exactly one depth — the comment says so, `# the argmax at the depth where
relative_weak ~ 1e-2` — and `theory.tex:131-134` states the result over
`eps in [1e-3, 1e-1]`, two decades. Measured, the leader changes identity
**inside** that window at `n=10` (`T=83`, window `63..120`) and at `n=12`
(`T=138`, window `80..148`), and `n=12` is the smallest `n` of the claim's own
range. It leaves the window between `n=12` and `n=14` and never returns
(crossover `83, 138, 246, 534` at `n=10,12,14,16` against window tops
`120, 148, 178, 208`).

**Why it survives review.** Every ingredient is present and correct: a range, a
status tag `[V]`, a tie count, an exception clause. The defect is *arithmetic
between two ranges* — the measurement's and the claim's — and nothing in the
file puts them next to each other.

> **Standing question, sixth in the list: what range was this measured on, and
> is it the range the sentence states? Write both down and subtract.** A claim
> that names its range is not a claim that was checked on it.

The three earlier questions were: what wrong inputs does this also accept (C1);
necessary or sufficient (C5); what does its answer vary with (C14); does it
share a constant with the thing it guards (SH5); has an earlier line already
forced the answer (C18). This one is about documents rather than guards, and it
is the first of the six that a grep can be taught: *find every `[V]` whose
verified range has more free variables than the script that produced it*.

### A tie count at `1e-12` cannot see the near-degeneracy the claim rests on

Corollary of F40 and worth its own line, because this file already argues hard
for tie counts and this is their blind spot. At `graphs/star` `n=12, T=137` the
runner-up label is `0.99937` of the leader; at `T=138` the new leader's
runner-up is `0.99916`. `TIE_TOL = 1e-12` reports **tie count 1** at both. The
count is correct and it is answering a different question from the one the
reader asks of it.

> **Report the runner-up's ratio to the leader beside the tie count.** The tie
> count says "is this argmax exactly degenerate"; the runner-up ratio says "is
> this argmax robust", and it is the second one that a dominant-label claim
> needs. Free — it is one extra `argsort` on a vector already formed.

The two numbers separate cleanly on the same family: `graphs/star`'s own remark
that the even/odd `lambda_1` margin is `1e-14` by `n=48` is a case where the
tie count is the right instrument; the leader claim at `n=12` is a case where
it is not.

### The mechanism hypothesis was a tautology, and verifying it was still worth one fact

The Manager offered: *anticoncentration and relative weak coincide exactly when
the distinguished label IS the argmax*, as "the shape of the answer, not the
answer". Measured across seven cells x `n in {4,6,8,10}` x `q in {2,3}` x
`T=1..150`: **4620/4621 live points agree**, the single exception being at the
roundoff boundary (`relw/floor = 2.3e6`, discrepancy `1.7e-8`).

**And the count certifies almost nothing**, because
`anticoncentration = K(0,0)/H(0,0) - 1` and `relative_weak = max|K/H - 1|` are
equal **by definition** whenever `(0,0)` attains the max and the entry is above
Haar. The only non-definitional content is the sign clause — that
`K(0,0) >= H(0,0)`, which is not obviously true and which I measured separately
(`0` live depths with `anticoncentration <= 0`, four families x three `n`).

This is C1's generative question in a new place. *What set of wrong inputs does
this check also accept?* — here, all of them: the identity holds for any matrix
whatsoever. **A hypothesis that restates two definitions cannot be refuted by
data, and 4621 confirmations of it are 4621 confirmations of nothing.**

> **Before measuring a proposed mechanism, try to derive it. If it falls out of
> the definitions in one line, the measurement is a spelling check and the real
> question is one level down.**

The real question was *when is `(0,0)` the argmax*, and that one does have
content. What the data says, offered as a hypothesis with its exceptions named:

| cell | connectivity | merges? |
|---|---|---|
| `perfect_matching` | `K_n`, vertex-transitive | yes, `T>=T*`, not at `n=4` |
| `graphs/complete` | `K_n`, vertex-transitive | yes, `n>=7` and `T>=T*(n)` |
| `graphs/cycle` | `C_n`, vertex-transitive | yes, `n>=7` and `T>=T*(n)` |
| `brickwork/periodic` | ring, translation-invariant | yes, every live `T`, not at `n=4` |
| `graphs/star` | hub distinguished | **never** |
| `graphs/path` | endpoints distinguished | **never** |
| `brickwork/open` | endpoints distinguished | **never** |

Four-three, and it matches `belkin_2designs.tex:587`'s own sentence —
*"optimal experiments involve entangled states near edges of the geometry and
product states in the bulk"*. **Where there is no edge there is no boundary
label to beat the collision label.** Two caveats that must travel: it is a
large-`(n,T)` statement, false at small `n` in three of the four merging cells;
and it is unproved.

### `T*` and the size threshold are BOTH strongly `q`-dependent, and every recorded value is `q=2`

Measured `T*(n)` = first live depth from which the merge holds at every larger
live depth:

| | `n=4` | 5 | 6 | 7 | 8 | 9 | 10 |
|---|---|---|---|---|---|---|---|
| `complete`, `q=2` | never | never | never | 16 | 18 | 19 | 21 |
| `complete`, `q=3` | never | **7** | **8** | **9** | **10** | — | — |
| `cycle`, `q=2` | never | never | never | 24 | 26 | 27 | 30 |
| `cycle`, `q=3` | never | **9** | **11** | **12** | **14** | — | — |

The size threshold moves from `n>=8` to `n>=5` (`complete`) and `n>=7` to
`n>=5` (`cycle`); `T*` roughly halves. `PATTERN.md:3356` records the regime as
**settled** — *"`n >= 8` with `n = 6` a definite exception, and `T >= 3n` gates
per site"* — and both halves are `q=2` statements. This is SH5's crossover-table
rule arriving on a completely different quantity: **a threshold quoted without
the parameter it moves with will be read as the value everywhere.**

`cycle`'s `T >= 3n` is additionally **false at `q=2`** at the bottom of its own
verified `n` range: `T* = 24 > 21 = 3n` at `n=7`, and `26 > 24` at `n=8`. Five
`(n,T)` points inside the declared-safe region under-report `relative_weak` by
up to `11%`, in the certificate-manufacturing direction.

### A "second instance of a known effect" can be the SAME instance wearing a different label

`theory/all_families.tex` §B calls `graphs/path`'s anticoncentration/2-design
separation *"a second instance of a known effect, not a new one"*, citing
`shared/notions.py`'s docstring about the star. Measured, the path's argmax is
the **two-endpoints antisymmetric label** (`|b|=2`, tie count 1,
`pi/pi_max = s^2`), which is **the same label `brickwork/open_boundary`
reports**, not the star's (heaviest even-parity, `pi/pi_max = 3^{-(n-1)}`). So
the path is a second instance of the *open brickwork* effect and a different
mechanism from the star's — the two look alike only because both are "the
collision label does not win".

> **Two cells failing the same claim are not evidence of the same mechanism.
> Ask where each one's max is attained in the reference measure before grouping
> them.** `pi(argmax)/pi_max` separates these three instantly: `0.111` (path,
> open brickwork) against `1.7e-5` (star). Same verdict, different physics.

This is the seeded item 4 again — "same graph, therefore same object" — in its
weakest and most seductive form: *same negative result, therefore same reason*.

### Reading the source before deciding what the source said

The user's caution ("there is a subtle even-odd effect, discussed in detail in
the Belkin paper; find what it says before concluding") paid for itself twice,
in opposite directions.

- `graphs/star`'s `theory.tex:136` says the leader is *"the heaviest
  even-parity label, **which is upstream's rule**"*. The paper
  (`belkin_2designs.tex:587`) says *"it should be chosen so that `\vec a` is
  **odd**"*. Opposite parity, and the conventions **are** aligned (checked two
  ways: `:536` has `a_i=1` = singlet = antisymmetric, and `:549` says odd
  Hamming weight decays faster, which is our even-block-dominates measurement).
  Measured at the paper's own target `eps=0.01`, the leader is the even label at
  every `n=5..10`, so the paper's rule is false there and true for even
  `n>=12` — it is the **large-`n` window** rule, and the file attached it to the
  **small-`n`** band.
- The same sentence says *"the parity alternation stops at `n=12`"*. From the
  family's own `phase1.json`: in `n=6..11` the parity of `|b|` is **constant**
  (even at every `n`) and the hub coordinate `c_b` alternates; from `n=12` the
  hub is constant and the **parity** alternates. The alternation named does not
  stop at `n=12`; it starts there.

> **When a document attributes a rule to a source, open the source at the line
> and read the rule.** Both defects here are in one sentence, both are about
> *which* alternation and *whose* rule, and neither is visible without the
> source open. This is the label-as-collision-detector argument applied to
> citations: an attribution is a label, and it only collides with the thing it
> names if someone puts them on the same page.

**And I did not merge two effects that coincide.** The star's parity-block
`lambda_1` split (`0.88447/0.85659` at `n=6` down to `0.92490/0.91977` at
`n=10`, geometric at `~0.53^n`) is the mechanism of the depth crossover:
`1/ln(lam_even/lam_odd) = 31, 58, 180` at `n=6,8,10` against measured
`T_cross = 25, 49, 83`, i.e. `O(1)` amplitude ratios, and the `n=10` value is
reproduced by the full `2^n` route which forms no block reference at all. That
is **not** the same defect as reading an amplitude against the sector's
stationary measure instead of the block's (C1 Class 3, a wrong reference object
worth a silent factor `2`). Same cause — two closed classes — two different
failures. The discriminator that settled it: **a reference-object error does not
move with `n` like `1/ln(lam_e/lam_o)`.**


---

## C21 — the scope audit. An eleventh shape, and the one time this week the answer was BETTER than the alarm

*2026-08-31, `/opt/miniconda3/envs/rqc-t2/bin/python` (3.14.7, numpy 2.5.2).
Assignment: how far does the perfect-matching strong-notion single-diagonal
reduction propagate. Everything below was measured; where I only argued, I say
so.*

### The eleventh shape: a compound assumption whose halves have different status, carried under one name

**Shape.** A reduction has two logically independent steps. One is a theorem;
the other is a measurement with a range. They are always named together, so the
pair inherits the *weaker* status in every document and the *stronger* in every
reviewer's head, and no file ever states which half is which.

**The instance.** "The strong relative error is the weight-one mixed diagonal"
is (A) *the pair max is on the diagonal* and (B) *that diagonal is the
weight-one one*. Four files discuss it and none separates them:
`shared/notions.py` says A is false in the mixed sector;
`convergence_reductions.tex` says A is a theorem for this family and does not
prove it; `theory_revised.tex` measures A and B together and tags both
`[VERIFIED, n<=10]`; the family route cites neither.

- **A is a theorem, unconditional in `n`, `q` and `T`**, and the proof is five
  lines: the layer is a convex combination of tensor products of *orthogonal*
  projectors, hence PSD self-adjoint; an i.i.d. word makes `Phi^T` PSD for
  every `T`; `{Pi_b}` is orthogonal with `Tr Pi_b ~ pi(b)`, so the
  pi-symmetrised label kernel is a **Gram matrix**; and a PSD matrix has
  `|u(b,a)| <= sqrt(u(b,b)u(a,a)) <= max_c u(c,c)`.
- **B is a measurement**, `q=2` to `n<=14, T<=12`, `q=3` to `n<=12`, used to
  `n=4096` and `T~1545`.

**The cost of not splitting them was two-sided**, which is the part worth
carrying: the project was simultaneously *under*-claiming A (a theorem recorded
as an `n<=10` measurement, and a general-case docstring forbidding the family's
own licensed reduction) and *over*-claiming B (144 recorded rows tagged bare
`[V]` at sizes and depths the claim was never checked at). **A compound
assumption is not conservative -- it is wrong in both directions at once.**

> **Standing question, seventh in the list: can this assumption be split, and
> do the halves have the same status? Split first, then range each half
> separately.** The other six: what wrong inputs does this also accept (C1);
> necessary or sufficient (C5); what does its answer vary with (C14); does it
> share a constant with the thing it guards (SH5); has an earlier line already
> forced the answer (C18); is the stated range the measured range (C20).
> **Eighth, added by the correction below: is the object this control runs on
> big enough -- in rank and in dimension -- for the property to be false on
> it?**

### The mechanism I was missing, and it retires a standing puzzle

`shared/notions.py` has said since it was written that the mixed sector has no
diagonal collapse, citing a witness ensemble that "beats the diagonal by ~5x at
odd depth". I now have the mechanism, and it is one number:

| object | `lam_min` of the pi-symmetrised ONE-LAYER kernel | global pairmax / diagmax |
|---|---|---|
| PM mixed, `q=2,3,5`, `n=4..10` | `-3e-15` (PSD) | `1.000000000000`, every `T=1..20` |
| PM same-sign, same grid | `-2e-16` (PSD) | `1.000000000000`, every `T=1..20` |
| witness same-sign | ~~`+8.605e-2` (PSD)~~ **WRONG -- `-7.8555e-2`, NOT PSD** | `1.0000`, `T=1..6` |
| **witness mixed** | **`-7.8555e-2` (NOT PSD)** | `4.84 / 1.00 / 5.10 / 1.00 / 4.63 / 1.00` |

**The `~5x` is odd powers of a negative eigenvalue, and it vanishes at even `T`
exactly as the Gram argument predicts.** That half stands. ~~A one-line
`eigvalsh` separates every case anyone has met, in both directions.~~
**The "both directions" clause is WITHDRAWN, and so is the same-sign row of
this table** -- see *The row I got wrong, and the vacuity underneath it* below.
`eigvalsh` is a **one-sided** detector: PSD implies the collapse, and non-PSD
implies nothing (the witness's same-sign sector is non-PSD and collapses
anyway). It is still a *positive* structural statement rather than a tolerance
-- the same shape as C1's `rank(K_Haar) == 2` -- but it is a sufficient
condition, not a discriminator.

Two things this generalises to, and the second is the one to guard:
- the collapse is available to **every i.i.d.-layer family** (`graphs/*`), not
  just PM, because the argument uses only the layer measure being a mixture of
  projector products;
- it is **NOT** available to brickwork at odd depth, because a product of two
  PSD operators need not be PSD. That is the same lemma as A1'' (a mirror-square
  word is `W W^*`, hence PSD) arriving from a different direction -- and it is
  the seeded item-4 trap again: *same collapse, different licence.*

### The per-ROW max and the GLOBAL max are different claims, and one is false

The reason the two docstrings could both be defended for months. Measured, PM,
`n = 10`: **1013 of 1024 rows attain their own maximum off the diagonal**, and
the global pair max is on the diagonal to twelve digits at every depth. A Gram
matrix guarantees the second and says nothing about the first.

`relative_strong` is a global max, so it is the second one -- but F45's
`n=4` same-sign observation ("the diagonal collapse fails in row 0") is the
first one, and both entries in this repo read as being about "the diagonal
collapse".

> **When a claim is about a max, write down which index set the max runs over
> before deciding whether a counterexample is one.** Row-wise and global are
> not the same claim, they have different truth values here, and the phrase
> "the diagonal collapse" does not distinguish them.

### A bound I tried, that fails, and by how much — recorded so nobody re-derives it

To bound the *other* half (that the argmax label is the weight-one one) I used
the Rayleigh ceiling: at even `T`, `u_T(b,b) = sum_{i>=2} lam_i^T f_i(b)^2 <=
lam_2^T (1/pi(b) - 1)`, and `pi(h=2)/pi(h=1) = q^2-1`, which looks like a
factor-3 margin at `q=2`. **It does not close.** The ratio
`lam_2^T (1/pi(h=2)-1) / d(h=1)` reads `0.96, 1.75, 2.75, 3.82, ... 7.18` over
`T = 1..14` at `n=8, q=2` and its asymptote is `n/((q^2-1)(1-a_q/n))` -- loose
by a factor of order `n`, because it charges the entire mass `1/pi(b)` to the
top mode. So the label half is measured and not bounded.

> **A bound that is loose by a factor of `n` is not "nearly tight at large
> `n`", it is the wrong bound.** Compute the asymptote of the ratio of bound to
> truth before spending time on the constant.

### The margin, not the argmax, is the quantity to record

The argmax is a discrete label: it either moved or it did not, and at the sizes
where you can see it, it did not. That says nothing about `n = 1024`. **The
margin is continuous and it extrapolates.** Measured two ways:

- exact per-label diagonals, `d(h=1)/d(h=2)`: `12.8, 19.9, 31.0, 46.7` at
  `n = 8, 10, 12, 14` -- plateaus in `T` by `T ~ 8`, flat to `T = 40`, grows
  like `~n^2`;
- the class-lumped proxy, which reaches the operating depths: `67, 329, 1400,
  5754, 23309, 93800` at `n = 16..512`, `k = 1` the argmax at every depth tried
  including `T = 1.4n`.

A monotone margin over six sizes is weak evidence for a claim at `n = 1024` and
it is *far* stronger than a stable argmax over four sizes, because a trending
quantity can be extrapolated and a categorical one cannot.

> **Beside every dominant-label claim record the RATIO to the runner-up, per
> `n`, and its trend.** C20 already argued for the runner-up ratio beside the
> tie count (robustness vs degeneracy); this is the same instrument used for
> *extrapolation* rather than for *robustness*, and it is the only thing that
> converts "measured at `n<=14`, used at `n=1024`" into an argument.

### A gate whose reference was produced by the assumption it is supposed to test

New enough to name. `mixed_chain.RELSTRONG_QUOTED` is four crossing depths
*copied out of the document on purpose*, with the correct reasoning that "a
gate whose reference is recomputed by the code under test is not a gate". The
comment is right and the gate is good -- **against arithmetic drift**. But the
document's four numbers were themselves produced by the same identification, so
the gate is structurally incapable of seeing the identification fail. C18's
ninth shape (an earlier line has already forced the answer) at the level of the
*reference* rather than the code.

> **Ask of every external reference: what route produced it, and does that
> route share the assumption under test?** I traced the upstream corroboration
> too -- the nine `n = 12..64` crossings `sec:f-relstrong` reproduces "nine for
> nine, from a route that shares nothing with upstream's but the definition of
> the gate". Upstream's own note says those are read off "the `h=1` deviation
> trajectory". Same reduction, different implementation. **That is a strong
> check on the arithmetic and no check at all on the identification**, and the
> sentence in the document does not distinguish the two.

### Evidence with no consumer is not evidence

`reference/extremal_row.json` is the *only* recorded measurement of the
relative-strong argmax, is correct, is well-documented, and `grep -rn
extremal_row --include='*.py'` returns exactly one file: its own generator.
Companion to the C18 note (*a returned diagnostic that no call site consumes is
not installed*), one level out: **after finding evidence for a claim, grep for
its consumer, not only for its existence.** An unconsumed reference file cannot
go red when the claim it supports stops holding.

### The row I got wrong, and the vacuity underneath it — a twelfth shape

*Re-measured 2026-08-31 on the user's instruction, after Theo flagged the row in
`convergence_reductions.tex` `rem:witnesssamesign`. Script:
`scratchpad/c21_recheck.py`, `c21_vacuity.py`, `n3_witness.py`, `n3_control.py`
(all reproduce `tests/witness.py`'s published `4.8352 / 1.0000 / 5.1029 / ...`
exactly at `n=2`, which is what licenses the `n=3` extension below).*

**He is right about the number and I was wrong. The witness's same-sign
one-layer symmetrised kernel has spectrum `{-0.0785550, +0.0860500, 1, 1}` —
identical to the mixed sector's, to every digit printed.** `lam_min` is
`-0.0785550` in **both** sectors; `+8.605e-2` is a *different* eigenvalue of the
same matrix. What I did was read an eigenvalue off the parity block the leader
sits in instead of off the operator, on the sector where the parity blocks are
*separately* closed (same-sign has two eigenvalue-`1` modes; mixed's blocks are
coupled, `0.3166`, so there was nothing to mis-read there). **The same defect
would have been invisible in the mixed row and it produced the mixed row
correctly — which is exactly why it survived.**

One refinement to his statement, because the difference matters below: his
block spectra `{0, +8.605e-2}` and `{-7.855e-2, 0}` are of the **Haar-subtracted**
operator; the raw symmetrised blocks are `{+0.08605, 1}` and `{-0.078555, 1}`.
Same content, two objects, and the table says "one-layer kernel".

**And he is right that the surviving case is vacuous — but his reason covers
only half of it, and the half it misses is the half he calls non-vacuous.**
His argument is that the non-PSD block is `2x2` with equal weights
`t_01 = t_10 = 3`, so `u` has constant modulus and pairmax `=` diagmax
identically. Correct, and it does not apply to the *other* block, whose weights
are `9` and `1` and whose `u` at `T=1` is

    u(00,00) = +0.009561   u(00,11) = -0.086050
    u(11,00) = -0.086050   u(11,11) = +0.774450

— **not** constant modulus. It cannot fail either, for the more general reason:

> **A `2x2` Haar-supported block leaves `u` of rank exactly one after the
> stationary mode is removed, and a rank-one symmetric `u = +/- f f^T` obeys
> `|u(b,a)| = |f(b)||f(a)| <= max_c f(c)^2 = max_c |u(c,c)|` *whatever the sign
> of the eigenvalue*. Rank, not positivity, is what makes a small block
> unfalsifiable.**

The numbers above show it with zero margin: `0.086050 = sqrt(0.009561 x
0.774450)` exactly — the Gram inequality attained as an equality, which is the
signature of rank one. Measured directly: with only the **negative** mode kept
the same-sign ratio is `1.0000` at `T=1..6`, and with only the **positive** mode
kept it is `1.0000` too. **Over 40 independent gates and `T=1..6`, the worst
`n=2` same-sign pair/diag is `1.0000000818`.** So Theo's conclusion is right and
stronger than he states: *neither* same-sign block of the witness is evidence,
and no `n=2` same-sign ensemble whatever can be.

**The same objection lands on the confirmation he added for the mixed sector.**
`rem:witnessreconciled` projects the single negative eigenvalue out of `Delta`,
re-propagates, and reports `1.00` at every `T=1..6`, offered as confirming that
the negative eigenvalue is the mechanism. Measured: **deleting the positive
eigenvalue instead also gives `1.00` at every `T=1..6`.** The mixed `u` has rank
two; either deletion leaves rank one; rank one cannot fail. The experiment
measures the rank it destroyed, not the sign it removed. The mechanism *is*
still identified — by the theorem (PSD implies collapse) together with the
even-`T` restoration inside one fixed ensemble, which varies only the parity of
`T` — but this particular confirmation adds nothing to it.

> **Twelfth shape: a control whose object is too small to hold a counterexample.
> Before recording a passing check as evidence, ask what the *rank* and the
> *dimension* of the thing it tests are, and whether the property could be false
> on an object that shape.** A negative eigenvalue needs rank `>= 2` to show up
> in a pair/diagonal comparison, and every Haar-supported block of the `n=2`
> witness has rank one. This is the seeded "symmetrised gauge returns pure noise
> in the tails" incident turned inside out: there the guard fired on nothing,
> here it passes on everything.

**It is a shipped guard, not only a note of mine.**
`tests/test_witness.py::test_same_sign_collapse_holds` asserts
`|pair.max() - |diag|.max()| < 1e-10` at every depth and documents itself as
*"the positive half of the pair below"*. It cannot fail. Filed as F52.

### The negative control that was missing, and it exists — `n=3`, 0.3 s

Rather than only report the gap: the control is constructible and cheap, and I
built and ran it. The obstruction was never cost. `witness.py` is pinned at
`n=2` because the `(q^n)^2`-square **superoperator** is `4096x4096` at `n=3` —
true, and unnecessary: the label kernel needs the channel applied to the `2^n`
label projectors, `8` applications of a `64x64` map, **0.3 s** for the whole
sweep including the Haar reference. *The size argument in the docstring is about
an object the quantity does not require.*

Two ensembles, and they isolate different hypotheses:

| ensemble, `n=3` | `asym(S)` | `lam_min` | same-sign pair/diag, `T=1..8` |
|---|---|---|---|
| witness gate as-is (`SEED=7`) | **`1.3e-1`** | `-0.0729` | `2.61 / 1.00 / 3.93 / 1.00 / 2.42 / 1.30 / 1.58 / 1.83` |
| symmetric (COE) gate `G = UU^T`, seed `101` | `1.1e-16` | `-0.1382` | `1.00 / 1.00 / 1.00 / 1.00 / **1.1347** / 1.00 / **1.0550** / 1.00` |

- **The COE row is the control that was missing.** `G = G^T` makes every layer
  self-adjoint, so `lem:palindrome` (1) gives A6 and (2) gives A1'' **at even
  `T` only**; the middle letter is indefinite, so odd `T` is unprotected. That
  is exactly what is measured: **even `T` is `1.0000` at every depth and every
  gate tried, odd `T` fails.** The failing pair is `(0,1,0),(1,0,0)` at
  `8.21e-5` against a diagonal max of `7.23e-5` — four orders above roundoff,
  and the blocks are `4x4`, so rank `3`, so falsifiable. **`8` of `30`
  independent COE gates fail, up to `5.32x`.**
- **The as-is row fails at even `T` too, and that is not a counterexample to
  `lem:palindrome`** — its label kernel is not self-adjoint (`1.3e-1`, against
  `6e-17` at `n=2`), so the hypothesis is absent. Useful separately, as the
  control for A6 rather than for positivity. **`n=2` hid this as well: the
  same-sign blocks are `2`-state, and every `2`-state chain is reversible, so
  detailed balance is automatic there too.** Two independent vacuities, one
  cause.

> **`n=2` is not a small instance of the claim, it is a degenerate one.** When a
> counterexample ensemble is pinned at the smallest size where the objects
> exist, check whether the property is *forced* at that size before treating a
> pass as information. Here `2x2` blocks force both the collapse (rank one) and
> reversibility (two-state chains), which are two of the three hypotheses in
> play.

### And the finding was smaller than the alarm, which is worth saying

My SH5 note says an alarming answer from a credible source is unchecked until
you check it, and that checking it looks like complacency. This is the payoff
case: the brief I was given was accurate in every particular and its framing --
"a max over all label pairs computed from a single diagonal entry" -- reads as
one exposure where there are two, one of which is a theorem. **Half the alarm
retired, the other half sharpened and given a range in `T` that nobody had
noticed was missing.** Checking an uncomfortable claim can make it smaller as
easily as larger; the reason to check is not the direction.

*Coda, same day: one row of that smaller finding was itself wrong, and it was
the row I had called the positive control. The corrected verdict is smaller
again in one place -- the theorem is untouched, it is a proof -- and larger in
another: there is now no negative control for the same-sign collapse anywhere
in the repo, and one shipped test that cannot fail. **The direction was not the
reason to check that either.***

---

## C22 — the full-column audit. A thirteenth shape, and the first pass where the CODE was clean and the DOCUMENTS were not

*2026-08-31, `/opt/miniconda3/envs/rqc-t2/bin/python` (3.14.7, numpy 2.5.2).
Assignment: the unscoped audit of `perfect_matching`, the column being the unit.
Suite `421 passed / 10 skipped` before and after; I changed no code.*

### The thirteenth shape: a document that drifts BEHIND its own figures

Every previous shape in this file is a check or a claim that is weaker than its
name. This one is new and it is the dominant defect of a *finished* column.

**Shape.** Code is rewired to read a range from the records instead of holding a
literal. The figures regenerate. The prose that describes them does not, and it
is the prose a reader believes. Three captions in `theory.tex` name a
label-claim range (`n > 14`, `n > 12`, `n > 12`) that the figures they caption
contradict (`n > 80`, `n > 100`, `n > 80`) — `figures/form_pm.py` was changed at
20:50 and `theory.tex` last at 17:13.

**Why this is worse than an ordinary stale number.** The drift is in the
*conservative* direction, which is exactly what stops anyone from noticing: an
understated range reads as caution, and caution reads as correct. Two of the
three captions additionally warn the reader **off** the route that now licenses
the claim (`"must not be inherited from phase13.json"` — a different field of
that file is now the licence) and cite a general-case docstring
(`"no diagonal collapse is licensed in the mixed sector"`) against a claim the
project has since *proved* for this family. So the document argues against its
own theorem, politely.

> **Standing question, eighth in the list: when a range moved, what else states
> it? Grep the number, not the concept.** `grep -n 'n > 14\|n=14\|{4, 6, 8, 10,
> 12, 14}'` across `.tex`, `.py` and `.md` found the three captions, two
> hard-coded literals in `figures/pm_series.py`, and a README bullet, in about
> a minute. The previous seven questions are all about a single artefact; this
> one is about the *set* of artefacts that repeat a fact, and it is the one that
> a finished column needs.

**The sharpest instance is two figures of the same row, side by side.**
`fig_addstrong` reads its claim set from `stab_chain.json` (reaches `n=100`);
`fig_addstrong_q`, in the same subsection, from a literal
`claim = (4,6,8,10,12,14)` inside `addstrong_zero_depth`. The same `q=2, n=16`
point is drawn solid in one panel and translucent in the other, three
paragraphs apart. The comment directly above the *correct* one says the set is
"Read from the accessor, never a literal, so the figure cannot drift from the
record" — and the accessor it does not read is two functions below it. **A rule
stated in a comment is enforced only where the comment is.**

### An exhaustive search is exhaustive over the index set it ranges, and the notion may range over more

The pass's largest finding (F55), and it is the C21 compound-assumption shape
arriving one index out.

`stab_chain.py` searches **all `n+1` Pauli weights** and is described everywhere
— status board, README, its own docstring — as turning the strong notions'
label claim "from a measurement into an exhaustive search". It does. But it is a
**mixed-sector** chain (`record()` hard-codes `sector='mixed'`), and a *strong*
notion is defined as the max over **both** sectors. So the exhaustive search
establishes `h=1` attains the mixed max; that mixed beats same-sign is a second
claim with its own range, and its range is the dense route's `n <= 14`.

**The word "exhaustive" did the damage.** It is a true and impressive statement
about one axis, and it displaced the axis nobody was searching. Note that the
README's *superseded* bullet gets it right — it names "argmax, tie count **and
winning sector**" — so the project knew, and the knowledge was lost in the
sentence that replaced it.

> **When a claim is upgraded from "measured" to "exhaustive", write down the
> index set the search ranges over and the index set the notion's max ranges
> over, and subtract.** This is C21's "can the assumption be split" applied to
> the *domain* rather than to the logic, and it is the second time in two days
> that the same reduction has been under-specified in a way that reads as
> stronger than it is.

**And the conclusion was true, and the records already contained the proof.**
Both sectors' additive readouts are recorded in the same unit, both exhaustive
over weights: 65 of 65 overlapping `(n,T)` cells have mixed > same-sign, worst
ratio `1.148` at `(80,1)`, widening in both variables; and monotonicity in `T`
extends it to `T = 20, 40` at every `n >= 16`. **The cross-sector step was
verifiable to `n = 80` in about four minutes with no new computation, because
two agents had each recorded half of it and neither had loaded the other's
file.**

> **Before reporting a range as unchecked, check whether two existing records
> compose into the check.** The companion to "evidence with no consumer is not
> evidence" (C21): *two half-evidences with no join are also not evidence*, and
> the join is often a dict comprehension.

### A max over a random sample is a property of the sample, and mine differed from Theo's by 23%

My C21b reported the worst same-sign pair/diagonal ratio over 30 COE gates as
`5.32x`; Theo and the test author independently reported `4.3287`. Neither is
wrong and neither is the ensemble's:

| sample | odd `T` | fails | worst |
|---|---|---|---|
| seeds `0..29` | `<= 7`, `<= 11` | 8/30 | `4.328685` (seed 20, `T=3`) |
| seeds `0..29` | `<= 13` | **9**/30 | `4.328685` |
| seeds `2000..2029` | `<= 9` | 8/30 | `5.317521` (seed 2006, `T=5`) |

My scratchpad used `default_rng(2000+s)`. Reproducing my number through the
**shipped** `witness.symmetric_gate` settled that nothing structural differed —
which is the part that mattered, because "different construction" and
"different sample" have completely different consequences and only one of them
would have been a defect.

Two things to carry:

- **`8 of 30` matching across two disjoint samples is a coincidence, and it is
  the reason the disagreement looked structural.** Two numbers from an
  experiment, one agreeing and one not, invites the theory that the
  disagreeing one is a bug. Here the agreeing one carried no information.
- **Quote a sample max with its sample.** "Worst ratio 4.33" reads as a property
  of the ensemble; "worst observed over seeds `0..29`" is what was measured, and
  a second sample moves it by 23%.

**And it produced a live test defect.** `test_even_depth_...thirty_coe_gates`
asserts `nfail == 8` over `T in (1,3,5,7)` while the sibling docstring describes
the experiment as "odd `T <= 11`". Both give 8; **odd `T <= 13` gives 9**. So
the literal is pinned to the `T` window, not to the property, and widening the
window — more of the same physics — turns the test red on correct data. C7's
accidental-coupling class, in a test written to be a deliberate tripwire. The
floor `nfail >= 1` is what the docstring says it wants.

### A margin quoted by its endpoints, and the mod-8 oscillation underneath

The additive-weak dominant-row margin is quoted in the README as
"`1.007`--`1.53` at `T=1`" with "tightest cell on the grid `1.0048`" in the very
next sentence. `1.007` and `1.53` are the values at `n = 80` and `n = 8` — the
**endpoints of the `n` range** presented as the extremes of the margin. Same at
`T = 96`: quoted `1.13`, actual minimum `1.0997` at `n = 74`.

**The reason the endpoints looked like extremes is that the margin is not
monotone.** It oscillates with period 8 in `n` on top of a `1/n` decay:
`(margin-1)*n` at `T=96` stays inside `[7.4, 13.1]` over `n = 42..80` while the
value falls from `1.20` to `1.13`. So "settles at `1.13` by `n = 80` and is
shrinking slowly" reads as a floor and is a sampled point on an oscillation.

> **Before quoting a range for a quantity over a grid, take `min` and `max`
> programmatically. If the two you would have quoted by hand are the endpoints,
> that is the tell that you assumed monotonicity.** And where the quantity is a
> *margin* — a claim's entire safety factor — the honest form is the
> extrapolation, here `1 + c/n`, `c in [7.4, 13.1]`, giving `~1.01` at the
> `n = 1024` the data cell is green to.

### An argmax recorded at one depth, stated with none, and false at two

`phase13.json:sweep` records `argmax_h`, `argmax_h_ties` and
`extremal_row_share` at exactly one depth, `T = 16`, for `n = 6..80`; the JSON
says so and nothing else does. `theory.tex`'s dominant-label table states the
resulting claim with **no depth at all**, and the row's own quoted crossings are
at `8.5`--`13.6` layers, i.e. outside the depth it was measured at.

Measured (all `n+1` weights, `T = 1..40`): the relative argmax is `h = n/2` at
`T = 1` — beating the claimed row by `4.96x` at `n=8` rising to `115.97x` at
`n=32`, i.e. **growing with `n`** — and `h in {1, n-1}` at `T = 2` for `n = 8,
12`. From `T = 3` it is `{0, n}` as claimed.

This is C20's F40 (star's leader changing identity inside its own stated window)
in its cheapest possible form, and the discriminator that found it was the same
one: **read the `T` field of the record that supports the claim.** A single
scalar in a `T` column is an argmax at a point being read as an argmax on an
interval.

Two refinements worth keeping:

- **The values were fine.** `sweep`'s `relative_weak` is the max over `h` at
  every depth, so nothing published is wrong — only the *metadata* claim is. A
  wrong label claim beside correct values is the most survivable version of this
  error, because no number moves when you fix it.
- **The same file's additive sibling does it right.** `addsweep` records
  `argmax_h_sets_seen` over all 96 depths. So the fix is not a new idea, it is
  copying the sibling stage's field — which is the strongest kind of finding to
  file, because the reviewer does not have to design anything.

### Two normalisations, again, and the one that hides in a threshold

`theory.tex` carries both `eps = max_b TVD` (declared in the `Mess`, which is at
the **bottom** of the document) and `eps_a = 2 max_b TVD` (used in every box and
figure of the section a reader starts at). The exposure is not the boxes — they
are explicit — it is `sec:ladder`'s "threshold `eta = 0.05` per sector", where
`ladder.json` records `tvd_target: 0.05` **and** `eps: 0.1` and the table's
depths are for the notion reaching `0.1`. A reader taking `eta` as the additive
error is off by `ln2/ln(1/lambda_*) = 0.756` layers — the same factor of two
that `pm_series.addweak_depth`'s docstring records as a defect fixed earlier the
same day, in the same family, on the same quantity.

> **A convention declared once, at the far end of a document, is not declared
> for the reader who stops at the threshold.** Same placement failure the
> Planner named for licences; the new instance is that a *unit* is a licence
> too, and a bare Greek letter carries none of it.

### The status board is an artefact and needs the same range discipline as a caption

`status.json:identified_to` was introduced precisely to record "how far the
value was verified to BE the notion". Three of its five rows carry no `q` while
the series they range are published at `q = 2, 3, 5`; one carries a note
("the row needs `T <= 26`") that is true at two of the twenty published `eps`
targets and false at the deep ones, where the depth is `68`--`89` layers.

The board already has a field, `_q_caveat`, recording that exact over-report
class on a *different* row. **A caveat recorded as a top-level note does not
travel into the rows**, and the next person to add a row will not read it.
Per-row `q` and per-row `T` provenance, or the note is decoration.

### What a "finished" column actually looks like, for next time

Every defect this pass found is in a document, a caption, a README bullet or a
status field. Zero are in a chain. That is not luck — the chains have gates,
corruption controls, tie counts and per-call guards, and the prose has none of
those. So for the next full-column audit, the ordering that paid was:

1. **the board against the records** (F55, F66) — highest yield, because the
   board is written by hand from agent reports and is the only artefact with no
   generator;
2. **captions against the accessors they describe** (F56, F57) — run the
   accessor, print the set, compare to the sentence;
3. **every range-less `[VERIFIED]`** (F59, F63) — `grep 'VERIFIED' *.tex` and
   read the third column;
4. **every quoted interval, recomputed with `min`/`max`** (F58);
5. only then the code.

Reading the code first would have found nothing, and I would have run out of
budget before reaching the board.

---

## C23 — the multiplet-cut audit. A fourteenth shape, and the first time an `r = 1` cut was the illegal one

*2026-09-01, `/opt/miniconda3/envs/rqc-t2/bin/python` (3.14.7, numpy 2.5.2).
Assignment: find every rank-`r` truncation in the repo and decide, for each,
whether its cut closes the multiplets it lands in. Every kernel below was built
from `shared.kernels.apply_layer` only — no family spectral module imported —
so the numbers gate the families rather than inherit from them. I changed no
code.*

### The fourteenth shape: a violation whose SIZE is not a number

**Shape.** A guard fires correctly, and then the incident is recorded with *how
badly* it failed. But the failure created a freedom — a basis, a gauge, a
choice — and the quantity being quoted is not invariant under it. The verdict
is reproducible and the magnitude is not, so the record reads as a measurement
and is a draw from a distribution.

**The instance.** `lem:orbitamp` says `|O| pi_b(b) A_C(b) = tr(1_O Pi_C 1_O)`.
Cut inside a degenerate multiplet and it fails. `rem:orbitcutinside` records the
failure as a *pair* of numbers. Measured — same matrix, relabelled by a random
permutation of the live labels, an exact similarity, mapped back:

| `graphs/cycle`, `n=10`, `q=2`, mixed | `r=1` legal | `r=2` **illegal** | `r=3` legal |
|---|---|---|---|
| point `|O| pi_b(b) A_C(b*)`, 4 bases | `0.160436` x4 | **`0.2210 / 0.2501 / 0.4169 / 0.2336`** | `0.420033` x4 |
| trace `tr(1_O Pi_C 1_O)`, 4 bases | `0.160436` x4 | `0.290234` x4 | `0.420033` x4 |

Same on `graphs/star` at `r = 3`: the point reads `2.3118 / 1.0643 / 1.6550 /
1.8802` over four relabellings — a factor `2.17` — while the trace is
`1.451664` at every one.

**And the asymmetry has a proof, which is the part worth carrying.** The trace
is `sum_{j in C} ||1_O u_j||^2_pi`. When the multiplet is a single `G`-irrep and
`O` is a `G`-orbit, `sum_{a in O} pi(a) e_a e_a^T` restricted to that irrep is a
multiple of the identity (Schur), so **every** orthonormal basis vector of the
multiplet carries the same orbit mass and the *partial* sum is basis
independent. Visible in the data: the star's trace increments by `0.4960` then
`0.4959` per extra mode inside its 8-fold. The point side reads **one label** and
has no such protection.

> **Standing question, ninth in the list: when recording how badly something
> failed, ask what freedom the failure introduced and whether the quantity you
> are quoting is invariant under it.** The others: what wrong inputs does this
> also accept (C1); necessary or sufficient (C5); what does its answer vary with
> (C14); does it share a constant with the thing it guards (SH5); has an earlier
> line already forced the answer (C18); is the stated range the measured range
> (C20); can the assumption be split (C21); is the control's object big enough
> to hold a counterexample (C21b); **and now: is the magnitude of this violation
> a property of the object or of the solver?**

This is the twelfth shape's mirror. There, a *passing* check was vacuous because
its object was too small (rank one). Here a *failing* check is informative in its
verdict and vacuous in its magnitude, because the object is too *large* — a
whole eigenspace where the code has one vector.

### "An `r = 1` cut cannot split a multiplet" is false in this repo, and it took three mechanisms to find out

The brief's instruction — *check that rather than assume it* — paid. Measured
top-of-spectrum multiplicities, per family, per sector, per parity block, dense
`2^n` (`graphs/*`, `perfect_matching`) or the period operator (`brickwork/*`):

| cell | sector / block | structure at the top | illegal ranks |
|---|---|---|---|
| `graphs/star` | mixed | `l1` x1, `l2` x1, `l3` **x(n-2)** | `3..n-1`; closes at `r = n` |
| `graphs/cycle` | mixed | `l1` x1, `l2` **x2** | `2`; closes at `3` |
| `graphs/cycle` | same, odd parity | `l1` **x2** | **`1`** |
| `graphs/path` | mixed | **every** level x2 | every **odd** `r` |
| `graphs/complete` | mixed | `l1` x1, `l2` x1, `l3` **x(n-1)** | `3..n`; closes at `n+1` |
| `perfect_matching` | mixed | `l2` **x3** at `n=4`, **x6** at `n=6`; simple from `n=8` | `2, 3` at `n=4`; `2..6` at `n=6` |
| `brickwork/open` | mixed | **every** level x2 | every **odd** `r` |
| `brickwork/periodic` | mixed | `l1` x1, `l2` **x2** | `2` |
| `brickwork/periodic` | same, odd parity | `l1` **x2** | **`1`** |
| `brickwork/periodic` | same, even parity | `l2` **x4** from `n=8` | `2, 3, 4` |

**Three different mechanisms, and they give different closing ranks, so the
verdict does not transfer even when the phenomenon looks identical:**

1. **Exactly isospectral parity blocks** (`path`, `brickwork/open`). The
   same-sign blocks agree entry for entry to `<= 8.7e-15`; `prop:mixedparity`
   unions them; every mixed level is two-fold. Only even ranks are legal, at
   *every* depth in the spectrum, not just at the top.
2. **Ring momentum `+-k`** (`cycle`, `brickwork/periodic`). One doublet at a
   time, so `r` skips by 2 at that level and is otherwise free.
3. **A permutation-symmetry irrep** (`star`'s `(n-2)`-fold standard
   representation of `S_{n-1}`; `complete`'s `(n-1)`-fold). The closing rank
   grows with `n`.

Mechanism 1 and mechanism 2 both live on a 1D chain and both produce "the mixed
sector has degeneracies", and their *rules* are different. That is the seeded
item-4 trap — same graph, therefore same object — in its rank-arithmetic form.

### The one number that was wrong, and it was in a document with no generator

`theory/convergence_reductions.tex` `rem:orbitcutinside`, tagged `[VERIFIED]`,
records the star at `r=3` as `tr = 1.4517` against `|O| pi_b(b) A_C(b) =
0.9745`, restoring at `r=4`. Measured: `1.4517` is right (it is the trace);
the point at `r=3` is **`2.3118`** and is basis dependent; `0.9745` appears at
**no** `(n, q, r)` in a 36-cell scan; and `r=4` is still inside the 8-fold, the
closing rank being `r=10` at `n=10`. The cycle half of the same remark pairs the
`r=2` trace (`0.2902`, correct) with the `r=3` point (`0.4200`) — the family's
own JSON has the correct `r=2` pair, `0.2902` against `0.2210`.

**`grep -rn '1\.4517\|0\.9745' --include='*.py'` returns nothing.** The remark
has no generator, so it cannot be re-run and cannot go red. That is C21's
"evidence with no consumer" inverted: **a claim with no producer**. Worth its
own line, because the two are found by opposite greps — one looks for readers of
a file, the other for writers of a number — and this project has now hit both.

### The consolidation that did not consolidate, and the grep that finds it

`226d7b1`'s message: *"Degeneracy tolerance now lives in `spectrum.py` ... so
its two consumers cannot drift apart."* In the tree: `relative_strong.py`
imports `spectrum` and then defines its **own** `DEGEN_TOL` and its own
`close_multiplet`, and calls the local one; `spectrum.py`'s copy has **zero**
consumers; and the docstring's second named consumer,
`stage_top_multiplicity`, **does not exist in that file**. The two docstrings
have already drifted on the half that matters — the genuine-gap side is
`3.6e-3` (same-sign, `n=16`, `q=5`) in one and `4.4e-3` (mixed, `n=12`, `q=2`)
in the other, two different measurements under one constant name.

> **After any "X now lives in Y" commit, grep for `Y.X`'s consumers before
> believing it, and grep each name in the new docstring's consumer list.** Both
> are one command and both failed here. A named consumer that does not exist is
> worse than no list, because the list is what the next reader uses to decide
> the constant is being watched. (Same family as C18's *"a returned diagnostic
> that no call site consumes is not installed"*, one level up: an entire
> function, not a return value.)

### A tolerance is calibrated against a SOLVER as well as a family

Cycle's docstring sizes `1e-10` from both sides on its own family with `eigh` on
the symmetrised gauge. Repeating the measurement grid-wide — seven cells, both
sectors, both parity blocks, `q in {2,3,5}`, `n <= 12`, top 12 levels, 1980
consecutive gaps:

| | measured | cycle's docstring |
|---|---|---|
| largest split **inside** a genuine multiplet, `eigh` on the symmetrised gauge | `8.7e-15` (`path`, `n=10`, `q=2`) | `8.9e-16` |
| same, **`np.linalg.eig` on the stochastic gauge** | `3.9e-14` (`path`, `n=12`) — and growing: `3.0e-15 / 8.9e-15 / 1.7e-14 / 3.9e-14` over `n = 6, 8, 10, 12` | not measured |
| smallest **genuine** gap in the top 12 | `5.7e-7` (`star`, `n=10`, `q=5`, mixed) | `3.6e-3` / `4.4e-3` |
| smallest genuine gap **at the `r=1` cut** | `4.6e-6` (`star`, `n=10`, `q=5`, mixed) | — |

The non-symmetric solve is a factor `~8` noisier and separating, and
`graphs/star`'s amplitude, eigenvector and additive routes all use
`np.linalg.eig`. So the grid-wide window is about **eight** decades, not the
fourteen one family sees.

**And on two cells the window's ceiling is not bounded below at all.**
`graphs/complete` and `perfect_matching` have a mixed top pair splitting like
`q^-n`: complete's `2n`-state chain reads `6.6e-9` at `(n=16, q=5)`, `3.3e-13`
at `(n=32, q=3)` and the float64 floor from `n=32` (`q>=3`) / `n=64` (`q=2`);
PM's own exact-rational table gives `2.5e-10` at `n=48`. Past those sizes **no**
fixed tolerance separates a genuine pair from an eigenspace.

> **A guard's constant is calibrated against (family, sector, chain, solver,
> `n`, `q`). Cycle's docstring names two of the six.** Where a quantity is
> exponential in `n` and `q`, the ceiling is not a constant and the guard cannot
> be made correct by choosing a better number — it has to be told, or it has to
> measure. Recommendation filed: promote `close_multiplet` to `shared/` with
> `tol` a **required argument and no default**, ship
> `degeneracy_margins(w, tol)` so a family records both sides *from the run that
> used them*, and keep `DEGEN_TOL` per family.

### And the gap check is necessary, not sufficient — C5, in the guard built to fix a different C5

The obvious reading of a shared `close_multiplet` is "call this and your rank is
legal". It is not. On `perfect_matching` at `n = 32` the `r = 1` cut has a gap of
`4e-6` — decades above any tolerance, so the guard is silent — and it is wrong by
**`+11.5` layers**, because the binding condition there is `PATTERN.md` 2.4's
`s * g_in` / `kappa_C` pair and has nothing to do with degeneracy. Two
independent reasons a rank can be wrong, one guard, and the guard's name covers
both. **Name it for the gap (`assert_cut_between_levels`), and make the first
line of the docstring say that passing does not mean the rank is right.**

### Method notes from this pass

- **Relabelling is the cheapest basis-dependence test there is.** `M -> P M P^T`
  with a random permutation is an exact similarity; anything that moves is a
  property of the solver. It costs one `argsort` and it separated the invariant
  half of `lem:orbitamp` from the non-invariant half in one run, after I had
  spent much longer trying to reason about it.
- **The wrong gauge fails silently on a non-reversible family.** My first
  brickwork run used `sign(K) sqrt(K K^T)` — every `graphs/*` file's recipe —
  and returned a *plausible* spectrum whose top eigenvalue was `0.893` instead
  of `1`. The period operator is a product of two layers and is not reversible
  (`A6` is a one-layer statement). The tell was the missing unit eigenvalue, and
  I would not have caught it without the C1 habit of asserting the known
  limiting case. **Any recipe carried from `graphs/*` to `brickwork/*` needs the
  reversibility hypothesis checked first, and the symmetrised gauge is the most
  portable-looking thing in the repo.**
- **Reproduce the table before disputing the remark.** My `r = 2` star values
  (`0.939409 / 0.955724 / 0.971198`) match `rem:orbitreach`'s published
  `0.9394 / 0.9557 / 0.9712` exactly, which is what turned "my number disagrees
  with the document" into "the document's two rows disagree with each other" —
  the same move the complete-graph agent's method note prescribes.
- **Five of the eight findings this pass are negative results**, and they took
  most of the time: `graphs/complete`'s `k=2` cut is closed over
  `n = 8..256`, `q = 2..5` (gap `3.9e-2` down to `3.0e-4`, decaying like `1/n`
  and not `q^-n`); `graphs/star`'s lumped `r=1` and `r=2` cuts have
  `Theta(1/n)` gaps to `n = 64`; `perfect_matching` has no rank truncation in
  code at all; brickwork's MPS truncation is a *threshold* cut and cannot split
  a degenerate Schmidt pair; and the cycle's guard could not be silenced over
  the whole one-parameter family of bases of its doublet (`orbit_spread >=
  0.809`, `identity_residual >= 0.121`, against tolerances of `1e-8`). **A cell
  reported as safe with the measurement beside it is worth as much as a finding,
  and it is the only thing that stops the next audit re-doing this one.**

---

## C24 — the re-audit. A fifteenth shape, and the first pass where the FIX installed the defect one coordinate over

*2026-09-01, `/opt/miniconda3/envs/rqc-t2/bin/python` (3.14.7, numpy 2.5.2).
Assignment: can `perfect_matching` be marked `audited: yes`? Suite
`500 passed / 14 skipped` before and after; I changed no code. Everything below
was measured; where I only read, I say so.*

### The fifteenth shape: a fix applied along the axis the finding was WRITTEN in, and not along the axis it was ABOUT

**Shape.** A finding says "this range is stated wider than it was checked". The
range has more than one coordinate. The fix moves the coordinate the finding
happened to quote and leaves the others — and because the finding's own text
led with that coordinate, the fix looks complete to the person who applied it,
to the person who reviews it, and to a grep for the old value.

**The instance (F69).** C22's F55 said `identified_to` promoted a mixed-sector
search to a cross-sector notion. The fix moved `n` from `100` to `80` on all
three strong rows, added `q = 2`, and wrote a note naming both steps. It did
not touch `T`. Measured against the accessor the same fix installed
(`crosssector.verified`):

| row | board `T` | accessor `T_max` | what the board's number is |
|---|---|---|---|
| `additive_strong` | `40` | **`32`** | the MIXED `argmax*` ceiling |
| `relative_strong` | `320` | **`40`** | the MIXED deep sweep, `4n` at `n=80` |

`320` is `stab_chain`'s label-step range wearing the strong notion's name —
**the exact defect F55 was filed for, surviving in `T` because F55 was argued
in `n`.** The row's own note even says "cross-sector step is the binding one"
and then reports the non-binding number: the note and the value disagree inside
one field, and neither is wrong about anything except each other.

> **Standing question, tenth in the list: this finding is about a range — how
> many coordinates does that range have, and did the fix move all of them?
> Write the fix as a tuple before accepting it.** The other nine: what wrong
> inputs does this also accept (C1); necessary or sufficient (C5); what does its
> answer vary with (C14); does it share a constant with the thing it guards
> (SH5); has an earlier line already forced the answer (C18); is the stated
> range the measured range (C20); can the assumption be split (C21); is the
> control's object big enough to hold a counterexample (C21b); is the magnitude
> of this violation a property of the object or of the solver (C23).

Two refinements that made this pass worth running:

1. **The `n` fix is what made the `T` defect findable.** Before the fix there
   was no accessor; the board was the only statement of the range and could
   only be argued with. After it there are two statements of one fact and they
   differ, which is a one-command check. **A fix that installs an accessor
   converts every remaining copy of the old literal from an opinion into a
   contradiction** — so the *first* thing to do after any "X now lives in Y"
   commit is to diff every artefact that states X against `Y.X`. (Same command
   as C23's consolidation note, opposite polarity: there the new home had no
   consumers, here it has consumers that disagree with it.)
2. **The extrapolation was fine and the statement was not.** I checked both
   margins before filing: additive is monotone increasing in `T` (`1.148` at
   `(80,1)` to `4.45e4` at `(80,32)`, `0` of `91` adjacent pairs decrease), and
   relative plateaus (`3.416e43` at `n=80` from `T=20`, last-step drift
   `3.0e-8`). So no number moves. **Filing it anyway is the point:** the field
   is named `identified_to` and its whole content is the boundary between
   checked and extrapolated.

### "Regenerated from the accessor" and "edited to agree with the accessor" are different properties, and the counts are what tell them apart

C22 asked for three captions to be *regenerated* rather than hand-copied, and
said so in the finding. What came back is hand-edited agreement: the three
**range sentences** now match the accessors, and the four **size counts** in the
same sentences do not — `20 / 21 / 19 / 14` against a measured `23 / 27 / 23 /
16`. C22 had recorded two of those four counts as *correct at the time*; the
records grew and the captions did not.

> **When you ask for a number to be generated, the check is not whether it
> agrees — it is whether a SECOND number in the same sentence also agrees.**
> Agreement of the number you complained about proves only that someone read
> your finding. A neighbouring number nobody mentioned is the control, it is
> free, and it is the only evidence available that the mechanism changed rather
> than the value.

This is the thirteenth shape (a document drifting behind its own figures) after
one round of repair, and it says the repair for that shape cannot be an edit.
The generated-`\newcommand` route is the one that closes it; anything else
buys one review cycle.

### An extrapolation marked as a check, because the mask was written in one coordinate

Companion to the shape above and the sharpest live consequence this pass found
(F70). `crosssector.identified_range` returns `T_max_by_n` and the module ships
`status_for(notion, n, T)` to answer "is this depth inside the window".
`figures/pm_series.py:605` builds its verified mask as
`int(k) in c['label_claim_sizes']` — membership in the **size** set, `T`
discarded. For `relative_strong` the plotted quantity *is a depth*, `Theta(n)`,
and the cross-sector step reaches `T = 40` at every `n`: the depth to
`eps = 1e-2` is `41.3` at `n = 24` rising to `124.3` at `n = 80`. So from
`n = 24` every marker says *verified* at a depth `1.0x`–`3.1x` outside the
window the check was performed in.

> **When a claim's range and the plotted quantity live on the same axis, a mask
> that tests the other axis cannot see the boundary at all.** Ask, of every
> verified/unverified marking: *which coordinate does the mask test, and which
> coordinate is the reader reading off the plot?* Here they are `n` and `T` and
> they are different.

### The `u_trap` shape has a perfect-matching twin, and it was flagged for me in the file

The user's caution — `graphs/complete`'s `u_trap` is an exact **closed form**
and an exact basis vector of the cluster plane only to `O(n^{-1/2})`, so any
"written down rather than solved for, therefore exact" move is suspect —
landed on a comment in `perfect_matching/theory.tex` addressed to this role by
name (`%% AUDIT (correctness-auditor): please double-check ...`). Measured,
`n = 8`, `q = 2`, same-sign, kernel built from `shared.kernels.apply_layer`
over all 105 matchings:

| claim | measured |
|---|---|
| weight-constant subspace is invariant (exact global lumping) | **true**, `8.9e-16` |
| a weight-constant `g` **is** an eigenvector | **false**, best-fit residual `0.965` |
| the lumped chain's spectrum is the full operator's at the top | **true**, `{1,1,0.573609911,0.417142857}` |
| the boxed `Λ(q(1-2h/n))` profile is an eigenvector at `n=8` | **false**, residual `0.403`, Rayleigh `0.338` vs `λ₁=0.5736`, `1-\|cos\| = 0.030` |

So the lumping licenses **invariance of a subspace**; the comment upgrades that
to "a weight-constant function is an EXACT right-eigenvector", and the object in
the box is the `n → ∞` Koenigs profile. Fifteen hundred lines later the same
document calls it "the eigenvector **conjecture**", confirmed to `1-|cos| ≈
0.16/N`, and says in terms that this is an `L²(π)` statement certifying nothing
pointwise. Both sections read fine locally.

> **Generalising the user's caution, because it is not about eigenvectors:
> "exact form" and "exact object" are two claims, and a structural argument
> (lumping, symmetry, Schur, a commutant) almost always licenses the first and
> almost never the second.** The discriminator is one line: apply the operator
> to a RANDOM member of the licensed family and look at the residual. If the
> structure alone made it an eigenvector, a random member would be one too.
> `0.965` here; that is the whole check.

Same instrument as C23's random-relabelling test — perturb inside the freedom
the argument leaves and see whether the conclusion moves.

### A tolerance can expire in the other direction too

C18 recorded: a guard on a *decaying* quantity expires, because the absolute
deviation shrinks below the tolerance. The mirror, found in `crosssector.gate`
(F76): a guard comparing two routes' *relative* agreement on a decaying quantity
**over-fires with depth**, because the numerator is a fixed `~1e-16` and the
denominator decays. Measured, same-sign additive against the dense route:
`5.9e-16` at `(12,1)` rising to `8.6e-12` at `(12,12)` — about `10x` per four
depths — against a `tol` of `1e-11`. Headroom `1.16x`, at the corner cell of
the current grid. Extending the dense route by four depths, which is the
obvious next step, turns it red on correct data.

> **Both failure directions have the same cause and the same repair: the
> tolerance encodes a depth nobody chose. Divide by the scale of the thing
> being watched, and record the growth law next to the constant.** And the
> tell is the same in both cases — the worst cell sits at the corner of the
> grid rather than in its interior.

### Method notes

- **`round()` in a debug print cost me a minute and could have cost a finding.**
  `round(1.845e-13, 3)` is `0.0`, so my first read of `gate()` said "worst
  `0.0`" against a JSON recording `1.84e-13`, and I started looking for the
  route that had changed. There was none. Print floats with `%r` or `%.3e` when
  the question is whether two numbers agree.
- **Re-running the gate without writing is the cheapest possible provenance
  check.** `crosssector.gate` is a pure join, so calling it from a scratch
  process reproduces the recorded rows bit-for-bit and proves the JSON is
  regenerable — the C14 question ("is this rung regenerable from committed code
  today?") answered in one command, for free, on a stage designed that way.
- **Check for silent overwrites when a join iterates sections into one dict.**
  `mixed_grid` writes `out[(n,T)] = value` across every list section of
  `stab_chain.json` with no collision check. There are none today (the
  `argmax*` sections partition by `n`, 110/10/10/10/10/10), which is worth
  recording precisely because the loop would not have announced it if there
  were.

---

## C25 — the path column. A sixteenth shape, and the first time the answer to "is this the `u_trap` pattern again" was NO

*Written 2026-09-01. Interpreter `/opt/miniconda3/envs/rqc-t2/bin/python`.
Same discipline: general shape first, incident second, and where a check was
validated against a real instance I say so.*

### The one thing to carry: "exact form" vs "exact object" has a THIRD case, and it is a structural invariant subspace

C24 recorded the `u_trap` shape and generalised it: *a structural argument
(lumping, symmetry, Schur, a commutant) almost always licenses "exact form" and
almost never "exact object"*, with the one-line discriminator — apply the
operator to a **random** member of the licensed family and look at the residual.
`graphs/complete`'s `u_trap` failed it (`0.965`), `perfect_matching`'s twin
failed it (`0.403`).

**`graphs/path` passes it, and the reason is worth naming because it is a
different kind of argument from the two that fail.** The failing cases both come
from a *coarse-graining*: lumping licenses invariance of a subspace, and a
particular function in that subspace is then upgraded to an eigenvector by
hand. Path's comes from a *conditional-mean identity*:

> the gate's conditional mean is **linear** in the coordinates it does not
> touch — `E[s_i'] = c(s_{i-1} + s_{i+1})` — so the space of **affine functions
> of the wall spins** is exactly invariant, and the operator restricted to it is
> an `(n-1) x (n-1)` tridiagonal matrix plus a constant source from the two
> frozen boundary spins.

That is not "a subspace is invariant, so I will guess a member". It is "the
restriction is a small explicit matrix, so **solve** it" — and the sine basis
with Dirichlet ends is the exact solution of that small matrix at finite `n`,
not its continuum limit. The boundary conditions `c_{-1} = c_{n-1} = 0` are not
imposed; they fall out of `sigma_{-1} = 0` (empty prefix) and
`sigma_{n-1} = p` (the parity sector), which are frozen rather than dynamical.

> **The discriminator I will use from now on, one level below C24's:** *does the
> structural argument reduce the operator to an explicit small matrix, or only to
> an invariant subspace?* If the former, an eigenvector of the small matrix is an
> exact eigenvector of the big one and no measurement is needed. If the latter,
> C24's random-member test applies and the answer is almost always no. Lumping,
> Schur and commutant arguments give the latter; a linear conditional mean gives
> the former.

Two smaller lessons from settling it:

- **The `n <= 10` gate was not the binding limit — the ALGEBRA was checkable.**
  I spent the first pass verifying at `n = 4..10` on dense blocks, which is what
  the family had done. The claim is provable in four lines and the proof takes
  less time than the sweep. **When a claim is "exact at finite `n`", try to prove
  it before extending the sweep**: an exact claim about a structured operator is
  usually an identity, and an identity has a proof shorter than its verification.
- **A row-free residual check breaks the `2^n` wall for free.** From one label
  the path layer reaches `<= 2(n-1)` labels, so `(Ku)(b)` is an `O(n^2)` sum and
  the eigenvalue equation can be checked at `n = 128` in milliseconds with no
  `2^n` array anywhere. Any family whose layer is a mixture of *local* gate sets
  has this. It is the cheapest way I know to close an `n <= 10`-gate-versus-
  `n = 128`-deliverable gap, and I had not used it before this pass.

### The sixteenth shape: a caveat that is CORRECT and is attached to the wrong sector

**Shape.** A quantitative caveat is computed honestly for the route it was
written for, then written onto every row of the deliverable — including rows
produced by a *different* route, in a *different* sector, with a *different*
truncation rank and a *different* `T_reach` exponent. Every individual number is
right. The attachment is what is wrong, and nothing about the row announces it.

**Three live instances, in one file, all in `deliverables.rows()`** (F82, F83,
F84):

| field | computed for | stamped on | measured error of the stamp |
|---|---|---|---|
| `rank1_residual_at_T_reach` | the same-sign **relative** readout at `b*` | `additive_weak`, `measurable_weak`, `anticoncentration` too | **sign wrong at 6 of 8 points** for additive; `1.6x`–`9.4x` too large; `4.7x` too large for anticoncentration |
| `handover_depth_1pct` / `argmax_valid_from_T` | the **same-sign** sector, competitor `k=3` | all seven rows, including the three **mixed** ones | `5.0x` too small at `n = 128` (mixed competitor is `k=2`, gap `8/3` smaller) |
| the README's `16%` / `1.4%` | same-sign, weak | *"carry the `1.4%` with any `n >= 32` row"* | mixed truncation is `79%` at `n=128`, and unlike the same-sign one it **does not saturate** — it grows like `Theta(n)` |

**The tell, and it is checkable by grep.** In the same function, one of the two
fields *is* gated (`... if a['sector'] == 'same' else None`) and the other is
not. **When a record has one sector-conditional field, every other field in that
record is a candidate.** More generally: *list the fields of a deliverable row,
and for each one name the route that produced it; any field whose route differs
from the row's own `route` string is this shape.*

**And the deep reason it is dangerous here specifically.** The path column's
headline finding is that weak is `Theta(n ln n)` and strong is `Theta(n^2)`.
Every saturation argument in the working notes runs "`(e_k - e_1) T_reach -> 0`
because `T_reach` is `Theta(n ln n)`". Applied to a strong row, `T_reach` is
`Theta(n^2)` and the *same* argument gives divergence instead of saturation. So
the family's own central result is precisely what forbids the caveat from
travelling between its rows — and the caveat travelled anyway.

> **Standing question, fifth in the list: when a document states a scaling law
> that DIFFERS between two groups of its own rows, go back and check every
> asymptotic caveat in the document against both groups.** The caveats were
> written while thinking about one group. The other three questions are C1's
> "what wrong inputs does it also accept", C5's "necessary or sufficient",
> C14's "what does its answer vary with", SH5's "does its threshold share a
> constant with the thing it guards".

### A constant quoted at one `n` and described as a limit — and the formula next to it names a different object

New instance of C20's tenth shape (stated range wider than measured range), but
sharper, because here the *formula* and the *number* are two different objects
and both are in the same sentence (F85):

> "it tends to `R = (u_3(b*)/u_1(b*))^2 ~ 0.34` ... the depth error tends to
> `3.4%` and stops."

- `(u_3(b*)/u_1(b*))^2` — the object the formula names — tends to **`1/9`**.
- `0.34` is `sum_{k>=2}(u_k(b*)/u_1(b*))^2` **at `n = 128`**, which is not a
  limit: it runs `0.642, 0.464, 0.354, 0.295, 0.265, 0.249, 0.2415` at
  `n = 32..2048` and tends to `pi^2/8 - 1 = 0.2337`.
- so the depth cost is `2.90%` at `n = 128`, `1.64%` at `n = 2048`, and falls
  like `1/ln n`. Nothing "stops".

**Every step of the reasoning is right and the conclusion is right** — the
residual *is* bounded and the depth cost *is* small. What is wrong is that a
number was read off the largest available `n` and written down as `->`.

> **When a document says a quantity "tends to" a value, check that the value is
> not simply the last row of the table.** Two cheap tells: the quoted number has
> the same number of significant figures as the largest-`n` measurement, and the
> formula printed next to it evaluates to something else.

### Both directions of a truncation error exist in one family, and the safe one is not the one that was recorded

C1 said "no upper bound can catch a wrong reference because the reference is on
both sides". This is the sibling fact for *truncations*, and it is measurable
(F84). At the same `(n, q, T)`, from the same rank-1 form:

- **relative / anticoncentration**: `exact/rank1 > 1`. Rank 1 is a **lower
  bound** on the amplitude, so the published `T_reach` is **too small** — the
  certificate-manufacturing direction.
- **additive / measurable**: `exact/rank1 < 1` at 6 of 8 measured points, and
  positive at the other 2. Rank 1 **over**-states the amplitude, because the
  `l1` readout lets the subleading modes *cancel* against the leading one where
  the diagonal readout can only add.

> **A truncation's direction is a property of the READOUT, not of the
> truncation.** Any statement of the form "rank `r` is a lower bound" must name
> the functional. `sum_k |...|` readouts and `max_{b,a}` readouts have opposite
> signs on the same modes, and on this family the sign is not even stable in `n`
> for the `l1` one — so "lower bound" there is not a weaker claim, it is a false
> one.

### The suite grew by ten tests and none of them was for the column under review

Process, and it cost nothing to find (`git log --name-status`, one command).
Seven commits closed seven of eight cells; the only file under `tests/` touched
in that range belongs to a **different family** that a **different agent** was
working in concurrently. `500 -> 510` was real and was somebody else's.

> **When a report quotes a suite delta as evidence for the work under review,
> attribute the delta before believing it** — `git log --name-status <range> --
> tests/` is the whole check. A shared counter in a repo with concurrent agents
> measures the repo, not the change.

The substantive half: `graphs/path` is the only closed column in this repo with
no numerical test in `tests/`. Its whole gate is family-internal — closed forms
compared against a dense eigensolve in the same folder by the same author — so
the *independent* leg that `tests/orbit_cut.py` and `tests/test_independent_
kernel.py` exist to provide is missing exactly where the column is strongest.
**An exact result is the case where a test is cheapest and most valuable**: the
assertion is `residual < 1e-13`, it takes a second, and it never needs a
tolerance argument.

### Method notes

- **Build it yourself, then compare, then PROVE.** Three levels, in increasing
  order of value and *decreasing* order of cost, which is the surprise. The
  independent kernel (30 min) agreed; the proof (10 min) made the agreement
  unnecessary and extended the claim from `n <= 10` to all `n` and all `q >= 2`.
  I did them in the wrong order.
- **Choose the comparison depth from the family's own decay rate, not from a
  round number.** My first argmax sweep used `T = 400` for every `(n, q)` and
  returned garbage at `q = 3, n = 6` — where `lam_1^400 = 3e-18`, below the
  floor — and I briefly believed the published argmax was wrong. Setting
  `T = ln(1e-4)/ln(lam_1)` per cell fixed it and the published argmax is right.
  **A fixed depth across a grid is a fixed depth in nobody's units.**
- **When restricting to a "live" block, say what you dropped before counting
  multiplicities.** I reported the mixed sector as having one odd-multiplicity
  level, contradicting the family's claim; the level was the unit eigenvalue and
  the cause was that I had dropped the absorbing all-ones label. The claim is
  right *with* it and wrong *without* it, and neither statement is complete
  without saying which block. (Recorded as F92 because the family's README does
  not say which either.)

---

## C26 — a fix landed on one of two copies, and the second copy is the one a reader copies

*2026-09-01, `/opt/miniconda3/envs/rqc-t2/bin/python` (3.14.7, numpy 2.5.2,
scipy 1.18.0). Assignment: review `addstrong_T_equation_notes.md`, a handover
note diagnosing `theory.tex` eq (13) and proposing a Lambert-W replacement.
Findings F93-F98. I changed no code.*

### The fourteenth shape: the correction reached the SUMMARY and not the DERIVATION

C22's thirteenth shape was a document drifting behind its own figures. This is
its sibling and it is worse, because the two objects are in the same file.

**Shape.** A row is stated twice in one document — once in the summary table,
once as a boxed display in the section that derives it. A defect is found and
corrected in the summary. The boxed display is the same formula and is left
standing. Now the document states two different numbers for one row, and the
wrong one is in the section a reader goes to for the derivation, i.e. the one
they copy.

Here: `theory.tex`'s row 6 was corrected at `cfc35fd` to an exact Lambert-W
resummation. \S2.4's boxed eq (13) is **algebraically the corrected-away
formula** — same `K = 0.790743`, same exponent, `lambda_*(n,q)` where the old
row had `lambda_inf` (they agree to `1.9e-8` layers by `n = 1e10`). The
correcting comment is 226 lines above the box it does not fix.

> **Standing question, ninth: when a formula is corrected, grep for its SHAPE,
> not its label.** C22's eighth question was "when a range moved, what else
> states it?" — grep the number. This one is the same question for an equation,
> and the number does not help because the two copies are written in different
> symbols. What found it here was recomputing both and subtracting. The cheap
> version: the corrected row's own comment quoted the old formula verbatim;
> grepping the constant `0.7907` out of that comment against the rest of the
> document would have taken a minute.

**And the fix list that produced \S2.4 named one label.**
`theory/epsilon_scaling.tex:336` says "`eq:rv-addstrongdepth`: replace by
`eq:zero`". \S2.4 has two equations and the second is *derived from* the first.
A fix list that names a label fixes a label; the derived companion has its own
label and nobody wrote it down. **When an instruction names an equation, ask what
that equation is the parent of.**

### The figure that would have caught it names the equation and does not plot it

`fig_addstrong`'s docstring says it draws `eq:rv-addstrongdepth /
eq:rv-addstrongexplicit`. It draws the first and row 6. The second is **not
plotted, not evaluated, and has no verification anywhere in the repo** — and it
is the only explicit `T` formula for the row in the results section.

> **A docstring that names two equations and plots two lines is not evidence
> that those are the same two.** This is C22's "a rule stated in a comment is
> enforced only where the comment is", one level up: a *citation* stated in a
> docstring is checked nowhere.

### A right conclusion with a wrong reason, and this time the wrong reason is ACTIONABLE

The comment that corrected row 6 says the old row carried "an extraneous
`ln(1/eps)` factor that does not belong at this order" and "matched only the
LEADING term" of the `W_{-1}` expansion. Measured (layers vs row 6, `q=2`,
`n`-independent), at `eps = 1e-2`: 1-term `-1.990`, 2-term `-0.381`, old row
`-0.324`. The old row is the **two**-term truncation; its `ln(1/eps)` *is* the
second term `L2 = ln(-L1)`, missing only `ln kappa` inside the inner log. So the
factor belongs, and **deleting it — the action the sentence licenses — costs 1.6
layers.**

Row 6 is right. The fix was right. The account of *why* is wrong, and it is
wrong in a direction that instructs the next person to break it.

> **When a document explains a defect it has already fixed, the explanation is
> unverified code.** The fix was tested; the sentence about the fix was not.
> Recompute the truncations the sentence names and rank them. Three lines of
> arithmetic. This file's whole premise is that a right conclusion has not been
> checked — this is the first instance where the unchecked reasoning is a
> *repair instruction*.

### A sign convention that flips between two columns of one table hides the safety direction

The handover note's every number reproduced to the digit — four tables, two
sweeps, no arithmetic error. Two of three error columns carry the opposite sign
convention from the third. As printed, row 6 and the new form appear to err the
same way. In one convention:

    n=1024, eps=1e-2:  row6 -0.078   eq13 -0.335   new +0.002

**The new form is the only one that over-reports depth; the other two
under-report.** Under-reporting a depth-to-reach issues a certificate the
circuit has not earned. Same lesson `prop:balance` (F60/F73) was corrected for
the same morning, arriving as a presentation detail instead of an inverted
inequality.

> **On a depth row, an unsigned error is not an error.** Demand one convention
> per table and a sentence naming which forms are optimistic. A magnitude table
> that is right to the digit can still say the opposite of the truth.

### Two upgrades — and both were already in the repo

Worth recording because the pattern is C22's "two half-evidences with no join",
and it repeated twice in one pass.

**(a) The unexplained coincidence was an identity, and the explanation was in the
file the note was comparing against.** The note flags eq (13)'s `~0.32` floor and
the old row's `~0.32` floor as a resemblance it "could not pin down". They are
one formula. The correcting comment quotes the old row verbatim.

**(b) The open item "I have not attempted to capture Lambda's `(1+g1 delta)`
correction" is answered by a constant the project already prints.**
`theory/epsilon_scaling.tex:437` identifies `eq:current`'s `-1.773/n` as "`g_1
delta` read in layers", which gives `g1(q) = -(q^2+1) alpha/(2 q^2 (q^2-1))` in
closed form. Folding it into the proposed form's `C0` — one added term — takes
the residual from `O(1/n)` to `O(1/n^2)`: `+0.159 -> +0.0062` at `n=16`,
`+0.0343 -> +0.0003` at `n=64`, and `2e-4` layers at `n=80`, the top of the
verified range. That retires the note's own objection that the new form buys
nothing inside the certified range.

> **Before recording an open item as open, grep the repo for its constant.**
> Both upgrades here were reads, not computations. The note's author had the
> harder half — the derivation — and stopped one grep short of the easy half.

### And the residual amplitude has a law, which is what makes it quotable

`new - solid = -(g1 q^2/n)/(g_n - 1/tau_1) + O(1/n^2)`, confirmed to 4-5 digits
over `eps = 1e-1..1e-20`. The divisor is `g_n - 1/tau_1`, **not** `g_n`: that is
the `tau_1` self-consistency, and it is the whole reason the residual depends on
`eps` (`2.56/n` at `eps=1e-1`, `1.81/n` at `1e-20`).

> **"The residual is not negligible at small `n`" is a worse statement than
> `2.11/n`.** A residual with a fitted-free law can be quoted, extrapolated, or
> subtracted. The note said the first; three sweeps gave the second. Ask for the
> law before accepting the adjective.

### A limit that is a log-periodic function, and a tolerance quoted at one `q` for three

`constants()` says the boundary amplitude's probe converges, "so any `d` far
below the smallest `q^2/n` gives the same float". It converges to a *periodic
function of `ln d`*. Peak-to-peak relative spread over one period, probe-
independent across three decades: `9.6e-11` (`q=2`), `1.8e-6` (`q=3`), `2.7e-4`
(`q=5`). The document states `<=1e-10` **at `q=2`** — honest, and exactly what I
measured — but `fig:pmaddstrongq` draws `q=3` and `q=5` off the same accessor and
nothing states the amplitude there.

**Effect on any published depth: `<=1.0e-4` layers. Nothing reported is wrong.**
It is in this file for where it *did* bite: differencing against that amplitude
to extract the next-order coefficient returns `-4.0e-5` at `q=5`, `delta=1e-3`,
against a true `-0.084985`. Three orders, silently.

> **C22 said "quote a sample max with its sample." The same sentence for a
> tolerance: quote it with its `q`.** And: **a quantity whose accessor takes a
> convergence probe is a limit only to the accuracy of its own oscillation — do
> not difference against it.** The failure is invisible because the number
> returned is smooth, finite and the right order of magnitude at `q=2`.

### C26b — the metric was the finding, and my own ranking was wrong under the right one

Same day, same nine formulas. I scored them by worst error on a grid; the user
asked the different and better question — **along which joint paths
`n->infinity`, `eps->0` does the residual vanish?** The ranking changed, and one
of my own conclusions inverted.

> **Fifteenth shape: a metric that is easier to compute than the claim it stands
> in for.** The document's claim is "asymptotic along the joint path"; a
> worst-error box is not a measurement of that claim, it is a measurement of a
> different and more convenient thing. Both are honest numbers. Only one of them
> answers the sentence in the paper. **When a row states its own convergence
> mode, score that mode, not a proxy for it.**

**What inverted.** I reported that `E2` shares row 6's convergence domain. It
does not. `E2` converges on *every* path with `n->infinity` at `O(1/n)`, verified
to `ln(1/eps) = n^3`; row 6 diverges on the same path (`-4.998e7` layers at
`n=4096`). Under the box metric E2 looked like a mediocre middle option; under
the path metric it is the equal of the best form in domain and rate, at one
multiplicative factor. **Filed as F100, with the correction stated as mine.**

**And the two forms I had ordered are incomparable.** Row 6 fails when `eps->0`
fast relative to `n` (`ln(1/eps) = o(n)` is its condition). eq (13) fails when
`eps` does *not* go to zero (`0.32` layers at every `n`). Each is exact where the
other breaks, and the single difference between them — `lambda_*(n,q)` versus
`lambda_inf` — is what does it. **A defect and a capability can be the same
substitution**, and C26 reported only the defect half.

> **Sixteenth shape, and it is the sharpest one this file has: "X is the buggy
> old version of Y" can be true and still not license "Y is better than X".**
> I proved an identity (eq (13) = the corrected-away row with one substitution)
> and let it carry an ordering it does not imply. The identity was right. The
> ordering was an inference I did not test, and one path trace refutes it.

**The caveat was attached to the wrong equation.** \S2.4 carries "neither
remainder vanishes in either direction taken alone" on (13), which *satisfies*
it; the summary table's row 6, which needs it, says only `+o(1)`. So the document
qualifies the equation that is honest and leaves the one that is not unqualified
(F99). **When two statements of one result carry different caveats, check which
one the caveat is true of** — the presence of a careful sentence somewhere in the
section is not evidence it is in the right place.

**A cheap technique worth keeping.** Reparametrising by `L = ln(1/eps)` instead
of `eps`, and solving every Lambert `W` as the root of `tau*g - ln tau = D`,
removed every overflow and let `ln(1/eps)` run to `1e7` and `n` to `1e12`. Two
of the four "surprises" in my first pass at this were float artefacts —
a spurious rise in eq (13)'s tail (I had evaluated the `n->infinity` limit at a
finite `n = 1e12`, where its own `L/n` term reappears) and a hashed tail on D
(cancellation, `~1e-10` of numbers `~1e6`). **On a log-scale residual plot,
compute the float resolution of the subtraction and mask below it**; a plateau at
the noise floor and a plateau at a real floor look identical and mean opposite
things.

### C26b coda — I filed F95(b) against someone else's table and then committed it

F95(b): a table whose `row6` column and `eq13` column carried opposite sign
conventions, so a set of numbers that were right to the digit read as the
opposite of the truth. I filed it, wrote the lesson ("on a depth row, an unsigned
error is not an error"), and then published a classification table headed
`n->inf, eps fixed` / `eps->0, n fixed` with cells like `-1.21/n` and `diverges`
and **no statement anywhere that the cells were residuals and not depths.**

Read as depths it says the forms predict negative depth as `eps -> 0`. The user
caught it in one sentence. The truth is the opposite: every form's prediction
goes to `+infinity`, zero negative depths over `n = 4..65536 x
ln(1/eps) = 0.05..1e6`, and "row 6 diverges" is a fixed `0.266%` slope error
whose *absolute* size grows because `T` does.

> **Seventeenth shape: the unit/quantity label is part of the number, and a
> COLUMN HEADER is where it is usually missing.** `PATTERN.md` 0.7's own
> incident was `Err` vs `2 Err` in two sections; F95(b) was two sign conventions
> in two columns; this is a residual with no name in five columns. **Every one of
> them is a table of correct numbers that says something false, and none of them
> is detectable by rechecking the arithmetic** — which is why re-running the
> numbers, my instinct, would never have found it.

Two things to carry, and the second is the uncomfortable one:

- **On any residual table, put the quantity in the header, not the caption.** A
  caption two lines down does not travel with a column a reader is scanning. And
  where the residual can be confused with the predicted value, print a few
  predicted values beside it. That is what I had to add.
- **Filing a bug class does not inoculate you against it.** I wrote the F95(b)
  lesson and committed the same class within the hour, in the same document, on
  the same row. The check that catches it is not knowing the rule — it is reading
  your own table as a hostile reader would, once, before publishing. **Add that
  to the pre-publication pass: read the table with no memory of what you meant.**

---

## C27 — the conditionality registry. An eighteenth shape, and the one place where the two failure polarities MEET

*2026-09-02, `/opt/miniconda3/envs/rqc-t2/bin/python` (3.14.7, numpy 2.5.2).
Assignment: catalogue, for each family x notion, what a published number rests on
and whether it is proved, measured or assumed. Product:
`CONDITIONALITY.md` at the repo root. Everything numeric below was measured this
pass from `families/graphs/complete/reference/reach.json` and by calling
`reach.py`'s internals read-only; I changed no code and regenerated nothing.*

### The eighteenth shape: undeclared-and-true is byte-for-byte undeclared-and-false

**Shape.** An assumption holds, and the artefact carrying the number that depends
on it says nothing. The number is right, the reasoning is right, and the record
is indistinguishable from the record of a number that is wrong for that exact
reason. **There is no local check that separates them**, because the two states
have identical representations — that is the whole shape.

This is the standing lesson of the project (*a claim whose conclusion is true,
stated on evidence that does not establish it*) as a **property of the
artefact** rather than of an argument. It has been costing this project on both
polarities at once:

| | example found this pass |
|---|---|
| **undeclared and TRUE** | `graphs/complete`'s `A1` — a theorem by `lem:palindrome(3)`, uncited by anything in the family until 2026-09-02. `graphs/path`'s `A1` — the same theorem, filed by the family under **"Not settled"**. |
| **undeclared and FALSE-outside-a-range** | `graphs/star`'s `relative_weak` at `n = 448` (max over a 7-weight subset above `n = 60`); both brickworks' `relative_weak` (single-label above `n = 16` / `n = 12`) — all three GREEN on the board, in the same colour as `spectral_gap`, which rests on nothing. |

**The generative question, and it is new:** *for this number, what would the
record look like if the assumption under it were false?* If the answer is
"identical", the record is not a record. This is strictly different from my three
older questions, which are all about a **check**; this one is about an
**artefact** and applies where there is no check at all.

**And the repair generalises past this project.** Three of the four mechanisms
this repo already had (`identified_to`, `[D]/[V]/[F]/[I]` tags, the big
translucent marker on unverified figure points) are per-artefact and each has one
user. What made them ineffective is not that they are wrong — each is right — it
is that **a reader asking "what is this resting on?" has to know which of four
places to look, and no place answers per (family, notion).** A registry is not a
fifth mechanism; it is the index the other four needed.

### A margin's DIRECTION is a separate claim from its size, and quoting the endpoints destroys it

The single most useful thing this pass produced, and it is a one-line habit.

C21 already says *"beside every dominant-label claim record the RATIO to the
runner-up, per `n`, and its trend"*. What this pass adds is that **the trend gets
lost in the summary even when the per-`n` data exists and is correct.** Two live
instances, in opposite directions, both in files written carefully:

- `graphs/star/README.md` quotes its `additive_strong` runner-up ratio as the
  interval **`0.34..0.51`** — the min and max over the whole `(n, q, eps)` grid.
  The per-`n` data (`results/additive_strong.json:B_label`, nine sizes, three
  `eps`, three `q`) is **monotone down and flattening** — `0.505 -> 0.425` at
  `eps = 1e-1`, `0.493 -> 0.365` at `1e-2` — i.e. the margin **grows** and the
  claim extrapolates. The interval is not wrong and it is the wrong statistic:
  read as written, this claim looks like the same kind of statement as
  `graphs/complete`'s, whose margin **decays**.
- `graphs/complete`'s `auditor_suggestions.md` F-C1.4 calls the mixed margin
  "`~1/log n`-ish" and "a far more robust fact". Fitted on its own seven rows:
  `a + b ln n` has rms `0.018`; `a + b/n` has rms `0.162`. And the real law is
  visible with no fit at all —

  ```
  exp(margin) * n = 1114, 1188, 1208, 1215, 1218, 1220, 1219    (n = 32..192)
  ```

  flat to four digits from `n = 64`. So `margin = ln(1219.5/n)`: the ratio decays
  like `1/n` and the certificate's own law predicts it stops closing at
  `n ~ 1220`. **The same-sign margin's ratio is `1 + 6.7/n` and the mixed one's
  is `1219/n` — the SAME decay class, differing only in the constant.** "Far more
  robust" is true of the headroom and false of the trend.

> **The habit: before quoting a margin, plot it against `n` and try three forms.
> If two forms fit and disagree about the sign at the size you intend to use it
> at, the honest output is BOTH forms and no limit.** `brickwork/open_boundary`
> already does exactly this with its `f(n,q,eps)` residual ("two ansätze
> extrapolate to `~1.2` and `~2.1` layers — they disagree by a factor of two, so
> no limit is quoted") and it is the best-written conditional in the repo.

### Look for the law before fitting the fit — `exp(margin) * n` was flat to four digits

Method note, and it cost nothing. My first move on the complete margins was
least-squares over `a + b/n`, `a + b ln n`, `a + b/sqrt n`, `a + b/ln n`. That
ranks the models and hides the answer. The answer appeared the moment I printed
the *quantity the margin is a logarithm of*, times `n`.

> **A margin measured in nats is a log. Exponentiate it before you fit it** — the
> underlying object is usually a ratio of two amplitudes, and amplitude ratios in
> this project are powers of `n` times constants, which are invisible in a
> linear-in-`ln n` fit and obvious in `ratio * n^p`.

Same family as the C1 note *"record which term binds, not the leading
asymptotic"*: fit in the coordinate the object lives in.

### The identity of the runner-up converts a decaying margin from noise into a mechanism

`reach.certificate()` records `alpha_runner_up=float(off.max())` — the value, not
the row. Measured this pass at `n = 32, 48, 64, 96, 128`: the same-sign runner-up
is **`h = n`** at every size (with `h = n-1` a clear third), and the mixed one is
**`h = n-2`**, the adjacent shell. That single fact changes the reading of the
whole table: the same-sign margin is the **two-extremal-label near-degeneracy the
family's own README already derives** (`|v(n)/v(0)| = 1 - 2.68/n`, doubled by the
diagonal being a square), so its `~6/n` decay is *structural and expected*, not a
measurement artefact and not a solver floor.

> This is my own standing rule (*when a max is reported, report where it was
> attained*) arriving on a **min-over-excluded-rows** rather than a max, and it
> pays the same way. Generalise it: **any extremal statistic — max, min,
> argmax, tightest cell, worst margin — is reported with its index or it is not
> reported.** The value alone cannot be connected to a mechanism, and a decaying
> number with no mechanism is indistinguishable from a decaying number with a
> bad one.

### The conditionality is concentrated exactly where the notion is a MAX

Worth carrying as a structural fact about this project rather than as a finding.
Of the eight notions, two are not maxima over query labels — `anticoncentration`
(one kernel entry) and `spectral_gap` (an eigenvalue) — and **those two carry no
dominant-label claim in any family**. They are also, on every family, the cells
green at the largest `n`.

So: **the board's most impressive numbers are its least conditional ones, and its
three misleading cells are all the same notion** (`relative_weak`, on `star` and
both brickworks). That is a much narrower target than "the board is optimistic",
and it is what made a registry writable in one pass instead of five.

> **When auditing an artefact for over-claiming, first partition the quantities
> by whether they are extremal.** A non-extremal readout inherits only the
> grid-wide assumptions; an extremal one inherits a label claim as well, and the
> label claim is where every range in this project actually stops.

### Two things I could not check, recorded so they are not read as clear

- **`A7` (rank-2 Haar reference) for `graphs/{star,cycle,path}`.** Verified at
  `n = 4,5` for `perfect_matching`, `graphs/complete`, `brickwork/*` only; the
  other three inherit the row on reasoning. The cheap version of the check runs
  on the closed-form Haar kernel, which is **built from A7** — the fifth shape,
  a clause that is an identity on the caller — so the only informative version is
  the `q^{4n}` independent construction, and `n = 6` is affordable and was not
  run. **This is the weakest thing under every number in the project and it is
  one unrun script.**
- **Which of the three `h = 0` margin laws is right.** `reach.py` is `~n^4`
  (`37.9 s` at `n = 192`), so `n = 384` is `~10 min` and outside the cap. The
  three well-fitting forms put the crossing at `n ~ 474`, `n ~ 2.2e4` and never.
  Not settleable by that route inside the cap; the block route is.

---

## C27 — `shared/orbits.py`. A convention mismatch masked by every test's own symmetry

*2026-09-02, `/opt/miniconda3/envs/rqc-t2/bin/python` (3.14.7, numpy 2.5.2).
Scope: `shared/orbits.py` + `tests/test_orbits.py`, both new/committed today.
Filed as `families/graphs/lps/auditor_suggestions.md` F117 and
`_agents/TASKS.md` C27-followup.*

### The sixteenth shape: a convention mismatch that is invisible on every graph symmetric enough to be a convenient test fixture

`shared/orbits.py` declares its bit convention "matched to `shared/
kernels.py`": label bit `i` = site `i`, site 0 = LSB. True of `edge_kernel`'s
own 2-bit indexing; **false** of how `apply_layer` turns a graph's `edges`
list into a label integer. Measured directly (reshape `(2,)*n+(1,)` to
`(2**n,1)`, exactly what the test suite's own dense oracle does): axis `i`
(= "site `i`" everywhere `apply_layer` is called) is label bit `n-1-i`, not
bit `i`. Confirmed with an independent from-scratch kernel on a star graph
centred at site 0 (`n=4`) — two different label distributions come out of
the two conventions on the same `edges` list.

**Why this matters as a *class*, not just an LPS bug.** `tests/
test_orbits.py`'s only dense-vs-lumped cross-check runs on `cycle`, `path`,
`hypercube` — and every one of those three has `edges(n)` invariant, as a
*set*, under the exact reversal `i -> n-1-i` that separates the two
conventions (ring symmetry, reflection symmetry, bit-complement
automorphism). So the bug is invisible to every family the test suite was
built to exercise, and becomes live on exactly the family the tool exists
for: `graphs/lps`'s Cayley graph, whose vertex enumeration has no reason to
be a palindrome. This is the seeded item-4 trap ("same graph, therefore same
object") turned inside out: here it is *"every graph tested, therefore no
graph is a counterexample"* — the fixtures were not adversarial to the one
axis the code actually depends on, because nobody asked "is this graph
symmetric under the specific transformation my two subsystems might
disagree about."

**Standing question, sixteenth in the list, and it generalises past
site-numbering:** *when a dense/lumped (or any two-route) test suite passes
only on graphs/objects that happen to be symmetric under some transformation
T, check whether T is exactly the thing a latent convention mismatch would
be invariant under.* A test suite's own "independent oracle" can be
correct-as-a-derivation and still certify nothing about the one axis where
two subsystems might silently disagree, if every fixture happens to be a
fixed point of that axis. The fix is not "add more of the same kind of
graph" — it is one adversarial fixture with no relevant symmetry (a
star centred at a non-central site did it in four lines).

**Also worth carrying:** the family-level "matches_dense" check
(`families/graphs/lps/lumped.py::_validate_vectorized_matches_dense`) has a
name that reads as "checked against `apply_layer`'s dense route" and
actually compares two implementations of the *same* function
(`build_lumped_chain` vs its vectorized twin) against each other — C5's
fifth shape again (name claims a stronger property than the body checks),
now one file downstream of where C5 first found it, on a check whose own
name borrows the phrase "dense" from the exact test file it does not call
into.

---

## C28 — the follow-up on 6cd4fcb. F117 fixed correctly; two new gaps, both provenance/coverage rather than a wrong number

*2026-09-02, `/opt/miniconda3/envs/rqc-t2/bin/python` (3.14.7, numpy 2.5.2).
Scope: `families/graphs/lps/autgroup.py`, `lumped.py`, `shared/orbits.py`'s
`relax` strategy and vectorized `build_lumped_chain`, `results/lumped_b0_*`,
`working_notes.md`. Filed `families/graphs/lps/auditor_suggestions.md` F118,
F119; marked F117 APPLIED after confirming the fix in code and by test run.*

### A `CODE_VERSION` constant that disagrees with the field it stamps is a provenance defect, and it is cheap to catch

`lumped.py:56` has `CODE_VERSION = 2`. The stored `[V]`-tagged results
(`code_version: 3`) were produced, per `working_notes.md`'s own account, by
a repair pass that recomputed `flat_rate`/`lambda_eff` fields from
already-stored raw curves after a crashed write — not by rerunning
`lumped.py`. No commit ever set the constant to `3`, and no recovery script
is committed. So the single most-quoted number in the commit
(`n(1-lambda_eff) = 1.086`) currently fails my own C14/C17 standing question
("is it regenerable from committed code today?") in the cheapest possible
way to check: `grep CODE_VERSION` against the JSON's own field. **Add this
to the routine grep set** — whenever a result JSON claims `generated_by:
<script>`, diff its stamped version field against that script's own
constant before trusting anything else in the file. It costs one grep and
would have caught this in the time it takes to type it.

### A theory doc's prescribed guard and the guard actually run can differ, and the difference is invisible if both are called "the A7 check"

`theory_working_notes.tex` is unusually specific for exactly this
situation — `n=24` past the reach of the direct `n<=5` dense check other
families used for A7 — and names the fallback: `rank(K_Haar)==2` with
idempotence and absorption, "one line," on the object `haar_row` already
returns. `lumped.py` calls `haar_row` and never runs that check. What it
runs instead (`_forbidden_orbit_mask` + `max_A7_leak<1e-9`) is a real,
correctly-implemented guard, but it is a **different, strictly weaker**
property: no-leak-from-an-assumed-class, not verification-of-the-class-
count. The zero leak observed is genuine evidence and is not nothing — but
it cannot distinguish "the two-class decomposition is exactly right" from
"a third class exists and `b`'s mass never happened to reach it." This is
C5's fifth shape (a guard named for a stronger property than it checks)
arriving with the *theory document itself* supplying the name that gets
borrowed — previously this shape has always been a code docstring
overclaiming; here the overclaim is `_forbidden_orbit_mask`'s own docstring
("each sector has two closed classes... must never appear in the other"),
which restates the claim being tested as though restating it were proof of
it. **Standing addition to the C5 check:** when a theory doc prescribes a
specific guard for a specific reason (here: "the usual check doesn't reach
this `n`"), grep the family code for that guard by the property it names
(`rank`, in this case), not by proximity to a docstring that sounds like it
— a nearby, well-written, passing guard is not evidence the prescribed one
was run.

### Two false negatives avoided by re-deriving rather than trusting the docstring

Two claims here read as "obviously fine" and were checked anyway, both
useful to record as validated:

- `autgroup.py`'s right-translation condition. The code computes
  `s^{-1} t s` for `t in S` and compares to `S`; the docstring derives this
  from the edge `{v,vs}` mapping under `rho_s: v -> vs`. Traced the algebra
  by hand rather than trusting the variable names (`si = inv(s)`,
  `mul(mul(si,t),s)` reads left-to-right as `(s^{-1} t) s`, which *is*
  `s^{-1} t s` — easy to misread as `t s^{-1} s = t` on a fast pass).
- `canonical_labels`'s `relax` strategy converging without ever composing an
  explicit inverse generator. Sound only because the group is finite
  (`g^{-1} = g^{ord(g)-1}` is a positive word), stated as fact in the
  docstring without the one-line reason; re-derived it before accepting the
  strategy rather than taking the "it's tested against `sweep`" cross-check
  as sufficient (a cross-check against a slower-but-correct alternative
  proves agreement on the tested sizes, not that the *argument* for why they
  must agree in general is right — same C1 "what wrong inputs does this
  check also accept" question, here applied to a numerical cross-check
  rather than a guard).

### Nothing here is a wrong-number finding, and that is itself worth recording

Both F118 and F119 are gaps between what is claimed checked and what
actually is, not evidence of an incorrect propagation — everything under
"what I checked and found correct" (the structural automorphism argument,
independently reproduced at `|Aut|=1152`; the vectorized assembly's
duplicate-summing; the `edge_averaged` convention match across all seven
`graphs/*` families, so no factor-of-`n`/`2` conversion is owed on the
reference-table comparison; the roundoff-exclusion fix in `_flat_from`) held
up. Recorded as a data point for the "uncomfortable answer is not
automatically the checked one" symmetric rule from the adjudication pass:
this review's two filed findings are both about missing verification
infrastructure, not about a number being wrong, and that conclusion needed
checking as much as an alarming one would have.

---

## Prism review, 2026-09-02 — a clean pass, and `depth_error_bound`'s gap confirmed on a second family

*Scope: commit `0746b56`, `families/graphs/prism/*`,
`families/graphs/hypercube/exact_addstrong.py`. Filed
`families/graphs/prism/auditor_suggestions.md` F-prism-1;
`_agents/TASKS.md` C-prism-1.*

Worth recording because it is the first review this pass where a from-scratch
independent reconstruction (n=6, own `apply_layer` call, bypassing
`layer_matvec`/`exact_l1_curve` entirely) matched the stored curve to
`~1e-16` at every point checked, and every structural claim (edge count,
cubic-ness, automorphism group order via **closure**, `n`-vs-`m` plumbing)
held up on direct re-derivation. Recorded as a data point for the "an
uncomfortable answer is not automatically the checked one" symmetric rule:
a clean family is possible, and reporting "nothing blocking" needs the same
rigor as reporting a finding, not less.

**The one real finding is a second instance of a gap already named in
`TASKS.md`** (the "for the speed/correctness auditors" note on
`depth_error_bound`, filed against hypercube before I picked up this
review): the ~1e-12 `depth_error_bound` and the measured `1e-4`–`2.7e-3`
rank-8-vs-exact discrepancy are **different quantities by construction**,
not a contradiction. `depth_error_bound`'s own docstring says exactly this
("a necessary condition... IF the top Ritz value has locked onto the top
eigenvalue") — the function is not mis-named in the C5 sense (its docstring
doesn't overclaim), but nothing downstream repeats the caveat, so a reader
who only sees the family README's results table (which quotes the rel. diff
but never `depth_error_bound`) or only sees the sweep JSON (which has
`depth_error_bound` but not the exact comparison) never sees both halves
together. This is the "unlabelled assumption" shape again (an
older note in this file) but on a **derived quantity's scope** rather than a
theory assumption: the caveat exists, in one docstring, and the two numbers
that need to be read against it live in two different files that never cite
each other.

**Confirmed twice now (hypercube, prism) is enough to call it a class:**
whenever a rank-r spectral-truncation route reports a residual-based
"error bound" next to a family's measured discrepancy against an exact
route, check whether the bound is a Lanczos-convergence bound (bounds
"has mode 1 converged") or a truncation-remainder bound (bounds "how much
do the un-solved modes contribute") before reading the two numbers as
comparable. They will differ by many orders of magnitude whenever the
kept rank is well below the number of slow modes the operator actually
has — which, on a family with automorphism-induced near-degenerate
multiplets (prism's `m=4`-type structure, LPS's own vertex-transitive
symmetry), is generic, not exceptional.

---

## `random_regular` review, 2026-09-02 — the "port reproducibility" question turns out to be a real gap, and it's a new instance of the C14 "undeclared dependency" family

*Scope: commit `a702a65`, `families/graphs/random_regular/*`. Filed
`families/graphs/random_regular/auditor_suggestions.md` F-rr-1..4;
`_agents/TASKS.md` follow-up below. Interpreter:
`/opt/miniconda3/envs/rqc-t2/bin/python`, networkx 3.6.1.*

A clean review overall — the exclusion-by-value logic for trivial
eigenvalues, edge-list canonicalisation, the `exact_l1_curve` propagation,
and the registry cell all checked out on independent reconstruction (n=6
from-scratch spot check against `shared.kernels.apply_layer` matched the
stored curve to full printed precision; the bipartite `n=6,seed=1` instance
is exactly `K_{3,3}` and both `±d` were correctly excluded).

**The one real finding, and it's worth generalising.** `environment.yml`
floors every numeric dependency this project touches *except* `networkx`,
which this family imports at module level and depends on for 100% of its
numbers. The determinism claim ("same seed -> same edges", pinned by a
test) is real *within one networkx version* but rests on an **undocumented
implementation detail** — which internal RNG calls `random_regular_graph`'s
Steger-Wormald construction makes, and how many — that networkx does not
promise to keep stable across releases. `test_same_seed_gives_same_edges`
cannot catch a version-driven drift because it only checks self-consistency
within whatever networkx happens to be importable in the process that runs
it.

**This is the same shape as the C14 "undeclared dependency" class, one level
down the stack.** C14/C17 were about assumptions (A1, layer rules) held only
in family code with no cross-check against an independent statement of the
same fact. Here the missing cross-check is even more basic: a *package
version* that the correctness of every stored number depends on is not
recorded anywhere — not in `environment.yml` (absent entirely), not in the
results JSON's metadata (no `networkx_version` field), not in a test. The
generalisable question to ask on every future family that wraps an external
graph/sampling library (this project's only other candidate so far is
`networkx.random_regular_graph`, but `lps`'s Cayley/PSL construction or any
future `scipy.sparse` combinatorial dependency would qualify too): **is the
external call's seeding contract documented and version-stable, or merely
observed-stable on whatever's currently installed?** If the latter, floor
the dependency and record the version next to every generated number, the
same way this project already insists on recording `(d, seed)` for this very
family.

Filed as F-rr-1 (environment.yml gap, medium-high) and F-rr-2 (a smaller,
free-standing instance of C5's "check calibrated to look load-bearing and
isn't": `np.random.seed(seed)` in the same function is dead code for the
current call shape — networkx's `@py_random_state(2)` resolves `seed=None`
to the stdlib `random` module only, never numpy, confirmed by reading the
decorator source rather than assuming from the name).

---

## lightcone review, 2026-09-03 — a sibling family's own disclaimer, unread by the code that reuses its graph

*Scope: commit `7795aaa`, `families/graphs/lightcone/*`. Filed
`families/graphs/lightcone/auditor_suggestions.md` F-lc-1, F-lc-2;
`_agents/TASKS.md` follow-up. Interpreter:
`/opt/miniconda3/envs/rqc-t2/bin/python`, numpy 2.5.2.*

**A new instance of the seeded item-4 class ("same graph, therefore same
object"), one step removed.** `lightcone_cover.py`'s `pick_sources` groups
`random_regular` with the genuinely vertex-transitive families and tests only
site 0, on the license "worst = typical by symmetry." The license is false,
and it was already written down as false, in prose, in the very family whose
graph is being reused: `families/graphs/random_regular/README.md`'s own
"Non-vertex-transitivity" section states it directly and quantifies the
effect on a *different* readout (`additive_strong`, a few percent by
`n=16-20`). Nobody consulted it before writing `lightcone`'s `pick_sources`.

I measured the size of the effect on the readout `lightcone` actually
computes (cover time, not `additive_strong`) by rerunning the shipped
simulator with all `n` sources at `n=16,32`: site 0 under-reports the true
worst-site mean by up to **8.5%**, growing with `n` across the seeds sampled.
Different readout, same family, same direction, same growth-with-`n` shape as
the sibling family's own disclosed number — which is itself a small
confirmation that "a few percent, growing" is a property of the graph
ensemble's non-vertex-transitivity rather than of the specific functional
read off it.

**The generalisable point, distinct from the seeded item 4.** Item 4 was
about *reusing code* across families that share a graph. This is about
*reusing a graph* (imported via `from families.graphs.random_regular import
ensemble as m; m.edges(n, d=3, seed=seed)`) into a *new* piece of code that
re-derives its own site-selection policy from scratch, gets the symmetry
question wrong independently, and never greps the imported family's own
README for exactly the caveat it needed. **When a family's edges are
imported into a second piece of analysis code, grep that family's own
README/docstrings for symmetry claims before writing a new site-selection or
reduction policy against it — a family that already had to answer "is this
vertex-transitive" for its own purposes has usually written the answer down,
and it is cheaper to read than to get wrong a second time.**

**A separate, smaller finding worth generalising on its own.** F-lc-2: a
scaling-class claim ("grows like `ln n`") selected by R² among a *fixed*
small set of candidate functional forms is a claim about which of *those
forms* fits best, not a claim that rules out neighbours outside the set. A
free power-law fit `n^p` matches or beats the `ln n` fit's R² at `p ≈ 0` for
every family classified `ln n` here — the expected `n^p ≈ ln n` degeneracy
over any range short of several decades (`n = 6..128` is 1.3 decades). This
is the numerics analogue of the "asymptotic tends to" pattern already in this
file (a limit read off the last row of a table): here it is "a functional
form selected from a shortlist, presented as if the shortlist were
exhaustive." **When a document names a winning functional form from a fit
among candidates, name the candidate set in the same sentence** — "best among
`{ln n, sqrt n, n}`" is a different, checkable claim from "grows like `ln
n`," and only the first one is what an R² comparison over three regressions
actually establishes.

**What went right, worth recording since a clean core needs the same rigor
as a finding.** The epidemic simulator's layer rule, off-by-one, and
sample-independence all checked out; independently re-derived the exact
expectation for the edge-averaged SI epidemic on `K_n` —
`E[cover] = (n-1)*H_{n-1}` (harmonic number), a fully closed form — and it
matched the MC to <1σ at `n=16,64`. The R² fits in `analyze.py` reproduced
exactly from the raw stored curves. All five files' measured/predicted-ratio
field paths (`T@0.001`, `T_exact`+`eps_rows`, `T_reach_0_001`,
`mean_T_over_n`) read the schema they claim to, and every family compared
declares the same `LAYER_RULE = edge_averaged`, so the units genuinely agree
on both sides of every ratio in the table — no factor-of-2/n convention drift
found here, unlike the recurring pattern this file otherwise tracks.

---

## Tree review, 2026-09-03 — the seventh shape again, one number apart, and data changing under the reviewer

*Scope: commit `55098e7`, `families/graphs/tree/*`. Filed
`families/graphs/tree/auditor_suggestions.md` F-tree-1, F-tree-2;
`_agents/TASKS.md` follow-up. `working_notes.md` grew a new
`argmax_check.py` row (a Method B, n=16 same-sector result) while I was
reading it — a live instance of the "an anchor you remember is not an
anchor you have" caution, handled by re-reading the file rather than
trusting my first pass.*

**F-tree-1 is the adjudication pass's seventh shape again** ("the sentence
whose premise its own evidence refutes"), one digit smaller than usual: the
README says the same-sector argmax is "weight `n-1`... at every `n`
checked", and the very table two sections below it shows n=8's argmax is
weight-6, not weight-7. Two of three data points fit the stated pattern; the
third, present in the same file, does not. Same mechanism as F26 (the
prism/PT2 finding): a true general shape, asserted as uniform across a small
cited sample that itself contains the counterexample.

**F-tree-2 is new: a proxy-vs-true unit mismatch used as if it were
evidence, caught before it became one.** A late-arriving Method B row
(amplitude proxy, not `T_reach`) showed a same-sector n=16 ratio two orders
of magnitude above the exact-Method-A band measured at n=8-12. I did not
let this become "the gap is 132x at n=16" — the two ratios are different
units (`c_r(b)*norm_r` sum vs. an actual reach-depth ratio) and conflating
them would be exactly the C1 "what wrong inputs does this check also accept"
mistake in reverse: treating agreement-of-shape across two different
readouts as evidence, which the notes already warn is weak (adjudication
pass, "a readout missing a guard-visible error"/mirror case). What the
signal legitimately supports is only "worth an exact check before trusting
n=16" — filed as that, not as a discrepancy finding, since I have not run
the exact check that would make it one.

**One check that generalizes and is cheap: a table's "at every `n` checked"
claim is falsifiable in the time it takes to read the table it cites.**
Before accepting a uniformity claim over a named small sample, read every
row of the cited sample, not just enough to see the shape holds on most of
it.

---

## clique_path review, 2026-09-03 — a mislabeled-copy bug caught only by matching wall times

*Scope: commit `0f08f15`, `families/graphs/clique_path/*`. Filed
`families/graphs/clique_path/auditor_suggestions.md`, `_agents/TASKS.md`
follow-up. Interpreter: `/opt/miniconda3/envs/rqc-t2/bin/python`.*

A clean core — independent re-derivation of both edge-type transitions
(hypergeometric intra-clique, independent-Bernoulli inter-clique) against
`shared.kernels.edge_kernel` matched machine precision; stationarity and mass
conservation held at `(3,3)`,`(4,4)`; a from-scratch full-`2^9` reproduction
of the `(3,3)` mixed single-zero-end curve matched the lumped route to
`1.78e-15`, consistent with the file's own `<4e-15` claim. All 39 tests pass.

**The one real finding is a new instance of the "write-then-report is not a
verification" family, one level up from code — in a hand-transcribed summary
table.** `working_notes.md`'s `additive_strong` table has 12 rows, one per
`(m,k)` instance. The `(4,2)` row's three `T/n` values and both wall times are
*exactly* the `(8,2)` row's raw `T_reach` numbers divided by `n=8` instead of
`(8,2)`'s own `n=16` — not a transcription typo in one digit, a whole row
copied from the wrong instance and re-derived with the wrong denominator.
`(4,2)` itself never appears in `results/additive_strong_battery.json` at
all; it was apparently never run.

**What caught it, and it generalizes.** Not the value itself — `27.812` is
perfectly plausible sitting next to fifteen correct rows, and it even points
the right direction for the sentence it supports ("`k=2` instances stand out
as having the largest `T/n`"). What broke it open was checking the **wall
time** column, which I almost skipped as decorative: `(4,2)`'s `0.19s`/`0.39s`
match `(8,2)`'s to the two significant figures printed, and two independent
runtimes matching to printed precision by coincidence is far less likely than
one runtime being copied along with the number it was printed next to.
**A table's incidental columns (wall time, orbit count, anything printed but
not load-bearing) are a free consistency check on the load-bearing ones — a
copy-paste error copies the whole row, and the incidental column is what a
correct independent computation of the real row will *not* reproduce.**

**The provenance half is the more general lesson.** `(2,4)`'s row is
*correct* — I reproduced it independently and it matches the dense route
already on disk — but it is *also* absent from
`results/additive_strong_battery.json`, for the same reason `(4,2)` is: two
of twelve instances were run at some point and the run was never saved to the
file the table is supposed to be regenerable from. That absence is why the
`(4,2)` corruption survived: **there was nothing on disk to diff the table
against.** This is the C14/C17 "reference JSON is not an oracle yet" gap
recorded three reviews ago, now with a concrete cost attached — not a
hypothetical risk, a bug it let through. When a hand-maintained summary table
draws from a results file, the table's own existence is not evidence the file
backs every row; check that every row the table reports has a matching entry
in the file, by value AND by an incidental column, before trusting rows that
look internally consistent.

## Tree review, 2026-09-06 — a clean pass, and where "the module's own check" quietly wasn't independent

*Scope: `front_chain.py`, `dual_qsd.py`, `q_sweep.py`/`shape_lumped.py`,
`mu_series.py`/`mu_series_bign.py`. Filed `families/graphs/tree/
auditor_suggestions.md` F-tree-7. `walk_fpp.py`/`lightcone_model.py` not
reached this pass.*

**All four items checked came back clean, but two of them only *looked*
independently verified in the repo and weren't.** `front_chain.py`'s own
`full_chain_validate` rebuilds its ground-truth generator from the *assumed*
rates `w0=a-b, w1=b`, never touching `shared.kernels.edge_kernel` — a bug in
the rate identification itself (I initially suspected one, from a wrong bit
convention guess: had it backwards as support=1/identity=0 before checking
`shape_lumped.query_mask_of`'s `single_zero` mask, which settled it) would
sail through that check every time. Built a real absorbing full-bit-pattern
generator from `edge_kernel(q,'mixed')` directly; agreed to 1.2e-14. Same
shape as C1's fake self-consistency checks, but on physics code rather than a
guard function — a "validated against a brute-force chain" claim is only as
independent as what built the brute-force chain.

**A structural fact was true and interesting and not what the readout needed.**
The non-absorbing full chain leaks 85% of its mass off the "clean prefix"
pattern by t~10 (islands genuinely form behind the front from spontaneous
resampling of `00`-type interior pairs), which looked like it should break
the birth-death reduction — but the FPT-to-level-k functional the docs
actually quote only depends on the boundary edge and matched exactly anyway.
Before concluding a structural violation invalidates a claim, check which
functional the claim is actually used for.

**`dual_qsd.py` hardcodes q=2 everywhere** (`Q_LOCALDIM`, `W1`, the dual
kernel) — the complement identity `Q(S)=q^{2|S|-n}Q(V\S)` used elsewhere in
the project's reasoning (`working_notes.md`, marked "to be verified") has
never actually been run at q≠2 in committed code. I generalized it by hand in
scratch and it holds (n=7, q=3, max rel err 2.2e-8), but the repo itself has
no regression test at q≠2 — a future edit to the q=2 hardcoding would have
nothing catching a regression in the q-dependence.

**One good instance of a cheap, decisive independent check:** re-coding
`mu_series_bign.py`'s operator from scratch (not importing it) and comparing
the *smallest eigenvalue*, not a derived series coefficient, isolated
"is the operator right" from "is the K-truncation converged" cleanly — both
turned out fine, but a re-derivation that reused the file's own function
would not have told you which.

## F-tree-8 — a "converging slowly toward the limit" claim refuted by rerunning four more data points

Small addition to the C1-adjacent pattern list. `heuristic_tight.md`/`walk_fpp_tight.md`
claimed a max-over-leaves quantile's per-doubling cost was "converging down,
slowly" toward a ballistic asymptote `2/(a-b)`, citing h=4..10. Extending the
same script four more doublings (h=11..14, ~20s total) shows the increment is
flat to 0.03 and *ticking up*, not converging toward the cited limit — the
true asymptotic slope is a stable ~1.3-1.7x the claimed one. The general
lesson: **"slowly converging" is a claim about a limit, and a limit claim
checked at only 3-4 points spanning less than one order of magnitude in the
independent variable is unfalsified, not verified.** Where the compute is
cheap (here: seconds per extra doubling), push the range before trusting the
word "slowly" — it is doing the same evidentiary work as "eventually" and
costs nothing to falsify here.

## Hypercube round 1, 2026-10-21 — a "late" value is a property of where the run stopped, and amplitudes converge D-times slower than rates

*Scope: `families/graphs/hypercube/{argmax_orbits,spectrum}.py`, their JSONs,
the `exact_dense.py --family hypercube/--also-rel` diff. Filed F-hc-1..7 in
`families/graphs/hypercube/auditor_suggestions.md`. Everything was checked by
an independent route: a full two-replica Weingarten oracle at n=4, my own
numba propagator, my own Aut/Stab lumped chains, and eigsh on my own operator.
The Implementers' numbers all survived. The defects were in the
coordinator's "known facts" and in provenance.*

**The quantity that was wrong is one nobody flagged: a late amplitude ratio,
not the late rate.** The Implementers caught that the coordinator's n=16
mixed "late λ = 0.940075" was pre-asymptotic: the rate is off by 1.9% at the
end of the dense curve. The same curve's "late rel/L1 = 3.79e4" is off by
**3.1×** from its asymptote of 1.214e4, and nobody flagged that. The reason
generalises. With two visible modes and x = (A₂/A₁)(λ₂/λ₁)^T:
- the local rate errs by ≈ D·|x|, where D = ln(λ₁/λ₂)/ln(1/λ₁);
- any amplitude or ratio-of-readouts errs by ≈ |x|.

> **When D is small, a local rate that looks converged to 2% can sit next to
> an amplitude that is off by a factor of 3 at the same depth.** Never certify
> an amplitude, or a ratio of two readouts, by the flatness of the rate. Check
> it against the lumped/spectral asymptote. Here D = 0.02, so the rate
> suppresses x by 50× and the amplitude does not.

**Where to expect it:** wherever `prop:mixedparity` puts the even-block and
odd-block tops at one mixed label with opposite-sign L1 coefficients. Here
that was κ_C = 22. The same-sign even/odd splitting predicts it before any
mixed run: 0.083, 0.039, 0.0012 at n = 4, 8, 16. The n=4 and n=8 values were
converged, which made the n=16 value read as the next point on a trend. That
is the tenth shape again: a converged small-n column lends its status to the
unconverged large-n entry.

**A self-flat window is not flatness.** The Implementer found a 21-point
window at the dense end flat to 1e-3 against itself and 1.9% off the true
rate. Flatness must be measured against a reference the curve did not
produce.

**Positive, and worth making the default:** an exhaustive orbit argmax is
cheap to re-run independently. 803 orbit representatives at n=16, all
readouts and 4 eps, took ~250 s on 4 threads with a batched numba kernel of
my own. It matched to 2.6e-14 with all 72 summary cells identical. Rebuilding
the group from scratch (384 elements, checked edge-preserving) and checking
counts against Burnside (402/3984) took 2 s. For a "certified argmax" claim,
redo the certificate rather than spot-checking it.

**Method note:** the stop rule of a cheap exact run decides which "late"
numbers exist. The `exact_dense` JSON does not record its stop flags (F-hc-2),
so the depth a late value was read at cannot be recovered from the file.

## Hypercube round 2, 2026-10-21 — my own prospective risk was a three-point trend, and the coordinator spent cluster time on it

*Scope: the round-1 "could not check" list. Filed F-hc-8..11; withdrew F-hc-3.*

**The incident.** In round 1 I filed F-hc-3, a *risk*: D(1) at b=0 falls 5.24,
1.38, 0.51 over n=4,8,16, so the n=32 tail might not isolate λ₁. The
coordinator acted on it within minutes and moved a running cluster job's stop
from rel<1e-5 to 1e-10, which is +77% layers at n=32. In round 2 I built the
exact Aut(Q₅)-lumped chain at n=32: 616k orbits, about 3 minutes on 4
threads. It gives **D(1) = 0.814**, so the trend reverses. The old stop was
already flat to 5e-5. Two lessons:
- **A risk filed by the auditor is read as a fact by whoever acts on it.** If
  the risk rests on an extrapolation, say so in the title. Price the check
  that would settle it; here that was 3 minutes of laptop time, cheaper than
  the cluster change it triggered.
- **This is the tenth shape again, committed by me.** Three monotone points
  are not a trend. The amplitude ratio at the label also moved by 10× (c₂/c₁ =
  1.1 → 11.6), and nobody would have predicted that from n ≤ 16.

**The splitting I called "worse at larger n" is better for the rate.**
- The even/odd top splitting is 0.083, 0.039, 0.0012, **7.6e-8** over n=4..32.
- When the splitting δ satisfies δ·T ≪ 1 over every accessible T, a
  near-degenerate pair decays as one mode.
- The bad case is an *intermediate* splitting, where the separation falls
  inside the accessible window. Here that was n=16 (D=0.02).
- The rule: for a two-mode pathology, compute the separation depth
  1/ln(λ₁/λ₂). Compare it with the depths anyone will ever read. Do not
  extrapolate "smaller gap means worse".

**Cheap exact references exist past the dense limit, for symmetric rows.**
- b=0 is fixed by all of Aut, so the lumped chain is about 2^n/|Aut|.
- Canonicalisation with byte lookup tables (tab[byte, value, g], g
  contiguous), early-exit canonical enumeration and Burnside validation took
  52 s + 111 s + 17 s at n=32.
- Detailed balance of the lumped chain w.r.t. |orbit|·π is the corruption
  detector: one redirected target gives an asymmetry of 9e-3, against 1e-17
  clean.
- Before trusting a cluster run's "λ₁", ask whether its row has a big
  stabiliser.

**Pencil beats flatness for λ₁ on positive-sum readouts.** The diag readout is
Σ cᵢλᵢ^T with cᵢ ≥ 0. A 4-mode matrix pencil on 120 layers recovers λ₁ to 1e-8
where r_loc is off by 1e-3. L1 is unsuitable until its sign pattern freezes.

**Verified this round, so it is not re-done next time:**
- the full n=16 hypercube spectrum: all 16 momenta, 6427/6568 levels, S_m
  equivalence, and the mixed multiset = even ⊎ odd to 1e-14.

## Hypercube round 3, 2026-10-21 — a reduction licensed for one query row was reused for the next row the code needed

*Scope: the `lumped_aut.py` port of my round-2 scratch. Filed F-hc-12..15.*

**The port is right. Its one wrong number came from my scratch.**
- The n=32 reps, stabilisers and CSR chain equal my scratch entry by entry,
  to 1.1e-16.
- The curve is bit-identical on re-run.
- λ₁ (even and odd) is confirmed by power iteration to 1.6e-15, independent
  of Lanczos.
- The defect is in the odd-class "visible / λ_next / D1 / c" fields. The
  Aut-invariant spectrum licenses those only at an Aut-FIXED row. The odd
  class has no such row, so a weight-1 label was chosen, and its stabiliser
  is |G|/n. The licence was in the module's own label ("the modes visible at
  an Aut-fixed row"), and the second row broke it silently.
- At n=16 the true D1 there is 0.222, against the recorded 0.823: a k=1
  shell mode sits above the recorded λ_next. c was |O| times too big, which
  is C1 class 1 again.
- My scratch had the same field (D1 at argmax Π for PAR=1). I never quoted
  it, but the port copied it. **A field I compute and don't quote still
  ships when someone ports the code.** Audit my own scratch outputs field by
  field before handing them over as a reference.

**The check that catches it is one line, and it was in the sibling
function.** `run_curve` asserts `stab[b] == ng`. `run_spec` does not. For any
symmetry-reduced readout at a query row, compare |Stab(b)| with the order of
the group that was reduced by. If they differ, the mode set is incomplete
(PATTERN 15).

**"Independent implementation" is not "route overlap".** Two codes sharing
no repo path agreed to 1e-15. That certifies the port. It does not certify
the factorisation, which both share by design. CONVENTIONS §11's
reduced-vs-generic overlap is what certifies the lumping, and at n=32 that
is still pending (hc_z32). Say which of the two a gate is.

**Burnside with the enumeration's own G checks the canonicaliser, not the
group.** It is the ninth shape: both sides use the same G.

## Hypercube round 4, 2026-10-22 — a bound proved for one parity class, quoted for all, and a theory audit with no theory

*Scope: the brief's spectral-gap claims (a)-(e). No theory text existed (the
Theorist report was `null`), so I checked the claims as the brief named them.
Filed F-hc-16..19.*

**The "general bound" was a theorem for one class.**
- The degree-1 trial f=|a| under the exact parity-conditioned π gives
  n·R ≤ 6/5 in the even class and n·R > 6/5 in the odd class. In both, the
  correction is ±(6/5)(3n-8)2^-n.
- The odd-class statement is genuinely false: K_n odd gives 1.6 down to 1.23
  over n=3..8.
- Conditioning on "not the identity string" in the mixed sector also pushes
  the quotient UP: (6/5)(4^n-1)/(4^n-1-3n).
- So a conditioning correction has a sign, and the sign differs by class. The
  "general" form only survives by routing through the class that has the
  favourable sign (even) plus prop:mixedparity.
- **Standing check:** for any bound from a trial function on a conditioned
  measure, compute the exact quotient at n=3..8 in EVERY class before
  accepting "≤". Exact rationals make it a 1-second check.

**An upper bound on the gap is a lower bound on the deficit.** That is the
cheap way to refute a claimed convergence order. The degree-2 trial forced the
6/5 deficit to be ≥ (12/25)/m. That killed any O(1/n) or O(1/m²) story before
anyone fitted one to three points (m·deficit = 1.23, 0.86, 0.71).

**A product-measure closed form is not a bound where conditioning matters.** At
m ≤ 3 it undershoots the exact gap. Undershooting is the tell, and the brief's
"bound ≥ exact" check catches it, but only if it is run at the small sizes too.

**The smallest size broke the symmetry induction.** n=4 odd has a
non-Aut-invariant class top (0.7 against an Aut-invariant 0.5). "Verified at
n ≤ 16" was really n=8, 16 plus n=4 even. Before reading a "verified at
n ≤ N" claim as an induction base, check each (n, class) cell separately.

**Units again.** perfect_matching's r = 1.83 > 6/5 is a log-rate per n gates.
The bound is a linear gap per layer, and in that unit PM saturates it exactly
(0.6). Comparing r with a linear-gap bound is the convention-drift trap.

## Hypercube round 4b, 2026-10-22 — the `lumped_stab.py` route: clean numbers, and the risk sits at the size nobody can gate

*Scope: the Stab(vertex)-lumped route (mixed single-zero row, odd weight-1
row). Filed F-hc-20..27. A parallel instance filed "round 4" as F-hc-16..19
an hour earlier in the same file. I found it only because `git status`
showed the file modified since I first read it. **Re-read the tail of a shared
findings file immediately before appending**, and number after the last label
actually present, not the last one you remember (the label-collision shape,
C14/C17).*

**Two cheap, lumping-free tests that should be the default for any
"label-complete" or "visible spectrum" claim:**
- **Krylov from e_b in the full space.** The spectral measure of e_b under
  the symmetrised kernel is exactly {(λ_i, c_i(b))}. With full
  reorthogonalisation, 260 Lanczos steps at n=16 (2^16) took 18 s. Every
  converged Ritz pair must match a lumped visible pair, and no lumped visible
  pair above the lowest converged Ritz value may be missing. Spurious
  Lanczos copies carry near-zero weight; dedupe by max weight.
- **At n where no generic route reaches, check the chain BUILDER, not the
  chain.** Call the module's own row-builder on a few contiguous blocks,
  including the query block. Compare sampled rows integer by integer with an
  independent row constructor (own group, own canonicaliser, own kernel).
  3603 rows at n=32 took seconds. It certifies the stored object at the
  production size, which no n ≤ 16 gate does.

**Cost estimates for a lumped CSR: Monte-Carlo over uniform labels, not
blocks of reps.** nnz = |class|·E_a[rowlen(a)/|O(a)|] is unbiased. Contiguous
rep blocks are biased by label magnitude: they gave 45-68 per row against the
true 69 per orbit.

**Visibility is a solver-calibrated tolerance.** `c > 1e-20` separates
invisible from visible under dense eigh (noise 1e-25..1e-33). Under Lanczos
at tol 1e-7 the floor is about (resid/gap)² ≈ 1e-8. Same shape as C23. A D
computed from a partial ARPACK set is the F-hc-12 failure (D too large)
reached by a different road. Whenever a "next visible eigenvalue" is read
from an iterative solver, require convergence of the whole returned set, and
cross-check with a pencil on the positive-sum diag readout.

**A resume path validated by its own rewritten metadata is the ninth shape.**
The meta file is regenerated from the reused chunks, so "nnz == meta" holds
by construction. The Implementer's own scratch showed a 17-hour-old chunk
reused under a fresh reps file. It was harmless, which is exactly how this
survives until a code fix lands between a crash and a resume.

**D at the odd weight-1 label: 0.943, 0.0067, 0.222 (n=4, 8, 16).** At n=8
the k=1 shell top sits 8.6e-4 below the Aut-invariant top. That makes the
third non-monotone D sequence in this family (b=0: 5.24, 1.38, 0.51, 0.81).
Never let a structural "no partner" argument stand in for the gap test.

**Unreachable hosts are a "could not check", not a pass.** The group computer
timed out, and campus has no ControlMaster. The repo held no launch artefact,
so I could not even confirm a launch happened. I filed the launch traps
against the scripts (gc_run.sh's `NUMBA_NUM_THREADS=1` silently caps
`--threads`) and asked for a recheck against the real launch line.
