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

**Direction, which is the part that was missing:** dropping `m(C) >= 1` always
**under**-reports the TVD, because it divides each `|P[C] - Pi[C]|` by `m(C)`.
That is a proof, not an observation, and it has a consequence: **no upper-bound
assertion can ever catch this class.** In particular the chi-squared bridge
cannot, though §2.8 of the reductions doc claims it does — verified at `n = 4`,
true TVD `1.1866e-1` against multiplicity-dropped `6.9218e-2`, assertion passing
at every depth. Under-reporting is also the dangerous direction: it manufactures
design certificates.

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
