# Manager — carryover notes

*Append-only. Working record of how running this team actually goes, including
where I've gone wrong.*

## Relaying findings by paraphrase introduces errors. Twice now.

**Incident 1.** I told Theo the near-degenerate pair was "independently
confirmed" by a line in `fastchains.py`. It wasn't independent and it wasn't a
confirmation — it was a float64 measurement at the sizes that code runs, and the
quantity's exact value sits at the measuring tool's own noise floor. He was
mid-document with the framing I gave him.

**Incident 2.** I relayed Adam's F2 to Theo as "the guard you wrote for trap 12
doesn't guard what it says it guards." F2 says no such thing: the guard fires
correctly (0.768 against 1.000, at every depth). What is wrong is a *different*
sentence, in a different section, over-advertising a χ² assertion. Theo:
**"Had I taken the summary as given I'd have gone looking for a defect in a
guard that works."**

**The shape.** Both times I compressed a finding to move fast, and the
compression is where the error entered. Speed was the right instinct — an agent
mid-document needs to know now — but paraphrase is the wrong vehicle for it.

**Practice, from here:**
- **Quote the finding, or point at the filed text.** `auditor_suggestions.md`
  has an entry per finding; a pointer plus a verbatim sentence costs no more
  than a paraphrase and cannot drift.
- **Name the source and its status.** "Adam filed F2, which I have not verified"
  is honest and lets the recipient weight it. "Adam found X" asserts X.
- **When relaying a criticism to the person criticised, be especially literal.**
  That is the case where a paraphrase does most damage: it sends someone
  hunting in the wrong place, and a defect that isn't there is expensive to not
  find.

**Incident 3, smaller but same family.** Relaying F3 to Anna I added
"including, presumably, `assert_reversible` — the one you added." That was my
speculation, not Adam's finding, and it was wrong: `assert_reversible` takes
`(q, sector, parity)` and checks detailed balance on the **one-edge** kernel, so
it never sees a layer at all. Anna's correction is worse than my guess — *no
oracle existed at the layer level*. Speculation attached to a relayed finding
inherits the finding's authority. Don't attach it.

Both agents caught my errors themselves. That is the system working — but it
worked by costing them time, and neither error was hard to avoid.

## What has actually caught errors on this project

Ranked by yield, for scoping future work:
1. **A fresh reader on an existing document.** The retraction, the stale grid
   sentence, the A6 label collision, F2's real target — all found by someone
   re-reading, not by someone computing.
2. **Independent reconstruction.** Adam rebuilding the kernel from scratch
   confirmed one lemma and caught F3, which every existing oracle passes.
3. **Authors auditing their own new work when prompted.** Theo transferred F1 to
   his own `lem:revexp` unprompted, and found his toy chain had "verified its own
   hypothesis" — a product of two-state chains has Gaussian `u_1` by
   construction, so the check could not have failed.

Note what is *not* on this list: running the tests. They pass throughout.


## Fact-checking a procedural document: sweep the shared phases too

The Planner's fact-checker found a wrong instruction ("restrict to parity blocks
in the mixed sector, which has none") in a notion's own section. The Planner then
found **the same instruction in the shared phase list**, which the fact-check had
not flagged — and that instance is the more dangerous one:

> "§2.4 is explicitly a per-sector step, and the one measured cluster in this
> project is in the *mixed* sector — so §2.4 is the step most likely to actually
> be run in the sector where the same-sign recipe silently returns
> `lambda_2 = 1`."

**Instruction for any future fact-check pass: for every instruction found wrong
in a section, sweep the shared/common phases for the same instruction.** A
document with a spine and per-case departures will carry a defect in both, and
the spine copy is executed more often.


## Why a fresh reader beats a better-informed one

The Planner, on why his fact-checker found things he had not, having written the
document and read the sources more than it had:

> "That is what an inherited number does: it arrives with authority attached and
> never gets tested against the text around it. … the fact-checker's real value
> was not knowing the sources better than me — it was **reading the document as
> a stranger, with nothing invested in any sentence.**"

The instance: a figure sat eleven lines below an inequality that refutes it and
one section above a rule that also refutes it. He had the refutation on the same
screen and did not hold the number against it.

This is now the top entry in "what has actually caught errors here", and it is
cheap: **a reader with no stake in the text, told to check it against its
sources, finds things the author cannot.** Spawn one against any document that
has been written over a long session. Do not spawn the author to re-read their
own work and expect the same yield.

## Every failure branch presupposed the step ran

The Implementer found Phase 0 had no branch for its prerequisite not existing.
The Planner then read **every** `If it fails:` branch in the document:

> "all of them diagnose a *wrong answer*, and every one presupposes the step ran
> and returned something. So there was nothing to patch in Phase 0 — the branch
> was missing from all of them."

A whole category of failure was absent from a document specifically written to
have a failure branch at every step. Worth remembering as an audit move: ask
what *kind* of failure the branches cover, not whether branches exist.

## The Planner caught himself reaching for the tidier claim

On two unreconciled regime conditions that would have been clean to merge:
nobody has checked whether they are the same condition, so he stated both, said
they are unreconciled, told the reader to take the conjunction meanwhile, and
named the cheap way to settle it. He flagged that this was the same pull he had
recorded against himself earlier, and that he noticed it this time.

The cost is real and he named it: the conjunction may be over-conservative. But
it is wrong in the safe direction and cheap to correct once measured.


## Two agents converged on one principle, independently, within the hour

The Implementer, having gated Phase 0 first try, corrupted the input on purpose
to see the gate fire:

> "A gate never shown to fail is worth what no gate is worth."

The Auditor, finding that a guard he had himself proposed could not fire because
both its clauses are identities on the route that calls it:

> "A guard that has never been seen to fire is not evidence; construct the
> failure and watch it fire, or mark it unvalidated in the same commit that adds
> it."

Same principle, reached from opposite directions — one from a gate that passed,
one from a guard that could not fail. Neither had seen the other's work. When
two agents working different problems land on the same rule, it is worth
promoting to a convention rather than leaving in two notes files, which is why
it is now in `CONVENTIONS.md`.

The Auditor's version is the more operational: **the same commit that adds a
guard either demonstrates it firing or marks it unvalidated.**


## Author discomfort is not reader discomfort

The Planner proposed merging four cross-cutting sections, then declined his own
proposal after looking properly. Two things worth keeping.

**The question was wrong.** They were never four locations of one kind. Two are
content and divide on a real seam: one collects failures where *the number comes
out wrong*, the other failures where *a right number is used wrongly* — and the
second set is exactly the set **no `If it fails:` branch can catch, because in
every one of them the step succeeded.** The other two are a lookup table and an
index. The reader's problem was never "four places to search"; it was not
knowing which to open, which is a map problem, and a map fixed it.

**Why he proposed it anyway:**

> "I had just *made* §0.8 and was feeling the cost of it. But that cost was mine
> — deciding where things go — and the reader's cost is different — knowing
> where to look. **I generalised from author discomfort to reader discomfort,
> and they aren't the same discomfort.**"

Worth watching for in myself: the urge to restructure usually arrives right
after doing the work of placing something, and it is about the placing, not the
reading.

**And the concrete argument that settled it**, which I would not have thought
of: §0.6's items are cited **by number**, and no longer only inside the
document — `dense.py`'s docstring, `working_notes.md` and `reference/phase0.json`
all cite them, all committed. A renumber would silently invalidate references in
committed code while an Implementer works against the text. *A restructure whose
cost lands on someone else's committed work, to fix something a table solves, is
not a trade worth making.*

Cross-document citation by number is a real constraint that arrives silently.
Worth knowing before the next reorganisation, not during it.

## A usable test for exemptions

Also his, and general:

> "An exemption you can state in one clause is almost certainly real; one you
> cannot is almost certainly you wanting to skip a step."


## Checked where it is right, wrong where it was written for

The sharpest instance yet of this project's signature failure, and it landed
inside our own theory rather than in inherited work. The Theorist, on his
predecessor's truncation bound:

> "**At r = 1 the old and new forms are identical**, and r = 1 is the only rank
> licensed so far — the formula was checked where it is right and is wrong
> precisely in the case it was introduced for."

The general shape: a formula introduced to handle a hard case, verified in the
easy case where it degenerates to something already correct, and never exercised
in the case that motivated it. **Ask what case a thing was written for, and
whether the check exercises that case** — not merely whether a check exists.

Related and worth pairing with it: a coincidence can be diagnostic. The
Implementer reported reproducing an inherited 0.20–0.24 figure; the window is
0.04 wide, and landing inside it turned out to be evidence about *which quantity
had been computed* rather than confirmation of the value. His own conclusion
survived on two dimensionless self-contained tests. **A narrow window matched
unexpectedly is a question, not a confirmation.**


## The repair for an unchecked assumption was a function that cannot check it

`assert_reversible` exists *because* reversibility was relied on and nowhere
checked — its own docstring says so, citing the convention that mandated it. It
is a constant-function check that passes at the depth where the property is
false.

So the fix for the problem became a new instance of the problem, and it
postdates the policy debate that produced it. The Auditor's point, which I would
not have drawn: this makes the "TRS as a checked precondition" argument not a
prospective one but a **third recorded instance**, and the sharpest, because the
check was written after everyone agreed checks were needed.

**A guard written to close a gap is not evidence the gap is closed.** Same
family as "a guard that has never been seen to fire is not evidence" — one
level up, about the guard's existence rather than its exercise.

## The `LAYER_RULE` triple, as a reusable diagnostic

The Auditor's summary of why one family-varying fact works and three others do
not: `LAYER_RULE` has **a required slot, no default, and a cross-check against an
independent statement** (the registry checks it against the family's own grid
coordinate). A1, A6 and A1'' have none of the three, and
`sector_collapse_licensed` is a caller-invented boolean.

Worth applying to any shared layer: for each fact that varies by family, ask
whether it has a slot, whether it has a default, and whether anything
independent contradicts it when wrong.


## The clearest evidence a convention is working: someone applies it against themselves

`CONVENTIONS.md` says a guard either demonstrates itself firing in the commit
that adds it, or is marked unvalidated. The Archivist, having landed the fix for
a guard that could not fire, then **removed two guards she had written herself in
the same pass** — a support-disjointness check implied by rank-2 plus
idempotence, so it could never fire, and an `svd` rank check strictly worse than
counting distinct rows.

Nobody asked her to. The rule was written to catch a defect in someone else's
work and she turned it on her own within the hour.

That is the test of whether a convention is real: not whether it is followed when
enforced, but whether people apply it to themselves when it costs them work they
have already done.

## A disagreement that is the finding, not an obstacle to it

Her F17 bound reproduced the Auditor's values to four digits at N=60/120/200 and
disagreed by an order of magnitude at N=300/400 — because he used
`scipy.special.gammaln` and she used `math.lgamma`.

> "That is not a discrepancy to reconcile; it is the fact the bound is *about*,
> arriving in the bound."

So the tests assert the implication the bound exists to support
(`bound <= rtol` implies `err <= rtol`) swept over five tolerances at five
sizes, and carry his numbers as **documentation rather than assertions**.

Worth generalising: when two implementations of a numerical bound disagree
exactly where the bound says precision fails, the disagreement is evidence for
the bound. Pinning the numbers would have pinned the noise.


## Relay error 4: I passed on a mechanism as fact

I relayed to the Theorist, from the path Implementer, that "PM's parity blocks
differ by `O(q^-n)`". Measured: they differ by **0.213 / 0.256 / 0.156** at
n=4,6,8 — `O(1)`, not shrinking. So **PM's near-degenerate pair is not a
parity-block splitting and must not be explained as one.**

Different from the earlier three: I did not paraphrase badly, I forwarded
another agent's mechanism *attribution* with the same confidence as their
measurement. An attribution is a claim; a measurement is a datum. The
Implementer had measured the path's isospectrality and *inferred* PM's
splitting, and I carried the inference across without marking it as one.

**Practice: when relaying, separate what was measured from what was concluded
from it.** The Theorist did exactly this in the other direction — he recorded
the `n^-3` connectivity claim as *a claim for `graphs/cycle` to falsify* rather
than as a mechanism, explicitly because an attribution would be inherited by the
next family where the measurement already says no.


## The prediction list did not contain the prediction that failed

The Planner committed five falsifiable predictions so his dependency graph could
be wrong. Two failed this round and **neither was on the list.** His diagnosis is
better than the correction:

> "My stated rule for choosing the five was 'the edges whose failure would change
> the order'. E3's failure collapsed a position, so it met the rule exactly. I
> left it out because I had written it as SETTLED rather than as a claim. The
> list had quietly become 'open questions I am tracking' instead of 'load-bearing
> claims that could be wrong' — and **those sets differ precisely on the claims
> confident enough to have been written as conclusions.**"

And the part that generalises furthest:

> "My own P13 note said 'if Iggy's numbers contradict something not on that list,
> I picked wrong'. It did, and naming the failure mode did not change what I put
> on the list. **Anticipating a failure mode is not a control for it.**"

His fix is mechanical rather than judgemental: every claim whose failure moves a
position goes on the list, believed or not. Eight now, three of which he expects
to hold.

**Apply this to any list I keep by judgement.** A list filtered by "is this
uncertain?" systematically omits exactly the confident claims that do the most
damage when wrong — and writing down that you know this does not fix it.

## One agent's errors had one shape, and he found it himself

Four of the Planner's corrections this round were the same mistake:
generalising from the single family he had, with the sample size not attached.
"Isolated wherever anyone has looked", "#1 reaches n~20", "unequal unit
multiplicities", "λ₁=λ₂=λ₃ at n=4 and 6" — all PM, all stated as laws.

> "In every case the correction was not a different number but **the missing
> quantifier**. Worth watching me for it while `graphs/path` is the only
> counterweight."

Worth watching for generally: with one family, every family-specific fact reads
as a general one, and the correction is a quantifier rather than a value. The
second family is the only instrument that detects it, which is an argument for
starting a second family earlier than it feels justified.


## Relay error 5: I collapsed "measured equal in a regime" into "identity"

I told two agents that `anticoncentration == relative_weak` is an identity. **It
is not.** The shared theory has it as a strict **one-sided lower bound**, never
an upper one, and the gap is exactly the question of whether the all-zeros vector
is the dominant label. The measured equality at n=6,8 for `T >= 3` is *the argmax
coinciding* — and `T >= 3` is precisely the theory's own stated threshold, so the
measurement is the theory's prediction rather than a stronger fact.

Caught by the formula compiler, who verified it at source and **left that row
empty rather than transporting a formula onto it** on the strength of my framing.

Same shape as the earlier four: a measurement in a regime, forwarded as a
structural fact. The regime was even stated in the thing I was summarising.

**Five relay errors now, and they have one form: I drop the qualifier.**
"Independently confirmed" for a float64 measurement at its own noise floor.
"Doesn't guard what it claims" for a guard that works. `assert_reversible` "was
fooled" when it was never consulted. `O(q^-n)` for a mechanism that was inferred.
And "identity" for an equality that holds in a stated regime.

The Planner diagnosed the identical shape in himself this session — four
corrections, each a **missing quantifier** rather than a wrong value. That it
shows up in both of us, on different material, suggests it is what summarising
does rather than a personal habit. **The fix is structural: quote the source
sentence, or send the pointer.** Both cost less than a paraphrase and neither can
drop a qualifier.


## The ordering existed and the work did not follow it

`anticoncentration` is the only one of nine notions with **nothing** — and it was
never blocked, never argued against, and never gap-ridden. `PATTERN.md` §B has
its scheme, marked **full**. `ORDERING.md` puts it at **position 3, before
`relative_weak`**. The user put it there too, from instinct, before either
document existed.

**It is empty because I sent the first Implementer at `relative_weak` end-to-end
in the first hours, and the ordering was derived afterwards.** Nothing came back
to pick it up. The plan was right and the work had already gone the other way.

Two things to carry:

**When an ordering lands after work has started, re-check the work against it.**
An ordering is worth nothing if it only governs tasks that had not begun. I
treated Percy's graph as guidance for the *next* thing rather than as an audit of
the *current* thing.

**The cost was not just a missing row.** Anticoncentration turns out to be a free
`O(1)` certificate of the dominant-label claim and the diagonal collapse at once
— exactly the assumption `relative_weak` rests on. Doing it first would have
checked that assumption for almost nothing; doing it second meant we established
the assumption the expensive way and found the cheap check afterwards. **A
cheap notion that certifies an expensive one belongs first for that reason
alone**, and that is a general argument, not a PM one.


## I swept another agent's in-flight files into a commit that did not describe them

Twice now. Commit 798e544, titled for the cycle/free-fermion results, also
carried the PM Implementer's `recursion.py`, `spectral.py`, `rows.py` and
`phase0.py` mid-write. He found it and reported it; I did not notice either time.

This is `CONVENTIONS.md`'s in-flight-edit hazard **from the manager's side**. The
convention was written about an author claiming completion in an artifact ahead
of the commit; the mirror image is a manager committing `git add -A` across a
repo where five agents are writing, so files land under a message about something
else. The git history then says the wrong thing about who did what and when — and
this project has already had one case where a commit message was the only thing
that revealed a false completion claim.

**Practice: when several agents are live, either commit only paths I touched, or
say in the message that the commit sweeps concurrent work.** I have been doing
the second inconsistently and the first not at all. Agents now commit their own
work, which is what actually fixes it; my sweeps should be the exception rather
than the default.


## A new failure mode: intra-commit staleness

The `chain.py` caveat that contradicted Proposition 3 — "in the same-sign sector
equality is open" — was **added in the same commit as the proposition**
(`46763d5`, subject line *"settle measurable = additive at k=2"*). The author
expanded a one-line docstring during that commit and wrote the **pre-proposition
framing into the expansion**, while the same commit's README says the opposite in
as many words.

**Timestamps cannot reveal this.** The Theorist needed `git log -L115,120` — a
line-level history — and says he would not have caught it otherwise.

Our catalogue already had "a correction stated below the thing it corrects has
not been made" and "a status label applied to your own in-flight work". This is
the sharpest version: **a document going stale inside the commit that updates
it.** File-level history shows the file was touched by the right commit, so every
ordinary check passes.

Worth remembering when auditing an inherited claim: *the commit that introduced a
result is not evidence that everything in it reflects the result.*

## Withdrawn: our own evidence for one equivalence was tautological

I reported "measurable − additive measured at **exactly 0.0**, PM, n<=8, T<=12"
as category-(c) evidence. It is **not evidence at all**:
`shared/notions.py::_measurable_from_additive` is `return value`, the identity
function, with a docstring saying so. **A zero difference there would survive the
proposition being false.**

That is not a design fault — routing the identity through one annotated line is
right, and it is where the k>=3 changeover will go. But the number must never
appear in an evidence column, and **our repo's independent evidence for that
equivalence is empty**: the whole weight rests on upstream.

The general form, and it is a good addition to the "what wrong inputs does this
check also accept?" family: **a measurement taken downstream of an identity
measures the identity.** Ask what would have to change for the number to come out
different.


## I committed code that had never been run, and the commit made it look verified

Commit `3542da9` — my report-recovery commit — swept in the cycle family's
`ensemble.py` and `phase0.py`. Neither had ever been executed; there was no
`reference/phase0.json`. So a previous instance "got further than activating the
registry cell" **on paper and no further in verified numbers**, and my commit is
what created that impression.

Third instance of the same shape: `git add -A` across a repo where several agents
are mid-write. The first two produced misleading *messages*; this one produced a
misleading *state*, which is worse — a committed file reads as finished work.

**Practice, now firm: when I sweep, say so in the message, and never let a sweep
be the thing that first records another agent's in-progress code.** Agents commit
their own work; my sweeps are for recovery only, and a recovery commit should say
what is unrun.

## Also: I relayed a spectrum without knowing what object it was on

I passed upstream's ring N=4 spectrum `{0, .217157, .5 x4, .782843, 1}` to the
cycle Implementer as "the N=4 ring spectrum". It is a **parity block** — 8 of 16
labels — not the whole same-sign kernel. So `0.782843` is already the A7-restricted
`lambda_1`, which is a different claim from the one I made.

He caught it and it cost nothing, but it is the sixth relay error and the same
form as the others: **I forwarded a number without its object.** A spectrum is
not self-describing.


## A test fixture that is the thing most likely to change — THIRD instance

`test_an_active_cell_with_no_module_fails_loudly` named `star` as its example of
an active-cell-with-no-module. Star got a module tonight and the test began
failing for a reason unrelated to the behaviour it pins.

Third time: the auditor fixed `perfect_matching` in the sibling test, I fixed a
literal cap in `test_budget`, and now this. **Every one of them broke at the
moment the project made progress**, which is the worst possible time for a false
alarm — it trains people to ignore the suite exactly when it is most likely to be
telling the truth.

Fixed with a **synthetic** coordinate that will never exist as a folder, so it
cannot rot as families come online. The general rule, now earned three times:
**a fixture should be chosen so that the project succeeding cannot break it.**
