# Planner working log

Append-only. Raw. Not a deliverable. Conclusions get promoted to `PATTERN.md`.

---

## 2026-08-29 — Task P1, first spawn

### Inputs read
`README.md`, `Planning/lead-agent-brief.md`, `Planning/agent-team-layout.md`,
`SOURCE_INVENTORY.md` (full, 949 lines), `families/README.md`,
`_agents/README.md`, `_agents/TASKS.md`, `STATUS.md`, `OPTIMIZATIONS.md`,
`theory/README.md`, `theory/sources/README.md`, `_agents/archivist/notes.md`,
one family stub set (`perfect_matching/`, `graphs/star/`).

### Spot-checks run against the source repo (read-only, nothing copied)
- `tools/bipartite_t2.py` docstring — confirms general `K(a,b)`, cost `~n^7`
  overall via `(a+1)(b+1)` labels and `O(n^4)` states. Star is `a=1`, which
  collapses states to `O(n^2)` and the whole thing to `~n^4`. **So the star is
  not merely "a case of" the bipartite code — it is a cheaper regime of it.**
  That matters for Q1: the generality is not free to carry.
- `tools/sector_kernels.py` — public surface is 20 functions, all
  `(n, q, sector)` or `(edges, q, sector)`. Confirms the Archivist: no ensemble
  anywhere in it. `SECTORS = ('same','mixed')`. Ships four assert-style oracles
  (`assert_conjugation_invariance`, `assert_sectors_complete`,
  `assert_inter_layer_local_invariance`, plus `conjugation_residual` /
  `local_twirl_residual` as the numeric versions). The assert-oracle pattern is
  the thing to copy, not just the kernel.
- `du -sh data/*` — **47 MB of the 52 MB tracked is `data/graph_connections/`
  alone**, i.e. the percolation / architecture-search store the Archivist
  doubts is even in our scope (§7.4). 775 of the 804 files are `.npy`.
  Everything else in `data/` is under 4 MB combined. This makes Q4 much easier
  than "52 MB, yes or no": their policy is dominated by one store for an
  activity we do not do.
- `tools/graphs.py` — nine graph constructors plus
  `standard_symmetric_graph_setup(name)`, i.e. a name -> generator table
  already exists upstream and is the seed of the registry idea.

### Reasoning that did not make it into PATTERN.md

**On Q2, the thing I kept circling.** I tried three restructurings
(`chains/{path,cycle}/{averaged,brickwork}`, a flat seven-leaf list with
coordinate names, and connectivity-first with layer-rule leaves). All three
lose an axis, because a tree with one root has one nesting order and there are
two axes. The realisation that settled it: *the tree does not have to carry the
relationship, because a table can.* Once the (connectivity x layer rule) grid
is written down, sibling questions are answered by coordinates and the folder
paths become mere addresses. Restructuring buys nothing and costs every path
citation in `SOURCE_INVENTORY.md` §5.

**Dead end: making `bipartite` a family.** Argued for it briefly on the grounds
that upstream has working code for it. Killed by asking what the deliverable
would be: brief §1 wants a curve vs system size, and `K(a,b)` has no canonical
one-parameter size scaling — `a/b` is a free axis. A family is a thing you can
draw one convergence curve for. `K(a,b)` is a solver generality; the star is
the family.

**Dead end: putting reference values in the shared layer.** Symmetric with the
harness, and wrong: it puts family-specific data behind a shared boundary and
makes activating a family a two-place edit. Reversed to family-local values,
shared reader — except for the genuinely family-independent ones
(`verify_identities.py`'s deliberately-non-PCG ensemble), which forced me to
admit brief §6's "values are family-specific" is not quite true. Both places,
one schema.

**Considered and rejected: a `shared/families/` adapter layer** — one module
per family inside the shared tree, wrapping the family's code. This is how
upstream got `architectures(n)` (§6.9). The registry as *data* (name -> callable
supplied by the family) does the same job without a shared file that grows a
branch per family.

**Naming the shared layer.** Weighed `rqc/`, `core/`, `src/`, `shared/`. Chose
`shared/` for one reason that outweighs taste: `SOURCE_INVENTORY.md` §5 already
uses `shared/` throughout as its placeholder, so choosing it makes the
Archivist's destination map literally correct with zero rewriting. Not a
distributable package, so a generic name costs nothing.

### Things I am least sure about
- Whether `shared/labels.py` and `shared/koenigs.py` should be one module
  (`approximations.py`). Kept separate *because* of the asymmetry — merging
  them would suggest they are two instances of one thing, which is the exact
  misreading the survey warns against. This is a presentational argument, not a
  technical one, and I would not fight for it.
- The `LabelClaim` refuse-outside-verified-range rule may prove annoying enough
  in practice that the Implementer routes around it. If it does, that is a
  finding, not a reason to drop the guard — but watch for it.
- Nine modules in `shared/` is more than "the lightest thing that works" if all
  nine appear at once. Mitigated by giving each a "when it appears" column, so
  the layout is a destination map rather than a build order. If the Implementer
  ends up creating all nine before writing physics, I got this wrong.

### Flagged upward (see the SendMessage to main)
1. Brief §4's "bake TRS into shared code" is a hazard as written — it should
   enter as a checked precondition, not an assumption.
2. Brief §6's "reference values are family-specific" is not quite true.
3. Brief §6 over-assigns "guessing the asymptotic form" to the family; the
   Koenigs finding makes the search space shared.
4. `open_boundary`/`periodic_boundary` are a second naming of `path`/`cycle` —
   the §6.2 alias hazard, inside our own taxonomy.
5. The five-file family template needs a sixth entry, `reference/`.

---

## 2026-08-29 — Task P1 re-scope

Manager relayed a user re-scope: `PATTERN.md` is a **procedural playbook** —
tips for how agents complete tasks, per convergence notion — not a structure
document. Old §3–§10 and §12 moved to a new `CONVENTIONS.md`; old §13 moved by
the user to `_agents/correctness-auditor/notes.md`; old §11 is the seed of the
new document.

### Correction accepted
My old §13.4 claimed brickwork open/periodic *are* the path/cycle graph
families. Wrong: the graph families draw gates **sequentially, i.i.d.**;
brickwork applies **alternating disjoint layers**. Same connectivity, different
ensemble. The grid survives — the layer-rule column was already doing the work
— but "same graph, therefore same object" is the error, and it is now seeded in
the auditor's notes as a worked example. Noting for my own future spawns: I
reached for the tidier claim (three axes collapse to two *and* two folders are
redundant) when only the first half was supported. The grid was load-bearing;
the redundancy claim was decoration on top of it, and decoration is where I
stopped checking.

### Inputs read this pass
`theory/convergence_notions.tex` (394 lines, §1–3 and §5 filled),
`theory/convergence_reductions.tex` (§1 landed mid-session while I was writing;
§2 still TODO), `families/perfect_matching/theory.tex` (317 lines, six-document
collation), `theory/belkin_2designs_summary.md`,
`theory/eight_notions_plan_summary.md`, `_agents/correctness-auditor/notes.md`,
corrected `families/README.md`.

### The acceptance criterion drove the whole rewrite
"A subagent should be able to follow the pattern without reading the theory
documents." That inverts cite-don't-restate, so §1 of the new `PATTERN.md` is a
facts sheet that states rather than cites. Everything in it is load-bearing for
a step below it; I dropped several genuinely interesting facts (the `k>=3`
adaptive gap, the Dalzell erratum, the cross-sector magnitude disagreement)
because no step in the weak-relative-error playbook consumes them. A facts
sheet that includes everything interesting stops being usable, which is the
same failure mode as a summary that accumulates narrative.

### Where I departed from the user's sketch, and why
Five substantive changes, all flagged upward:

1. **Phase 2.1 measures the dominant label; it does not guess it.** The argmax
   table is nearly free (one extra `O(2^n)` reduction on a step already costing
   `O(|E| 2^n)`). The guess shrinks to the *form in n*.
2. **Parity split moves to Phase 1**, before any label search. Odd-Hamming-weight
   labels are orthogonal to the dominant eigenspace and decay strictly faster;
   searching without splitting finds an artifact.
3. **Slope before amplitude** (2.5 before 2.6, reversing the sketch's 4-then-5).
   Slope and amplitude errors are different diagnoses; the slope is cheaper
   both to obtain and to check. The calibration case is decisive: both slopes
   right to <1% while one amplitude needed a fitted constant of 20.1. Fitting
   first would have hidden a correct slope inside a wrong amplitude.
4. **Every check step gets a failure branch.** The sketch has checks but no
   "what it means when it fails" — which is precisely where ablation belongs.
   Ablation is therefore not a separate stage in the new document; it is the
   failure branch of every check.
5. **Phase 0 gate against the exact oracle** did not exist in the sketch. Added
   because a kernel bug corrupts all nine notions *correlatedly*, so no later
   cross-check catches it.

Plus one outright bug in the sketch: step 4's "exact eigenvalue from Lanczos"
collides with the recorded trap that the moment operator is **not symmetric** in
the permutation basis. Lanczos assumes symmetry. The "or whatever" in the
sketch is where the bug hides.

### Dead ends this pass
- Tried organising the playbook by *phase* with the notions as variants inside
  each phase. Abandoned: the notions diverge at different phases (relative vs
  additive diverge at the readout; the gap diverges by having no Phase 2 at
  all), so a shared spine with per-notion deltas would have put the deltas in
  four different places. One notion written straight through, plus a coverage
  table naming where each other notion departs, is both shorter and honest.
- Considered inlining the assumption-coverage table (A1/A1''/A2/A3/A5 per
  family). Dropped from the facts sheet — no weak-relative-error step consumes
  it — but kept the single actionable consequence (brickwork's PSD holds at
  **odd depth only**) as a pointer in §8. That one *will* bite someone.

### Least sure about
- Whether §1's facts sheet is genuinely sufficient for a cold subagent. I
  believe it is for weak relative error. The honest test is the first
  Implementer who works a cell from it without opening `theory/`; if they open
  it anyway, note *which* fact sent them there — that is the gap.
- The residual-flat-vs-growing criterion (§7 rule 5) is mine, generalised from
  two data points in one family (same-sign shrinking like `N^{-1/2}`, mixed flat
  from `n ~ 2000`). It is a good heuristic and I have stated it as one, but it
  is not established.
- `families/README.md` still says "`open_boundary` *is* path connectivity"
  inside the grid section while the alias table two sections below now says
  "**not the same family**". Both are defensible read carefully — the first is
  about connectivity, the second about family identity — but it is the exact
  sentence shape the auditor is now told to watch for. Flagged upward; not mine
  to edit.

---

## 2026-08-29 — Task P4, per-notion phase lists

### Inputs read
`theory/approximations.tex` (1372, full), `theory/numerics.tex` (752, full),
`theory/convergence_reductions.tex` §1–2 and the assumption index,
`theory/convergence_notions.tex` §2 (the nine-row table),
`_agents/TASKS.md` (P4 and everything filed under it since P1), `CONVENTIONS.md`
§5–6, my own `PATTERN.md`.

### The three corrections, and what each cost the old text

**Rank.** The old §0.3 taught the dominant *eigenvector* and licensed it with
"at large depth only `lambda_1` survives". That sentence is true and, in a
clustered sector, useless: the depth at which it starts being true is `q^n`. The
repair is not a caveat on the old sentence but a different primitive — the
truncation is at a cluster, its error is set by the gap *below the cut*, and
`r` is an input. I added a whole step (2.4) rather than a paragraph, because a
rank you do not measure is a rank you have defaulted, and the failure is +33
layers at n=64 and growing linearly. Renumbered 2.4–2.8 to 2.5–2.9.

The thing I nearly got wrong: weak relative error lives in the **same-sign**
sector, where the top mode is isolated and `r = 1` is right. So the cluster does
not bite this notion for PM, and I could have written the rank step as a
mixed-sector footnote. It is a full step anyway because *no other family has
been checked in either sector*, and the diagnostic that settles it costs two
depths and no spectrum. Cheap positive gate over remembered exception, same
argument as the gauge ceiling in §0.6 item 4.

**Sign rule.** This is the best thing in `approximations.tex` from a playbook
point of view, because it converts a tolerance question into a proof. It also
has a sharp boundary — quadratic readouts only — and the boundary is invisible
(both shapes decay like `lambda_1^T`, both fit an exponential). So it went in as
its own §0.4 with the per-notion table attached, rather than as a line in 2.3,
specifically so that §C cannot inherit it by proximity.

**Too-clean plateau.** `PATTERN.md` had no plateau check at all, so I could not
"add the failure branch" — I had to add both the check and its inversion
together. The inversion is the interesting half and I want to record why: the
guard that catches roundoff (plateau, because roundoff is noisy) is *defeated*
by a stationary component, because a stationary component is smooth. So the
error class the check was built for and the error class it hides are told apart
by exactly the property the check tests on. That is a general shape and I have
not seen it named anywhere; it is worth watching for elsewhere.

### A correction to my own earlier text, found in passing
Old §0.2 said the diagonal collapse "holds unconditionally in same-sign". It
does not. It is licensed by `A1''` plus the parity split; `A1''` is *sufficient
but not necessary* there (one witness ensemble, a handful of depths, no proof);
and it is unlicensed for brickwork at even depth. I had compressed
"unconditional for our families" into "unconditional", which is the same
over-strengthening the auditor is carrying as a standing pattern. Now stated
with all three riders, including that a small-`n` verification at even brickwork
depth is *actively misleading* because the collapse is numerically exact there
while unlicensed.

### Where I departed from the theory's own framing
`approximations.tex` §7 recommends scoping `relative_strong` separately rather
than writing it inside a phase list. I took that, and §D is deliberately not a
phase list — but I did not leave it empty. It carries the concrete
what-to-do-now (same-sign half on the weak playbook, mixed half exhaustive to
the memory wall, report the max with its reach), because "blocked" in a
procedural document reads as "do nothing" and there is real work available.

The reframing I promoted hardest, because it changes what anyone should go do:
the useful question for a new family is **not** "is there a dominant-pair
theorem" but "does `A1''` hold in the mixed sector" — the second is already in
the shared assumption audit and is far cheaper, and answering it yes returns the
label step, the sign and the free check all at once.

### Judgement calls I would not fight for
- I put `C/A` in §C as *standard output*, not as a diagnostic to reach for when
  something looks wrong. The theory says it is computable alongside the
  estimate and that nothing downstream recovers it; making it optional would
  mean it is computed only by people who already suspect a problem, which is
  the wrong set.
- I named the live `chi^2`-bridge disagreement (reductions §2.9 vs the
  auditor's F2) inside the playbook rather than waiting for it to settle, and
  gave a way to work around it (run the lumped normalisation guard separately —
  one line, not in dispute). A playbook that silently picks a side in a live
  dispute is worse than one that names it.
- The A/B/C/D lettering for the per-notion sections, against numbering them §4-§7.
  Letters because they are not a sequence and nobody works them in order.

### Least sure about
- Whether §C is too long to be followed. It is the longest section in the
  document, and it earned that by having four independent changes from the
  relative-error playbook rather than one. If an Implementer works an additive
  cell and skips to the end, the ordering (readout, label, sign loss, `C/A`) is
  the thing to check they kept.
- The notation collision I flagged in §A — gap-notion `lambda_2` is §0.3's
  `lambda_1` — is real and I have only warned about it. Fixing it properly
  means choosing one indexing across the whole document, which touches
  `theory/` too, so it is a cross-document decision and not mine alone.
- `spectral_gap_*` is now written in full while `TASKS.md` still records it as
  blocked on a decision about whether we want a per-family gap deliverable. I
  wrote it anyway and made the coverage table say the decision does not affect
  G3, because `lambda_2/lambda_1` is a prerequisite for every other notion.
  That is me routing around an open decision by narrowing it; flag it upward.

---

## 2026-08-29 — Task P7, folding in the fact-check

Source: `_agents/planner/factcheck-2026-08-29.md`, 13 findings. 11 mine;
finding 11 and 13's third bullet are the Theorist's and left alone.

### Findings 1, 6, 7 — landed first, reported to main before continuing

**1 (§0.2, "always holds").** The fix is not a caveat, it is moving the licence
into the sentence a reader stops at. The bolded lead now reads "**Where it is
licensed**, it collapses…", the code block carries `[licensed: A1'' + A6 + A7]`
inline, and the next bolded line is the instruction to check. What I got wrong
originally is worth naming: I put the licence *after* the procedure, which is
correct as prose and useless as a playbook, because the procedure is where
reading stops. **A licence stated below the step it licenses has not been
stated.** Also added to the brickwork rider that `A6` fails there too — two of
the three conditions go at even depth, not one, which I had never said.

**6 (§A G1, parity blocks in the mixed sector).** This was a step instructing an
implementer to do something impossible. Rewrote G1 as two explicit `Do:`
branches, because the general phrasing ("restrict to each ergodic class") is
correct and *unusable* — it does not tell you what to type in either sector. The
mixed branch is: delete the absorbing all-ones row and column, take the
subdominant eigenvalue of the complement. G3's "within the block" inherited it
and is now "within the class" naming both restrictions.

Found the same instruction a second time in **§2.4's confirming test**, which the
fact-checker did not flag — and that one is worse, because §2.4 is explicitly
per-sector and the one measured cluster is in the *mixed* sector, so it is the
step most likely to be run in the sector where the recipe silently returns `1`.
Fixed there too. Noting the pattern: the fact-checker found the instance in the
notion's own section; the dangerous instance was in the shared phase list.

**7 (A7 absent).** Added as a labelled bullet in §0.1 replacing the unlabelled
"the stationary measures are not symmetric between sectors" fact — which was
itself wrong: it said mixed has **one** stationary measure. Mixed has two closed
classes as well (absorbing all-ones / complement), and §0.6 item 5 already said
so 300 lines below. So §0.1 and §0.6 had been contradicting each other and the
missing label is exactly why nobody noticed: without a name, the two statements
never had to meet.

Corrected the assumption lists the fact-checker gave: expansion / `c_i = u_i^2`
is `A6 + A7` (four sites), diagonal collapse is `A1'' + A6 + A7`, gap->TVD is
`A6 + A7`. Added an `A7` row to the §A–D table as the row every other row stands
on, and a reconciliation note for the two different lists in
`approximations.tex` vs `convergence_reductions.tex` §2.4(d) — they are two
derivations of one statement, not a disagreement, and a reader who found both
would otherwise think the sources conflict.

Theo's implementer-facing A7 paragraph had not arrived, so the wording is mine,
compressed from `convergence_reductions.tex` §3, and marked **pending his
review** in the text.

### Findings 2, 3, 4, 5, 8, 9, 10, 12, 13 — second pass

**2 (mixed all-ones row).** I had followed `numerics.tex` §8.3, which flags
itself non-normative, over `convergence_reductions.tex` §1, which is normative
and says the opposite: include the row in the row functionals and assert it
contributes `0`. The argument is the one I had backwards — *"including it changes
no number"* is the reason **to** include it, because excluding it means no row
functional ever exercises the reference at the one label where a closed form is
most likely to be wrong. Moved the instruction into §0.6 item 5 so both §C and §D
inherit it from one place instead of restating it.

**3 (chi^2 bridge).** Settled in the auditor's favour and I had it as open.
Rewrote Phase 1b to state the settled scope — the bridge catches a transposed
applier, full stop — with the mechanism and the measured witness for each of the
two things it does *not* catch. Kept the generalisable rule, which is the part
worth having: **a one-sided assertion catches only errors that push the bounded
quantity through the inequality**; an error that deflates the left side or
transforms both sides consistently is invisible by construction. Operational
advice was already right, so no number was ever wrong here — but the coverage
table was advertising an open item that is closed, which costs the reader.

**4 and 5 — taken together as one rule, per the manager's steer.** These are the
same mistake: a reduction's assumption list quoted where the scheme's is needed
(§C), and a figure measured on one readout attributed to another (§0.3's `3.9e5`,
which is the strong *additive* error and cannot happen on a quadratic readout).
Third recurrence in one document. Fixed both sites *and* promoted it to §0.8
rule 1, because patching it per section is exactly what let it recur three times.
The two halves belong together: "which assumption list" and "which readout" are
both the question *what am I actually doing here*, asked about the licence and
about the measurement.

Worth recording that §0.3's rank-3 sentence was not merely mis-sourced — it was
self-contradicting. A `3.9e5` relative error on `M` contradicts both §0.4's sign
rule and `M_r <= M` stated eleven lines above it. I had the refutation on the
same screen. That is what an inherited number does: it arrives with authority and
does not get held against its neighbours.

**8, 9, 10 (§0.3).** Phrasing, digits, formula.
- 8: the master sum was stated with no hypothesis and its non-negativity in the
  indicative. Split into the two non-negativity facts, which have *different*
  licences — `c_i >= 0` unconditional, `lambda_i >= 0` only under `A1''` — and
  said which is which, since "the terms are non-negative" was covering both.
- 9: quoted `float64` numbers under an exact-arithmetic label. Fixed to
  `1.48e-2 / 3.96e-6 / 1.00e-14 / 8.66e-24`.
- 10: the handover denominator is `ln(lambda_1/lambda_{r+1})`; I had `g_out(r)`,
  its `g_out << 1` limit, which is the clustered case and not the isolated one
  the same-sign sector is in. `10`–`14%` low at the measured gaps, and §2.5 asks
  for that depth in a deliverable. Fixed in both places it appears.

**Finding 9 as a class, which is the part that generalises.** The number was
near-right and the *label* was wrong. That is the same shape as the finding that
started this thread — a `float64` measurement cited as exact confirmation — with
the direction reversed. Promoted to §0.8 rule 2: **provenance labels drift more
easily than the numbers they label**, because a wrong number usually looks wrong
and a nearly-right number under a wrong label looks fine forever. The operational
form is to re-check the label whenever you touch the number and vice versa; they
decay independently, and the label is the half nothing downstream tests.

**12 (§B's two regimes).** A depth condition and a size-and-gate-count condition
presented as one. I could not reconcile them from the sources — "2 gates per
site" and "`T >= 3`" are *plausibly* the same depth condition in two currencies,
but nobody has checked. Stated both explicitly, said they are unreconciled, told
the reader to take the conjunction meanwhile, and pointed at §2.1's argmax table
as the thing that settles it for a cost lower than reading the two conditions
carefully. Resisted writing the tidy reconciliation — that is the same reach for
the tidier claim recorded in my P1 re-scope entry.

**13 bullets 1 and 2.** G2 called an inference *invalid* where the source flags
it *unproven*; corrected, and kept the mechanism, since "not established, do not
build on it" is the actionable status. The §A–D preamble attributed `A1`'s cost
to brickwork generally when only `open_boundary` pays it — `periodic_boundary`
is rescued by its shift automorphism. §C said so 180 lines later, and the
preamble is read first.

### The two Theorist items — noted, not edited

**11 (`C` uncomputable by the route §C mandates).** A reader *is* stuck here: §C
mandates `C/A` with every number and gives no route to `C` consistent with its
own conditioning rules. Added a `Pending` block saying so, with an interim
(report `A`, `r`, `g_out(r)`; say `C/A` is not yet computable by a licensed
route) and an explicit **do not substitute a cheap proxy** — an `L2`-flavoured
surrogate is precisely the substitution §0.3 says cannot certify an amplitude,
so it is the wrong thing a reader would reach for.

**13's `2 GB`.** Left for Theo, with a note. One thing the fact-check did not
say and that changes what a reader should do: the source derives `n ~ 12`
**from** the bad arithmetic ("2 GB at `n = 12`, so `n ~ 12` is the wall"), so
correcting the slip moves the conclusion — the wall's location is open, not just
its justification. Softened the three places that quoted `n ~ 12` as the
`relative_strong` wall and told the reader to size the array themselves. The
shape of the claim (memory, not time) is unaffected.

### Cross-cutting: §0.8, new

Three rules, all promoted rather than patched, all from failures that recurred:
1. the reduction's list is not the scheme's, and carry the readout with every
   number (findings 4, 5, and §B's earlier fix);
2. provenance labels drift more easily than numbers (finding 9);
3. **a missing prerequisite is not a failed check** (P6).

On 3: the Implementer's report was that Phase 0 gates against `shared/solvers.py`
and it does not exist. I checked and the general form holds — **every** `If it
fails:` in this document diagnoses a *wrong answer*, and every one presupposes
the step ran and returned something. So this is not a Phase 0 defect. Wrote the
rule so the response is explicit: report what was missing and stop; do not
default it, do not work around it, and do not read the absence as evidence about
the physics. Added the concrete branch to Phase 0 as well, since that is where it
was found. Also added rules 12–14 to the cross-cutting list so the three are
reachable from the end of the document, where someone re-checking work looks.

### `CONVENTIONS.md` §3

Added `LAYER_RULE` to the family-interface table as required-with-no-default, and
wrote down *why* there is no default, which the table could not say in a cell:
receiving the wrong layer rule is numerically silent — every assert-oracle still
passes — so a default would reintroduce the same-graph-therefore-same-object
error the second grid axis exists to prevent, through a default rather than
through a sentence. Also fixed a stale pointer (`PATTERN.md` §3, Phase 2 step 1
-> §2.2).

### Least sure about
- §0.8 is a fourth cross-cutting location, after §0.6, the §A–D table and the
  end-of-document rules list. That is one more place to look, and I have made
  the thing I was complaining about slightly worse in order to make three
  specific recurrences better. If a fifth appears, the four want merging.
- The §B regime conjunction is conservative and may be *too* conservative — if
  the two conditions are the same condition, I have just told people not to
  quote the notion in a range where it is fine. Cheap to correct once measured,
  and wrong in the safe direction, which is why I took it.

---

## 2026-08-29 — Task P7–P11, and the merge decision

### The merge: I asked the wrong question, and the answer is a map, not a merge

I raised "four cross-cutting locations, a fifth means merge them". Having looked
properly, **it was never four locations of one kind.** It is:

- **§0.6** — six conventions: get these wrong and **the number is wrong**.
- **§0.8** — now five: get these wrong and **a right number is used wrongly**.
- **§A–D head** — a lookup table of per-step assumptions. A reference, not a rule.
- **end of document** — a numbered recap. An index, not a location.

Two of those carry content and they divide on a real seam — *wrong number* vs
*right number, wrong use*. §0.8's failures are exactly the ones no `If it fails:`
branch can catch, **because in every one of them the step succeeded**. That is
worth keeping apart from §0.6, not merging into it.

So the reader's actual problem was never "four places to search" — it was **not
knowing which to open**. That is a map problem. Added a four-row table at the head
of §0 saying what is in each and when you want it, retitled §0.6/§0.8 so their
titles state the distinction rather than gesturing at it ("Right number, wrong
use" against "silently produce wrong numbers"), and left the structure alone.

**The decisive argument against restructuring was concrete, not aesthetic.**
§0.6's items are cited *by number* — not only throughout PATTERN, but now from
`dense.py`'s docstring, `working_notes.md` and `reference/phase0.json`, all
landed. Renumbering would silently invalidate references in committed code and
in a reference file, while the Implementer is working against the text. A
restructure whose cost falls on someone else's committed work, to fix a problem
a table solves, is not a trade I would make.

Recording the shape of my own error: I proposed a merge because I had *made* a
new section and felt the cost of it. The felt cost was mine (I had to decide
where things go); the reader's cost was different (knowing where to look). I
generalised from the author's discomfort to the reader's, and they are not the
same discomfort.

### P7–P11

**P7 — the gate must be shown able to fail.** Took it as both a §0.8 rule (4) and
a concrete `Phase 0b` step, because it is genuinely both: the general form
applies to every check in the document, and Phase 0 is where it is most
load-bearing and where the corruptions exist. Wrote it to require **both**
columns of the margin — full kernel and diagonal — because that is what turns the
run from a pass/fail into a measurement. Iggy's transposed-applier row
(`6.2e-1` vs `7.8e-16`) is now in §0.6 item 1 as the measurement of a claim that
had been unquantified since I wrote it.

The pairing I like: §C Phase 1b now says *reason* about what a one-sided
assertion can catch (which way does each failure move the two sides), and §0.8
rule 4 says *then demonstrate it*. Reasoning tells you a check should fire; only
firing it tells you the wiring is connected. Those two arrived from opposite
directions — a theory dispute and an Implementer's initiative — and they are the
same rule in its two halves.

**P8 — one sentence, and the sentence he praised needed the other half.** §0.1's
exclusion list was good *because* it was specific; the fix is to be equally
specific about the positive side (may share the moment tensor, sector
superoperator, minimal projectors; must share nothing built on them). Also wrote
down *why* "the factorisation" is the load-bearing exclusion — it forces a full
two-replica propagation, which is what makes a depth-2 comparison a real test of
Markovianity — since that was the item that did the work and nothing said so.

**P9 — tolerance.** Stated as a multiple of `row_functional_floor(n)` with the
`3.0e-15 / 1.9e-14 / ~9e-13` numbers, and named the failure mode precisely: a
fixed `1e-12` starts firing around `n = 12` for pure accumulation reasons, which
is the worst kind of false alarm because it arrives exactly where hand-checking
stops being possible.

**P10 — scope clause on §0.6 item 6, plus §0.8 rule 5.** The clause is one
sentence. The general rule is worth more: three of this batch's findings were the
same shape — a claim stated without its conditions (finding 1 by *placement*,
finding 8 by *mood*, P10 by *scope*). Wrote rule 5 reader-facing rather than
author-facing, since readers outnumber authors: when a rule cannot be obeyed,
write the exemption down where the work is, then report it upward. With the test
I think is the useful part — **an exemption you can state in one clause is
almost certainly real; one you cannot is almost certainly you wanting to skip a
step.**

**P11 — cost as a step, not only a rule.** Put it at the top of Phase 0 with the
oracle's `q^{4n}` reach numbers, the split-by-sector instruction, and the 170s /
88.6s+116.3s measurement. Named `budget.py` as not existing and told the reader
to do the arithmetic by hand rather than wait — which is §0.8 rule 3 applied to
itself, and worth doing explicitly so the rule has a worked instance in the
document.

### Least sure about
- §0.8 is now five rules and the longest thing in §0 that is not physics. Rules
  4 and 5 both earned their place, but the section has grown from three to five
  in one sitting and I have no evidence about the rate. If it reaches seven,
  that is a signal the document's *steps* are underspecified and the rules are
  absorbing the slack — worth checking then rather than trimming now.
- I have not tested whether the §0 map actually helps. It is one more thing to
  read before the facts sheet, which is the cost; the benefit is hypothetical
  until someone uses it. First Implementer to work a cell should be asked
  whether they read it and whether it sent them anywhere.

---

## 2026-08-29 — Task P13, the notion ordering

Deliverable is `ORDERING.md` (new, top level). Draft reported to main before
polishing, as instructed.

### Inputs read
`theory/convergence_notions.tex` (full — §3 is the relations section and did the
most work), `theory/convergence_reductions.tex` §2 per-notion entries #1–#8 plus
the `chi^2` bridge head, `theory/approximations.tex` `sec:othernotions` (the map
per notion, written for me), `sec:schemeassum`, `prop:l1computable` with
`rem:l1computable_fix`, `rem:exactdegen`, `rem:gapwindow`, `sec:clusterscope`,
`theory/README.md`, `STATUS.md`, `_agents/TASKS.md` tail, `PATTERN.md` coverage
table.

### The reframing, and why it arrived late

I started by drawing edges between nine notions and got a graph that was mostly
edges. That was the signal I had the wrong nodes. **The nine are not nine
computations — they are two, and seven of the nine are reductions on one array.**
The Archivist's "every notion is a readout on one label kernel" is the framing I
already had; what I had not done is push it from *conceptual unity* to *work
unity*. One eigensolve per sector, one `K^T` per sector, then argmax and sum.

That inverts the deliverable. The question "what order for the nine" has a
different answer at the exact rung (essentially none — one pass) than at the
approximation rungs (a real chain through the gap). Since Iggy is on the exact
rung right now, the most useful thing I can say is *don't serialise this*.

Worth recording the shape: I was asked for an ordering and nearly produced one
for the wrong rung, because the question named the notions and the notions are
how the work is *described*, not how it is *done*. The same shape as P1's
folder-tree problem — the natural unit of description was not the natural unit of
structure, and a table beat a tree there too.

### Edge taxonomy — two types were not enough

The brief asked me to split "needs X's number" from "needs X's machinery". Two
more turned up and both license orderings the first two do not:

- **C, containment.** Y's object contains X's output. This is the one that gets
  read backwards: `#3 →C #1` means *computing #3 gives #1 free*, not that #1
  precedes #3. Most of the apparent ordering among #1/#3/#4/#5/#6 is C edges,
  which is exactly why it is free — and the C edges frequently run *opposite* to
  cost order, so reading one as a prerequisite gets you a serialisation in the
  wrong direction.
- **Q, waits on a question.** `#4`'s route depends on whether A1'' holds in the
  mixed sector. That is not a number anyone can compute; it waits on Theo. Filing
  it as N would have parked #4 behind Iggy indefinitely.

### On the user's first three — endorsed, with one insertion

`#2, #1, #3` is right and I did not find a reason to move any of them. The
insertion is `#2'` at position 2. One eigensolve on a kernel that must exist
anyway; it unblocks the amplitude rung of all four strong notions; and it is
**not** inheritable from `#2` despite the two sectors having identical full
spectra (verified multiset match at n=4,6,8). Unequal unit multiplicities give
unequal gaps. `convergence_reductions.tex` flags that inference as *unproven*
rather than merely unmade, which is the stronger warning of the two.

**What I got wrong on first pass and corrected:** I had #1 before #3 as a
dependency and wrote the edge that way. It is a containment edge pointing the
other way. The reasons to do #1 first are reach (n~20 vs n~12) and machinery
warm-up — both good, neither a dependency. Had I not caught it, the document
would have asserted a false prerequisite in the one place the user already had
an opinion, which is the worst place to be wrong.

### The finding I'd defend hardest

**Whether `#5` is free or a full recomputation is decided inside `#3`, by a route
choice nobody currently has to make consciously.** Keep whole rows: one extra
`O(2^n)` reduction per depth. Diagonal-only — which is what the legacy machinery
does, and what a reader following #3's reduction would naturally implement — and
`#5` is a rerun. The theory says "nearly free" in two places and neither says
*conditional on which route you took for the notion before it*. That conditional
is the whole content.

### P14 got promoted by the ordering, not by me

Every serial edge except the kernel gate passes through
`g_out(1) = 1 - lambda_2/lambda_1`. That is the exact formula with two live
readings in `PATTERN.md` — 0.585 intended, 0.453 textbook, at PM same-sign n=4,
neither erroring. So the most-depended-upon number in the project is the one
whose convention is unsettled. I did not go looking for this; the graph put the
ambiguous formula at its root. Reported upward as a consequence rather than
actioned, since the sweep is a whole-document pass and my brief scoped P14 out.

### Scope held
No third cross-cutting rules section. `ORDERING.md` carries no conventions — only
edges with their reasoning, which is what makes it re-derivable rather than
memorable. `PATTERN.md` untouched pending main's steer on whether to add the
pointer line. Nothing in `theory/`, `shared/`, `tests/`, `families/`.

### Least sure about
- **Placement.** Top level is crowded and I added to it. `_agents/planner/` would
  be tidier and would also make it look like scratch, which it is not — Iggy and
  the Manager are both consumers. Flagged for main rather than decided.
- **Whether §6's five predictions are the right five.** They are the edges whose
  failure would change the order, not the edges I am least sure of — those are
  different sets and I chose the first deliberately. If Iggy's numbers contradict
  something not on that list, I picked wrong.
- **`#4` at position 9.** Its *exact* rung is free alongside 4–7 and I say so, but
  a reader skimming the table sees "9" and defers the whole notion. The split
  between a notion's exact rung and its scheme is load-bearing in that row and
  nowhere else, which makes it the row most likely to be read flat.

---

## 2026-08-29 — Task P14, the eigenvalue-convention sweep (and G2)

### What the previous spawn actually landed

One paragraph in §A, committed as part of `4748243`. It states the convention
correctly and then says *"Swept, and G3 now carries a worked number."* **Neither
clause was true.** Eleven `lambda_2`-means-subdominant sites survived, including
four inside §A itself, and G3 carried no number. The paragraph was written in
the past tense of a pass that had not run yet.

Recording this because it is a failure mode with a name in this document
already: §0.8 rule 2, provenance labels drift more easily than the numbers they
label — here the label was *"swept"* and it was applied by the author to his own
in-flight work. **A status written before the work is a status nobody will
re-check**, because it reads as a record rather than a claim. The lesson is not
"don't get killed mid-edit"; it is that a completion note belongs in the commit
that completes the thing.

### The convention, and where I put it

`theory/convergence_notions.tex` §1 had already settled it (T13, two passes),
with a comment block naming `PATTERN.md` and `shared/notions.py` as the two
unswept consumers and explicitly saying *do not silently fix one side*. So the
decision was not mine to make, only to apply: `1 = lambda_0 >= lambda_1 >= ...`,
non-unit spectrum indexed from 1, gap deliverable `lambda_1`.

**I moved the statement out of §A into §0.6 as item 7.** §A is where the
confusion *lands*; §0.6 is where a reader who is about to write code looks, and
§0.6's own title is the argument — "conventions that silently produce wrong
numbers" is exactly what this is, at `0.5854` against `0.4533`. Appending as
item 7 also renumbers nothing, which mattered: §0.6 items are cited by number
from `dense.py`, `working_notes.md` and `reference/phase0.json`.

### The substantive find, which was not in the brief

The landed paragraph wrote the ordering as `1 = lambda_0 > lambda_1`, strict.
**That strictness is false on exactly the object §A G1 is about.** Both sectors
have two closed classes, so the unrestricted kernel has `lambda_1 = 1`. The
convention paragraph, as written, asserted the negation of the failure mode
sitting four lines below it. Fixed to `>=` with the rider stated as `A7`:
*index after you restrict, never before.*

Worth keeping as a shape: the convention and the counterexample were adjacent
and still did not meet, because one was framed as notation and the other as
physics. Notation is not exempt from the assumption index.

### Sweep result

Fourteen sites changed. Every surviving `lambda_2` is now either the genuine
*second* non-unit eigenvalue (§0.3's rank test, §2.4's confirming test, G3's
ratio) or an explicit naming of the textbook convention as the other one.
Prose sites went to **"subdominant"** rather than to `lambda_1`, per the
Theorist's steer — it is the one name no convention can invert. Two of the
fourteen were prose-only ("the second eigenvalue of the unrestricted kernel"),
which a symbol-level grep would have missed; that is why this had to be a read
rather than a substitution.

G3 now carries `lambda_1 = 0.546667`, `lambda_2 = 0.226667`, `g_out(1) = 0.5854`
at PM same-sign `n = 4`, **with the wrong answer named**: if you get `0.4533`
you divided by the unit eigenvalue. A worked number that only shows the right
value does not make a drift visible; you have to print the attractor too.

### G2 — rewritten, because it was carrying a refuted claim

Not scoped into P14, but it is inside the section I was sweeping and it was
wrong, so leaving it was not available. The Auditor's similarity is symbolic and
exact for all `q`; I reproduced `cond(m) = 2.618034` at `q=2`, `2.21e3` at
`n=8`, `5.63e26` at `n=64`. G2 now states the theorem and inherits the strong
gap from the weak one.

**What I kept, and it is the part I would defend.** The old step's structural
observation — different unit eigenspaces, `128/128` against `1/255` at `n=8` —
is *true*, and the temptation is to delete a step wholesale once its conclusion
falls. The invalid move was one implication inside it: structurally different
eigenspaces to different multiplicity. Both are 2. Different subspaces of equal
dimension is the ordinary case. The refutation was **already inside the evidence
I had cited** — a full *multiset* match counts unit eigenvalues too, so "equal
spectra with unequal unit multiplicities" contradicted its own citation on the
same line. I cited faithfully and did not hold the citation against the claim it
was supporting. That is the same failure as the inherited `3.9e5` in P7: a
number arriving with authority and never being checked against its neighbours,
except this time the neighbour was the citation itself.

Two riders written into the new G2, both easy to lose with the old claim:

1. **The theorem is free for the eigenvalue and not for the eigenvector.**
   `cond(m^{(x)n}) = 2.618^n`. Transport is accurate at `n=8` and worthless at
   `n=64`, which is the regime this project exists for. Every other notion's
   amplitude step still needs its own sector's solve.
2. **`gap_by_sector`'s two entries can now never disagree**, so their agreement
   is not evidence. Added as a block quote pointing at §0.8 rule 4 — this is a
   check that cannot fail arriving through the front door, having been *derived*
   into that state rather than built that way.

Also added a line to G1: what the similarity transports is the sector's max over
classes, not a class-to-class correspondence. Take the max before you transport.

### Not mine to edit — flagged upward

- **`families/perfect_matching/working_notes.md` is not swept**, despite PM's
  `theory.tex` being. It names the *same number* `lambda_2` in §1.1
  (`A(T) = eps(T)/lambda_2^T`, table at line 394) and `lambda_1` in §2.4 (table
  at line 525, `0.546666667`). Both conventions, one file, four sections apart,
  and it is the file holding the anchor numbers everything else quotes.
- **`shared/notions.py`** — `subdominant_modulus`'s docstring says "lambda_2
  within the class". Function name is convention-free and right; only the prose
  is on the old side. Already on the Theorist's list.
- `SOURCE_INVENTORY.md` §141–142 and `_agents/TASKS.md` §457/470/656–663/704.
  The inventory may be a faithful quote of upstream's table, in which case it
  should say so rather than be converted.

### Least sure about
- Moving the statement to §0.6 makes §A depend on a forward reference for its
  central symbol. I mitigated with a pointer line at the top of §A that says
  *read item 7 first, not after*. If someone still lands in §A cold and gets it
  wrong, the pointer is not enough and the convention wants restating inline.
- §0.6 is now seven items and its title is a count. The count in the title is
  the thing that will drift next.

---

## 2026-08-29 — The path defects (D1–D6), folded into PATTERN.md

First defect report from a family the document was **not written against**. That
is the difference that matters: every previous finding came from
`perfect_matching`, which is exchangeable, and the document was written while
looking at it. Six defects on his *first step*, before any code.

**The positive result first, because it is the acceptance criterion from P1.**
He got through step 1 without opening `theory/` once. Named what did the work:
§0.1's `A7` table (wrote G1's two restrictions correctly first try, and measured
the trap it warns about as a *confirmation* rather than diagnosing it as a bug),
§2.4's "report `lambda_2/lambda_1`, the eigensolve already has it", §0.6 item 1,
and rule 5. His sentence: "§2.4's one sentence is the entire reason finding 3
exists."

**And the same section that produced that finding carried D3's wrong framing.**
Both at once, which is the honest way to hold it: §2.4's *instruction* was right
and its *expectation* was wrong, and the instruction was strong enough to
survive the expectation pointing him at the wrong sector. That is an argument
for cheap unconditional measurements over remembered exceptions — the same
argument as the gauge ceiling and the rank step — now with a witness.

### D4, the biggest, and why it is not a caveat

§0.3's rank test was a **dichotomy**: isolated top, or exponentially tight pair.
The path is a third case and it is not a tighter version of the second. PM-mixed
is a tight pair that is *isolated below*, which is what makes `r = 2` a cut. The
path has no boundary anywhere — `lambda_3` is as far from `lambda_2` as
`lambda_2` is from `lambda_1`, a continuum — so rule 6 ("truncate by clusters,
never inside one") admits **no legal cut below `r ~ n`**, and rank 1 is true and
vacuous at every depth a deliverable is quoted at.

What I had to accept: **this is not fixable by adding a branch to the rank
step.** §2.7 assumes the answer has the shape `amplitude x lambda_1^T`, and on a
continuum that shape is wrong — not loosely fitted, *wrong*, and the residual
grows with `n` while §2.8's ablation list contains nothing that can be turned
off, because the defect is in the ansatz rather than in an applied
approximation. So I wrote it as three things: a third row in §0.3's case table
with the diagnostic ratio `(lambda_1-lambda_2)/(1-lambda_1)` (`~29.6/n^2` on the
path — the second mode is only 30% faster *per relaxation time* at `n=10`), a
`no r is legal` branch in §2.4, and a block quote in §2.7 that says the missing
step is a **scaling collapse** and that nobody has written it.

**I stated the gap as open rather than inventing the branch.** A scaling
collapse over `j pi / n` is what the physics wants and I could have written a
plausible-sounding step for it. That would be a Planner guessing at a Theorist's
result and putting it in a document whose whole claim is that it can be followed
without checking. Naming a gap is usable; a fabricated step is worse than
nothing, because it will be followed.

### D3 — my sentence sent him to the wrong sector

"Same-sign has been isolated wherever anyone has looked" was true of the one
family looked at, and read as a property of same-sign sectors. Now two
mechanisms, explicitly independent: **(i) a continuous spectral density, which
is a fact about the *connectivity* and hits the *weak* notion**; (ii)
near-isospectral parity blocks, which is PM-mixed. (i) generalises by
connectivity, so `graphs/cycle` and both brickwork cells are a standing
prediction with cycle as the cheap falsification.

The generalisable shape: **a one-family observation stated without its sample
size becomes a law.** I wrote "wherever anyone has looked" believing the phrase
carried the caveat. It does not — it reads as *everywhere*.

### D1 — a third kind of reduction

§1.3 offered exchangeability and lumpability. Both are **state-space
aggregations**. The path's route is a **similarity transform**: character basis,
block-triangular in domain-wall number, top block `O(n)`, verified to `2.9e-15`
on the projector at `n=4..10`. Nothing was aggregated.

The consequence I would not have predicted: **§1.3's failure branch is
vacuously green on this route.** "Check the class multiplicities first" cannot
fire when there are no classes — so the guard reports success by having nothing
to check, which is §0.8 rule 4's disease arriving through a *different* door
than G2's. Two instances of it in one day, from opposite causes: G2's check
could not fail because a theorem made both inputs equal; §1.3's could not fail
because the route has no objects of the type it inspects. Worth watching for as
a class: **a guard is only a guard on the routes whose objects it names.**

Wrote the third bullet with **conditioning of the transform** as its standing
check, replacing multiplicities. The path's transform is Hadamard, `cond = 1` —
which he correctly called luck rather than a property of the method.

Also folded in the PM Implementer's `pi`-constant-on-classes condition under
lumpability, with the part that makes it an ordering fact: kernel lumpability
gives class *masses*, so `TVD` survives and `eps_r` does not. **A family with
only the first condition gets the additive notions and not the relative ones.**
The path does not need this test at all — nothing is aggregated — which he
spotted and which I would have got wrong, since I had it queued as "check
whether path passes". The question does not arise. Not the same as passing.

### D5, D6

D5 is one clause: §0.7 anchored on `n/2` gates per layer and the `graphs/*`
edge-averaged layer is **one** gate. The hazard is not a wrong number, it is a
reader hunting for a discrepancy that does not exist — and finding one.

D6 is a genuine hole in rule 14, not a missing module. Rule 14 had "prerequisite
missing" and "prerequisite returns the wrong thing"; the third case is **"it
exists, in a place I am not allowed to take it from."** Import forbidden by the
taxonomy, copy forbidden by `CONVENTIONS.md` §9, do-without means reporting
compliance from arithmetic. All three rules individually right, and together
they close every route. He reported instead of picking the least-bad, which is
exactly what rule 14 asks for and which rule 14 did not cover.

The part I added beyond his fix: **the artifact existing in the wrong place is
evidence it should be promoted**, and that is a decision above the step. A
second family hitting the same wall is the strongest promotion signal the
project produces, and it is only legible if the first one reported rather than
quietly copying. That reframes the branch from a prohibition into a mechanism.

### Also updated
Open question 2 was "does any family other than PM have a clustered mixed
sector?" — **answered, and worse than the question allowed for.** Path is
clustered in *both* sectors, and the two families do not match each other in
either. So rank one is not "a default with PM as the exception"; it is a
per-family per-sector claim with two data points and no agreement. Replaced with
the universality question, and added the continuum functional form as a fourth.

Two families, two spectra, no shared shape. The right posture on rank is that we
have **no** default.

---

## 2026-08-29 — ORDERING.md revised: the gap edge falls, an eigenvector edge replaces it

### The miss, and the thing about it I want to keep

I predicted `#2′` could not be inherited from `#2`. It can; it is a theorem. My
premise was refuted **by the evidence I had cited in the same sentence** — a
full *multiset* match includes the unit eigenvalues, so "equal spectra with
unequal unit multiplicities" contradicted its own citation one clause later.

The structural half I wrote is true (different unit eigenspaces, `128/128`
against `1/255` at `n=8`). The invalid step was one implication: *structurally
different eigenspaces* to *different multiplicity*. Both are 2. **Different
subspaces of equal dimension is the ordinary case**, and I treated a difference
in *description* as a difference in *number* — which is the same class as P1's
"same graph, therefore same object", now in its spectral form.

### The prediction table did not contain the prediction that failed

This is the process finding and it is worth more than the correction.

My stated inclusion rule for §6 was *"the edges whose failure would change the
order"*. E3's failure collapsed a position, so it met the rule exactly. I left it
out because I had written it as **settled** rather than as a claim.

> A claim you have marked settled stops being a candidate for your own
> prediction list.

The list had silently become "open questions I am tracking" rather than
"load-bearing claims that could be wrong" — and those sets differ precisely on
the claims confident enough to have been written as conclusions, which are the
ones worth testing. Both of this round's failures (E3; E5/E8's reach figures)
were stated as settled fact in the prose and absent from the list.

My own P13 note said: *"if Iggy's numbers contradict something not on that list,
I picked wrong."* It did, and I had named the failure mode without it changing
what I put on the list. **Anticipating a failure mode is not a control for it.**
The new list's rule is mechanical instead of judgemental: every claim whose
failure moves a position, believed or not. Three of the eight are things I
expect to hold.

### The second miss: reach is not a property of a notion

E5 and E8 both priced *notions*. The cost table prices *kernels*: `30.35 s` to
build at `n=8` against `9.39 s` for all nine readouts, and no notion dies before
any other. My `n ≈ 20` for `#1` against `n ≈ 12` for `#3` described a **single-row
route that does not exist in the code** — `#1` is an `O(1)` read of one diagonal
entry *given* the kernel, not a cheaper way to avoid building it.

So the whole `#1`-before-`#3` argument evaporated at the exact rung: no reach
advantage, and no machinery warm-up either, because it is literally the same code
path. What survives is at the *reduced* rung and on different machinery — shell
chain `n=200` against pair chain `n=40`, a factor of 5 in `n` rather than `2^n`.

Common cause with the "2 GB at `n=12`" slip, and worth stating as a rule:
**an inherited figure keeps its authority and loses its provenance.** Both were
upstream numbers quoted here without an owner, and both were wrong in ways that
left the conclusion standing — which is exactly why neither got re-checked.

### What I kept, and this was the part I was warned not to lose

The eigen*value* is free from one solve; the eigen*vector* is not.
`cond(m^{⊗n}) = 2.618^n` — I reproduced `2.21e3` at `n=8` and `5.63e26` at
`n=64`. So `#4`, `#6`, `#8` still have an `[N]` edge into their amplitude rungs,
and **it is no longer an edge from a notion**: `#2′` supplies nothing, and what
the strong amplitudes need is a *solve*, not a published number. That is the
revision's main structural effect — an edge that cannot be discharged by reading
someone else's deliverable.

Also wrote down that `gap_by_sector`'s two entries can now never disagree. A
check that cannot fail, *derived* into that state rather than built that way.

### E2 got stronger, from the path family rather than from the theorem

The most useful thing in this pass and it came from D4. I had `λ₂/λ₁` as an
*input* to the amplitude rung — the number that picks `r`. It is the **go/no-go
on whether the approximation rung has a valid functional form at all**. On
`graphs/path` `g_out(1)` decays like `n^-3` with no cluster boundary at any
rank, so the verdict is not "a different `r`" but "no legal `r`, and §2.7's
`amplitude × λ₁^T` shape does not apply to this family".

One eigensolve, three sizes, and a family learns its Phase 2 needs a functional
form nobody has written — **before** building the row machinery for it. That is
the largest single saving in the graph and it exists only if the gap goes first.
So the user's instinct on position 1 was better than my justification for it.

Also: **read `g_out(1)` as a function of `n`, never at one `n`.** At `n=4`,
PM's `0.585` and path's `0.221` both look like healthy gaps. The finding is
entirely in the trend.

### E14, new — and the question that does not arise

Folded in the two lumping conditions as an availability filter on **ratio**
readouts: kernel lumpability gives class masses, so `TVD` survives and `ε_r`
does not, and a family with only the first condition gets the additive notions
and not the relative ones. That would swap positions 3 and 4, since `#5` is
currently a free reduction *on* `#3`.

I had queued "check whether path passes the π-on-classes test". **Wrong
question.** Path's route is a similarity transform; nothing is aggregated, so
the test has no subject. *Not applicable* differs from *yes* in a way that
matters, because the guard attached to the test is also not applicable — its
hazard is the conditioning of the transform instead. Second instance in one day
of a guard that is vacuously green rather than passing.

### Least sure about
- Eight predictions is more than five and I have no evidence the longer list is
  better. It is mechanically selected rather than curated, which is the point;
  if half of them turn out untestable in practice, the rule is too loose.
- P6 (`#1 == #3` fails on path) is the one I would most like to be wrong about,
  which is a bad reason to include it and a good reason to watch how I read the
  result.
- §5 now has three items and one is a Theorist escalation. `ORDERING.md` is not
  a place to park theory requests; if a fourth appears, they want their own home.

---

## 2026-08-29 — Three relayed items: §0.7 stale, E4's reason, multiplicity-in-index

### §0.7 — the check was not disputed, it was *stale*

I had been carrying this as a possible disagreement between `PATTERN.md` and
`theory/`. It is not: `theory/` never held the wrong relation — an earlier sweep
had already replaced it — and `PATTERN.md`'s own Phase 1 carried the corrected
form 1100 lines below, *explicitly telling the reader to use it in §0.7's
self-check*. So the document contained its own correction and a pointer to it,
and the stale block still won, because §0 is read first and read alone.

**That is the same failure as the P14 convention**, and it is now twice in one
document: the correct statement existed, in the same file, and never met the
wrong one because readers arrive at one of them and stop. Placement beats
correctness. I wrote "a licence stated below the step it licenses has not been
stated" in P7; the general form is broader — **a correction stated below the
thing it corrects has not been made.**

The replacement is the Theorist's three tests, lifted from `numerics.tex`
`par:selfcheck`, and the shape I most want kept is that **none of them compares
a slope to a predicted constant**. Test 2 (`eps_r/Err` flat in `T`) is the
sharpest precisely because it needs no independent `lambda_*` — a mis-set depth
unit tilts it and nothing else does. Ordered it first in the list even though
the Theorist has it second, because it is the one that works when you are least
sure of everything else.

**The rule that generalises, and it is the reason this defect was expensive:**

> A self-check whose failure branch is "your convention is wrong" is dangerous
> exactly when its own prediction is wrong, because that branch is always
> available and always plausible.

The old check ran against a *correct* curve, reported a clean factor of 2, and
sent the reader to fix a convention that was not broken. A clean factor is
evidence about the **pair**, and there is nothing in the check that makes the
half you wrote yesterday the reliable half. Wrote it as: *if a slope comes out a
clean multiple of a prediction, check the prediction before touching the
convention.*

Also recorded the outstanding item: `cor:sloperatio`'s factor-2 test has never
been run, because nobody has read the two depth-slopes over a **common window of
n**. Cheapest thing available in that section.

Origin worth keeping for the archivist's sake: upstream is self-consistent. The
error was in an upstream **one-line summary** that put `e^D - 1` beside
`erf(sqrt(D/2)/2)` "with the same D". It was imported, corrected at the import
site, and had already been copied onward before the correction landed. **A
summary is a lossy copy that travels faster than its source**, so a correction
applied at the import site does not reach what the import already spawned.

### E4 — conclusion right, reason wrong, and the reason is what travels

I had `lambda_1 = lambda_2 = lambda_3` as a **standing** symmetry fact. Measured
multiplicities are `3, 6, 1` at `n = 4, 6, 8` — `n`-dependent, not standing —
and the `n=8` *second* level is seven-fold. `q`-independent (`3, 6, {1,7}` at
`q = 2, 3, 5`), hence structural. And they are **exchangeability** degeneracies:
break `S_n` with a generic non-uniform matching distribution and the `n=6`
six-fold top splits into six simple eigenvalues.

**Exact degeneracy is what a large symmetry group buys, and it is not generic.**
A non-exchangeable family reverts to the *cluster* arm, which is the harder one.
**No rank floor travels from PM to `graphs/path`** — and the path proves it in
both directions at once: same-sign a continuum, mixed an exact two-fold arriving
through the sector similarity rather than through `S_n`.

The conclusion (carry `mult` as a third field) is unchanged and better founded.
A fixed exception is something a reader can hold in their head; an `n`-dependent
multiplicity is not, so the field went from tidy to necessary.

Noting the pattern in my own errors this round, because it is one pattern:
**I generalise from the single family I have.** "Same-sign has been isolated
wherever anyone has looked" (D3), "`#1` reaches `n≈20`" (E5), "unequal unit
multiplicities" (E3), and now "`lambda_1=lambda_2=lambda_3` at n=4 and 6" — four
instances, all PM, all stated without the sample size attached. The correction
in each case was not a different number but **the missing quantifier**.

### The convention question — half right, and the important half

The user hypothesised the eigenvalue clash was about *multiplicity* conventions
rather than indexing. Verdict: the `0.5854`/`0.4533` symptom is a pure
start-index clash, so the hypothesis does not explain what prompted the sweep
and the sweep was correctly scoped — **but it explains the defect that produced
a wrong theorem.** My display opened `1 = lambda_0 > lambda_1` strictly, and
strictness is a *hypothesis* (unit eigenvalue simple, i.e. `A7`), not notation.

I found this independently during the sweep and wrote "notation is not exempt
from the assumption index". The Theorist reached the same place and added the
count: **three live errors have been multiplicity claims in index clothing** —
the retracted gap claim, the rank rule, and the strictness. That is a class, not
a coincidence, and I had it as a one-off.

Actionable form now in §0.6 item 7: **an index is not a place to put a
multiplicity; report `(value, multiplicity)` pairs.** Which is E4's third field,
arrived at from the other end — the graph wanted the field for a
degeneracy-handling reason and the convention wants it for a notation reason.
When two independent lines of argument land on the same field, that is the
strongest signal available that the field is real.
