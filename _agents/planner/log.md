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
