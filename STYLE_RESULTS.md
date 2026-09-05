# House style for a statement of results

**The reference implementation is `families/perfect_matching/docs/theory/theory.tex`.**
Read it before writing or editing one of these. (Its former archive companion,
the 2875-line `families/perfect_matching/theory.tex`, has been retired — the
material unique to it (derivations, structural facts, assumptions, open
questions, the (j,i) stabiliser-chain proposition) is folded into
`families/perfect_matching/docs/theory_working_notes/theory_working_notes.tex`.)

This file governs **fourteen** documents: the family `theory.tex` files under
`families/`, one of which (perfect_matching's own) doubles as the reference
implementation. They are in various states of drift.

---

## A. The document skeleton

Four sections, these titles, in this order. A family that has nothing for a
section still carries the section, templated and empty.

| § | Title | Contains |
|---|---|---|
| 1 | `Summary: asymptotic formulas for $q=2$, $n\rightarrow\infty$` | One table. Nothing else. |
| 2 | `Asymptotic forms in full` | One boxed `T(n,q,ε)` per row, at general `q`. |
| 3 | `Where did the asymptotic formulas come from?` | The derivations. Mostly math. |
| 4 | `How accurate are they?` | Ranges, status, gates, dropped terms, caveats. |

§3 and §4 open with the reference's short italic preamble saying what the
section is for — **copy it verbatim** so the fourteen documents read alike.

**§1 is the table plus a short note.** The note defines any symbol the table
uses and states any caveat that changes how a cell is read — nothing else. No
displayed equations, no discussion. The table is the only thing a reader
comparing families across the grid needs at a glance, and prose under it defeats
that.

**Emit the table's constants; do not type them.** Where a family has a script
that derives them, have it write them to `reference/*.json` and copy from there,
so the document cannot drift from the values that file verifies
(`graphs/path`: `asymptotics.summary_rows(q)`). A constant typed by hand into a
table is a constant nothing checks.

**Leave the rate exact in §2 where the family has it exact.** §1 is at fixed
`q=2` and needs a numeric prefactor, so it carries the expansion of
`1/ln(1/lambda_1)`; §2 is at general `q` and should divide by
`ln(1/lambda_1(n,q))` itself, expanding only the amplitude. The reference does
this, and it keeps §2's only approximation in one place.

**§2's subsections are the table's rows**, one per row, plus `Dominant
eigenspace` first (with `Eigenvector` and `Eigenvalue` subsubsections). Invent no
other subsection or subsubsection in §1–§2. §3 and §4 carry the same subsection
list; being discursive, they may add unnumbered (`\subsubsection*`) headings.

**When two notions share a subsection.** Merge *only* where the two are the same
quantity on that family. On `perfect_matching`, `complete` and `cycle`,
anticoncentration and relative-error-weak coincide and are merged; on `path`,
`star` and `brickwork/open_boundary` they have different amplitudes and are
**split**. The merge is a fact about the family, never a template slot to fill.
`additive`/`measurable` merge wherever `prop:meas` applies at `k=2`, which so far
is everywhere.

## B. Density, and how a form is presented

This is the half that documents fail. The complaint that produced this section:
*"way too much extraneous text, and the equations aren't presented in a way that
makes it easy to see what's going on."*

B1. **The box carries the content; the prose does not.** A reader should see
    *what the form is* by looking at the subsection, without reading a paragraph
    first. The reference's rhythm is: one short lead-in clause, the box, one or
    two sentences. Copy that rhythm.
B2. **Budget, measured on the reference.** Its §1 and §2 together are 244 lines,
    of which ~70 are figures and `%%` comment blocks — so ~170 lines of content
    for six subsections. **A row's subsection should be under ~25 lines, most of
    it the box.** If yours is mostly sentences, it is too wordy, not too
    thorough.
B3. **No prose that explains, hedges, or justifies.** Equations and the numbers
    that qualify them are not the target; sentences about them are. A sentence
    that would survive deletion should be deleted.
B4. **Caveats attach to the form as short qualifying clauses.** If a caveat needs
    a paragraph, it belongs in §4. This is how a caveat survives the cut without
    bloating §2 — it moves, it is not dropped.
B5. **No provenance in the document.** No "this came from `wall_form.py`", no
    per-row source table, not even as a `%%` comment. Provenance lives in
    `working_notes.md`. The document is a statement of results, not its own audit
    trail.

## C. What §4 carries

Everything rule D4 evicts from §2, which is where it was always meant to go:
verified ranges, status tags, `q` values, gate residuals, argmaxes and tie
**units**, depth ranges of validity, truncation residuals, and the size of the
dropped term. **Prefer a small table to a paragraph** — it is denser and a reader
can find one row in it.

A tie count is meaningless without its unit (labels? classes? orbit
representatives?), so the unit is named wherever a count appears.

## D. The original rules, unchanged

These came from the user's line edits, 2026-08-30/31, and are about §2.

**What the section IS.** The summary table's rows, at general `q`, with the
finite-n corrections the table drops. Nothing else. That is the test for every
line: if it is not the table's formula generalised in `q`, or a correction to it,
it does not belong.

1. **One boxed `T(n,q,ε)` per row.** Intermediate readouts are working, not
   results — delete them. The box is the deliverable.
2. **Restate nothing already defined above it.** If an ingredient is defined in an
   earlier subsection, use it silently.
3. **Nothing shared across families.** Reference measures, readout definitions,
   general lemmas — point at `theory/` at the point of use, do not restate. A
   fact copied into fourteen family documents is fourteen things to keep in sync.
4. **No discussion at all.** No assumptions, no empirical findings, no
   provenance, no verified ranges, no `q` values, no status tags, no "why". There
   is time for that later and it is a different section.
5. **Factor each log as `(coefficient in q) · (simple function of n and ε)`.**
   Puts the dependency structure on the page instead of inside a fraction.
6. **Collapse additive terms into a single log where the identity is exact.** Five
   terms over a shared denominator is one logarithm. Check it numerically before
   claiming it.
7. **Absorb constants into the remainder rather than discussing them — BUT ONLY
   WHERE THE GAP IS `Theta(1)`.** A multiplicative prefactor inside a log is an
   additive `O(1)` in the depth *when the depth coefficient is `O(1)`*, which is
   true on perfect matching and **false on all six other families**, whose depth
   coefficient is `Theta(n)`. There an unknown prefactor inside the log costs
   `Theta(n)` layers and **cannot be absorbed** — leave the row blank instead.
   *(I wrote this rule from perfect matching alone and it does not generalise;
   caught by the first agent to apply it elsewhere.)*
8. **Carry the remainder inside the box**, matching the summary table's claim for
   that row, in §2.1's placement (correction inside, remainder outside).
   `o(1)` and `O(1)` are **not rigorous bounds** — they characterise how the thing
   looks on a graph. Do not reason about them as if they were bounds, and do not
   homogenise them.
9. **Completing clauses only where a box is otherwise ambiguous.** One sentence,
   never a paragraph. And if the box does not use a quantity, do not define it —
   check the box against its own preamble, not against your expectations.
10. **Unambiguous notation.** `even h <= n`, not `h in {0,2,...,n}`.
11. **Blank sections are fine.** An empty subsection for something not yet known
    is better than a placeholder describing its absence — the forms are coming and
    writing about the gap now is work that gets thrown away.

---

## E. Discoverability, and the known drift

**Every family `theory.tex` must point here from its template header**, so the
rules are reachable from the file they govern:

    %% House style for this document: ../../../STYLE_RESULTS.md.  Read it
    %% before editing.

**Known drift, 2026-09-01.** All six family `theory.tex` files still carry a
header reading *"Sections 1 and 2 only ... Nothing else belongs in this file."*
That predates the four-section skeleton of §A and is now wrong. `graphs/path` is
fixed; `graphs/star`, `graphs/complete`, `graphs/cycle`,
`brickwork/open_boundary` and `brickwork/periodic_boundary` are not.

**Two inconsistencies in the reference itself**, recorded so they are not copied:

- Its §2 header comment declares the scope *"Formulas, evaluations, corrections,
  ranges, status"*, which contradicts rule 4 and its own §2, where no row carries
  a range or a status tag. Rule 4 and the realised §2 are the style; the comment
  is stale. Ranges and status go to §4.
- Its §2 and §4 merge anticoncentration with relative-error-weak, while its §3
  splits them. Per §A the merge is a family fact, so one of the two is wrong
  there; on that family they coincide, so the merged form is the correct one.
