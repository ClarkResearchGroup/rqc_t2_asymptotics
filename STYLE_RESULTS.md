# House style for a statement of results

Distilled from the user's line edits on `families/perfect_matching/theory.tex`,
2026-08-30/31. That file's first two sections — the `q=2` summary table and the
arbitrary-`q` forms — are the reference implementation; read them before writing
one of these.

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
   fact copied into seven family documents is seven things to keep in sync.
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
