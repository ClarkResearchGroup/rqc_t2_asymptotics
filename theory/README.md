# Shared theory

Family-independent theory only. The test is simple: if a statement is true only
of one circuit family, it belongs in that family's own doc under `families/`,
not here. Genuinely shared material — the two approximation techniques in
general, time-reversal symmetry, the relations between convergence notions —
stays here.

Getting this boundary right is most of the leverage in the whole project setup,
so when something is borderline, say so explicitly in the document rather than
picking a folder silently.

| File | Covers | Status |
|---|---|---|
| `convergence_notions.tex` | the notions and how they relate — **definitions only** | §§1–3, 5 written |
| `convergence_reductions.tex` | the rearranged forms the code evaluates, and the assumptions licensing them | §§1, 2, 4 written (T1); §3 audit by A2a; §5 open |
| `belkin_2designs_summary.md` | finding aid for the Belkin paper — what we rely on and where it is | written (A2a) |
| `mele_strong_summary.md` | finding aid for Mele et al. — third-party, summary only, never copied | written (A2a) |
| `eight_notions_plan_summary.md` | finding aid for the upstream eight-notions plan; most of its content is already imported above | written (A2a); **source is not in `sources/` and is volatile — see its Handling section** |
| `sources/` | full reference papers, deliberately not first-class | see `sources/README.md` |

Large reference papers live in `sources/` with a short summary one level up. The
summary is what gets read and cited; the full text is for when the summary
points at a specific result. Nobody should have to read a 100-page paper mostly
about other things to work here.

## Why notions and reductions are two files

A definition says what a quantity *is*. A reduction says what we *evaluate
instead* — and it equals the definition only under hypotheses. Kept in one
document, a reduction quietly acquires the authority of a definition, at which
point its hypothesis stops being visible and stops being re-checked when a new
family arrives.

So `convergence_reductions.tex` carries a standing rule: **every reduction cites
the assumption that licenses it, by label.** One with no citation is either
unconditional — which must be said explicitly — or unfinished. The assumptions
live in that file rather than with the definitions for exactly this reason.

The case that shows it matters: the relative error's diagonal collapse holds for
PCG and in the same-sign sector, but is false in general, with a known
counterexample beating the diagonal by 5.7×. That is a family theorem in the
shape of a reduction, and the citation rule is what catches it.

## On `convergence_notions.tex`

Its purpose is conversion: a rate measured or proved in one notion should
convert to another by substitution, without re-deriving the relation. Section 3
(relations) is the part that earns the document; sections 1–2 exist to make
section 3 statable.

Section 4 is the assumption audit trail — every structural assumption the shared
theory and shared code rely on, where it's used, and what breaks without it. An
assumption live in code but missing from that list is a bug in the list.

Fill the notion enumeration from what already exists in `../graph_t2_simplified`
(its git log references an "eight-notions plan") rather than inventing a
parallel list. Two competing enumerations would be worse than none.
