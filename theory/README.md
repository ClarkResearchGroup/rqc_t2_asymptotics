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
| `convergence_notions.tex` | the 8–9 notions of convergence, how they relate, and the architecture assumptions the project relies on | skeleton; §4 assumption audit started |
| `belkin_2designs_summary.md` | finding aid for the Belkin paper — what we rely on and where it is | not yet written (Anna, A2a) |
| `sources/` | full reference papers, deliberately not first-class | see `sources/README.md` |

Large reference papers live in `sources/` with a short summary one level up. The
summary is what gets read and cited; the full text is for when the summary
points at a specific result. Nobody should have to read a 100-page paper mostly
about other things to work here.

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
