# Optimizations — shared

*Short and current. Tricks that apply across circuit families. Family-specific
ones live in `families/<family>/optimizations.md`.*

A trick belongs here the moment it helps a second family. Promote it and leave a
pointer in the family file — don't copy it. Seven copies of one idea is seven
things to re-audit and seven chances for them to drift.

Entry format:

> ### <name of the trick>
> **What:** one line.
> **Why it works:** the structural fact it exploits.
> **Applies to:** which families, and which it explicitly does not.
> **Speedup:** measured, with the instance measured on.
> **Costs:** precision, generality, or readability given up.

## Standing constraint

The 120s per-script cap is a design constraint, not an obstacle. If code can't
produce a useful data point inside it, that's a speed problem to fix here — not
a reason to raise the cap. Watch for the cap being worked around (chunking a
long job into short scripts *is* allowed; silently needing hours is not).

Nothing recorded yet.
