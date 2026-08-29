# Circuit families (architectures)

One folder per architecture we intend to handle. Each leaf folder is a family in
the sense of brief §6: it holds that family's code *and* its own
theory/assumptions/algebra doc. Family-independent implementations never get
duplicated here — they live in shared tooling.

A folder exists even when its code would be light (often 1–2 Python files). The
folder is the default because every family needs its own theory doc regardless
of code volume.

## The taxonomy

```
families/
  brickwork/
    open_boundary/
    periodic_boundary/
  perfect_matching/          <- PM / PCG, the current active phase
  graphs/
    complete/
    star/
    path/
    cycle/
```

This is the full set we care to handle for now. Adding an architecture is a
deliberate decision, not a side effect of finding one in a source repo.

## Naming aliases

Our names are canonical **here**. The same objects appear under different names
in `../graph_t2_simplified` and in the literature. Translate on import; don't
propagate the old name.

| Ours | Called elsewhere |
|---|---|
| `graphs/path` | `linear` |
| `graphs/cycle` | `circle` |
| `perfect_matching` | `PM`, `PCG`, `pm_ensemble` |

`PM` and `PCG` are synonyms, both denoting the perfect-matching ensemble.
**Perfect Matching is the name currently preferred in the literature**, which is
why the folder carries it; `PCG` is legacy and should be translated away on
import rather than kept alive alongside it.

Extend this table whenever an alias turns up. A silent rename is how two names
for one thing become two half-implementations of one thing.

## `perfect_matching` and `graphs/complete` are siblings, not nested

Settled by the user: `PM` and `PCG` are simply two names for the perfect-matching
ensemble, so `perfect_matching/` is a genuine sibling of `graphs/complete/` and
the two do not overlap. Recorded because the abbreviation invites the opposite
guess — that `PCG` expands to *perfect matching on the complete graph* and the
folders are nested.

Deviation from the brief noted for readers: brief §6 writes this folder as
`families/pm_pcg/`; it is `families/perfect_matching/` here, using the name the
literature prefers.

## Per-family folder contents

Each leaf folder carries a `README.md` with the same headings — definition,
status, theory doc, code, aliases — so families stay comparable at a glance.
That comparability is the point: it's what lets the auditors' cross-family
notes stay relevant, and what makes a missing piece visible.
