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
  spiral_staircase/          <- star, spokes swept in fixed cyclic order
  graphs/
    complete/
    star/
    path/
    cycle/
    prism/
    lps/
    hypercube/
    cayley/
    random_regular/
    tree/
    clique_path/
```

This is the full set we care to handle for now. Adding an architecture is a
deliberate decision, not a side effect of finding one in a source repo.

## The grid behind the tree

The folder tree flattens **two** axes — connectivity and layer rule. Boundary
condition is not a third axis; it is a choice *within* connectivity, open
selecting path and periodic selecting cycle. The seven leaves are seven filled
cells of:

| connectivity \ layer rule | edge-averaged | alternating disjoint | uniform random matching |
|---|---|---|---|
| path | `graphs/path` | `brickwork/open_boundary` | — |
| cycle | `graphs/cycle` | `brickwork/periodic_boundary` | — |
| complete | `graphs/complete` | — | `perfect_matching` |
| star | `graphs/star` | `spiral_staircase` | — |
| prism | `graphs/prism` | — | — |
| LPS | `graphs/lps` | — | — |
| hypercube | `graphs/hypercube` | — | — |
| cayley | `graphs/cayley` | — | — |
| random regular | `graphs/random_regular` | — | — |
| tree | `graphs/tree` | — | — |
| clique path | `graphs/clique_path` | — | — |

**`graphs/clique_path` is the fourth corner of a degree x locality 2x2.**
`complete`/`star` are high degree and not geometrically local; `path`/`cycle`
are low degree and local; `hypercube`/`lps`/`random_regular` are high degree
and NOT geometrically local (small-world). `clique_path` -- `m` cliques of
size `k`, consecutive cliques joined by a complete bipartite graph -- is high
degree (`O(k)`) but geometrically local: a 1D chain of `m` mean-field blocks.
`k -> infinity` at fixed `m` gives a chain of complete graphs; `m ->
infinity` at fixed `k` gives a path of mean-field patches. It is also the
high-degree, shallow-lightcone foil to the low-degree, deep-lightcone
question `graphs/tree` studies.

**Sharing a row does not make two families the same.** `brickwork/open_boundary`
and `graphs/path` sit on the same connectivity but are different ensembles: the
graph families draw gates **sequentially and i.i.d.**, brickwork applies
**alternating disjoint layers**. Morally very similar, genuinely distinct. The
layer-rule column is what separates them and it is doing real work.

Read the grid as: same row means same graph, same cell means same family.
Nothing weaker than a shared cell licenses reusing one family's code for
another.

No folder tree can carry two axes — a tree has one nesting order — so the grid
has to be a table whatever the folders look like. With it written down,
"is X a sibling of Y?" stops being a judgement call: distinct cells are
siblings. It also confirms the PM-vs-complete ruling — same connectivity,
different layer rule.

The grid is also **the registry schema**: a family is specified to shared code
by its coordinates. That is the structural fix for a hard-coded family menu
living inside a solver.

## Naming aliases

Our names are canonical **here**. The same objects appear under different names
in `../graph_t2_simplified` and in the literature. Translate on import; don't
propagate the old name.

| Ours | Called elsewhere |
|---|---|
| `graphs/path` | `linear` |
| `graphs/cycle` | `circle` |
| `perfect_matching` | `PM`, `PCG`, `pm_ensemble` |
| `spiral_staircase` | `star_sweep` (our name; the star's `alternating_disjoint` cell) |
| `graphs/star` | implemented upstream as the degenerate complete bipartite `K(1,n-1)` |
| `brickwork/open_boundary`, `brickwork/periodic_boundary` | upstream's single `brickwork` maps to **both** of these cells. `registry.translate('brickwork')` refuses to guess — resolve it by hand at every import. |
| `brickwork/open_boundary` | shares path connectivity with `graphs/path` — **not the same family**. Upstream has no unqualified name for it; see below. |
| `brickwork_open`, `brickwork_periodic` | our names. **Upstream's bare `brickwork` means PERIODIC** — `periodic=True` is its default and `architectures()` calls it bare — while the Belkin paper's 50-qubit figure is the **open** one. `registry.translate('brickwork')` refuses the bare name, and that refusal is doing real work. |
| `brickwork/periodic_boundary` | shares cycle connectivity with `graphs/cycle` — **not the same family** |
| `graphs/clique_path` | "row of cliques", "blow-up of the path by a clique". Not upstream; see below. |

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

Every leaf folder carries the same five files, whether or not the family is
active. The uniformity is the point twice over: it keeps families comparable at
a glance, and each file's existence tells an agent where a given kind of writing
belongs *before* it writes. A stub that prevents one misfiling has paid for
itself.

| File | Holds | Length |
|---|---|---|
| `README.md` | definition, status, aliases, index of the rest | short |
| `theory.tex` | the statement of results: the `q=2` large-`n` summary table, then the same rows at arbitrary `q` | grows |
| `theory_working_notes.tex` | the previous `theory.tex`, kept whole — derivations, structural facts, assumptions, open questions, refuted list | grows |
| `optimizations.md` | what clever things the code does and why they work | short |
| `working_notes.md` | the long detailed record — attempts, dead ends, reasoning | grows |
| `auditor_suggestions.md` | correctness/speed findings, per the layout doc | churns |

Plus `reference/` (the family's exact small-system values, read by the shared
harness at a fixed relative path) and `results/`, both created on first use, and
the family's code — often 1–2 Python files, more only if symmetry-exploiting code
genuinely grows heavy.

### The short/long split

`optimizations.md` and `theory.tex` are **short and current**: what is true now,
rewritten in place. `working_notes.md` and `theory_working_notes.tex` are **long
and append-only**: how we got there, including what failed.

**`theory.tex` is unstable indefinitely.** Never cite it by section or line
number — those will be silently wrong the next time it moves. Cite it by
*describing what you are pointing at*: a section title, a `\label`, or the
claim's own words. A citation a reader can search for is the only kind that
survives.

Keeping them apart is what makes either usable. A summary that accumulates
narrative stops being a summary; a record that gets tidied loses the dead ends
that were its reason for existing. When something in the long file settles,
promote it to a short one and leave the raw record behind — promote, don't move.

### Scope rule for `theory.tex` and `optimizations.md`

Family-specific content only. Anything that generalises goes up — theory to
`theory/`, tricks to the shared `OPTIMIZATIONS.md` — with a pointer left behind,
never a copy. Seven copies of one idea means seven things to re-audit and seven
chances for them to drift apart.

### `results/`

The project's deliverable is, per brief §1, a graph per (family, convergence
notion) pair. Those land in `families/<family>/results/`, created when the first
one exists rather than pre-made empty.

**Unresolved:** with up to 7 architectures × 8–9 notions, the naming convention
for results needs deciding before the first batch lands, not after. Deferred
until there's a result to name.
