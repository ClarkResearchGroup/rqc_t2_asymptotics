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
