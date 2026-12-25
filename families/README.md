# Circuit families

One folder per family of random circuits. A family is fixed by two choices: the
graph on which two-site Haar gates act, and the rule for which gates make up one
step. Boundary conditions are part of the graph (open chain = path, ring =
cycle).

The layer rules are:

- **edge-averaged**: each step applies one gate on a uniformly random edge.
- **alternating disjoint**: a deterministic sequence of layers of disjoint gates.
  On the star, where no two gates are disjoint, it is a fixed cyclic order of the
  spokes.
- **uniform random matching**: each layer is a uniformly random perfect matching.

Two families on the same graph with different rules are different ensembles, and
code or results for one do not carry over to the other.

## The families

Status: **complete** means the family is in the summary table
(`summary_table/table.tex`); **partial** means some results but no full set of
depth formulas; **numerical only** means exact data with no asymptotic depth
formula. "Complete" does not mean proved: each `theory.tex` states what is
proved, derived, numerical or assumed.

| folder | graph | layer rule | status |
|---|---|---|---|
| [graphs/path](graphs/path/README.md) | open chain | edge-averaged | complete |
| [brickwork/open_boundary](brickwork/open_boundary/README.md) | open chain | alternating disjoint | complete |
| [graphs/cycle](graphs/cycle/README.md) | ring | edge-averaged | complete |
| [brickwork/periodic_boundary](brickwork/periodic_boundary/README.md) | ring | alternating disjoint | complete |
| [graphs/complete](graphs/complete/README.md) | complete | edge-averaged | complete |
| [perfect_matching](perfect_matching/README.md) | complete | uniform random matching | complete |
| [graphs/star](graphs/star/README.md) | star | edge-averaged | complete |
| [spiral_staircase](spiral_staircase/README.md) | star | alternating disjoint | complete |
| [graphs/hypercube](graphs/hypercube/README.md) | hypercube | edge-averaged | complete |
| [graphs/tree](graphs/tree/README.md) | tree | edge-averaged | complete |
| [graphs/lps](graphs/lps/README.md) | LPS (Ramanujan) graph | edge-averaged | partial |
| [graphs/clique_path](graphs/clique_path/README.md) | path of cliques | edge-averaged | partial |
| [graphs/prism](graphs/prism/README.md) | prism | edge-averaged | numerical only |
| [graphs/cayley](graphs/cayley/README.md) | Cayley graph | edge-averaged | numerical only |
| [graphs/random_regular](graphs/random_regular/README.md) | random regular graph | edge-averaged | numerical only |

`graphs/clique_path` is `m` cliques of `k` sites with consecutive cliques joined
by a complete bipartite graph: high degree, but geometrically a one-dimensional
chain.

[graphs/lightcone](graphs/lightcone/README.md) is not a family. It is a study of
light cones across several families.

## Other names

Code and filenames use the folder names. `shared/registry.py` translates these
others (its `translate` function):

| family | other names |
|---|---|
| `graphs/path` | `linear` |
| `graphs/cycle` | `circle` |
| `graphs/clique_path` | `row_of_cliques` |
| `brickwork/open_boundary` | `brickwork_open` |
| `brickwork/periodic_boundary` | `brickwork_periodic` |
| `perfect_matching` | `PM`, `PCG`, `pm_ensemble` |
| `spiral_staircase` | `star_sweep` |

The bare name `brickwork` is rejected because it could mean either boundary
condition. In the literature and in some code it means the ring by default.
`perfect_matching` and `graphs/complete` use the same graph with different layer
rules.

## Inside a family folder

| file | holds |
|---|---|
| `README.md` | definition, results, assumptions, how to run |
| `theory.tex` | the statement of results, with derivations and accuracy checks |
| `theory_working_notes.tex` | longer derivations, structural facts, open questions |
| `working_notes.md` | working record, including dead ends |
| `optimizations.md` | what the code does to be fast, and why it works |
| `ensemble.py` and other `.py` | the family's code |
| `reference/` | stored values that the documents and tests use |
| `results/` | raw run outputs; not in git |

Not every folder has every file, and `perfect_matching` keeps its documents in
`docs/`. Where the working notes and `theory.tex` differ, `theory.tex` is
current.

`results/` folders hold raw outputs that are not in git, so a script that reads
them needs the producing script run first. The values the documents use are in
`reference/`. The exception is the top-level
`results/exact_weekend_2026-10-16/`, which is tracked. `brickwork/exact_results/`
holds tracked exact data as well.

Comments in the code cite `PATTERN.md`, `CONVENTIONS.md`, `ORDERING.md` and similar
files. These are process documents, kept unmaintained in
[`notes/process/`](../notes/process/).
