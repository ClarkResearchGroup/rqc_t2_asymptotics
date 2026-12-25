> Working record, kept for transparency and not maintained. It may contain superseded
> statements and refer to files that are not in this repository. Current results:
> `summary_table/` and this family's `theory.tex`.

# Working notes — Cayley graphs

*Long, append-only, timestamped, messy. This file exists so the short documents
can stay short.*

## 2026-09-02 — initial build

Built the generic `Cay(G, S)` ensemble and the `S_m`-tower instance registry
(`sym_tc` default, `sym_star`, `sym_bubble`) per the handover. Group elements
are represented as permutation tuples of `range(m)`, composed via
`(g h)[i] = g[h[i]]` (matching `shared/orbits.py`'s `_compose` convention);
`G` is built by BFS closure from `S` itself using `shared.orbits.close_group`
directly (reused, not reimplemented) and asserted to have order `m!`.

Prototyped in a scratch script before writing `ensemble.py` to settle the
numbers that went into `README.md`:

- `sym_tc`, `m=3` (`n=6`): 3-regular, connected, **not bipartite** (`t` odd,
  `c`=3-cycle even -- mixed parity). `|Aut|` by closure of {3 translations +
  1 conjugation-normalizer} = 12, cross-checked against `networkx`'s
  `GraphMatcher` self-isomorphism count: 12. Match.
- `sym_tc`, `m=4` (`n=24`): 3-regular, connected, **bipartite** (`t` odd,
  `c`=4-cycle odd -- all of `S` odd). `|Aut|` = 48 by closure, `networkx`: 48.
  Match.
- `sym_star`, `m=4` (`n=24`): 3-regular (`m-1=3`), bipartite, girth 6,
  diameter 4 -- matches the handover's cited survey value. `|Aut|` = 144 (3
  translations + 5 conjugation-normalizers as generators), `networkx`: 144.
  Match.
- `sym_bubble`, `m=4` (`n=24`): 3-regular, bipartite, `|Aut|` = 48,
  `networkx`: 48. Match.

Adjacency spectral gap (second-largest `|eigenvalue|`, EXCLUDING the trivial
`+-degree` pair -- `sym_tc` at `m=4` is bipartite so `-3` is present and is
NOT the number to report):

- `sym_tc`, `n=6`: `lambda_2 = 2.0`, gap `= 1.0`.
- `sym_tc`, `n=24`: `lambda_2 = 1+sqrt(2) ~ 2.4142`, gap `~ 0.5858`.

The gap shrinks from `n=6` to `n=24`, consistent with `sym_tc` NOT being a
Ramanujan-quality expander family -- see `README.md`'s "Why this family"
section, added after a coordinator clarification mid-task asking for this
comparison to be made explicit and honest rather than implied.

`exact_addstrong.py` mirrors `families/graphs/hypercube/exact_addstrong.py`
exactly (same `b`, same `eps`, same `shared.solvers.exact_l1_curve` route);
ran `sym_tc` at `n=6` (both sectors, sub-second) and `n=24` (both sectors,
budgeted at 20 min/sector) in the background while the rest of the family
scaffold was written. See `results/exact_addstrong.json` for what landed and
this file's next entry (if any) for whether n=24 finished within budget.

## 2026-09-02 — exact_addstrong result

`n=6` (both sectors) ran in milliseconds. `n=24` `same`-sector ran to
completion (`T_reach(1e-3) = 196.13`, `eps_final ~ 9.9e-5`, `T_final = 258`)
but took `1232.4s` -- past the script's `20*60 = 1200s` per-sector budget --
so, per the handover ("stop it if it exceeds 20 min; report what you got"),
`mixed` at `n=24` was NOT attempted; the script stopped after `same`. Peak
RSS for the whole run: 483 MB (`/usr/bin/time -l`), comfortably under the
3 GiB ceiling. See `results/exact_addstrong.json`.

## 2026-09-02 — registry wired; mixed n=24 launched

`shared.registry` cell `('cayley', 'edge_averaged')` is live: `cayley` added
to `CONNECTIVITIES`, `GRID`, `ACTIVE`, and `ALIASES`, exactly mirroring how
`prism` was added in `0746b56`. `families/README.md`'s taxonomy tree and grid
table both have a `cayley` row now. `tests/test_registry.py`'s filled-cell
pin moved from 10 to 11. `R.load(('cayley', 'edge_averaged')).routes()`
resolves; `tests/test_registry.py tests/test_cayley_ensemble.py
tests/test_prism_ensemble.py` all pass (64 tests).

`exact_addstrong.py` gained minimal `--instance`/`--n`/`--sector` CLI flags
(`run_single`/`load_out`) so a single row can be appended to
`results/exact_addstrong.json` without recomputing the others -- needed
because `n=6` (both sectors) and `n=24`/`same` are already on disk, and only
`n=24`/`mixed` (the point the previous entry left undone, past the 20-min
budget on `same` alone) was still missing. With no flags `main()` is
unchanged.

Launched detached:

```
nohup python families/graphs/cayley/exact_addstrong.py \
  --n 24 --sector mixed \
  > families/graphs/cayley/results/exact_mixed_n24.log 2>&1 &
```

PID `46931`, log `families/graphs/cayley/results/exact_mixed_n24.log`.
Expected ~20-25 min (the `same`-sector run at the same `n` took 1232s) and
under 1 GiB RSS (`same` peaked at 483 MB). On completion it will merge a
`sym_tc n=24 mixed` row into `results/exact_addstrong.json` alongside the
three rows already there, leaving them untouched.
## 2026-09-02 argmax_check.py

Verify/refute: is the fixed probe b=(1<<n)-2 the argmax over all 2^n labels for additive_strong, per sector? (2 row(s), `families/graphs/cayley/results/argmax_check.json`)

- n=6 same: single-zero is NOT the argmax: true max T_reach=51 (label: all-zero) vs probe T_reach=31 (ratio 1.645x)
- n=6 mixed: single-zero (this site) IS the argmax (T_reach=62, tied with the global max)



# Earlier README text (archived)

# Cayley graphs (generic `Cay(G, S)`)

**Status:** scaffold: ensemble + tests, one exact data point. `ensemble.py`
builds `Cay(G, S)` for a pluggable group `G` (given as permutations) and
symmetric generating set `S` (`m_of`, `edges`, `layers`,
`LAYER_RULE='edge_averaged'`, `routes()`, `automorphism_generators()`), with a
small named-instance registry (`INSTANCES`: `sym_tc` default, `sym_star`,
`sym_bubble`) instantiating the default instance family, the bounded-degree
Cayley graphs of the symmetric groups `S_m`. `tests/test_cayley_ensemble.py`
checks vertex count, regularity, connectivity, bipartiteness (computed, not
assumed), the automorphism generators, the automorphism group order (cross-
checked against `networkx`), and `sym_star`'s girth/diameter at `n=24`.
`families/graphs/cayley/results/exact_addstrong.json` has the exact
`additive_strong` `T_reach` for `sym_tc` at `n=6` (both sectors) and `n=24`
(`same` sector only -- it ran to completion but past the script's 20-minute
per-sector budget, `1232s`, so `mixed` at `n=24` was not attempted; see that
file).

## Spectral gap (2026-11-02)

Exact, `q = 2`, `R = n(1-lambda_1)`, from folded Walsh blocks lumped by `Aut`
(`families/graphs/walsh_consequences.py`, stages `core`, `big`). `lambda_1` is the
even class's top and `Aut`-invariant at every `n`, `q`, so the lump is exact for it
(`thm:glperron`, `theory/gap_lower_bound.tex`). `R_odd` is the top of the
`Aut`-invariant odd sector; the true odd top is not covered. `R_J` is the rigorous lower
bound from the exact edge profile.

| instance | `n` | `d` | `R` | `R_odd` | `R_J` |
|---|---|---|---|---|---|
| `sym_tc` | 6 | 3 | `0.781124` | -- | `0.698980` |
| `sym_tc` | 24 | 3 | `0.879156` | `0.880358` | `0.745676` |
| `sym_bubble` | 24 | 3 | `0.879156` | `0.880358` | `0.745676` |
| `sym_star` | 24 | 3 | `0.908420` | `0.908860` | `0.849237` |

`sym_tc` at `n=6` is the prism `Y_3`. At `n=24` it is isomorphic to `sym_bubble`,
the truncated octahedron (`networkx.is_isomorphic`), so `n=24` has two distinct graphs,
not three. Every degree-3 instance has `0.4 <= R <= 0.9956 + 3n 2^-n` (`cor:glmincut`
with Mader's theorem, `thm:glupper`).

**`sym_star` and `sym_bubble` have growing degree** (`d = m-1`), are vertex-transitive,
and satisfy (E) of `thm:gluniv` [D]. Let `b(A)` be the edge boundary, `w = |A| <= n/2`.

- `sym_star` has no 4-cycles (girth 6), so its mean internal degree on `A` is
  `<= 1 + sqrt w`, and `b(A) >= w(d/2 - 1)` for `w <= d^2/4`. Above that use
  `b(A) >= (d - a_2) w/2`, with `d - a_2 = 1`.
- `sym_bubble` is a partial cube (labels are inversion sets), so Harper's bound gives
  `b(A) >= w(d - log2 w)`. Above `w = 2^(d/2)` use the spectral bound, with
  `d - a_2 = 2(1 - cos(pi/m))`.

The two spectral gaps are [imported], and match the adjacency spectrum at `m = 4..7`. The
set-size bounds were checked on all `2^24` subsets at `m = 4`. So as `m -> infinity`
`R -> 6/5`, `thm:glamp` gives `c_1(0)/n -> 3/4`, and `prop:glmirror`,
`cor:glwilson` and `cor:glstrongrel` hold; `c(G) -> 12/25` (`0.5050`, `0.5135` at `m = 7`).
**None of these limits is tested:** `m = 4` has `d = 3` and is far off (`P_1 = 0.247`
against `0.5`, `c_1(0)/n = 1.14` against `0.75` on `sym_star`). `sym_tc` has fixed
degree and `sec:glamp`'s theorems do not apply to it.

Not yet wired into `shared.registry`: this folder was built by an agent
forbidden from touching `shared/registry.py` (a concurrent edit was in
flight); see `EXACT REGISTRY LINES TO ADD` below for what a human applies
after that lands.

## Definition

Fix a finite group `G` given as permutations of `m` points `0, ..., m-1`, and
a symmetric generating set `S subset G` (`S = S^{-1}`, identity excluded).
`Cay(G, S)`: one vertex per group element (`n = |G|`), edges `g ~ g s` for
`s in S` -- **right multiplication**. `|S|`-regular by construction (`S`
symmetric and identity-free, so no self-loops and no double edges once `S`
has no element of order 2 counted twice).

`G` is built by BFS closure from `S` itself (`shared.orbits.close_group`),
and its order is asserted against the expected `|G|` before anything else
runs.

Per `families/README.md`, placed in the `edge-averaged` column: one edge
drawn uniformly per layer, one Haar two-site gate, same layer rule as
`complete`/`star`/`path`/`cycle`/`prism`/`lps`/`hypercube`.

## The `S_m` tower: three instances

All three below are on `G = S_m`, `n = |G| = m!`. Pass `instance=` to every
function in `ensemble.py` (default `'sym_tc'`).

| instance | `S` | degree | `n` |
|---|---|---|---|
| `sym_tc` (default) | `{t, c, c^{-1}}`, `t=(0 1)`, `c` the `m`-cycle | 3 (`m>=3`) | `6, 24, 120, 720` |
| `sym_star` | star transpositions `{(0 i) : i=1..m-1}` | `m-1` | `m!` |
| `sym_bubble` | adjacent transpositions `{(i,i+1) : i=0..m-2}` | `m-1` | `m!` |

Members within numerical reach (dense `2^n`-state propagation): `n=6`
(`m=3`) and `n=24` (`m=4`). `n=120` (`m=5`) needs an orbit-lumped route,
following `families/graphs/lps`'s pattern, not attempted here.

## Why this family

The goal this instance family is built to serve: a **constant-degree** graph
that is **not geometrically local in any finite dimension** -- unlike `path`,
`cycle`, `prism` (all locally `d`-dimensional lattices) it has no notion of
"nearby" vertices being close in any fixed-dimensional embedding, since `S_m`
itself does not embed that way. A Ramanujan-quality spectral gap (the LPS
construction's defining property) is preferred where available but is NOT
required for this family's purpose; `sym_tc` is included specifically as the
**non-expander constant-degree baseline** against `graphs/lps`.

`sym_tc` is honestly NOT Ramanujan. Measured (adjacency spectrum, excluding
the trivial `+-|S|` pair):

| `n` | `m` | degree | `lambda_2` (second-largest `|eigenvalue|`, trivial pair excluded) | gap `= deg - lambda_2` |
|---|---|---|---|---|
| 6 | 3 | 3 | `2.0000` | `1.0000` |
| 24 | 4 | 3 | `2.4142` (`= 1 + sqrt(2)`) | `0.5858` |

The gap is *shrinking* with `m`, not converging to a positive Ramanujan-style
constant -- consistent with the generic expectation that a "natural" small
generating set of `S_m` (a transposition plus a long cycle) gives a spectral
gap decaying polynomially in `m`, not a family-wide constant. The genuinely
expander-quality Cayley towers on record here -- `graphs/lps` (`PSL(2,p)` with
the LPS generating set) and, in the literature, `SL(2, Z_p)` with Margulis
generators -- all have **sparse `n` ladders**: their vertex counts jump by
large multiplicative factors between consecutive primes/moduli, not the dense
`m!` tower this family walks. `sym_tc`/`sym_star`/`sym_bubble` trade the
Ramanujan property for a dense, easy-to-enumerate `n`-ladder (`6, 24, 120,
720, ...`) and constant degree; `graphs/lps` is the family to consult for the
expander-quality comparison point.

## Aliases elsewhere

`Cayley graph`, `Cay(G,S)`. `sym_tc`, `sym_star`, `sym_bubble` are this
repo's names; the underlying constructions (a transposition + long cycle;
star transpositions; adjacent/bubble-sort transpositions) are standard
generating sets for `S_m` in the group-theory and interconnection-network
literature (the star and bubble-sort networks by those names specifically).

## Files

- `ensemble.py` -- the construction (`m_of`, `edges`, `layers`,
  `LAYER_RULE`, `routes()`, `automorphism_generators()`, `INSTANCES`).
- `exact_addstrong.py` -- exact (no truncation) `additive_strong` `T_reach`
  for `sym_tc` at `n=6` and `n=24`, mirroring
  `families/graphs/hypercube/exact_addstrong.py`.
- `tests/test_cayley_ensemble.py` (repo-level `tests/`, not under this
  folder -- see `CONVENTIONS.md`) -- structural, layer-shape, spectral,
  automorphism-group and (for `sym_star`) girth/diameter checks.
- `theory.tex` -- statement of results; currently a stub, no results yet.
- `theory_working_notes.tex` -- derivations, assumptions, open questions;
  currently a stub.
- `optimizations.md` -- family-specific tricks; currently a stub.
- `working_notes.md` -- the long append-only record; currently a stub.
- `auditor_suggestions.md` -- correctness/speed findings; currently a stub.
- `results/exact_addstrong.json` -- the exact `additive_strong` `T_reach`
  data point(s) (gitignored data, generated by `exact_addstrong.py`).

## `EXACT REGISTRY LINES TO ADD` (not applied by this agent -- see status)

`shared/registry.py` is being edited concurrently by another agent (adding a
`prism` cell); as of this writing its `CONNECTIVITIES` reads `('path',
'cycle', 'complete', 'star', 'lps', 'hypercube', 'prism')`, its `GRID` has
`('prism', 'edge_averaged'): 'graphs/prism'`, etc. Add `cayley` the same way,
alongside `prism`, once that lands:

```python
CONNECTIVITIES = ('path', 'cycle', 'complete', 'star', 'lps', 'hypercube',
                   'prism', 'cayley')
...
GRID = {
    ...
    ('prism', 'edge_averaged'): 'graphs/prism',
    ('cayley', 'edge_averaged'): 'graphs/cayley',
}
...
ACTIVE = frozenset({..., ('prism', 'edge_averaged'),
                    ('cayley', 'edge_averaged')})
...
ALIASES = {
    ...
    'prism': ('prism', 'edge_averaged'),
    'cayley': ('cayley', 'edge_averaged'),
}
```

In `families/README.md`'s taxonomy tree, add `graphs/cayley/` next to
`hypercube/`; in its grid table, add a `cayley` row: `| cayley |
`graphs/cayley` | — | — |`.
