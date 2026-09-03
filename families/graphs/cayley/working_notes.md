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
nohup /opt/miniconda3/envs/rqc-t2/bin/python families/graphs/cayley/exact_addstrong.py \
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

