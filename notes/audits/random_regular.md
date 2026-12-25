# Auditor suggestions — random regular graphs

*Written by the auditors, worked by the Implementer. Per
`Planning/agent-team-layout.md`.*

Nothing yet.

## Adam Auditor, 2026-09-02 — review of commit a702a65 (ensemble.py, exact_addstrong.py, tests, registry)

*Scope per Manager's task: `families/graphs/random_regular/ensemble.py`,
`exact_addstrong.py`, `tests/test_random_regular_ensemble.py`, the registry
cell, and `results/exact_addstrong.json` (read-only, not staged). Did NOT
touch `lps/` or `working_notes.md` (another agent's active area).*

### [correctness] F-rr-1 (medium-high) — `networkx` is not a declared project dependency, and this family's determinism claim rests entirely on an undocumented networkx implementation detail

`environment.yml` floors `numpy`, `scipy`, `pytest`, `matplotlib`,
`mpmath`/`sympy`, `tectonic` — each with a stated reason — but never mentions
`networkx`, even though `ensemble.py` imports it at module level and every
number this family produces depends on `nx.random_regular_graph(d, n)`.

`ensemble.py:103-104` seeds `random.seed(seed); np.random.seed(seed)` and
then calls `nx.random_regular_graph(d, n)` with no `seed=` kwarg. I traced
this against the installed networkx (3.6.1,
`/opt/miniconda3/envs/rqc-t2`): `random_regular_graph` is decorated
`@py_random_state(2)`, and `seed=None` (the default, which is what's passed
here) resolves to *the stdlib `random` module's global instance* —
confirmed by reading `create_py_random_state`'s docstring and the decorator
source. So `random.seed(seed)` is genuinely load-bearing; `np.random.seed`
is not used by this call at all (see F-rr-2).

The problem: the exact *sequence* of `random`-module calls the Steger–Wormald
algorithm makes (`seed.shuffle(stubs)` inside `_try_creation`, retried an
unbounded number of times on `None` returns) is an implementation detail of
networkx's `random_regular_graph`, not a documented stable contract. A
networkx version bump can change the number or order of shuffle calls (e.g.
a rewritten stub-matching heuristic, an early-exit optimization, a different
internal retry cap) and silently draw a *different* graph for the same
`(n, d, seed)` under the *same* project-level seed. Nothing in this repo
pins networkx, and nothing records which version produced
`results/exact_addstrong.json` (its top-level metadata has no
`networkx_version` field). `test_same_seed_gives_same_edges` only checks
self-consistency *within one process*, on whichever networkx happens to be
importable — it cannot and does not test cross-version stability, so it will
keep passing after a networkx upgrade silently invalidates every stored
number.

**Actionable fix:** (1) add `networkx` to `environment.yml` with a floor
and a comment analogous to the numpy one, naming this exact hazard; (2)
record `networkx.__version__` in `instance_info()` or in
`exact_addstrong.py`'s output metadata, so a future re-run can detect
(not merely suspect) a version-driven graph change; (3) consider passing an
explicit `seed=random.Random(seed)` (or a numpy `Generator` per networkx's
newer `PythonRandomViaNumpyBits` path) to `random_regular_graph` rather than
relying on global-state mutation, which is orthogonal but would also make
the family's `_build` reentrant.

### [correctness] F-rr-2 (low) — `np.random.seed(seed)` is dead code, and its docstring overclaims

`ensemble.py:104` and the module docstring ("Seed both `random` and `numpy`
from `seed`") both state or imply numpy's global RNG is part of the
determinism contract. Per F-rr-1's trace, `nx.random_regular_graph(d, n)`
(called with no `seed=` kwarg) never touches `np.random` — only the stdlib
`random` module. This is harmless today (doesn't corrupt anything) but is
misleading: a future edit that changes only `np.random.seed`'s value (e.g.
believing it controls the draw) would have zero effect and no test would
catch it, since no test exercises `np.random` independently of `random`.

**Actionable fix:** either delete the `np.random.seed(seed)` line and the
"and numpy" clause in the docstring, or make it actually load-bearing by
passing it into `random_regular_graph(..., seed=<derived from np.random>)`
explicitly — don't leave a seeding call in the code that looks load-bearing
and isn't.

### [correctness] F-rr-3 (low) — dangling doc reference

`theory.tex:27` cites
`families/graphs/random_regular/README.md` for the ensemble definition; no
such file exists in this family (only `ensemble.py`'s docstring and
`working_notes.md`). Not a numeric bug — just a citation that will 404 for
the next reader.

**Actionable fix:** either write the README (mirroring another `graphs/*`
family's) or repoint the citation at `ensemble.py`'s module docstring.

### [correctness] F-rr-4 (low, informational) — `routes()`'s declared `valid_n` range (6..22) is verified only to n=16

`ensemble.py:191` declares `dense_2n` valid for `n in range(6, 23, 2)`
(6..22), but `exact_addstrong.py`'s own `NS = (6, 8, 10, 12, 14, 16)` never
runs the dense route past 16, and `results/exact_addstrong.json` has no rows
above `n=16`. I spot-checked instance *construction* (not the dense
propagation) at n=18/20/22, all four seeds — succeeds in 1-2 attempts,
Ramanujan bound holds every time — so the ensemble sampler itself is fine up
to 22; what's unverified is the `dense_2n` *exact route* claim at 18-22,
which is exactly the "verified range" distinction the brief asks for.
`theory.tex` is honest about this ("no asymptotic results exist yet");
`routes()`'s docstring is not equally explicit that only a sub-range has
been run. Low severity because it's consistent with every other family's
`routes()` convention (declaring the *theoretical* valid range, not the
*run* range) — flagging only because the brief specifically asks for this
distinction to be checked.

### Checked and found correct — no finding

- **Trivial-eigenvalue exclusion is by value, not index, and handles both
  parities correctly.** `nontrivial = eigenvalues[np.abs(np.abs(eigenvalues)
  - d) > 1e-9]` (`ensemble.py:115,161`) strips **both** `+d` and `-d` when
  both are present. Verified on a real instance: `n=6, seed=1` draws
  (deterministically) the bipartite graph `K_{3,3}`, whose spectrum is
  `{+3,0,0,0,0,-3}` — `instance_info` reports `bipartite=True,
  second_largest_abs_eigenvalue=0.0`, i.e. both `±3` were correctly excluded
  and none of the four zero eigenvalues were mistaken for trivial. The
  `1e-9` absolute tolerance is safe at these scales: eigenvalues of a
  0/1-adjacency matrix with `|λ|<=d<~23` have float noise `~1e-13`, twelve
  orders below tolerance, and accepted (Ramanujan-satisfying) instances have
  a genuine spectral gap `d - 2*sqrt(d-1)` (`0.17` at `d=3`) far above it —
  no risk of a trivial eigenvalue slipping into the nontrivial set or vice
  versa at the sizes this family runs.
- **Edge list is canonicalised.** `edges = sorted((min(u,v), max(u,v)) for
  u,v in G.edges())` (`ensemble.py:125`) — sorted tuples, deterministic
  given a fixed graph.
- **Site-sweep for the single-zero probe (task item 3) was already run and
  the spread is small.** `results/exact_addstrong.json['site_sweep']`, n=8,
  all 4 seeds, both sectors: `T_reach_max_over_sites - T_reach_site0` in
  `{0.0, 0.28, 0.90}` (same sector, `T_reach ~ 50-52`, i.e. <=1.8%) and
  `{0.0, 0.076, 1.53}` (mixed, `T_reach ~ 96-99`, i.e. <=1.6%). The fixed
  probe `b=(1<<n)-2` (site 0) is never the max over sites in this sample but
  is close to it in every case checked — the non-vertex-transitivity effect
  is real but small at n=8. Not independently re-run by me (already present
  and I reproduced the general shape via the from-scratch n=6 check below,
  not this specific sweep) — reporting the numbers already on disk, not a
  fresh independent computation of the site sweep itself.
- **`exact_addstrong.py`'s route spot-checked from scratch at n=6.** Built
  the graph via `ensemble.edges(6, d=3, seed=0)`, propagated the probe
  `b=62` through `shared.kernels.apply_layer` directly (bypassing
  `layer_matvec`/`exact_l1_curve` entirely, both sectors), and compared
  `eps(T=1) = sum|K(b,.) - pi|`: same-sign `1.827381` vs. stored
  `1.8273809523809523`, mixed `1.980952` vs. stored `1.9809523809523806` —
  agree to the full precision printed. `shared.solvers.exact_l1_curve`/
  `layer_matvec` is confirmed doing the right thing for this family, same as
  the already-audited hypercube/prism pattern.
- **`instance_info` fields are all independently sane**: spot-checked
  `n=8,seed=0`: `girth=3, second_largest_abs_eigenvalue=2.414 (=2*sqrt(2),
  the exact Ramanujan bound at d=3, i.e. this instance saturates it),
  bipartite=False, diameter=3, attempts=1` — all plausible for a random
  cubic graph on 8 vertices.
- **No `[VERIFIED]` claims exist yet for this family to check (item 5).**
  There is no `README.md` for `graphs/random_regular`, and `theory.tex`'s
  result table and all three prose sections are explicitly placeholder
  ("Nothing yet" / "---"). Nothing to audit here yet; noting it as
  unchecked-because-absent, not checked-and-clean.
- **Registry cell (`shared/registry.py`, `tests/test_registry.py`) is a
  clean, minimal addition** — one grid cell, one alias, one active-set entry,
  the pinned grid-size test bumped `11 -> 12` consistently. No finding.
- **`shared.solvers`/`shared.kernels` machinery is reused unmodified** — no
  new copy of a layer rule, no site-convention issue (no `orbits.py` in this
  family, so the F117 site-convention class does not apply here, confirmed
  by grep: no `orbits` import anywhere in `families/graphs/random_regular/`).

## Implementer, 2026-09-02 — disposition of F-rr-1..4

- **F-rr-1: applied.** Verified explicit `seed=random.Random(seed)` to
  `nx.random_regular_graph` reproduces bit-for-bit the same edge lists as
  the prior global-`random.seed` approach, for all 24 `(n,d,seed)` triples
  in `results/exact_addstrong.json` — switched `ensemble.py` to the
  explicit path (reentrant, no global-state mutation). `networkx` pinned in
  `environment.yml` at the installed `3.6.1` with the hazard stated inline.
  `networkx.__version__` now recorded in `instance_info()` (every result
  row) and in `exact_addstrong.py`'s top-level output metadata.
- **F-rr-2: applied.** Deleted the dead `np.random.seed(seed)` line and the
  "and numpy" docstring clause; module docstring rewritten to describe the
  actual (now explicit-seed) construction.
- **F-rr-3: applied.** Wrote `README.md` (definition, instance key,
  construction, site-choice spread <=1.8% at n=8, networkx determinism
  caveat, status, file index) — `theory.tex`'s existing citation to it now
  resolves; no change needed in `theory.tex` itself.
- **F-rr-4: applied.** `routes()`'s `dense_2n` entry now also declares
  `valid_n_exact_run = tuple(range(6, 17, 2))` (what
  `results/exact_addstrong.json` actually contains) alongside the existing
  `valid_n` (the constructible range, `6..22`, spot-checked separately by
  instance construction), with the distinction stated in the `note` field
  and a code comment.
- **Bonus (per task item 5): added** `test_n8_d3_seed0_edges_match_stored_fingerprint`
  to `tests/test_random_regular_ensemble.py`, pinning the n=8,d=3,seed=0
  edge list so a future networkx version drift is caught by the test suite,
  not merely suspected.

Full suite: `pytest tests/test_random_regular_ensemble.py tests/test_registry.py`
— 43 passed.
