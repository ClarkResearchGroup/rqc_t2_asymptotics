#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
The random `d`-regular Ramanujan-conditioned graph ensemble.

Ported from the user's `graph_convergence.py` (`random_ramanujan`).  A member
at qubit count `n` is not a single graph: it is **one instance**, drawn by a
rejection sampler and identified by the pair `(d, seed)`.

CONSTRUCTION (`_build`).  Build a private `random.Random(seed)` instance and
pass it explicitly as `seed=` to networkx (per its docstring: "seed :
integer, random_state, or None" -- an int-seeded `random.Random` is accepted
directly and used as the RNG for that call, not the stdlib global instance),
then loop up to `MAX_ATTEMPTS = 10000` times:

  1. `G = networkx.random_regular_graph(d, n, seed=rng)` (uses the
     call-local RNG, not global state);
  2. require `G` connected -- **retry on failure, never assert** (a
     disconnected draw is an ordinary, expected outcome of the sampler, not a
     bug);
  3. `eigenvalues = eigvalsh(adjacency(G))`; the two eigenvalues equal to
     `+-d` in absolute value are the *trivial* pair (the all-ones Perron mode,
     always present at `+d`, and `-d` iff `G` is bipartite) -- every other
     eigenvalue is *nontrivial*;
  4. accept iff every nontrivial eigenvalue has `|lambda| <= 2*sqrt(d-1)`,
     the Ramanujan bound (Alon--Boppana asymptotic optimum, `d`-regular).

F-rr-1 (2026-09-02, correctness audit): verified the explicit-`seed=`
call-local-RNG path reproduces, bit-for-bit, the same edge lists as the
prior `random.seed(seed); nx.random_regular_graph(d, n)` global-state
approach for all 24 `(n, d, seed)` triples already on disk in
`results/exact_addstrong.json` -- see `auditor_suggestions.md`. Switched to
the explicit path since it verified clean; `networkx.__version__` is now
recorded in `instance_info()` so a future networkx upgrade that changes the
Steger-Wormald draw is *detected*, not merely suspected.

The accepted graph's sorted edge list is cached under `(n, d, seed)`;
everything downstream (`edges`, `layers`, `instance_info`) reads the cache
rather than re-sampling, so calling any of them twice on the same key is free
and, more importantly, DETERMINISTIC -- a second call cannot silently draw a
different graph.

WHY SEEDED INSTANCES, NOT A CANONICAL GRAPH.  Every other `graphs/*` cell
(`path`, `cycle`, `complete`, `star`, `prism`, `hypercube`, `lps`, `cayley`)
names one specific graph at each `n`.  This family cannot: "a random
3-regular Ramanujan graph on n vertices" is a *distribution*, not a graph, and
collapsing it to "the first one the sampler finds" would silently pick
whichever instance the default seed happens to draw and report it as if it
were canonical. The instance key is `(d, seed)` instead, and every result row
this family produces carries its seed explicitly -- see `README.md` "why this
family" for the consequence: curves are reported per seed and as
mean/min/max over seeds, never as a single instance.

`n` VS `d`.  `n` is the qubit count (vertex count), matching every other
family's convention. `d` needs `n * d` even for a `d`-regular graph on `n`
vertices to exist at all; the default `d = 3` therefore needs `n` even.

MODULE-LEVEL DEFAULTS, LOOKED UP AT CALL TIME.  `edges`/`layers`/
`instance_info` all take `d=None, seed=None` and resolve `None` to
`DEFAULT_D`/`DEFAULT_SEED` *inside the function body* (not as literal default
values bound at `def` time), specifically so an external driver that has no
other way to plumb a seed through -- e.g.
`families/graphs/lps/rank_r_sweep_local.py`, which calls a family's `layers`
with only `n` -- can select an instance by setting
`ensemble.DEFAULT_SEED = 1` before calling, and get that seed rather than
always `0`. A literal `seed=0` default would not be overridable this way: it
is bound once, at import, and a later assignment to the module attribute
would never be re-read.
"""

import random

import networkx as nx
import numpy as np

#: Axis 2 of the registry grid.
LAYER_RULE = 'edge_averaged'

#: `random_regular_graph(d, n)` requires `n*d` even and `d < n`; this sampler
#: needs a connected, near-Ramanujan draw on top of that, which is why the
#: retry budget below exists.
MAX_ATTEMPTS = 10000

#: The instance-selection defaults, looked up at call time (module docstring
#: "MODULE-LEVEL DEFAULTS") so an external driver can select an instance by
#: assigning to these names before calling `edges`/`layers`/`instance_info`.
DEFAULT_D = 3
DEFAULT_SEED = 0

#: `(n, d, seed) -> dict(edges=..., eigenvalues=..., attempts=..., graph=...)`
#: Unbounded on purpose: the keys actually touched are a handful of `(n, d,
#: seed)` triples per run, never enough to matter.
_CACHE = {}


def _resolve(d, seed):
    return (DEFAULT_D if d is None else d), (DEFAULT_SEED if seed is None else seed)


def _build(n, d, seed):
    key = (n, d, seed)
    if key in _CACHE:
        return _CACHE[key]
    if n < 1:
        raise ValueError(f'random_regular needs n >= 1, got n={n}')
    if d < 1:
        raise ValueError(f'random_regular needs d >= 1, got d={d}')
    if d >= n:
        raise ValueError(f'random_regular needs d < n, got d={d}, n={n}')
    if (n * d) % 2 != 0:
        raise ValueError(
            f'random_regular needs n*d even (a d-regular graph on n '
            f'vertices needs an even number of half-edges), got '
            f'n={n}, d={d}')

    rng = random.Random(seed)

    bound = 2.0 * np.sqrt(d - 1) if d >= 1 else 0.0
    G = None
    attempts = 0
    for attempts in range(1, MAX_ATTEMPTS + 1):
        candidate = nx.random_regular_graph(d, n, seed=rng)
        if not nx.is_connected(candidate):
            continue                                    # retry, never assert
        A = nx.to_numpy_array(candidate)
        eigenvalues = np.linalg.eigvalsh(A)
        nontrivial = eigenvalues[np.abs(np.abs(eigenvalues) - d) > 1e-9]
        if nontrivial.size == 0 or np.all(np.abs(nontrivial) <= bound + 1e-9):
            G = candidate
            break
    if G is None:
        raise RuntimeError(
            f'random_regular(d={d}, seed={seed}, n={n}): no connected, '
            f'Ramanujan-bound-satisfying instance found in {MAX_ATTEMPTS} '
            f'attempts')

    edge_list = sorted((min(u, v), max(u, v)) for u, v in G.edges())
    result = dict(edges=edge_list, eigenvalues=eigenvalues, attempts=attempts,
                 graph=G)
    _CACHE[key] = result
    return result


def edges(n, d=None, seed=None):
    """ The `n*d/2` edges of this instance's graph, as `(i, j)` with `i < j`,
    sorted. Cached per `(n, d, seed)` -- see module docstring. """
    d, seed = _resolve(d, seed)
    return _build(n, d, seed)['edges']


def layers(n, d=None, seed=None):
    """ One depth step, as the gate-set MIXTURE `shared.kernels.apply_layer`
    wants: `[[e] for e in edges]`, the same shape `path`/`cycle`/`prism`/
    `hypercube`/`lps`/`cayley` produce. """
    return [[e] for e in edges(n, d, seed)]


def instance_info(n, d=None, seed=None):
    """ Per-instance diagnostics, recorded alongside every result row so a
    small-`n` non-expander instance (the Ramanujan bound is asymptotic; at
    small `n` the accepted draw can still be a poor expander in absolute
    terms) is visible rather than silently averaged away.

    Returns girth, the adjacency second-largest |eigenvalue| among nontrivial
    eigenvalues, the Ramanujan bound `2*sqrt(d-1)`, whether the instance is
    bipartite, how many sampler attempts it took, and the diameter.
    """
    d, seed = _resolve(d, seed)
    built = _build(n, d, seed)
    G = built['graph']
    eigenvalues = built['eigenvalues']
    bound = 2.0 * np.sqrt(d - 1) if d >= 1 else 0.0
    nontrivial = eigenvalues[np.abs(np.abs(eigenvalues) - d) > 1e-9]
    second_largest_abs = (float(np.max(np.abs(nontrivial)))
                          if nontrivial.size else 0.0)
    return dict(
        n=n, d=d, seed=seed,
        girth=int(nx.girth(G)),
        second_largest_abs_eigenvalue=second_largest_abs,
        ramanujan_bound=float(bound),
        satisfies_ramanujan_bound=bool(second_largest_abs <= bound + 1e-9),
        bipartite=bool(nx.is_bipartite(G)),
        attempts=int(built['attempts']),
        diameter=int(nx.diameter(G)),
        networkx_version=nx.__version__)


def routes():
    """ The named routes producing a number for this family, with the `n`
    range each is valid on (`CONVENTIONS.md` section 3). Mirrors
    `graphs/cayley.routes()`'s `dense_2n` entry.

    NOTE ON INSTANCES: unlike every other `graphs/*` cell, `valid_n` here
    names sizes at which *an* instance can be built for the default `(d,
    seed)`, not a single canonical graph -- every recorded value must also
    carry its `seed` (module docstring "WHY SEEDED INSTANCES").
    """
    return {
        'dense_2n': {
            'what': 'full 2^n label kernel, layer applied as a mixture over '
                    'the n*d/2 edges of one random d-regular, Ramanujan-'
                    'bound-satisfying instance, drawn by rejection sampling '
                    'and keyed by (d, seed)',
            # F-rr-4 (correctness audit, 2026-09-02): 'valid_n' names the
            # THEORETICAL range -- construction (ensemble.py's rejection
            # sampler) is spot-checked to work up to n=22, all four default
            # seeds, in 1-2 attempts each. It is NOT the range this route has
            # actually been RUN at: exact_addstrong.py's own NS stops at 16,
            # and results/exact_addstrong.json has no row above n=16. See
            # 'valid_n_exact_run' for what is actually on disk.
            'valid_n': tuple(range(6, 23, 2)),          # d=3 needs n even
            'valid_n_exact_run': tuple(range(6, 17, 2)),  # on disk today
            'exact': True,
            'note': 'instances are keyed by seed: two calls with different '
                    'seeds at the same n are different graphs, and a '
                    'reported value is only reproducible together with its '
                    '(d, seed). Cost is (n*d/2) * 2^n per depth -- linear in '
                    'the mixture size, same as path/cycle/lps/hypercube/'
                    'prism/cayley; the wall is 2^n memory. valid_n is the '
                    'constructible range (verified by instance construction '
                    'alone, not by running this route); valid_n_exact_run is '
                    'what results/exact_addstrong.json actually contains.',
        },
    }
