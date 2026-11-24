#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
The family registry: which circuit families exist, and how shared code reaches
one without knowing anything about it.

A family is identified by its **coordinates on the two-axis grid** --
`(connectivity, layer_rule)` -- not by a string that happens to be a folder
name.  `families/README.md` is the authoritative statement of that grid and of
why the folder tree cannot carry it (a tree has one nesting order; the taxonomy
has two axes).  This module is the executable half of the same table.

WHY A REGISTRY AT ALL.  Upstream's `tools/eight_notions.py` contains

    def architectures(n):
        out = {'linear': ..., 'circle': ..., 'complete': ..., 'star': ...,
               'brickwork': ...}
        if n % 2 == 0:
            out['pcg'] = pcg_layers(n)
        return out

-- a hard-coded menu of six families, built eagerly, inside the module that
defines what a convergence notion *is*.  Every consequence of that is on
record: adding a family means editing a solver; the layer generators are
duplicated in three other modules; and `perfect_matchings` is defined twice more
elsewhere in the same repo.  `SOURCE_INVENTORY.md` section 6 lists it among the
imports needing surgery, `CONVENTIONS.md` section 2 assigns the pieces, and this
file is where the menu lands: as **data**, outside the solvers, keyed by
coordinates.

DEPENDENCY DIRECTION.  `shared/` must not import `families/`.  So this module
holds the grid and the *dotted module path* of each family, and imports it
lazily on request; the family module is what supplies the callables
(`CONVENTIONS.md` section 3).  A family therefore appears here as one row of a
table, and adding one is a data change plus a family folder -- never an edit to
a solver.

WHAT IS DELIBERATELY ABSENT.  Six of the seven cells are **declared but not
implemented**, and asking for one raises.  Their destinations are settled but
nobody is studying them, and porting code into an empty folder is how a repo
acquires unmaintained code (`TASKS.md`, A2).  A declared-and-raising cell is
worth more than a ported-and-rotting one: it names the family, fixes its
coordinates, and says precisely what is missing.

PROVENANCE.  The *content* is adapted from `tools/eight_notions.py` of
`graph_t2_simplified` (read-only) and from the graph constructors in its
`tools/graphs.py`.  The *structure* is not adapted from anything -- upstream has
no registry, and the schema here is `families/README.md`'s grid, which is ours.
Upstream names are translated on the way in (`translate`), never propagated.
"""

import importlib

#: Axis 1 of the grid: which graph the gates live on.  Boundary condition is
#: NOT a third axis -- it is a choice within connectivity, open selecting
#: `path` and periodic selecting `cycle`.
CONNECTIVITIES = ('path', 'cycle', 'complete', 'star', 'lps', 'hypercube',
                  'prism', 'cayley', 'random_regular', 'tree', 'clique_path')

#: Axis 2: how a layer is drawn from that graph.  This column is doing real
#: work: `graphs/path` and `brickwork/open_boundary` share a connectivity and
#: are different ensembles, because one draws gates sequentially and i.i.d.
#: while the other applies alternating disjoint layers.
#:
#: HOW REAL: measured at n=4, q=2, `graphs/complete` against `perfect_matching`
#: -- same graph, same six edges, different rule -- `||dK||_max = 0.81`, and the
#: additive error differs by a factor rising from 2.6 at T=2 to 64 at T=12.  A
#: different decay rate, not a different constant.  And it is silent: the wrong
#: operator is row-stochastic, non-negative and has the same Haar limit, so
#: every assert-oracle passes (correctness audit F3; `tests/test_layer_rules.py`
#: pins it).  That is why a family must DECLARE its rule and why there is no
#: default.
LAYER_RULES = ('edge_averaged', 'alternating_disjoint',
               'uniform_random_matching')

#: `layer_rule -> the shared applier that implements it`, as a dotted name.
#: `None` means declared but not implemented.
#:
#: `shared.kernels.apply_layer` is general -- a mixture of simultaneous gate
#: sets covers all three rules -- so what is missing for the other two is not
#: an operator but the LAYER SPEC each one produces, which is family code.
#: `alternating_disjoint` additionally needs depth-dependent layers (the
#: depth-T kernel is an alternating product, not a power), which no caller
#: here supports yet.
LAYER_RULE_APPLIERS = {
    'edge_averaged': 'shared.kernels.apply_row_transfer',
    'alternating_disjoint': None,
    'uniform_random_matching': 'shared.kernels.apply_layer',
}

#: `(connectivity, layer_rule) -> family folder`, relative to `families/`.
#: The nine filled cells of a 6x3 grid; the empty ones are empty on
#: purpose and adding to them is a deliberate decision, not a side effect of
#: finding an architecture in a source repo.
GRID = {
    ('path', 'edge_averaged'): 'graphs/path',
    ('cycle', 'edge_averaged'): 'graphs/cycle',
    ('complete', 'edge_averaged'): 'graphs/complete',
    ('star', 'edge_averaged'): 'graphs/star',
    ('lps', 'edge_averaged'): 'graphs/lps',
    ('hypercube', 'edge_averaged'): 'graphs/hypercube',
    ('prism', 'edge_averaged'): 'graphs/prism',
    ('cayley', 'edge_averaged'): 'graphs/cayley',
    ('random_regular', 'edge_averaged'): 'graphs/random_regular',
    ('tree', 'edge_averaged'): 'graphs/tree',
    ('clique_path', 'edge_averaged'): 'graphs/clique_path',
    ('path', 'alternating_disjoint'): 'brickwork/open_boundary',
    ('cycle', 'alternating_disjoint'): 'brickwork/periodic_boundary',
    ('complete', 'uniform_random_matching'): 'perfect_matching',
    ('star', 'alternating_disjoint'): 'spiral_staircase',
}

#: Which cells have code behind them.  `perfect_matching` was the one to
#: activate first -- it is the active phase -- and activating it meant writing
#: `families/perfect_matching/ensemble.py` with `LAYER_RULE`, `layers(n)` and
#: `routes()` and adding its cell here.  The other six remain declared and
#: raising: listing a cell as active before its module exists would turn a
#: missing file into a mid-sweep failure instead of an up-front one.
#:
#: `ACTIVE` is the set a sweep over "every family we can run" should iterate;
#: `GRID` is the set a taxonomy question should consult.  They are separate on
#: purpose -- see `active()`.
#:
#: The two `alternating_disjoint` cells are active while
#: `LAYER_RULE_APPLIERS['alternating_disjoint']` is still `None`, and that is
#: consistent rather than an oversight: `ACTIVE` says the family module exists
#: and satisfies the interface, `LAYER_RULE_APPLIERS` says a SHARED applier is
#: wired to the rule.  Brickwork's depth-cycle driver lives at
#: `families/brickwork/cycle_driver.py` pending promotion to
#: `shared.kernels.apply_cycle`; until it is promoted, `applier_for` correctly
#: refuses, and its refusal message already names this exact gap.
ACTIVE = frozenset({('complete', 'uniform_random_matching'),
                    ('path', 'edge_averaged'),
                    ('cycle', 'edge_averaged'),
                    ('complete', 'edge_averaged'),
                    ('path', 'alternating_disjoint'),
                    ('cycle', 'alternating_disjoint'),
                    ('star', 'edge_averaged'),
                    ('lps', 'edge_averaged'),
                    ('hypercube', 'edge_averaged'),
                    ('prism', 'edge_averaged'),
                    ('cayley', 'edge_averaged'),
                    ('random_regular', 'edge_averaged'),
                    ('tree', 'edge_averaged'),
                    ('clique_path', 'edge_averaged'),
                    ('star', 'alternating_disjoint')})

#: Upstream and literature names -> our coordinates.  Translation happens once,
#: here, on import; a source-repo name never propagates into our code or our
#: filenames.  `families/README.md` carries the same table in prose and is
#: authoritative -- `tests/test_registry.py` checks the two agree with the
#: folder tree, because an alias table that drifts is worse than none.
#:
#: NOTE the shape of the `brickwork` entry.  Upstream has ONE name for what we
#: call two families, separated by a `periodic=True/False` keyword.  A single
#: alias would therefore have to pick one and silently discard the other, so
#: both spellings are listed and the bare name is deliberately NOT an alias --
#: `translate('brickwork')` raises rather than guessing.  This is the clearest
#: single case of a source-repo name that does not survive translation.
ALIASES = {
    'linear': ('path', 'edge_averaged'),
    'path': ('path', 'edge_averaged'),
    'circle': ('cycle', 'edge_averaged'),
    'cycle': ('cycle', 'edge_averaged'),
    'complete': ('complete', 'edge_averaged'),
    'star': ('star', 'edge_averaged'),
    'lps': ('lps', 'edge_averaged'),
    'hypercube': ('hypercube', 'edge_averaged'),
    'prism': ('prism', 'edge_averaged'),
    'cayley': ('cayley', 'edge_averaged'),
    'random_regular': ('random_regular', 'edge_averaged'),
    'tree': ('tree', 'edge_averaged'),
    'clique_path': ('clique_path', 'edge_averaged'),
    'row_of_cliques': ('clique_path', 'edge_averaged'),
    'brickwork_open': ('path', 'alternating_disjoint'),
    'brickwork_periodic': ('cycle', 'alternating_disjoint'),
    'spiral_staircase': ('star', 'alternating_disjoint'),
    'star_sweep': ('star', 'alternating_disjoint'),
    'pcg': ('complete', 'uniform_random_matching'),
    'pm': ('complete', 'uniform_random_matching'),
    'pm_ensemble': ('complete', 'uniform_random_matching'),
    'perfect_matching': ('complete', 'uniform_random_matching'),
}

#: The names a family module must expose, per `CONVENTIONS.md` section 3, plus
#: `LAYER_RULE`.
#:
#: **`LAYER_RULE` is required and has no default.**  A family that has not
#: declared its rule fails to resolve rather than quietly receiving
#: edge-averaging, because receiving the wrong rule is numerically silent (see
#: `LAYER_RULES`).  `load` checks the declaration against the family's
#: coordinates, so the module and the grid cannot disagree.
#:
#: `layers` and `routes` are required of every family; `mean_map` and
#: `label_claim` are required only by the approximation route that reads them,
#: so they are checked when asked for and not at import.
REQUIRED = ('LAYER_RULE', 'layers', 'routes')
OPTIONAL = ('mean_map', 'label_claim')


class LayerRuleNotImplemented(NotImplementedError):
    """ The rule is on the grid's second axis but no applier is wired to it. """


class FamilyNotImplemented(NotImplementedError):
    """ The cell is on the grid but has no code behind it -- on purpose.

    Distinct from `KeyError` (not a family at all) because the two want
    different responses: an unknown name is a typo or an untranslated upstream
    alias, while this is a deliberate scope decision recorded in `TASKS.md`.
    """


def cells():
    """ Every declared family, as `(connectivity, layer_rule)` pairs. """
    return tuple(sorted(GRID))


def folder(cell):
    """ The family's folder under `families/`, e.g. `graphs/path`. """
    if cell not in GRID:
        raise KeyError(
            f'{cell!r} is not a declared family. Declared cells are '
            f'{cells()}; the empty cells of the grid are empty deliberately '
            f'(see families/README.md).')
    return GRID[cell]


def module_name(cell):
    """ The dotted path of the family's Python package.

    Derived from the folder rather than stored, so the two cannot drift.  The
    module itself may not exist: `load` is where that is discovered, with a
    message that says which folder to look in.
    """
    return 'families.' + folder(cell).replace('/', '.') + '.ensemble'


def translate(name):
    """ An upstream or literature name -> our coordinates.

    Raises on anything unlisted, including the bare name `brickwork`, which
    upstream uses for two of our families at once.  Raising is the point: a
    silent rename is how two names for one thing become two half-implementations
    of one thing, and a silent *guess* is worse.  Extend `ALIASES` when a new
    spelling turns up, and extend the table in `families/README.md` with it.
    """
    key = str(name).strip().lower()
    if key not in ALIASES:
        extra = ''
        if key == 'brickwork':
            extra = (" Upstream's `brickwork` is TWO families here, separated "
                     "by its `periodic` keyword: use 'brickwork_open' or "
                     "'brickwork_periodic'.")
        raise KeyError(f'unknown family name {name!r}.{extra} Known aliases: '
                       f'{sorted(ALIASES)}.')
    return ALIASES[key]


def applier_for(layer_rule):
    """ The shared applier implementing `layer_rule`, imported by name.

    Raises for a rule with no applier rather than falling back to one that
    exists.  There is no sensible fallback: the three rules are three different
    operators, and substituting one for another changes the decay rate while
    leaving every structural check satisfied.
    """
    if layer_rule not in LAYER_RULE_APPLIERS:
        raise KeyError(f'{layer_rule!r} is not one of the declared layer rules '
                       f'{LAYER_RULES}')
    dotted = LAYER_RULE_APPLIERS[layer_rule]
    if dotted is None:
        raise LayerRuleNotImplemented(
            f'layer rule {layer_rule!r} has no applier wired to it. '
            f'`shared.kernels.apply_layer` is general enough to express it; '
            f'what is missing is the layer spec, which is family code. Do NOT '
            f'substitute another rule -- the difference is a decay rate, and '
            f'every oracle passes on the wrong one (audit F3).')
    mod, _, fn = dotted.rpartition('.')
    return getattr(importlib.import_module(mod), fn)


def load(cell, require=REQUIRED):
    """ Import and return the family module for `cell`, checking its interface.

    The one place `shared/` reaches into `families/`, and it does so lazily and
    by data, so the static dependency direction stays one-way.

    The interface check is not ceremony.  `CONVENTIONS.md` section 3 fixes what
    a family supplies precisely so the shared layer can be written against a
    contract rather than against whichever family happened to exist first --
    which is exactly how upstream's solvers ended up with perfect matchings
    baked in.  A family missing `routes()` in particular means no recorded value
    can say which route produced it.
    """
    if cell not in GRID:
        raise KeyError(f'{cell!r} is not a declared family; see families/README.md')
    if cell not in ACTIVE:
        raise FamilyNotImplemented(
            f'{folder(cell)} is declared but has no code. Its destination is '
            f'settled and nobody is studying it; porting into an empty folder '
            f'is how a repo acquires unmaintained code (TASKS.md, A2). '
            f'Activating it means writing families/{folder(cell)}/ensemble.py '
            f'and adding the cell to registry.ACTIVE.')
    name = module_name(cell)
    try:
        mod = importlib.import_module(name)
    except ImportError as exc:
        raise FamilyNotImplemented(
            f'{cell} is marked ACTIVE but {name} does not import ({exc}). '
            f'Either write families/{folder(cell)}/ensemble.py or take the '
            f'cell out of registry.ACTIVE -- a cell that claims to be active '
            f'and is not will fail in the middle of a sweep instead of at the '
            f'start.') from exc
    missing = [a for a in require if not hasattr(mod, a)]
    if missing:
        raise AttributeError(
            f'{name} does not supply {missing}, which CONVENTIONS.md section 3 '
            f'requires of every family.')
    declared = getattr(mod, 'LAYER_RULE', None)
    if declared is not None and declared != cell[1]:
        raise ValueError(
            f'{name} declares LAYER_RULE={declared!r} but sits at grid cell '
            f'{cell}, whose rule is {cell[1]!r}. One of the two is wrong, and '
            f'the consequence of guessing is a different decay rate that every '
            f'oracle accepts (audit F3).')
    return mod


def active():
    """ The cells a "run every family we can" sweep should iterate.

    Separate from `cells()` on purpose: a taxonomy question wants all seven, a
    sweep wants the ones that will run.  Conflating them is how a sweep silently
    covers less than its name claims.
    """
    return tuple(sorted(ACTIVE))
