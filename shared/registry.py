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
CONNECTIVITIES = ('path', 'cycle', 'complete', 'star')

#: Axis 2: how a layer is drawn from that graph.  This column is doing real
#: work: `graphs/path` and `brickwork/open_boundary` share a connectivity and
#: are different ensembles, because one draws gates sequentially and i.i.d.
#: while the other applies alternating disjoint layers.
LAYER_RULES = ('edge_averaged', 'alternating_disjoint',
               'uniform_random_matching')

#: `(connectivity, layer_rule) -> family folder`, relative to `families/`.
#: The seven filled cells of a 4x3 grid; the five empty ones are empty on
#: purpose and adding to them is a deliberate decision, not a side effect of
#: finding an architecture in a source repo.
GRID = {
    ('path', 'edge_averaged'): 'graphs/path',
    ('cycle', 'edge_averaged'): 'graphs/cycle',
    ('complete', 'edge_averaged'): 'graphs/complete',
    ('star', 'edge_averaged'): 'graphs/star',
    ('path', 'alternating_disjoint'): 'brickwork/open_boundary',
    ('cycle', 'alternating_disjoint'): 'brickwork/periodic_boundary',
    ('complete', 'uniform_random_matching'): 'perfect_matching',
}

#: Which cells have code behind them.  **Currently none**, and that is the
#: honest state rather than an oversight: no family folder has a Python module
#: yet.  `perfect_matching` is the one to activate first -- it is the active
#: phase, and activating it means writing
#: `families/perfect_matching/ensemble.py` with `layers(n)` and `routes()` and
#: adding its cell here.  Listing it as active before that module exists would
#: turn a missing file into a mid-sweep failure instead of an up-front one.
#:
#: `ACTIVE` is the set a sweep over "every family we can run" should iterate;
#: `GRID` is the set a taxonomy question should consult.  They are separate on
#: purpose -- see `active()`.
ACTIVE = frozenset()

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
    'brickwork_open': ('path', 'alternating_disjoint'),
    'brickwork_periodic': ('cycle', 'alternating_disjoint'),
    'pcg': ('complete', 'uniform_random_matching'),
    'pm': ('complete', 'uniform_random_matching'),
    'pm_ensemble': ('complete', 'uniform_random_matching'),
    'perfect_matching': ('complete', 'uniform_random_matching'),
}

#: The names a family module must expose, per `CONVENTIONS.md` section 3.
#: `layers` and `routes` are required of every family; the other two are
#: required only by the approximation route that reads them, so they are
#: checked when asked for and not at import.
REQUIRED = ('layers', 'routes')
OPTIONAL = ('mean_map', 'label_claim')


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
    return mod


def active():
    """ The cells a "run every family we can" sweep should iterate.

    Separate from `cells()` on purpose: a taxonomy question wants all seven, a
    sweep wants the ones that will run.  Conflating them is how a sweep silently
    covers less than its name claims.
    """
    return tuple(sorted(ACTIVE))
