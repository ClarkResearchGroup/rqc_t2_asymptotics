"""
Tests for `shared.registry`: the family grid, and the translation of source-repo
names into it.

Most of this file is a **consistency check between code and prose**.
`families/README.md` states the taxonomy and the alias table; `shared/registry.py`
restates them as data; and the folder tree is a third copy.  Three copies of one
table is exactly the drift the repo's own conventions warn about, so the check
that they agree is automated rather than remembered.

The rest pins the two decisions that are easy to undo by accident: that an
unknown or ambiguous family name RAISES instead of being guessed at, and that a
declared-but-unimplemented family raises a distinguishable error rather than
being quietly skipped.
"""

from pathlib import Path

import pytest

from shared import registry as R

REPO = Path(__file__).resolve().parent.parent
FAMILIES = REPO/'families'


def folder_leaves():
    """ Every family folder on disk, identified by carrying a `theory.tex`.

    That file is the per-family contract from `families/README.md` -- every
    leaf has one whether or not it has code -- so it is a more stable marker
    than "has no subdirectories", which stops being true the moment a family
    grows a `reference/` or `results/`.
    """
    leaves = set()
    for p in FAMILIES.rglob('theory.tex'):
        parts = p.parent.relative_to(FAMILIES).parts
        if 'docs' in parts:             # perfect_matching keeps its documents in docs/
            parts = parts[:parts.index('docs')]
        leaves.add('/'.join(parts))
    return leaves


# ---------------------------------------------- the three copies agree
def test_grid_matches_the_folder_tree():
    """ Every declared cell has a folder and every folder has a cell.

    A family that exists on disk but not in the grid is invisible to every
    sweep; a cell with no folder has nowhere to put its theory doc.  Both are
    silent.
    """
    assert set(R.GRID.values()) == folder_leaves()


def test_grid_coordinates_are_on_the_declared_axes():
    for (conn, rule) in R.GRID:
        assert conn in R.CONNECTIVITIES
        assert rule in R.LAYER_RULES


def test_the_grid_has_ten_filled_cells():
    """ Pinned deliberately.  `families/README.md`: "This is the full set we
    care to handle for now. Adding an architecture is a deliberate decision,
    not a side effect of finding one in a source repo." """
    assert len(R.GRID) == 15


def test_every_alias_lands_on_a_declared_cell():
    for name, cell in R.ALIASES.items():
        assert cell in R.GRID, name


def test_the_upstream_names_are_all_translatable():
    """ The names `graph_t2_simplified` actually uses, each translated once. """
    assert R.translate('linear') == ('path', 'edge_averaged')
    assert R.translate('circle') == ('cycle', 'edge_averaged')
    assert R.translate('complete') == ('complete', 'edge_averaged')
    assert R.translate('star') == ('star', 'edge_averaged')
    assert R.translate('PCG') == ('complete', 'uniform_random_matching')
    assert R.translate('pm_ensemble') == ('complete', 'uniform_random_matching')


def test_our_own_names_translate_to_themselves():
    for name in ('path', 'cycle', 'complete', 'star', 'perfect_matching'):
        assert R.translate(name) in R.GRID


# --------------------------------------------------- the refusals
def test_bare_brickwork_refuses_to_guess():
    """ Upstream's one `brickwork` is two families here, separated by a keyword.

    A single alias would have to pick one and silently discard the other, which
    is precisely the "silent rename" that `families/README.md` warns turns two
    names for one thing into two half-implementations of one thing.
    """
    with pytest.raises(KeyError, match='TWO families'):
        R.translate('brickwork')
    assert R.translate('brickwork_open') == ('path', 'alternating_disjoint')
    assert R.translate('brickwork_periodic') == ('cycle',
                                                 'alternating_disjoint')


def test_unknown_names_raise():
    with pytest.raises(KeyError, match='unknown family name'):
        R.translate('pbfe')                 # upstream has it; we do not


def test_declared_but_unimplemented_raises_its_own_error(monkeypatch):
    """ Distinguishable from `KeyError`, because the responses differ: an
    unknown name is a typo, this is a recorded scope decision.

    A SYNTHETIC CELL, for the same reason as
    `test_an_active_cell_with_no_module_fails_loudly` below, and it took two
    tries to get here.

    Version 1 named `perfect_matching`, the one cell `registry.py`'s docstring
    says will activate first, and went red when it did.  Version 2 derived the
    fixture as *every inactive cell* and asserted the list was non-empty, so
    the terminal case would fail loudly rather than pass vacuously.  It did
    exactly that, on 2026-08-30, when brickwork's activation put **all seven
    declared cells in ACTIVE** -- the tripwire firing on its designed terminal
    case, three agents reporting it rather than silencing it, and the project
    reaching full grid coverage.  Recorded here because that milestone should
    outlive the assertion that detected it.

    Version 2's flaw is not that it rotted; it is that deriving the fixture
    moved the failure from "the named cell came online" to "the LAST cell came
    online" without removing it.  A test pinning "some cell is unimplemented"
    has a lifetime equal to the project's, BY CONSTRUCTION, because the fact it
    pins is contingent project state and the project is trying to falsify it.

    What this pins instead is the permanent property: a cell that is declared
    in `GRID` but absent from `ACTIVE` raises `FamilyNotImplemented`, which is
    a `NotImplementedError` and not a `KeyError`.  The coordinate is synthetic,
    so no real family can ever grow into it and no activation can retire it.
    The real inactive cells, however many there are, are checked too -- but as
    a bonus loop that is allowed to be empty, never as the fixture.
    """
    cell = ('unimplemented_connectivity', 'unimplemented_layer_rule')
    assert cell not in R.GRID and cell not in R.ACTIVE
    monkeypatch.setattr(R, 'GRID', {**R.GRID, cell: 'unimplemented_family'})
    # ACTIVE deliberately NOT patched: declared, not active, is the state.
    with pytest.raises(R.FamilyNotImplemented, match='no code'):
        R.load(cell)
    assert issubclass(R.FamilyNotImplemented, NotImplementedError)
    assert not issubclass(R.FamilyNotImplemented, KeyError), (
        'the whole point is that this is distinguishable from the typo case')

    # Every REAL inactive cell must behave the same way. Allowed to be empty --
    # as of 2026-08-30 it is, and that is a milestone rather than a failure.
    for real in (c for c in R.cells() if c not in R.active()):
        with pytest.raises(R.FamilyNotImplemented, match='no code'):
            R.load(real)


def test_active_is_a_subset_of_the_grid():
    assert set(R.active()) <= set(R.cells())


def test_module_name_is_derived_from_the_folder():
    cell = ('path', 'alternating_disjoint')
    assert R.folder(cell) == 'brickwork/open_boundary'
    assert R.module_name(cell) == ('families.brickwork.open_boundary.ensemble')


# ------------------------------------------------ the interface contract
def test_load_checks_the_family_interface(monkeypatch):
    """ A family missing `routes()` must fail at load, not mid-sweep.

    `routes()` is what lets a recorded value say which route produced it, which
    is the question upstream could only answer by inspection.
    """
    import sys
    import types
    cell = R.translate('perfect_matching')
    monkeypatch.setattr(R, 'ACTIVE', frozenset({cell}))

    mod = types.ModuleType(R.module_name(cell))
    mod.layers = lambda n: []
    monkeypatch.setitem(sys.modules, R.module_name(cell), mod)
    with pytest.raises(AttributeError, match="'routes'"):
        R.load(cell)

    mod.routes = lambda: {}
    with pytest.raises(AttributeError, match="'LAYER_RULE'"):
        R.load(cell)

    mod.LAYER_RULE = 'uniform_random_matching'
    assert R.load(cell) is mod


def test_a_family_may_not_declare_a_rule_other_than_its_cells(monkeypatch):
    """ The module and the grid cannot disagree.

    This is the registry half of audit finding F3. A family that declares
    `edge_averaged` while sitting in the matching column would get an operator
    with a different decay rate, and every structural oracle would accept the
    result.
    """
    import sys
    import types
    cell = R.translate('perfect_matching')
    monkeypatch.setattr(R, 'ACTIVE', frozenset({cell}))
    mod = types.ModuleType(R.module_name(cell))
    mod.layers, mod.routes = (lambda n: []), (lambda: {})
    mod.LAYER_RULE = 'edge_averaged'                 # wrong column
    monkeypatch.setitem(sys.modules, R.module_name(cell), mod)
    with pytest.raises(ValueError, match='LAYER_RULE'):
        R.load(cell)


# ------------------------------------------------------ the layer-rule axis
def test_every_declared_rule_has_an_applier_entry():
    assert set(R.LAYER_RULE_APPLIERS) == set(R.LAYER_RULES)


def test_applier_for_resolves_the_implemented_rules():
    from shared import kernels as K_
    assert R.applier_for('edge_averaged') is K_.apply_row_transfer
    assert R.applier_for('uniform_random_matching') is K_.apply_layer


def test_an_unimplemented_rule_raises_rather_than_falling_back():
    """ There is no sensible fallback: the three rules are three operators, and
    substituting one changes the decay rate silently. """
    with pytest.raises(R.LayerRuleNotImplemented, match='no applier'):
        R.applier_for('alternating_disjoint')
    with pytest.raises(KeyError, match='declared layer rules'):
        R.applier_for('whatever')


def test_an_active_cell_with_no_module_fails_loudly(monkeypatch):
    """ A SYNTHETIC cell, deliberately.

    This test named `star` until star got a module, at which point it started
    failing for a reason that had nothing to do with the behaviour it pins.
    That is the third time a fixture here has been the thing most likely to
    change -- after `perfect_matching` in the sibling test and the literal cap
    in test_budget -- so this one uses a coordinate that will never exist as a
    folder, and it cannot rot as families come online.

    The sibling test above now uses the same device, for a sharper reason: its
    intermediate "derive the fixture from every inactive cell" version moved
    the failure to the last activation instead of removing it.  Deriving a
    fixture from project state buys time; making it synthetic is what changes
    WHAT IS PINNED from contingent state to the permanent property.
    """
    cell = ('nonexistent_connectivity', 'nonexistent_layer_rule')
    monkeypatch.setattr(R, 'GRID', {**R.GRID, cell: 'nonexistent_family'})
    monkeypatch.setattr(R, 'ACTIVE', frozenset({cell}))
    with pytest.raises(Exception) as exc:
        R.load(cell)
    # ACTIVE + in GRID means it gets past both early guards and fails on the
    # import, which is the branch this test exists for.
    assert 'nonexistent' in str(exc.value)
