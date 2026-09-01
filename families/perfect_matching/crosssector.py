#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
THE STRONG NOTIONS AS A GENUINE MAX OVER SECTORS, and the range that fact
holds on, computed rather than remembered.

    python -m families.perfect_matching.crosssector gate    # first, always
    python -m families.perfect_matching.crosssector additive
    python -m families.perfect_matching.crosssector relative

--------------------------------------------------------------------------
THE DEFECT THIS MODULE EXISTS TO REMOVE
--------------------------------------------------------------------------
A strong notion is defined as **the worse of the two sectors**
(`theory/convergence_notions.tex`), and `shared/notions.py::additive_error`
says so in its own docstring: *"the maximum over sectors.  A GENUINE max,
never shortcut to the mixed sector"*, with the reason -- hard-coding the
observed winner "would make the supremum silently wrong on the first family
that breaks it".

Until this module, this family's strong-notion series were the MIXED sector's
value recorded under a strong-notion name.  `stab_chain.py` and
`mixed_chain.py` and `addstrong_deep.py` all hard-code `sector='mixed'` in
their `record()` and none of them calls `additive_error` or `relative_error`.
The cross-sector step -- that mixed is the worse sector -- was checked at
`n <= 14` by the dense `2^n` route and then carried past it in prose (audit
F55).

**What is new here is not the answer; it is the route.**  Mixed does win at
every cell anyone has measured, and no recorded value moves.  What changes is
that the recorded value is now formed by a max over both sectors wherever both
sectors exist, so a cell where the same-sign sector won would change the
number rather than be swallowed by an assumption -- and every cell where only
one sector exists says so **in a field**, not in a comment.

--------------------------------------------------------------------------
THE TWO INPUTS, AND WHY EACH IS ENTITLED TO BE CALLED "THE SECTOR"
--------------------------------------------------------------------------
Neither input is a single label.  Both are exhaustive over the query row, so
the max this module takes is a max over sectors of two genuine per-sector
suprema, not a max of two lower bounds.

  SAME-SIGN   `phase13.json:addsweep`  -- `additive_weak`, the pair chain read
              at ALL `n+1` query weights, `q = 2`, even `n = 4..80`,
              `T in REPORT_T` (13 depths, `1..96`).
              `phase13.json:sweep`     -- `relative_weak`, the same chain's
              relative readout, max over all `n+1` weights, `n = 4..80`,
              `T = 1..40`.
  MIXED       `stab_chain.json:argmax*` -- both notions from the exact `(j,i)`
              `Stab(b)` orbit chain, max over ALL `h = 0..n`, `n = 8..100`,
              `T in {1,2,4,8,12,20,40}`.

`S_n` symmetry is what makes "all `n+1` weights" the same statement as "all
`2^n` labels" on both sides (`stab_chain.py` (L1)-(L3), `lumped.py`).

--------------------------------------------------------------------------
UNITS, CHECKED AND NOT ASSUMED
--------------------------------------------------------------------------
The two sides are written by different files with different `unit` strings,
and one of them (`phase13.json:sweep`) carries no `unit` field at all -- its
`record()` default has none.  **A max taken across two units is not a max**,
so this module does not read the unit strings and believe them.  It gates the
joined result against a THIRD, independent route: the dense `2^n`
`all_notions.json`, which computes both strong notions through
`shared/notions.py` itself, over every label and both sectors.  Agreement
there exercises both sides' units at once and does so numerically.

MEASURED, `q = 2`, the 20 cells `n in {8,10,12,14} x T in {1,2,4,8,12}` where
all three routes overlap: worst relative disagreement `2.4e-13` (additive) and
`1.2e-14` (relative), and the winning sector agrees with
`strong_sector_additive` / `strong_sector_relative` in 40 of 40.

--------------------------------------------------------------------------
THE RANGE IS A MEASUREMENT, AND IT IS NOT THE MIXED SECTOR'S RANGE
--------------------------------------------------------------------------
The mixed side reaches `n = 100`; the same-sign side stops at `n = 80`,
because `lumped.matching_dp` holds every count vector at level `n` and that
table grows like `n^4.7` -- 1.89 GB at `n = 80`, ~5.5 GB at `n = 100`.  So at
`n = 88, 96, 100` there is **no same-sign value to take a max against**, and
the honest record there is `cross_sector = 'mixed only'` with
`status = '[V] lower bound'`, not a silent strong-notion claim.

That is a real gap, not bookkeeping: a cheaper same-sign route would close it,
and the shape of one is visible -- `stab_chain.py`'s `(j,i)` orbit chain is
`O(n^4)` in the worst `h` and its census recursion is sector-independent; only
`_edge_law` and `orbit_reference` are mixed-specific.  Nobody has built the
same-sign twin, so nobody may assume its answer.  See `working_notes.md`.
"""

import json
import sys
import time
from pathlib import Path

import numpy as np

from shared import kernels as K_
from shared import notions as N_

from . import cap

HERE = Path(__file__).resolve().parent
REF = HERE/'reference'
OUT = REF/'crosssector.json'
CODE_VERSION = 1
GENERATED_BY = 'families/perfect_matching/crosssector.py'

Q = 2

#: `A1` (transposition invariance) is what collapses the sixteen orientation
#: words onto the two sectors this module maximises over, and
#: `shared/notions.py::_sectors_for` refuses to take a strong max without it
#: being declared -- no default, for the same reason `LAYER_RULE` has none.
#: It is TRUE for `perfect_matching` (`theory/convergence_reductions.tex` sec 3,
#: where it is recorded as measured FALSE at even brickwork depth), and it is
#: declared here, at the one call site, rather than defaulted anywhere.
A1_LICENSED = True

ADD_UNIT = 'diamond = 2*max_b TVD = additive_strong (prop:add)'
REL_UNIT = 'relative error, max over label pairs'
LAYERS = 'layers (depth)'

#: The `(n, T)` grid this module joins on, per notion, as
#: `(file, section(s), notion-name, per-sector)`.  Data, so that a route
#: moving is a data change and not an edit here.
SOURCES = {
    'additive_strong': dict(
        same=('phase13', ('addsweep',), 'additive_weak'),
        mixed=('stab_chain', None, 'additive_strong'),
        mixed_unit_prefix='2 max_b TVD',
        dense='additive_strong', dense_sector='strong_sector_additive',
        dense_same='additive_weak',
        unit=ADD_UNIT,
        same_route='phase13.py addsweep: pair chain, all n+1 query weights',
        mixed_route='stab_chain.py argmax*: exact (j,i) chain, all h'),
    'relative_strong': dict(
        same=('phase13', ('sweep',), 'relative_weak'),
        mixed=('stab_chain', None, 'relative_strong'),
        mixed_unit_prefix='relative error, max over label pairs',
        dense='relative_strong', dense_sector='strong_sector_relative',
        dense_same='relative_weak',
        unit=REL_UNIT,
        same_route='phase13.py sweep: pair chain, max over all n+1 weights',
        mixed_route='stab_chain.py argmax*: exact (j,i) chain, all h'),
}

#: `measurable_strong` IS `additive_strong` at `k = 2` (`prop:meas`), and is
#: recorded under its own name from the same numbers rather than recomputed.
MEASURABLE_OF = {'additive_strong': 'measurable_strong'}


# ------------------------------------------------------------------- loading
def _blob(name):
    p = REF/f'{name}.json'
    if not p.exists():
        raise AssertionError(
            f'{p} does not exist, so one of the two sectors has no recorded '
            f'values and the strong notion cannot be formed as a max over '
            f'sectors here. Run the stage that writes it; do NOT fall back to '
            f'the sector that is present.')
    return json.loads(p.read_text())


def _sections(blob, want):
    """ Every list-valued section of `blob`, or the named ones. """
    if want is not None:
        return [(k, blob[k]) for k in want]
    return [(k, v) for k, v in blob.items() if isinstance(v, list)]


def same_grid(notion):
    """ `{(n, T): value}` for the SAME-SIGN sector, in the notion's units. """
    name, secs, field = SOURCES[notion]['same']
    blob = _blob(name)
    out = {}
    for _, rows in _sections(blob, secs):
        for r in rows:
            if (isinstance(r, dict) and r.get('notion') == field
                    and r.get('q') == Q and r.get('sector') == 'same'
                    and r.get('n') is not None and r.get('T') is not None
                    and isinstance(r.get('value'), (int, float))):
                out[(int(r['n']), int(r['T']))] = float(r['value'])
    if not out:
        raise AssertionError(
            f'no same-sign {field!r} rows in reference/{name}.json; the max '
            f'over sectors would silently become a max over one sector.')
    return out


def mixed_grid(notion):
    """ `{(n, T): value}` for the MIXED sector, in the notion's units.

    Selected on the `unit` prefix and not on the section name: `stab_chain`
    writes the VALUE, the ARGMAX `h` and a MARGIN under one notion name and
    tells them apart by `unit`.  A join that took every row with the right
    notion name would silently mix a probability with a Pauli support.
    """
    name, secs, field = SOURCES[notion]['mixed']
    pref = SOURCES[notion]['mixed_unit_prefix']
    blob = _blob(name)
    out = {}
    for _, rows in _sections(blob, secs):
        for r in rows:
            if (isinstance(r, dict) and r.get('notion') == field
                    and r.get('q') == Q and r.get('sector') == 'mixed'
                    and str(r.get('unit', '')).startswith(pref)
                    and 'argmax over ALL h' not in str(r.get('route', ''))
                    and r.get('n') is not None and r.get('T') is not None
                    and isinstance(r.get('value'), (int, float))):
                out[(int(r['n']), int(r['T']))] = float(r['value'])
    if not out:
        raise AssertionError(
            f'no mixed {field!r} rows in reference/{name}.json matching unit '
            f'prefix {pref!r}.')
    return out


# --------------------------------------------------- the max, and only there
def _strong(notion, mixed, same):
    """ The strong notion at one cell, THROUGH `shared/notions.py`.

    `same is None` means the same-sign sector has no value at this cell.  The
    shared functionals REFUSE that case -- `_sectors_for` raises when a sector
    is missing, "the result would be a max over a subset, which is not a
    supremum and does not announce itself" -- and that refusal is the whole
    point, so it is not worked around: the caller records the mixed value as a
    LOWER BOUND with `cross_sector = 'mixed only'`.
    """
    if same is None:
        return None
    if notion == 'additive_strong':
        # the shared functional takes TVD and applies `prop:add`'s factor 2
        # itself, so the recorded notion values are halved on the way in and
        # the factor is applied exactly once, by the shared code.
        v = N_.additive_error(
            {'same': np.array([0.5*same]), 'mixed': np.array([0.5*mixed])},
            {'same': np.array([0]), 'mixed': np.array([0])},
            strong=True, sector_collapse_licensed=A1_LICENSED)
    else:
        v = N_.relative_error(
            {'same': np.array([same]), 'mixed': np.array([mixed])},
            strong=True, sector_collapse_licensed=A1_LICENSED)
    return float(v)


def _winner(mixed, same):
    """ `shared.notions._winning_sector`, which reports `'tie'` rather than
    picking one -- a bare `>` calls an exact tie `'same'` (audit F20). """
    return N_._winning_sector(mixed, same)


def join(notion):
    """ `{(n, T): row-dict}` for one strong notion, over the UNION of the two
    sectors' grids.

    Every cell carries what it was formed from.  A cell with both sectors is
    the notion; a cell with one is a lower bound on it and says so.
    """
    mg, sg = mixed_grid(notion), same_grid(notion)
    out = {}
    for k in sorted(set(mg) | set(sg)):
        mixed, same = mg.get(k), sg.get(k)
        if mixed is None:
            # A same-sign-only cell is NOT a lower bound we would record under
            # a strong name: the mixed sector is the one that wins here, so a
            # same-sign-only value is far from the notion and recording it
            # would be worse than recording nothing.
            continue
        v = _strong(notion, mixed, same)
        both = v is not None
        out[k] = dict(
            value=v if both else mixed,
            sector_values={'mixed': mixed, **({'same': same} if both else {})},
            sectors_compared=['mixed', 'same'] if both else ['mixed'],
            cross_sector='both sectors' if both
            else 'mixed only -- cross-sector UNCHECKED',
            winning_sector=_winner(mixed, same) if both else None,
            sector_ratio=(mixed/same if both and same else None))
    return out


def verified(notion):
    """ The cross-sector range: what the max was actually taken over.

    Returns a dict with the sizes, the `(n, T)` bounds, the cell count and the
    sizes where only the mixed sector exists.  **This is the object every
    downstream range should read**; the literal `80` it currently reproduces
    is a coincidence that will stop being one when either sweep moves.
    """
    j = join(notion)
    both = sorted(k for k in j if j[k]['cross_sector'] == 'both sectors')
    only = sorted(k for k in j if j[k]['cross_sector'] != 'both sectors')
    sizes = tuple(sorted({n for n, _ in both}))
    per_n = {}
    for n, T in both:
        per_n[n] = max(per_n.get(n, 0), T)
    losses = sorted(k for k in both if j[k]['winning_sector'] != 'mixed')
    return dict(
        notion=notion, q=Q, sizes=sizes,
        n_max=max(sizes) if sizes else None,
        T_max=max(T for _, T in both) if both else None,
        T_max_by_n=per_n, cells=len(both),
        mixed_only_sizes=tuple(sorted({n for n, _ in only} - set(sizes))),
        mixed_only_cells=len(only),
        same_sign_wins_at=losses,
        tightest=min(((j[k]['sector_ratio'], k) for k in both
                      if j[k]['sector_ratio'] is not None), default=None),
        same_route=SOURCES[notion]['same_route'],
        mixed_route=SOURCES[notion]['mixed_route'],
        note=('the strong notion is a max over BOTH sectors; these are the '
              'cells where both sectors were available and the max was '
              'genuinely taken. Outside them only the mixed sector exists '
              'and the recorded value is a LOWER BOUND on the notion.'))


# ------------------------------------------------------------- what it feeds
def cross_sector_sizes(notion='additive_strong'):
    """ The size set a figure or a status board should read.

    One function, so the three artefacts that currently each hold `80` read
    the same object.  Returns `()` rather than raising if nothing has been
    recorded, so a caller can distinguish "not checked" from "checked and
    empty" only by looking -- which is why `verified` is the richer accessor
    and this is the thin one.
    """
    return verified(notion)['sizes']


def status_for(notion, n, T=None):
    """ `(status_tail, cross_sector)` for a row of a MIXED-SECTOR route at
    `(n, T)`, given what the cross-sector step actually covers.

    A mixed-sector depth series may call itself the strong notion only where
    the cross-sector step reaches.  `T=None` (a depth-to-reach row, whose
    `value` is a depth rather than a depth index) is judged on `n` alone and
    the covered `T` window is reported beside it, so a reader can see whether
    the crossing sits inside the checked window.
    """
    v = verified(notion)
    if n is None or n not in v['sizes']:
        return ('[V] lower bound (mixed sector only; cross-sector step '
                'UNCHECKED at this n)', 'mixed only -- cross-sector UNCHECKED')
    top = v['T_max_by_n'][n]
    if T is not None and T > top:
        return (f'[V] lower bound (cross-sector step checked only to T={top} '
                f'at n={n})', f'both sectors, T<={top}')
    return '[V]', f'both sectors, T<={top}'


# --------------------------------------------------------------- the records
def record(rows, **kw):
    row = dict(family='perfect_matching', notion=None, sector='both',
               q=Q, n=None, T=None, value=None, unit=None, eps_unit=None,
               route=None, status='[V]', tolerance=None, cost_seconds=None,
               sectors_compared=None, cross_sector=None, winning_sector=None,
               sector_values=None, sector_ratio=None,
               identification='max over BOTH sectors of two exhaustive-over-'
                              'query-row per-sector maxima',
               identification_range=None,
               generated_by=GENERATED_BY, code_version=CODE_VERSION)
    row.update(kw)
    rows.append(row)


def write(rows, stage):
    OUT.parent.mkdir(parents=True, exist_ok=True)
    blob = json.loads(OUT.read_text()) if OUT.exists() else {}
    blob[stage] = rows
    OUT.write_text(json.dumps(blob, indent=1, sort_keys=True,
                              default=float) + '\n')
    print(f'wrote {len(rows)} rows to {OUT} under stage {stage!r}')


# ----------------------------------------------------------------- the gate
def dense_grid(notion, which='strong'):
    """ `{(n, T): value}` from the dense `2^n` route: the strong notion, the
    same-sign (weak) notion, or the winning sector.

    THE INDEPENDENT THIRD ROUTE.  `all_notions.py` maximises over every one of
    the `2^n` labels in both sectors and calls `shared/notions.py`'s
    functionals directly, sharing neither the pair chain, the `(j,i)` chain,
    nor either lumping argument with the two inputs joined above.
    """
    field = {'strong': SOURCES[notion]['dense'],
             'same': SOURCES[notion]['dense_same'],
             'sector': SOURCES[notion]['dense_sector']}[which]
    out = {}
    for _, rows in _sections(_blob('all_notions'), ('sweep', 'sweep_fast')):
        for r in rows:
            if r.get('q') == Q and r['notion'] == field:
                out[(int(r['n']), int(r['T']))] = r['value']
    return out


def _compare(got, want, tol, what, bad):
    """ Relative agreement on the overlap; appends to `bad` and returns
    `(cells, worst, where)`.  Refuses an EMPTY overlap loudly -- agreement on
    an empty overlap is not agreement (`PATTERN.md` 1.3). """
    cells, worst, where = 0, 0.0, None
    for k in sorted(set(got) & set(want)):
        a, b = float(got[k]), float(want[k])
        rel = abs(a - b)/max(abs(b), 1e-300)
        cells += 1
        if rel > worst:
            worst, where = rel, k
        if rel > tol:
            bad.append((what, k, a, b, rel))
    if not cells:
        raise AssertionError(
            f'{what}: empty overlap with the dense 2^n route, so nothing '
            f'gates it. Agreement on an empty overlap is not agreement.')
    return cells, worst, where


def gate(notion, tol=1e-11, _same_scale=1.0):
    """ Three checks against the dense `2^n` route, and the third is the one
    the first two structurally cannot make.

    1. **the joined max** vs `all_notions`'s strong notion.  Gates the mixed
       side and the max itself.
    2. **the winning sector** vs `strong_sector_*`.
    3. **the same-sign INPUT alone** vs `all_notions`'s weak notion.

    Check 3 is not redundant, and the reason is the whole hazard this module
    was written for: **the mixed sector wins every cell by at least `1.148`,
    so a factor-2 unit error on the SAME-SIGN input is invisible to the max**
    and checks 1 and 2 both pass on it.  A gate that only compared the max
    would be exactly `PATTERN.md` 0.8's check that does not check.  Measured:
    with `_same_scale = 0.5` (the same-sign side read as `TVD` instead of
    `2 TVD` -- the live defect in this family twice) check 1 sees `0.0` and
    check 3 sees `0.5`.  `_same_scale` exists ONLY for that control, which
    `stage_gate` runs and records.
    """
    j = join(notion)
    bad = []
    mx = {k: c['value'] for k, c in j.items()
          if c['cross_sector'] == 'both sectors'}
    cells, worst, where = _compare(mx, dense_grid(notion, 'strong'), tol,
                                   f'{notion}: joined max', bad)
    sec = dense_grid(notion, 'sector')
    secs = 0
    for k in sorted(set(j) & set(sec)):
        if j[k]['cross_sector'] != 'both sectors':
            continue
        secs += 1
        if sec[k] != j[k]['winning_sector']:
            bad.append((f'{notion}: winning sector', k,
                        j[k]['winning_sector'], sec[k], None))
    sg = {k: _same_scale*v for k, v in same_grid(notion).items()}
    scells, sworst, swhere = _compare(sg, dense_grid(notion, 'same'), tol,
                                      f'{notion}: same-sign input', bad)
    if bad:
        raise AssertionError(
            f'{notion}: {len(bad)} disagreements with the dense 2^n route. '
            f'First few: {bad[:5]}')
    return dict(cells=cells, worst=worst, where=where, sector_cells=secs,
                same_cells=scells, same_worst=sworst, same_where=swhere)


def control_same_sign_unit(notion, scale=0.5):
    """ The same-sign unit gate must FAIL when the same-sign input is halved,
    and the max-only gate must NOT -- both halves recorded, because the second
    is the reason the first exists. """
    try:
        gate(notion, _same_scale=scale)
    except AssertionError as e:
        fired = [ln for ln in str(e).split('(') if 'same-sign input' in ln]
        return dict(fired=True, detail=str(e)[:160], hits=len(fired))
    return dict(fired=False, detail='the halved same-sign input passed the '
                                    'gate, so the gate does not gate units')


# ------------------------------------------------------------------ stages
def stage_gate():
    """ Gate both notions against the dense `2^n` route before any value is
    kept, and record the numbers rather than the word "passed". """
    tok = cap.predict('crosssector gate (pure JSON join)', 5.0)
    rows = []
    for notion in SOURCES:
        g = gate(notion)
        print(f'{notion}: joined max vs the dense 2^n route -- {g["cells"]} '
              f'cells, worst relative {g["worst"]:.3e} at n,T={g["where"]}; '
              f'winning sector agrees on {g["sector_cells"]} of '
              f'{g["sector_cells"]}; same-sign INPUT alone -- '
              f'{g["same_cells"]} cells, worst {g["same_worst"]:.3e} at '
              f'{g["same_where"]}')
        record(rows, notion=notion, value=g['worst'],
               unit='max relative difference vs the dense 2^n route',
               eps_unit=None, tolerance=1e-11, status='[V] gate',
               route='crosssector.gate: joined max vs all_notions.json',
               n=g['where'][0], T=g['where'][1],
               sectors_compared=list(K_.SECTORS),
               cross_sector=f'{g["cells"]} cells, both sectors',
               note=f'winning sector agrees with the dense route on '
                    f'{g["sector_cells"]} of {g["sector_cells"]} cells')
        record(rows, notion=notion, value=g['same_worst'],
               unit='max relative difference, SAME-SIGN input alone vs the '
                    'dense 2^n weak notion',
               eps_unit=None, tolerance=1e-11, status='[V] gate',
               route='crosssector.gate: same_grid vs all_notions.json',
               n=g['same_where'][0], T=g['same_where'][1],
               sectors_compared=['same'], cross_sector='n/a (one sector)',
               note=f'{g["same_cells"]} cells. NOT redundant with the row '
                    f'above: the mixed sector wins every cell, so a unit '
                    f'error on the same-sign input is invisible to the max')
        c = control_same_sign_unit(notion)
        print(f'  control -- same-sign input halved: '
              f'{"gate FIRES" if c["fired"] else "GATE DID NOT FIRE"}')
        record(rows, notion=notion, value=float(c['fired']),
               unit='1 iff the gate refuses a same-sign input in TVD units '
                    'instead of the notion (2 x TVD)',
               eps_unit=None, tolerance=1.0, status='[X] control',
               route='crosssector.control_same_sign_unit, scale=0.5',
               sectors_compared=['same'], cross_sector='n/a (control)',
               note=c['detail'])
        if not c['fired']:
            raise AssertionError(
                f'{notion}: halving the same-sign input did not make the gate '
                f'refuse. A gate never seen to fail has not been shown to be '
                f'a gate (PATTERN.md 0.8 rule 4).')
    write(rows, 'gate')


def stage(notion):
    """ **The strong notion at every joined cell, as a genuine max over
    sectors**, plus the range that fact was established on.

    Nothing here computes a curve: both sectors are already recorded,
    exhaustively over the query row, by routes that were separately gated.
    What this stage does is the one step neither of them could do alone, and
    it does it through `shared/notions.py` so the max is the shared
    definition rather than a local `max()`.
    """
    t0 = time.time()
    tok = cap.predict(f'crosssector {notion} (pure JSON join)', 5.0)
    g = gate(notion)
    print(f'gate -- vs the dense 2^n route: {g["cells"]} cells, worst '
          f'relative {g["worst"]:.3e} at n,T={g["where"]}')
    j, v = join(notion), verified(notion)
    if v['same_sign_wins_at']:
        print(f'*** THE SAME-SIGN SECTOR WINS at {v["same_sign_wins_at"]}. '
              f'That is a finding, not a glitch: every strong-notion series '
              f'in this family propagates a MIXED-sector label.')
    rows = []
    unit = SOURCES[notion]['unit']
    names = [notion] + ([MEASURABLE_OF[notion]] if notion in MEASURABLE_OF
                        else [])
    for (n, T), c in sorted(j.items()):
        st, _ = (('[V]', None) if c['cross_sector'] == 'both sectors'
                 else ('[V] lower bound (mixed sector only; the max over '
                       'sectors is NOT formed at this n)', None))
        for name in names:
            record(rows, notion=name, n=n, T=T, value=c['value'], unit=unit,
                   eps_unit=unit, status=st if name == notion
                   else st + ' (= additive_strong by prop:meas at k=2)',
                   route='max over sectors via shared.notions; mixed = '
                         + SOURCES[notion]['mixed_route'] + '; same = '
                         + SOURCES[notion]['same_route'],
                   sectors_compared=c['sectors_compared'],
                   cross_sector=c['cross_sector'],
                   winning_sector=c['winning_sector'],
                   sector_values=c['sector_values'],
                   sector_ratio=c['sector_ratio'],
                   tolerance=g['worst'],
                   identification_range=dict(
                       cross_sector=dict(n_max=v['n_max'], T_max=v['T_max'],
                                         cells=v['cells']),
                       gated_against_dense=dict(q=2, cells=g['cells'],
                                                worst=g['worst'])))
    # the range itself, as rows, so nothing downstream holds a literal
    for name, val, u in (
            ('cross_sector_sizes', list(v['sizes']),
             'the n at which the max was taken over BOTH sectors'),
            ('cross_sector_n_max', v['n_max'], 'largest such n'),
            ('cross_sector_T_max', v['T_max'], 'largest such T'),
            ('cross_sector_cells', v['cells'], 'count of (n,T) cells'),
            ('cross_sector_mixed_only_sizes', list(v['mixed_only_sizes']),
             'the n where ONLY the mixed sector exists: cross-sector '
             'UNCHECKED, value is a LOWER BOUND on the notion'),
            ('cross_sector_same_sign_wins', list(v['same_sign_wins_at']),
             'cells where the SAME-SIGN sector attains the strong max'),
            ('cross_sector_tightest_ratio',
             None if v['tightest'] is None else v['tightest'][0],
             'min over cells of mixed/same-sign; 1.0 is a crossing')):
        record(rows, notion=name, value=val, unit=u, eps_unit=None,
               route='crosssector.verified', tolerance=None,
               T=None if v['tightest'] is None
               or name != 'cross_sector_tightest_ratio' else v['tightest'][1][1],
               n=None if v['tightest'] is None
               or name != 'cross_sector_tightest_ratio' else v['tightest'][1][0],
               cross_sector=v['note'], sectors_compared=list(K_.SECTORS),
               identification_range=dict(
                   same_route=v['same_route'], mixed_route=v['mixed_route'],
                   T_max_by_n=v['T_max_by_n']))
    cost = round(time.time() - t0, 3)
    for r in rows:
        r['cost_seconds'] = cost
    cap.check(tok)
    print(f'{notion}: {v["cells"]} cells with BOTH sectors '
          f'(n = {min(v["sizes"])}..{v["n_max"]}, T <= {v["T_max"]}), '
          f'{v["mixed_only_cells"]} mixed-only; tightest mixed/same '
          f'{v["tightest"][0]:.4f} at n,T={v["tightest"][1]}; mixed loses at '
          f'{v["same_sign_wins_at"] or "no cell"}')
    write(rows, notion.split('_')[0])


STAGES = {'gate': stage_gate,
          'additive': lambda: stage('additive_strong'),
          'relative': lambda: stage('relative_strong')}

if __name__ == '__main__':
    if len(sys.argv) != 2 or sys.argv[1] not in STAGES:
        raise SystemExit(f'usage: crosssector.py <{"|".join(STAGES)}>')
    cap.hard_cap(120)
    STAGES[sys.argv[1]]()
