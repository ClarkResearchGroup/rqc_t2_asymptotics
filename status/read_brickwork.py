"""What the brickwork columns of `status/status.json` should say, READ from the
result files rather than typed.

`status/provenance.md` records that the first attempt to populate the chart
heuristically *"returned `perfect_matching` as empty and four families as
`n=4` — the first entry rather than the maximum — so this was done by reading"*.
Reading by hand is the right correction to a bad scan; a small script that names
exactly which file and field each number comes from is a better one, because the
next person can re-run it instead of re-reading.

**This script does not write `status.json`.** It prints what the brickwork
columns should contain and where each number came from, so the edit stays a
deliberate human act and the chart cannot drift silently when a sweep is re-run.

    python status/read_brickwork.py
"""
import json
import os

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))

NOTIONS = ('spectral_gap', 'anticoncentration', 'relative_weak',
           'relative_strong', 'additive_weak', 'additive_strong',
           'measurable_weak', 'measurable_strong')

CELLS = {'brick/open': 'families/brickwork/open_boundary',
         'brick/peri': 'families/brickwork/periodic_boundary'}


def _load(path):
    p = os.path.join(ROOT, path)
    return json.load(open(p)) if os.path.exists(p) else None


def evidence(folder):
    """ `{notion: (max_n, [source lines])}` for one cell.

    Three files carry brickwork notion data and they answer different
    questions, so they are read separately rather than merged:

    `reference/phase1.json`
        the `2^n` exact route -- every label, `eps_r` and the additive error, to
        `n = 12`, plus the in-class eigensolve for the gap.
    `results/tn.json`
        the matrix-product single-label route: `eps_diag` at the cell's claimed
        leader, and `anticoncentration` at `b = 0`, to `n = 256` / `40`.  These
        are `eps_diag`, so they are `relative_weak` only under the diagonal
        collapse AND the dominant-label claim.
    `results/tn_classes.json`
        the `2^(n/2)` label-class route: seven notions as EXACT maxima over
        every label, to `n = 16`.  This is the one that can support a
        `relative_*`/`additive_*`/`measurable_*` cell without a side claim.
    """
    ph = _load(f'{folder}/reference/phase1.json')
    tn = _load(f'{folder}/results/tn.json')
    cl = _load(f'{folder}/results/tn_classes.json')
    out = {n: (None, []) for n in NOTIONS}

    def put(notion, n, src):
        if n is None:
            return
        cur, srcs = out[notion]
        out[notion] = (max(n, cur) if cur else n, srcs + [src])

    if ph:
        ns = [r['n'] for r in ph.get('reach', [])]
        if ns:
            put('relative_weak', max(ns), f'phase1.json reach (2^n exact)')
            put('additive_weak', max(ns), 'phase1.json reach (additive field)')
        sp = [s['n'] for s in ph.get('spectra', [])]
        if sp:
            put('spectral_gap', max(sp),
                'phase1.json spectra (in-class eigensolve vs closed form)')
    if tn:
        ns = [r['n'] for r in tn.get('reach', [])]
        if ns:
            put('spectral_gap', max(ns),
                'tn.json reach.period_rate vs closed form (decay rate, not an '
                'eigensolve)')
            put('anticoncentration', max(ns),
                'tn.json reach.T_*_anticoncentration (eps_diag at b=0)')
            put('relative_weak', max(ns),
                'tn.json reach (eps_diag at the claimed leader -- '
                'relative_weak only under the collapse + label claim)')
    if cl:
        ns = [r['n'] for r in cl.get('reach', [])]
        for notion in ('anticoncentration', 'relative_weak', 'additive_weak',
                       'measurable_weak', 'relative_strong', 'additive_strong',
                       'measurable_strong'):
            have = [r['n'] for r in cl.get('reach', [])
                    if r.get(f'T_0.0001_{notion}') is not None]
            if have:
                put(notion, max(have),
                    f'tn_classes.json (EXACT max over all 2^n labels'
                    + (', odd depth only' if 'strong' in notion else '') + ')')
    return out


def main():
    S = json.load(open(os.path.join(ROOT, 'status/status.json')))
    for cell, folder in CELLS.items():
        ev = evidence(folder)
        print(f'=== {cell}')
        cur = S[cell]['data']
        for notion in NOTIONS:
            mx, srcs = ev[notion]
            was = cur[notion][0]
            flag = '' if was == mx else '   <-- CHANGED'
            print(f'  {notion:22s} chart={str(was):>5s}  files={str(mx):>5s}'
                  f'{flag}')
            for s in srcs:
                print(f'      {s}')
        print()
    print('The `plots` invariant still applies: a data cell may be green only '
          'if this family\'s plots cell is green. This script reports max n; '
          'greenness is a judgement made from the figure.')


if __name__ == '__main__':
    main()
