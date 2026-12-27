"""Draw the summary table with selected entries highlighted, for the README.

Numbers are read from table_data.json.  To change what is emphasised, edit
HIGHLIGHTS: each group is a colour, the (family, measure) cells to outline, and
the cells to tint without an outline.

Run:  python summary_table/highlights.py
writes summary_table/highlights.png and the plain copy of the table in README.md
(between the 'table' comment markers).
"""
import json
import os

import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.patches import Circle, FancyBboxPatch, Rectangle

HERE = os.path.dirname(os.path.abspath(__file__))

ROWS = [
    ('brickwork/open_boundary', 'open chain, brickwork'),
    ('brickwork/periodic_boundary', 'ring, brickwork'),
    ('graphs/path', 'open chain, random gates'),
    ('graphs/cycle', 'ring, random gates'),
    ('graphs/complete', 'complete graph'),
    ('graphs/hypercube', 'hypercube'),
    ('graphs/star', 'star, random order'),
    ('spiral_staircase', 'star, repeated order (spiral)'),
    ('graphs/tree', 'binary tree'),
    ('perfect_matching', 'random perfect matchings'),
]
COLUMNS = [
    ('spectral_gap', 'gap rate'),
    ('anticoncentration', 'anti-\nconcentration'),
    ('weak_additive', 'additive\nerror'),
    ('weak_relative', 'relative\nerror'),
    ('strong_additive', 'additive\nerror'),
    ('strong_relative', 'relative\nerror'),
]
OTHERS = [m for m, _ in COLUMNS if m != 'strong_additive']
RANKED = ['perfect_matching', 'graphs/complete', 'graphs/star']
# (colour, outlined cells, tinted cells, inset of the outline, badge corner); numbered in this order
HIGHLIGHTS = [
    ('#257de0', [(f, 'strong_additive') for f in ('graphs/star', 'spiral_staircase')], [], 0.11, 'bottom'),
    ('#f47230', [(f, 'strong_additive') for f in RANKED],
     [(f, m) for f in RANKED for m in OTHERS], 0.05, 'top'),
    ('#00b894', [('graphs/hypercube', 'strong_additive')],
     [('graphs/hypercube', m) for m in OTHERS], 0.05, 'top'),
]
INK, MUTED, RULE = '#191919', '#666666', '#c2c2c2'
X0, W, H = 3.05, 1.18, 0.40          # label width, cell width, cell height (inches)


def cell_text(entry, measure):
    if measure == 'spectral_gap':
        return '%.2f' % entry['r'], False
    c, linear = entry[measure]['gates_per_site_leading_coeff'], entry[measure]['form'] == 'n'
    star = '*' if 'unsure' in entry[measure] else ''
    return (r'%.2f $n$%s' if linear else r'%.2f ln $n$%s') % (c, star), linear


def blocks(cells):
    """Split a group's cells into rectangles of adjacent rows and columns."""
    rows, cols = [f for f, _ in ROWS], [m for m, _ in COLUMNS]
    pos = {(rows.index(f), cols.index(m)) for f, m in cells}
    out = []
    while pos:
        r0, c0 = min(pos)
        c1 = c0
        while (r0, c1 + 1) in pos:
            c1 += 1
        r1 = r0
        while all((r1 + 1, c) in pos for c in range(c0, c1 + 1)):
            r1 += 1
        out.append((r0, r1, c0, c1))
        pos -= {(r, c) for r in range(r0, r1 + 1) for c in range(c0, c1 + 1)}
    return out


def markdown(data):
    """The same table as GitHub markdown; the number of each example marks its outlined cells."""
    names = ['gap rate', 'anticoncentration', 'weak additive', 'weak relative',
             'strong additive', 'strong relative']
    marks = {}
    for k, group in enumerate(HIGHLIGHTS, 1):
        for cell in group[1]:
            marks.setdefault(cell, []).append(str(k))
    lines = ['| circuit family | ' + ' | '.join(names) + ' |', '|---' * (len(names) + 1) + '|']
    for fam, label in ROWS:
        row = [label]
        for m, _ in COLUMNS:
            s, linear = cell_text(data[fam], m)
            s = s.replace('$n$', 'n').replace('*', r'\*')
            s = '**%s**' % s if linear else s
            if (fam, m) in marks:
                s += ' <sup>(%s)</sup>' % ', '.join(sorted(marks[fam, m]))
            row.append(s)
        lines.append('| ' + ' | '.join(row) + ' |')
    return '\n'.join(lines)


def main():
    with open(os.path.join(HERE, 'table_data.json')) as fh:
        data = json.load(fh)
    width, height = X0 + W*len(COLUMNS) + 0.15, H*len(ROWS) + 1.60
    fig = plt.figure(figsize=(width, height), facecolor='white')
    ax = fig.add_axes([0, 0, 1, 1])
    ax.set_xlim(0, width)
    ax.set_ylim(0, height)
    ax.axis('off')
    top = H*len(ROWS) + 0.55
    y = lambda r: top - H*(r + 0.5)
    x = lambda c: X0 + W*(c + 0.5)
    c = [m for m, _ in COLUMNS].index('strong_additive')      # grey band: the odd column out
    ax.add_patch(Rectangle((X0 + W*c, 0.52), W, top + 0.55 - 0.52, fc='#f0f0f0', lw=0, zorder=0))
    ax.plot([0.1, width - 0.1], [top + 0.03]*2, color=RULE, lw=1)
    ax.plot([0.1, width - 0.1], [0.52]*2, color=RULE, lw=1)
    for c, (_, name) in enumerate(COLUMNS):
        ax.text(x(c), top + 0.12, name, ha='center', va='bottom', color=MUTED, fontsize=10)
    for c0, c1, name in ((2, 3, 'usual (weak)'), (4, 5, 'strong')):
        ax.text((x(c0) + x(c1))/2, top + 0.68, name, ha='center', color=INK, fontsize=10.5)
        ax.plot([x(c0) - 0.45*W, x(c1) + 0.45*W], [top + 0.60]*2, color=RULE, lw=0.8)
    style = 'round,pad=0,rounding_size=0.06'
    for k, (color, outlined, tinted, inset, corner) in reversed(list(enumerate(HIGHLIGHTS, 1))):  # 1 on top
        for cells, outline in ((tinted, False), (outlined, True)):
            for r0, r1, c0, c1 in blocks(cells):
                a, b = X0 + W*c0 + inset, top - H*(r1 + 1) + inset - 0.015
                w, h = W*(c1 - c0 + 1) - 2*inset, H*(r1 - r0 + 1) - 2*inset + 0.03
                ax.add_patch(FancyBboxPatch((a, b), w, h, boxstyle=style, fc=color,
                                            alpha=0.10, lw=0))
                if not outline:
                    continue
                ax.add_patch(FancyBboxPatch((a, b), w, h, boxstyle=style, fc='none', ec=color, lw=1.8))
                yb = b + h - 0.01 if corner == 'top' else b + 0.01
                ax.add_patch(Circle((a + 0.01, yb), 0.105, fc=color, ec='white', lw=1, zorder=4))
                ax.text(a + 0.01, yb - 0.008, str(k), ha='center', va='center', color='white',
                        fontsize=8.5, fontweight='bold', zorder=5)
    for r, (fam, label) in enumerate(ROWS):
        ax.text(0.15, y(r), label, va='center', color=INK, fontsize=11)
        for c, (m, _) in enumerate(COLUMNS):
            s, linear = cell_text(data[fam], m)
            ax.text(x(c), y(r), s, ha='center', va='center', color=INK, fontsize=11,
                    fontweight='bold' if linear else 'normal')
    ax.text(0.15, 0.24, 'Leading depth in gates per site, qubits, large n at fixed error. '
            'Bold: linear in n. *: not settled.\n'
            'Tinted: same ranking in every column (2), or equal to the complete graph (3). Outlined in 2 and 3: the exception.', color=MUTED, fontsize=9, va='center')
    out = os.path.join(HERE, 'highlights.png')
    fig.savefig(out, dpi=200)
    print('wrote', out)
    readme = os.path.join(HERE, '..', 'README.md')
    with open(readme) as fh:
        text = fh.read()
    start, end = '<!-- table:start -->', '<!-- table:end -->'
    head, rest = text.split(start)
    tail = rest.split(end)[1]
    with open(readme, 'w') as fh:
        fh.write(head + start + '\n\n' + markdown(data) + '\n\n' + end + tail)


if __name__ == '__main__':
    main()
