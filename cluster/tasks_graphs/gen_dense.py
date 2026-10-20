"""Write cluster/tasks_graphs/dense.txt and dense_submit.sh: exact_dense.py runs for
path/cycle at n = 22..34 (even), rows: single-zero mixed (additive_strong argmax) and
all-zeros same sector (anticoncentration / relative_weak / weak notions)."""
import os
H = os.path.dirname(os.path.abspath(__file__))
rows = {'path': ('end', 'mixed'), 'cycle': ('probe', 'mixed')}
lines, sub = [], []
for n in range(22, 35, 2):
    for fam in ('cycle', 'path'):
        for row, sec in (rows[fam], ('zero', 'same')):
            lines.append(f'$PY families/graphs/cycle/exact_dense.py --family {fam} --n {n} '
                         f'--sector {sec} --row {row} '
                         f'--outdir families/graphs/{fam}/results/exact_dense')
            mem = max(16, int((3.5 if sec == "mixed" else 9) * 8 * 2**n / 2**30) + 16)
            cpu = 16 if n <= 26 else 32
            sub.append(f'sbatch --job-name=dn_{fam[0]}{row[0]}{n} -c {cpu} --mem={mem}G '
                       f'cluster/cc_chain.sbatch cluster/tasks_graphs/dense.txt {len(lines)}')
open(os.path.join(H, 'dense.txt'), 'w').write('\n'.join(lines) + '\n')
open(os.path.join(H, 'dense_submit.sh'), 'w').write('#!/bin/bash\n# run from ~/rqc_t2; pass n values\n'
    + '\n'.join(sub) + '\n')
