#!/bin/bash
# run from ~/rqc_t2. Hypercube Q_5 (n=32) exact dense rows, checkpointed chains (exit 3 = resubmit).
# Line 1: same sector b=0 (anticoncentration, weak rows), tail to rel<1e-5 (local rate there is within 5e-5 of the lumped lambda_1; gate vs the exact Aut(Q_5)-lumped b=0 chain: T_L1(1e-3)=249.2273, T_rel(1e-3)=307.1548).
# Line 2: mixed sector single-zero b=(1<<n)-2 (strong rows); runs until L1<1e-4 AND rel<1e-4
#         so strong-relative T_reach(1e-3) is on the curve (rel/L1 ~ 1e10-1e14 at n=32).
sbatch --job-name=hc_z32 -c 32 --mem=160G cluster/cc_chain.sbatch cluster/tasks_graphs/hypercube_dense.txt 1
sbatch --job-name=hc_p32 -c 32 --mem=128G cluster/cc_chain.sbatch cluster/tasks_graphs/hypercube_dense.txt 2
