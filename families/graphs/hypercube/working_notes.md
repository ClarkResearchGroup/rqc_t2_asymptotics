# Working notes — Hypercube graphs

*Long, append-only, timestamped, messy. This file exists so the short documents
can stay short.*

Nothing yet.
## 2026-09-02 argmax_check.py

Verify/refute: is the fixed probe b=(1<<n)-2 the argmax over all 2^n labels for additive_strong, per sector? (2 row(s), `families/graphs/hypercube/results/argmax_check.json`)

- n=8 same: single-zero is NOT the argmax: true max T_reach=71 (label: all-zero) vs probe T_reach=51 (ratio 1.392x)
- n=8 mixed: single-zero (this site) IS the argmax (T_reach=92, tied with the global max)

