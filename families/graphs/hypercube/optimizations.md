# Optimizations — Hypercube graphs

*Short. Current. A summary of what was done and why it works — not a record of
how it was arrived at. That belongs in `working_notes.md`.*

- **Orbit reduction under `Aut(Q_m)`** (`argmax_orbits.py`): `L1`, `rel`, `diag` of row `b` are invariant under `b -> g.b`, so the certified argmax over all `2^n` labels needs one dense propagation per orbit representative (402 same-sector / 401 mixed at `n=16`, vs 65536 labels). Gated by an exhaustive brute-force check at `n=4, 8`.
- **`Stab(b)`-lumped chain** (`argmax_orbits.py rloc`, `spectrum.py lumped`): a single row propagates exactly on the orbits of the stabiliser of `b` (3984 states for single-zero, 402 for `b=0`, vs 65536 at `n=16`), giving exact top eigenvalues and tails to `E` ~ 1e-64; agrees with dense to <= 7e-13 relative.
