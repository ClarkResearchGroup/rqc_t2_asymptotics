# Optimizations: path graph

### Closed forms instead of `2^n` eigensolves
**What:** the spectrum is given by subset sums of `n-1` single-particle levels
(`spectrum.py`), and the dominant eigenvectors are explicit functions of the
label (`wall_form.py`, `mixed_form.py`).
**Why it works:** in the domain-wall basis the chain is a free-fermion problem.
**Speedup:** the gap needs no eigensolve at any `n`; the same-sign eigenvector
costs `O(n)` per label.
**Costs:** explicit eigenvectors are written only for the one-wall modes.
