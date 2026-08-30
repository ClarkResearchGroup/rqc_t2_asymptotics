# Optimizations — Cycle graph

*Short. Current. A summary of what was done and why it works — not a record of
how it was arrived at. That belongs in `working_notes.md`.*

**Family-specific tricks only.** Anything that would help another family is in
the wrong file: promote it to the shared optimization notes and leave a pointer.

### Closed-form spectrum instead of an eigensolve

**What:** every same-sign eigenvalue is `1 - sum_{k in W} eps_k` over
even-size subsets `W` of `n` free-fermion levels — periodic momenta for one
parity block, antiperiodic for the other (`spectrum.py`).
**Why it works:** the ring's same-sign layer is a free-fermion (BdG) problem in
the domain-wall/character basis, and walls come in even numbers because they
have no end to fall off.
**Speedup:** unbounded — `lambda_1`, `lambda_2` and `g_out(1)` at any `n` in
constant time, against a dense `eigh` that costs 4.0 s and 134 MB at `n = 12`
and is memory-bound near `n = 14`.
**Costs:** eigenvalues only. Nothing here gives eigenvectors, so the amplitude
still needs a propagation.

### Single-row propagation for the deliverable, licensed by the label claim

**What:** propagate one row (the all-zeros label) instead of all `2^n`
(`amplitude.py`), in the additive deviation gauge with reprojection.
**Why it works:** the weak-relative-error argmax **is** the all-zeros label,
uniquely, for `n >= 7` and `T >= 3n` (measured, `curve.py`), and the diagonal
collapse is measured exact. So the single row is the max-over-labels quantity
inside that range, not a lower bound on it.
**Speedup:** `n = 18` in 12.6 s against an all-labels route that costs 21.6 s at
`n = 10` and `4^n` memory. Reach goes from `n = 10` to `n = 20`.
**Costs:** outside the claim's verified range (`n > 10`, or `q != 2`) it is a
**lower bound** and must be labelled one.

### Extrapolate with closed-form rates, fit only amplitudes

**What:** read `A = c_1(a*)` off `eps(T)/lambda_1^T` by least squares against
`A + sum_j B_j rho_j^T`, where the `rho_j` come from the closed-form spectrum
and only the `B_j` are free.
**Why it works:** the momentum selection rule says exactly which modes
contaminate the plateau, and the spectrum gives their rates exactly. A fit with
no free exponent cannot absorb a modelling error into a rate.
**Speedup:** not speed — accuracy. Agreement with the dense eigendecomposition
goes from `9e-4` (last plateau point at `n = 18`) to `1e-7`.
**Costs:** it presumes the selection rule. Using `lambda_2/lambda_1` as the rate
instead — the number the playbook would hand you — is wrong by `2.2e-4` at
`n = 12` and the error grows with `n`; that is the gate's tooth.

### Corrupt with the neighbouring cell, not with the named corruption

**What:** `PATTERN.md` Phase 0b names "an edge-averaged mixture over the same
edges" as a corruption. That **is** this family's correct rule, so it is an
inert no-op here. The corruptions that bite on a ring are
`alternating_disjoint` (= `brickwork/periodic_boundary`, even `n` only, since a
2-colouring of the ring's edges needs even `n`) and `dropped_wraparound_edge`
(= `graphs/path`).
**Why it works:** both are same-graph, different-ensemble — the mistake a
taxonomy slip would actually produce.
**Speedup:** n/a; this is a correctness trick.
**Costs:** the wraparound corruption has the smallest margin of the three by
construction (`1.4e-1`), which is the number worth knowing.
