# Working notes — Brickwork — open boundary

*Long, append-only, timestamped, messy. This file exists so the short documents
can stay short.*

Detailed records go here: what was tried, what failed and why, parameter sweeps
that went nowhere, half-finished derivations, reasoning that was superseded.
Dead ends are worth writing down precisely because they are dead ends — the next
agent should not re-walk them.

Discipline, so this stays useful rather than becoming a swamp:
- **Append; never rewrite.** Correct an earlier entry with a later one.
- **Timestamp and sign every entry** (`## 2026-08-29 — Iggy Implementer`).
- **Nothing here is authoritative.** When something settles, promote it into
  `theory.tex`, `optimizations.md`, or `README.md`, and leave the raw record
  here. A reader must never need this file to understand the family.
- **Don't summarise.** The short docs are the summary; that's their job.

---

## 2026-08-30 — Iggy Implementer (brickwork) — the driver, and Phase 0/0b green

### What was built

- `families/brickwork/cycle_driver.py` — `apply_cycle(S, layer_cycle, q, sector,
  depth, t0=0, ...)`, plus `averaged_layer` (the corruption) and
  `period_layer_cycle`. **STAGING LOCATION.** It is proposed for
  `shared/kernels.py` beside `apply_layer`; it sits under `families/brickwork/`
  because both my cells need it and `CONVENTIONS.md` §9 forbids duplicated
  infrastructure. Header carries the promotion checklist.
- `families/brickwork/open_boundary/ensemble.py`,
  `families/brickwork/periodic_boundary/ensemble.py`.
- Both cells added to `shared.registry.ACTIVE` (my registry entry).
  `LAYER_RULE_APPLIERS['alternating_disjoint']` left at `None` deliberately:
  that key means *a shared applier is wired*, and none is yet.
- `families/brickwork/open_boundary/phase0.py` — **PASSED, 36.6 s**, record at
  `reference/phase0.json`. Predicted 19.3 s, actual 36.6 s (1.90x; the cost
  model is calibrated off `graphs/path`, whose oracle layer is 1 gate against
  brickwork's `~n/2`, so the miss is in the expected direction).

### Phase 0: the gate

Production (`apply_cycle` on `shared.kernels.apply_layer`) against the
independent construction (`tests/test_independent_kernel.py`'s invariant-theory
twirl on the full `q^(4n)` two-copy operator), driven around the same cycle.
Worst `|dK|_max` over all depths and both sectors:

| n, q | worst | tol |
|---|---|---|
| 3, 2 | 2.8e-16 | 1.1e-13 |
| 4, 2 | 5.6e-16 | 2.3e-13 |
| 3, 3 | 7.3e-15 | 1.1e-13 |
| 5, 2 | 3.3e-16 | 4.5e-13 |

Depths 1–3 (both parities). `[V]`.

### The defining property, measured rather than asserted

Upstream pins `assert not np.allclose(K_even @ K_odd, avg @ avg)`. A `not
allclose` passes on any difference at all, so I recorded the margin instead
(`stage_alternation`), q=2:

| n | sector | `\|K_e K_o - avg^2\|` | on the DIAGONAL | `\|[K_e, K_o]\|` |
|---|---|---|---|---|
| 4 | same | 3.24e-1 | 1.75e-1 | 6.48e-1 |
| 4 | mixed | 2.70e-1 | 2.40e-1 | 4.80e-1 |
| 6 | same | 3.35e-1 | 1.68e-1 | 5.83e-1 |
| 6 | mixed | 2.70e-1 | 2.40e-1 | 4.80e-1 |
| 8 | same | 3.00e-1 | 1.59e-1 | 4.78e-1 |
| 8 | mixed | 2.70e-1 | 2.40e-1 | 4.80e-1 |

The mixed-sector numbers are **exactly constant in n** (2.70e-1 / 2.40e-1 /
4.80e-1 at n=4,6,8) while the same-sign ones move. Not chased; recorded.

Also asserted and green: `spec(K_e K_o) = spec(K_o K_e)` to 1.8e-15 (they are
conjugate). That is what licenses reporting **one** period gap for the family
even though the period *kernel* depends on the starting phase.

### A6 IS FALSE AT EVEN DEPTH — measured here on 4 (n, q) points and both sectors

Detailed balance of `K^(T)` itself, within each closed class's stationary
measure, `max |pi_b K(b,a) - pi_a K(a,b)|`:

| n, q | sector | T=3 (odd) | T=4 (even) | `shared.kernels.reversibility_residual` |
|---|---|---|---|---|
| 3, 2 | same | 1e-17 | **1.03e-2** | 3e-17 |
| 3, 2 | mixed | 1e-17 | **3.66e-3** | 0.0 |
| 4, 2 | same | 1e-17 | **1.30e-2** | 3e-17 |
| 4, 2 | mixed | 1e-17 | **3.25e-3** | 0.0 |
| 3, 3 | same | 0.0 | **4.15e-3** | 0.0 |
| 3, 3 | mixed | 0.0 | **7.12e-4** | 0.0 |
| 5, 2 | same | 1e-17 | **9.41e-3** | 3e-17 |
| 5, 2 | mixed | 0.0 | **1.74e-3** | 0.0 |

**Independent confirmation of audit F21, and a stronger one than the recorded
instance.** `shared.kernels.reversibility_residual` takes `(q, sector, parity)`
— no `n`, no layer word, no depth — so it returns `3e-17` and passes at every
row of that table, including the eight where the property it is named for is
false by 1e-2. The recorded instance was one point (n=4 q=2 open, depth 2,
3.3e-2); this is eight points spanning two `q` and three `n`, and the residual
is `O(1e-2)` to `O(1e-4)` throughout while the shared check is flat at machine
epsilon. Nothing that consumes `assert_reversible` can distinguish this family's
odd depths from its even ones.

### The diagonal collapse IS numerically exact at even depth, where it is unlicensed

`PATTERN.md` §0.2's rider, confirmed at n=4, q=2, same-sign, T=1..8:
`max_{b,a} |K^T(b,a)/pi_b(a) - 1|` equals its diagonal restriction **exactly**
(agreement to 1e-12 relative) at every depth of both parities — including
T=2,4,6,8 where `A1''` and `A6` both fail.

The new number is the **argmax tie count**, which does depend on parity:
**16 ties at odd depth, 8 at even depth** (out of 256 pairs), at every depth
checked. So the max is attained by a diagonal/off-diagonal tie at odd depth and
by a strictly smaller tie set at even depth. A collapse argmax quoted without
its tie count would report index order here.

### The A1 failure reproduced from the other side

`additive_weak` at n=4, q=2, T=2 comes out **0.8235294117647058**. That is
exactly the `eps_a = 0.8235` recorded in `PATTERN.md` §C as *one of the two
orientation-word values* for `brickwork/open_boundary` at n=4 depth 2 (the other
is 1.2706). So the sector-reduced route returns the **smaller** of the two —
independent confirmation, from a route that knows nothing about orientation
words, that the under-report is real and is in the certificate-manufacturing
direction. `ensemble.a1_holds(T)` is `False` at even T and
`notions_at_depth(..., sector_collapse_licensed=False)` **withholds**
`additive_strong`, `measurable_strong`, `relative_strong` and
`spectral_gap_strong` at T=2,4,6,8 rather than returning them wrong.

### Phase 0b teeth — four corruptions, and the playbook's named one is LIVE here

Margins as `full / diagonal`, q=2, over sectors and T=1..4. `n=4` is against the
independent oracle; `n=6,8` against the already-gated production route.

| corruption | full | diagonal |
|---|---|---|
| `averaged_layers_power` (upstream's pinned error) | 1.8e-1 .. 4.8e-1 | **1.2e-1 .. 4.8e-1 — CAUGHT** |
| `transposed_applier` | 1.8e-1 .. 8.0e-1 | **0.0 .. 5.6e-16 — MISSED, always** |
| `wrong_cycle_phase` (`t0=1`) | 1.5e-1 .. 9.6e-1 | 4.3e-2 .. 9.6e-1 at ODD T; **0.0 at EVEN T** |
| `edge_averaged_same_edges` (= `graphs/path`) | 2.7e-1 .. 7.3e-1 | 2.7e-1 .. 7.3e-1 |
| `stationary_measure_as_haar_reference` | 3.0e-1 same / 1.0 mixed | rank 1, want 2 |

Three findings in that table.

1. **PLAN-D7, from the other side of the boundary.** `PATTERN.md` Phase 0b's
   *named* corruption — an edge-averaged mixture over the same edges — was found
   inert on four of seven cells because it is those families' own rule. **On
   brickwork it is live**, caught at 2.7e-1..7.3e-1 on both the full kernel and
   the diagonal, because edge-averaging these edges is `graphs/path`: a
   different cell of the grid on the same connectivity. So the general form
   ("the layer rule from a different cell on the same connectivity") is
   confirmed a fifth time, and brickwork is the cell where the specific
   instance happens to be the right one.
2. **The transposed applier is invisible to the diagonal here too** — 0.0 to
   5.6e-16 at every n, both sectors, every depth. Fifth family, same conclusion.
3. **NEW, and brickwork-only: a diagonal readout cannot see the CYCLE PHASE at
   even depth.** `wrong_cycle_phase` moves the full kernel by 1.5e-1..6.5e-1 at
   even T and the diagonal by **exactly 0.0 to 5.6e-17**. At odd T the diagonal
   does see it (4.3e-2..9.6e-1). No other family can express this corruption —
   a length-1 cycle has one phase — and it is a second, independent instance of
   §0.6 item 1's mechanism: at even depth the two phase-shifted words are
   `(K_e K_o)^{T/2}` and `(K_o K_e)^{T/2}`, which are conjugate, and their
   diagonals coincide to machine epsilon. **Verified range: n = 4, 6, 8; q = 2;
   T = 2, 4; both sectors.**

Guards fed the input they exist to refuse, all FIRED: `apply_cycle` on a bare
gate set; `apply_cycle` on `[even, odd]` gate sets read as a cycle;
`layers(1)`.

### Spectral gap of the PERIOD operator (recorded, not yet Phase 2 work)

`subdominant_modulus` of the two-layer period, q=2: **0.16 at n=3, 0.32 at n=4,
0.4189 at n=5**; q=3: 0.09 at n=3. Same and mixed sectors agree to 1.7e-16 at
every point — **G2's sector similarity confirmed on a fifth family**, and note
the gap is read off the PERIOD, not off `K^T`, which would have returned
`lambda_1^T`.

### Dominant label at n=4 — measured, with its tie count

`arg_relative_same = 5` with **4 ties** at every depth T=1..8. Label 5 = `0101`;
the tie set is the four weight-2 labels `{0101, 0110, 1001, 1010}`, and **`1001`
is the paper's entangled-boundaries label `[1 0 ... 0 1]`**. So at n=4 the
published leader is tied-optimal, not uniquely optimal, and `best_row` returns
the lowest index among the ties. A bare argmax here would have reported `0101`
as the finding, which is index order. Not yet a claim — n=4 only.
