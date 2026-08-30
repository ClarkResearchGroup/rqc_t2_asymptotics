# Working notes — Cycle graph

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

## 2026-08-30 — Iggy Implementer (cycle) — Phase 0 + 0b RUN AND PASSED

Context on inheritance: `ensemble.py` and `phase0.py` were written by the
previous cycle instance and committed by the shift lead in `3542da9` ("Recover
two reports that survived only as messages"), but **had never been run to
completion** — there was no `reference/phase0.json` on disk. This entry is the
first execution.

`/opt/miniconda3/envs/rqc-t2/bin/python families/graphs/cycle/phase0.py`
-> **PASSED in 36.3 s** (budget predicted 49.4 s, ratio 0.73x, verdict ok).
Artifact: `families/graphs/cycle/reference/phase0.json`.

### Phase 0 — production vs the independent construction

20 gate rows, all passed. Coverage `(n, q, sector)`:
`(3,2), (4,2), (5,2)` x {same, mixed} and `(3,3)` x {same, mixed}, depths
`T = 1..3`. Worst full-kernel disagreement over all 20 rows: **7.1e-15**
(at `n=3, q=3, mixed, T=1`), against a scaled tolerance
`64 * 2^n * eps_mach` = `1.1e-13` at `n=3` to `4.5e-13` at `n=5`.
The oracle is `tests/test_independent_kernel.py`, which propagates the full
`q^{4n}` two-copy operator and shares no closed form, no factorisation and no
Haar reference with production.

### Phase 0b — the teeth. Three corruptions, and the margin for each

The cycle carries a **third** corruption the playbook does not name, because
`PATTERN.md` Phase 0b's "edge-averaged mixture over the same edges" is this
family's *correct* rule and would be an inert no-op here.

| corruption | rows | full-kernel margin | diagonal margin | caught on diagonal |
|---|---|---|---|---|
| `wrong_layer_rule` (= `brickwork/periodic_boundary`, alternating disjoint) | 18 | 1.67e-1 .. 6.05e-1 | 7.94e-2 .. 6.05e-1 | 18/18 |
| `dropped_wraparound_edge` (= `graphs/path` on `n` sites) | 24 | 1.43e-1 .. 3.41e-1 | 1.30e-1 .. 2.18e-1 | 24/24 |
| `transposed_applier` | 24 | 9.82e-2 .. 4.53e-1 | **0.00e+00 .. 2.22e-16** | **0/24** |

`wrong_layer_rule` runs at `n = 4, 6, 8` only: a periodic brickwork is a proper
2-colouring of the ring's edges, which exists only at even `n`. That is a fact
about the ring, not about the code — a genuine structural difference from
`graphs/path`, where the alternating decomposition exists at every `n`.

**§0.6 item 1's blindness, measured for this family and it is worse than PM's.**
`perfect_matching` records `7.8e-16` on the diagonal; here the transposed
applier moves the diagonal by **exactly 0.00e+00** on 22 of 24 rows and
`2.22e-16` on the other two, against `9.8e-2`–`4.5e-1` on the full kernel. So
for `graphs/cycle` the statement is not "no tolerance will catch it" but the
stronger "the diagonal is bit-identical". Verified range: `n = 4..8`, `q = 2`,
both sectors, `T = 2, 4, 6`.

### The A7 / Class-3 positive gate, and it fires

- `rank K_Haar == 2` with `K_Haar^2 = K_Haar` (1.4e-17) and
  `K K_Haar = K_Haar` (1.1e-16), both sectors, `n = 3, 4, 5`, `q = 2, 3`.
- Deliberate Class-3 corruption — the **stationary (trace) measure** used as the
  Haar reference — caught at `|K^256 - ref| = 2.98e-01` (same-sign) and
  `1.00e+00` (mixed), and by `rank 1 (want 2)` in both. Both the decay check and
  the rank check discriminate; neither is inert.
- Layer-rule structural guards fire: a non-disjoint gate set (the whole ring as
  one simultaneous layer) and the degenerate 2-cycle (a multigraph, not a ring)
  are both refused.
- `detailed_balance` at `T=5` holds to `1.4e-17`; `decays_to_haar` to `2.7e-14`.

### The nine notions, both routes, `n = 4`, `q = 2`

Worst `|production - oracle|` over all nine notions and `T = 1,2,3,4,6,8`:
**1.4e-14**, floor `2^n eps_mach = 3.6e-15`. `spectral_gap_weak ==
spectral_gap_strong == 0.7828427124746198` at every depth (as §A G2 requires —
and note that a check comparing those two entries is now comparing a number with
itself and is not evidence).

That `0.782843` is the same number as upstream's ring `N=4` spectrum
`{0, .217157, .5 x4, .782843, 1}` — so that upstream list is a **parity block**
(8 of the 16 labels), not the whole same-sign kernel, and `0.782843` is
`lambda_1` **within the class**, i.e. already the `A7`-restricted quantity.
Recording that because the list is quoted upstream without saying which object
it is on, and the unrestricted kernel's subdominant is `1`.

Argmax and tie counts at `n=4, q=2`, same-sign, above the floor:
`relative_weak` argmax `15` (all-ones, ties 1) at `T=1`, `7` (ties 4) at `T=2`,
then **label `5` = `0101` (ties 2) for every `T = 3, 4, 6, 8`**;
`additive_weak` argmax `15` at `T=1` then `5` (ties 2) from `T=2` on. So the
two argmaxes differ only at `T = 1, 2` at this size — recorded as data, not yet
a claim (§2.2 wants a range, and `n=4` alone is not one).

### Exemption recorded (rule 17)

Phase 0 is exempt from §0.6 item 6 (carry the deviation, reproject every step):
it compares whole kernels entrywise, so there is no reference row to deviate
from and no tail being read. One clause, so it is a real exemption.
