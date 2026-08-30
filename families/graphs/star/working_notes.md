# Working notes — Star graph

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

## 2026-08-30 — Iggy Implementer (star), Phase 0 + Phase 0b

First code in this folder. Written: `ensemble.py`, `phase0.py`. Results
serialised to `results/phase0.json`.

**Definition fixed.** Hub is site `0`; leaves are `1..n-1`; edges are the `n-1`
spokes `(0,i)`. Layer rule `edge_averaged`: one spoke drawn uniformly per layer,
**one gate per layer**, so `s = T` (`PATTERN.md` §0.7) and there is no
gates-per-layer factor to reconcile.

**Phase 0 gate — PASS.** Production `dense_2n` (built through
`shared.kernels.apply_layer`) vs `tests/test_independent_kernel` at `n=4, q=2`,
depths 1,2,3, both sectors. Max abs diff `1.1e-16`–`3.3e-16` against a tolerance
of `64 * 2^n * eps_mach = 2.27e-13`.

**Assert-oracles.** `haar_rank = 2` in both sectors (`A7`'s one-line witness);
`K H - H`, `H K - H`, `H^2 - H` all `<= 1.7e-16`. `assert_conjugation_invariance`,
`assert_sectors_complete`, `assert_inter_layer_local_invariance`,
`assert_haar_structure`, `assert_haar_reference`, `assert_no_leakage_off_support`
all pass at `n=4`, `q=2`, both sectors.

**Phase 0b — both corruptions rejected. Margins, full kernel vs diagonal:**

| n | sector | corruption | full kernel | diagonal | ref |
|---|---|---|---|---|---|
| 4 | same | sweep layer rule | `5.35e-1` | `3.82e-1` | oracle |
| 4 | same | transposed applier | `3.38e-1` | **`3.33e-16`** | oracle |
| 4 | mixed | sweep layer rule | `5.09e-1` | `5.09e-1` | oracle |
| 4 | mixed | transposed applier | `3.47e-1` | **`8.33e-17`** | oracle |
| 6 | same | sweep | `5.38e-1` | `5.38e-1` | production |
| 6 | same | transposed | `2.11e-1` | **`0.0`** | production |
| 6 | mixed | sweep | `6.72e-1` | `6.72e-1` | production |
| 6 | mixed | transposed | `3.36e-1` | **`0.0`** | production |
| 8 | same | sweep | `6.20e-1` | `6.20e-1` | production |
| 8 | same | transposed | `1.53e-1` | **`0.0`** | production |
| 8 | mixed | sweep | `7.48e-1` | `7.48e-1` | production |
| 8 | mixed | transposed | `3.31e-1` | **`0.0`** | production |

So `PATTERN.md` §0.6 item 1's blindness is now a number for this family:
**a transposed applier is invisible on a star diagonal readout at every `n`
tested (exactly `0.0` at `n = 6, 8`), while costing `1.5e-1`–`3.5e-1` on the
full kernel.** No tolerance will ever catch it on a diagonal. Note the margin on
the full kernel *shrinks* with `n` (`3.4e-1 -> 2.1e-1 -> 1.5e-1` same-sign),
which is worth knowing before anyone quotes it as a fixed safety factor.

**PATTERN.md defect #1 (star).** Phase 0b names one corruption — "an
edge-averaged mixture over the same edges". That is this family's *correct* rule,
so the named corruption is a no-op here. `graphs/path` already reported this and
substituted `alternating_disjoint` on the same connectivity. **That substitution
is not available on the star**: a star has matching number 1, so
`alternating_disjoint` on it is a single deterministic gate and
`families/README.md`'s grid has no such cell. I substituted the **sweep** —
all `n-1` spokes as a sequential product in one layer, `n-1` gates per layer —
which is the gates-per-layer hazard of §0.7 in the shape this connectivity makes
available. It is caught at `5.3e-1`–`7.5e-1`. So the general shape the document
should name is "the layer rule from a different cell on the same connectivity,
**or, where no such cell exists, the same edge set under a different
gates-per-layer convention**".
