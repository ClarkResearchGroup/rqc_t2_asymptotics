# Star graph

**Status:** Phase 0 gated, Phase 1 exact to `n = 448`, two semi-empirical forms
fitted. Active in `shared.registry`.
**Aliases elsewhere:** upstream calls it `star` too.

## Definition

Interaction graph is a star: hub at site `0`, leaves `1..n-1`, the `n-1` spokes
`(0,i)`, no leaf-leaf coupling. Layer rule `edge_averaged` — **one spoke drawn
uniformly per layer, one gate per layer**, so `s = T` and there is no
gates-per-layer factor. The grid has no `alternating_disjoint` cell here because
a star has matching number 1.

## What is different about this family

It is the only cell with a **non-trivial automorphism group that is not `S_n`**:
`S_1 x S_{n-1}`. Two consequences, and they are separate objects.

- The chain is **strongly lumpable to `(hub bit, leaf weight)`** — `2n` states —
  and that chain is exactly the **trivial `S_{n-1}` isotypic block**.
- The general `Stab(b)` orbit chain has `2(h+1)(n-h) = O(n^2)` states with `2n`
  distinct rows, so `O(n^3)` per depth for the whole family.

**The truncation rank therefore depends on the label's stabiliser, not only on
the sector.** The full `2^n` block's `lambda_2` is an `(n-2)`-fold multiplet in
the *standard* representation, on which every leaf-symmetric label has exactly
zero amplitude. `PATTERN.md` §2.4 has no slot for that; see `theory.tex` §2.3.

## Headline results

| | | verified at |
|---|---|---|
| gap | `1 - lambda_1 = (1 - q^-2)/n + O(n^-2)` | `q = 2,3,4,5`, `n = 16..1024` |
| top of spectrum | equally spaced ladder, `1 - lambda_2 = 2(1 - lambda_1)`; **rank 1 is legal** | `q = 2,3,4,5`, `n = 32..1024` |
| leader label | `(hub bit, leaf weight) = (0, n-1)`, tie count 1 | `q = 2`, `n = 12..60` full max |
| anticoncentration/2-design gap | `-> 2 n ln((q+1)/(q-1))` | `q = 2,3,4`, `n = 64..448` |
| binding resource | **float64 dynamic range at `n ~ 512`** — not time (`24 s` at `n = 448`), not memory | `q = 2` |

The two closed forms agree with the measurement to `5e-6` and `2e-4` relative
respectively, with nothing fitted. The leader label is `q = 2` only, and the
depth gap at `q = 3, 4` assumes it.

## Files

- `theory.tex` — the formulas, their status tags and verified ranges, the
  assumptions and where each enters.
- `optimizations.md` — the reduction and what it costs.
- `working_notes.md` — the long append-only record, including the four
  `PATTERN.md` defects found and one bug that nearly became a reported result.
- `auditor_suggestions.md` — correctness and speed findings.
- `reference/reference.json` — pinned reference values (lumped spectrum, row
  curves, the four same-sign notions with argmax and tie count, the two closed
  forms, the three walls). Regenerate only when the physics changes, never to
  make a test pass.
- `results/` — every number above, as JSON. `phase1.json` is `n = 6..60` with
  the **full** max over all leaf weights; `phase1_large.json` (`68..224`) and
  `phase1_xl.json` (`256..448`) take the max over a documented `h` subset,
  recorded as `h_set` in every row.

## Code

| file | what it is |
|---|---|
| `ensemble.py` | `LAYER_RULE`, `edges`, `layers`, `routes` — the registry's view |
| `phase0.py` | the gate against `tests/test_independent_kernel`, plus Phase 0b's two corruptions with their margins |
| `spectrum.py` | matrix-free `2^n` spectrum per closed class, both sectors |
| `reduced.py` | the `S_{n-1}` lumping and the general `Stab(b)` orbit chain |
| `gate_reduced.py` | the reduced route vs the dense `2^n` route, and three teeth |
| `phase1.py` | exact depth curves in the ratio deviation gauge |
| `qdep.py` | the `q` dependence of both closed forms |

**Run order:** `phase0.py`, `gate_reduced.py`, then `spectrum.py` / `phase1.py`.
Nothing in the last two should be believed without the first two having passed —
this family produced a plausible wrong answer once already (`working_notes.md`,
"a bug I nearly reported as a result").

## Notes

The `120 s` project cap is never approached: the longest script here is `46 s`
(`spectrum.py` to `n = 18`) and `phase1.py` reaches `n = 448` in `24 s`.
