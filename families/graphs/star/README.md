# Star graph

**Status:** Phase 0 gated; Phase 1 exact to `n = 448` (same-sign) and to
`n = 40` for **all nine notions in both sectors**. The dominant **eigenvector**
has a closed form (`PATTERN.md` 2.5b), and the eigenvalue ladder, both
amplitudes, their ratio and the leader label follow from it with nothing fitted.
Active in `shared.registry`.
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
| **dominant eigenvector** | `u_1(a) = sqrt(n)[G(y) + c_b H(y)/(n-1)]`, `y = \|a\|/n` — the degree-1 Krawtchouk mode times a tilt `[1 + 2q(y-ybar)/(q^2-1)]^{-1/q^2}`, plus the hub's back-reaction. **Derived, no fitted constant** | `q = 2,3,4,5`, `n = 16..448`, pointwise |
| **amplitude** | `A(a)/n -> G(\|a\|/n)^2`; `A_anti/n -> s((q+1)/q)^{2/q^2} = 1/sqrt6` and `A_lead/n -> (1/s)((q-1)/q)^{2/q^2} = 3/sqrt2` at `q=2` | `q = 2,3,4`, `n = 16..448` |
| gap | `1 - lambda_1 = (1 - q^-2)/n + O(n^-2)`, and the whole ladder `n(1-lambda_j) -> j(1-q^-2)` — **derived from the eigenvector** | `q = 2,3,4,5`, `n = 16..1024` |
| top of spectrum | equally spaced ladder; `u_j -> He_j(sqrt(n) G)/sqrt(j!)`, so `G` is the Koenigs linearizer; **rank 1 is legal** | `q = 2,3,4,5`, `n = 32..1024` |
| leader label | `(hub bit, leaf weight) = (0, n-1)`, tie count 1 — and **derived**: `A(0,n-1) - A(1,n-1) -> (4/q)((q-1)/q)^{2/q^2} > 0` | `q = 2`, `n = 12..60` full max; margin at `q = 2,3,4`, `n = 32..448` |
| anticoncentration/2-design gap | `-> 2 n ln((q+1)/(q-1))` | `q = 2,3,4`, `n = 64..448` |
| binding resource | **float64 dynamic range at `n ~ 512`** — not time (`24 s` at `n = 448`), not memory | `q = 2` |
| `relative_strong` | `Theta(n^2)` layers, against `Theta(n)` for every other notion — **and no `PATTERN.md` §D memory wall here** | `q = 2`, `n = 6..40` |
| strong-notion sector | **mixed** attains both strong notions at every size | `q = 2`, `n = 6..40` |

The two closed forms agree with the measurement to `5e-6` and `2e-4` relative
respectively, with nothing fitted. The leader label is `q = 2` only, and the
depth gap at `q = 3, 4` assumes it.

**The amplitude constants are derived, not recognised.** `1/sqrt6` and `3/sqrt2`
were originally read off the `q = 2` decimals; they now come out of one
`q`-dependent object checked at four `q` and at every label at once. See
`theory.tex` §4 for the form, the derivation and its three checks — the
eigenvalue equation at every component, the ratio `u_1(0,n-1)/u_1(0,0)`, and the
pointwise residual (never `L2`: `PATTERN.md` §0.3). The whole of §4 costs
`13.2 s` in `eigenvector.py`.

**The tilt is why an `L2` check would have passed a wrong form.** It equals `1`
at `y = ybar`, where `pi` puts all its mass, so the exact eigenvector's `L2`
overlap with the *plain* Krawtchouk mode is `1 - 1.2e-3` while its pointwise
value at the anticoncentration label is `23%` off. `figures/star_tilt.png`.

**`relative_strong` escapes §D's memory wall because of the automorphism group,
not because of anything about the notion.** §D's `4^n` pair max collapses under
`S_1 x S_{n-1}` to `O(n^3)` orbit pairs, and the collapse is legal for a *ratio*
readout because `pi` is constant on orbits. Read that as *"the §D wall is a wall
for families with small automorphism groups"* — `graphs/complete` and
`perfect_matching` carry `S_n` and should do at least as well; nobody has
checked. No dominant-pair claim is made or needed: the max is taken over every
orbit pair.

Leading-order form, **derived, nothing fitted**, for the `n^2`:
`T(eps) ~ n[2n ln q - ln(q^2-1) + ln(1/eps)]/(1 - q^-2)`, giving
`1.848 n^2 + 4.68 n` at `q = 2, eps = 1e-2` against a measured
`1.800 n^2 + 25.9`. The measured/predicted ratio rises `0.854 -> 0.924` over
`n = 6..40` — converging from below. Separating the finite-`n` gap correction
from the amplitude is Phase 2 and is **open**.

## Files

- `theory.tex` — the formulas, their status tags and verified ranges, the
  assumptions and where each enters.
- `optimizations.md` — the reduction and what it costs.
- `working_notes.md` — the long append-only record, including the four
  `PATTERN.md` defects found and one bug that nearly became a reported result.
- `auditor_suggestions.md` — correctness and speed findings.
- `reference/notions_all.json` — the nine notions, both sectors, at the gated
  sizes and depths only, with the gate residuals beside them.
- `reference/reference.json` — pinned reference values (lumped spectrum, row
  curves, the four same-sign notions with argmax and tie count, the two closed
  forms, the three walls). Regenerate only when the physics changes, never to
  make a test pass.
- `results/eigenvector.json` — the eigenvector form's three checks at
  `q = 2,3,4,5`, `n = 16..448`, plus the derived ladder, the leader margin, the
  parity splitting and the closed forms themselves.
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
| `notions_all.py` | **all nine notions, both sectors**, gated against dense `2^n` at `n = 6, 8, 10` |
| `amplitude.py` | the amplitude `A = u_1(b)^2`, measured, two independent routes |
| `eigenvector.py` | **`PATTERN.md` 2.5b**: the closed-form eigenvector, its three checks, the derived ladder, the derived leader margin, and four teeth. `13.2 s` |

**Run order:** `phase0.py`, `gate_reduced.py`, then `spectrum.py` / `phase1.py` /
`notions_all.py`.
Nothing in the last two should be believed without the first two having passed —
this family produced a plausible wrong answer once already (`working_notes.md`,
"a bug I nearly reported as a result").

## Notes

The `120 s` project cap is never approached: the longest script here is `66 s`
(`notions_all.py` to `n = 40`, both sectors), then `46 s` (`spectrum.py` to
`n = 18`); `phase1.py` reaches `n = 448` in `24 s`.

**One `PATTERN.md` defect is live and is not ours to fix:** Phase 0's tolerance
rule is an *absolute* `2^n eps_mach`, which is the right scale for a kernel entry
or a TVD and the wrong one for the relative-error notions, whose size is
`~q^{2n}`. It **rejects two correct routes** at `n = 10` on `relative_strong` at
a relative discrepancy of `1.8e-16`. `notions_all.py` uses a two-armed tolerance
and records `rejected_by_absolute_rule` on every row so the defect stays in the
data. Detail in `working_notes.md`.
