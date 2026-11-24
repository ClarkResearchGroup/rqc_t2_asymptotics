# Star graph

**Status:** all nine notions have a written-out asymptotic form as of
2026-09-01. Phase 0 gated; Phase 1 exact to `n = 448` (same-sign) and to
`n = 40` for **all nine notions in both sectors**. The dominant **eigenvector**
has a closed form (`PATTERN.md` 2.5b), and the eigenvalue ladder, both
amplitudes, their ratio, the leader label and — as of 2026-08-30 —
**`additive_weak`/`measurable_weak`** follow from it with nothing fitted.
`additive_strong`/`measurable_strong` closed 2026-09-01 from the mixed sector's
**rank-2 near-degenerate cluster** — an amplitude affine in the depth, with two
fitted constants that both sit inside a logarithm.
Active in `shared.registry`.
**Aliases elsewhere:** upstream calls it `star` too.

## Definition

Interaction graph is a star: hub at site `0`, leaves `1..n-1`, the `n-1` spokes
`(0,i)`, no leaf-leaf coupling. Layer rule `edge_averaged` — **one spoke drawn
uniformly per layer, one gate per layer**, so `s = T` and there is no
gates-per-layer factor. The star's `alternating_disjoint`
cell is a different family, `families/spiral_staircase` (spokes swept in fixed
order).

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
zero amplitude. `PATTERN.md` §2.4 has no slot for that; see
`theory_working_notes.tex`, the subsection showing the truncation rank is a
property of the label's stabiliser.

## Headline results

| | | verified at |
|---|---|---|
| **dominant eigenvector** | `u_1(a) = sqrt(n)[G(y) + c_b H(y)/(n-1)]`, `y = \|a\|/n` — the degree-1 Krawtchouk mode times a tilt `[1 + 2q(y-ybar)/(q^2-1)]^{-1/q^2}`, plus the hub's back-reaction. **Derived, no fitted constant** | `q = 2,3,4,5`, `n = 16..448`, pointwise |
| **amplitude** | `A(a)/n -> G(\|a\|/n)^2`; `A_anti/n -> s((q+1)/q)^{2/q^2} = 1/sqrt6` and `A_lead/n -> (1/s)((q-1)/q)^{2/q^2} = 3/sqrt2` at `q=2` | `q = 2,3,4`, `n = 16..448` |
| gap | `1 - lambda_1 = (1 - q^-2)/n + O(n^-2)`, and the whole ladder `n(1-lambda_j) -> j(1-q^-2)` — **derived from the eigenvector**. The limit at `j = 1` is **proved two-sided**, no ansatz (`prop:stargap`, 2026-11-02); the `O(n^-2)` and `j >= 2` stay as derived | `q = 2,3,4,5`, `n = 16..1024` |
| top of spectrum | equally spaced ladder; `u_j -> He_j(sqrt(n) G)/sqrt(j!)`, so `G` is the Koenigs linearizer; **rank 1 is legal** | `q = 2,3,4,5`, `n = 32..1024` |
| leader label | `(hub bit, leaf weight) = (0, n-1)`, tie count 1 — and **derived**: `A(0,n-1) - A(1,n-1) -> (4/q)((q-1)/q)^{2/q^2} > 0` | curve claim **at `eps = 1e-2`**, `q = 2`, `n = 12..60` full max; margin at `q = 2,3,4`, `n = 32..448` |
| anticoncentration/2-design gap | `-> 2 n ln((q+1)/(q-1))` | `q = 2`, `n = 68..448`; `q = 3,4`, `n = 64..256` |
| parity-block splitting | `lambda_1^even - lambda_1^odd` decays like `q^-n` — **derived** (conditioning a product measure on a parity costs `(1-2 ybar)^n = q^-n`) | `q = 2,3,4`, `n = 8..24`; `q = 2` to `n = 48` |
| binding resource | **float64 dynamic range at `n ~ 512`** — not time (`24 s` at `n = 448`), not memory | `q = 2` |
| **`additive_weak` = `measurable_weak`** | `eps_a(T) -> sqrt(2 c_lead n/pi) lambda_1^T`, so `T -> (n/(1-q^-2))[ln(1/eps) + (1/2)ln n + (1/2)ln(2 c_lead/pi)]` — **derived from the eigenvector, nothing fitted**; prefactor `1.162099` at `q=2` | amplitude `q = 2,3,4,5`, `n = 16..448`; depth `q = 2`, `n = 6..448`, `eps in [1e-3,1e-1]` |
| additive label claim | leaf weight `h = n-1`; the hub bit is undetermined and worth `<0.5` layers | `q = 2,3,4`, `n = 8..24`, all three `eps` (one recorded exception at `q=4, n=6`) |
| **`additive_strong` = `measurable_strong`** | `eps_a(T) = alpha (T - T_0) lam_1^T` with `alpha = sqrt(2(q^2-1)/(pi n)) n^{1/q^2} h(q)`, `T_0 = c(q) n ln n`, so `T ~ (n/(1-q^-2))[(1/2+q^-2) ln n + ln(1/eps)]` — **`Theta(n ln n)` layers = gates**, leading coefficient `1` at `q=2`. Shape and rate derived; `h(q)`, `c(q)` fitted (two constants, both inside a log) | form vs recorded exact: `1.0115/1.0025/1.0002/0.9991` at `n = 16,24,32,40`, `q=2`, `eps=1e-2`; amplitude `q = 2,3,4,5,7`, `n = 48..256` |
| additive_strong label claim | mixed sector, `b* = (hub 1, leaf weight n-2)`, tie count 1, runner-up ratio `0.34..0.51` | `q = 2,3,4`, `n = 6..40`, all three `eps`, **no exceptions** |
| `relative_strong` | `Theta(n^2)` layers, against `Theta(n)` for every other notion — **and no `PATTERN.md` §D memory wall here** | `q = 2`, `n = 6..40` |
| strong-notion sector | **mixed** attains both strong notions at every size | `q = 2`, `n = 6..40` |

The two closed forms agree with the measurement to `5e-6` and `2e-4` relative
respectively, with nothing fitted. The leader label is `q = 2` only, and the
depth gap at `q = 3, 4` assumes it.

**The amplitude constants are derived, not recognised.** `1/sqrt6` and `3/sqrt2`
were originally read off the `q = 2` decimals; they now come out of one
`q`-dependent object checked at four `q` and at every label at once. See
`theory.tex`'s "Dominant eigenspace" for the form, and
`theory_working_notes.tex`'s "The ingredients, as explicit forms" for the
derivation and its three checks — the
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

## Figures

**One plot per written-out formula, sitting beside that formula in
`theory.tex`.** Each plots the exact data against the asymptotic form, scaled so
the form is a *horizontal line* and the correction shows as the approach, with
the form's value and the final relative error in the legend. A figure that
restates a number without testing it is not added.

| figure | script | the formula it tests | final relative error |
|---|---|---|---|
| `figures/form_star_gap.png` | `figures/formfig.py` | `1 - lambda_1 = (1-q^-2)/n + O(n^-2)` (§3.1) | `0.21%` (`q=2`), `0.51%` (`q=3`) at `n = 448` |
| `figures/form_star_depthgap.png` | `figures/form_star_depthgap.py` | `T_2design - T_anticonc -> 2n ln((q+1)/(q-1))` (§3.4) | `0.67%` at `n = 448`, `q = 2`, all three `eps` |
| `figures/star_tilt.png` | `figures/star_tilt.py` | the dominant eigenvector `u_1`, i.e. the tilt `Psi` (§4.2) | `1.03%` (`q=2`), `1.44%` (`q=4`) at `n = 448` |
| `figures/form_star_amplitude.png` | `figures/form_star_amplitude.py` | the two amplitude constants `A/n -> ...` (§4.3) | `0.30%`/`0.46%` (`q=2`), `0.03%`/`0.24%` (`q=3`) at `n = 448` |
| `figures/form_star_additive.png` | `figures/form_star_additive.py` | `additive_weak`'s amplitude and depth form (§3.6, §4.4) | amplitude `0.07%`/`0.15%`/`0.02%`/`0.11%` at `q=2,3,4,5`, `n=448`; depth `0.22%` at `q=2`, `n=448` |

`star_tilt.png` is the one whose horizontal axis is not `n`, and it cannot be:
the eigenvector form is a function of `y = |a|/n`. All four use recorded JSON;
none required a re-run.

## Files

- `theory.tex` — the asymptotic formulas: the `q=2` large-`n` summary table and
  the same rows written out at arbitrary `q`.
- `theory_working_notes.tex` — the previous `theory.tex`, kept in full: the
  derivations, structural facts, assumptions, open questions and refuted list
  that the two sections above are drawn from.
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
- `results/additive_strong.json` — `additive_strong`/`measurable_strong`: the
  gate against the full row max and against `notions_all.json`, the additive
  label claim at `q = 2,3,4`, the top-cluster diagnostics (`D` at rank 1 and at
  the cluster boundary, `kappa_C` both ways, the dressed-trap constant, the
  multiplet guard), the amplitude at five `q`, the four-rung ablation, four
  teeth, and the form against every recorded exact depth.
- `results/additive.json` — `additive_weak`/`measurable_weak`: the gate, the
  additive label claim with runner-up ratios, the `chi^2` bridge slack, the
  amplitude at four `q`, the four-level ablation, four teeth, and `C/A` with the
  `n` at which it stops being computable.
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
| `phase1.py` | exact depth curves in the ratio deviation gauge — **see the F40 warning below before re-running** |
| `qdep.py` | the `q` dependence of both closed forms |
| `notions_all.py` | **all nine notions, both sectors**, gated against dense `2^n` at `n = 6, 8, 10` |
| `amplitude.py` | the amplitude `A = u_1(b)^2`, measured, two independent routes |
| `eigenvector.py` | **`PATTERN.md` 2.5b**: the closed-form eigenvector, its three checks, the derived ladder, the derived leader margin, and four teeth. `13.2 s` |
| `additive.py` | **`PATTERN.md` §C**: `additive_weak`/`measurable_weak` read off the 2.5b eigenvector — label claim, bridge, amplitude, ablation, teeth, `C/A`. `13 s` |
| `additive_strong.py` | **`PATTERN` 15–17**: `additive_strong`/`measurable_strong` from the mixed sector's rank-2 cluster — gate, label claim, cluster diagnostics with the multiplet guard, amplitude, ablation, four teeth, form vs recorded. `16 s` |

**Run order:** `phase0.py`, `gate_reduced.py`, then `spectrum.py` / `phase1.py` /
`notions_all.py`.
Nothing in the last two should be believed without the first two having passed —
this family produced a plausible wrong answer once already (`working_notes.md`,
"a bug I nearly reported as a result").

## Notes

**F40 is now fixed in the instrument as well as in the document
(2026-08-30).** `phase1.py` used to record `argmax_pair`, `tie_count_pair`,
`argmax_diagonal` and `collapse_ratio` at exactly one depth,
`T = round(relative_weak@0.01)`, while `theory_working_notes.tex`'s subsection on
the dominant label (the amplitude claim and the curve claim) states the leader claim
*at `eps = 1e-2`* and says where it is false across the rest of the band — so a
routine re-run regenerated a `results/phase1.json` that could not see what the
document said. It now records, at **each** of the three `eps` and for **both**
readouts, the argmax, the runner-up label, **the runner-up's ratio to the
leader** and the depth it was read at. The old single-depth keys are kept
unchanged so nothing downstream moves. `results/phase1.json` is regenerated
(`n = 6..60`, `26 s`, every previously recorded value bit-identical) and the
crossover is now visible in it: at `n = 12`, `argmax_pair` reads `(0,11)` at
`eps = 1e-1, 1e-2` and `(1,11)` at `1e-3`. **`phase1_large.json` and
`phase1_xl.json` (`n = 68..448`) were not regenerated and carry the old keys
only** — `T_cross ~ 2^68` there, so no argmax in them is at issue.

The **additive** argmax is now recorded too, as its own claim
(`PATTERN.md` §C 2.1–2.2), and it is a different function: its crossover sits at
`T_cross/2`, because the `l1` readout at depth `T` reads the family at `2T`.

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
