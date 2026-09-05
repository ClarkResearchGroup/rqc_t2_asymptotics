# Perfect matching (PM / PCG)

**Status:** **active — current phase (brief §2)**
**Aliases elsewhere:** `PM`, `PCG`, `pm_ensemble`

## Definition

One layer draws a perfect matching **uniformly from all $(n-1)!!$ perfect
matchings of the complete graph $K_n$** ($n$ even) and applies a gate to every
pair simultaneously. Gates are independent Haar-random two-qubit gates on
$U(d)$, $d=q^2$; work is done at $q=2$, with $q=3$ (and some $q=5$) as
cross-checks.

**Layers are i.i.d. across depth**, so the depth-$T$ kernel is the $T$-th power
of the one-layer kernel. This is a property of *this* family, not a general one
— it is false for permuted brickwork — so state it rather than assume it. It
also delivers time-reversal symmetry for free (see `theory/` assumption A2).

`PM` and `PCG` are synonyms for this ensemble; Perfect Matching is the name the
literature currently prefers. This family is a sibling of `graphs/complete/`,
not nested in it — the `PCG` abbreviation invites that misreading.

## Files

`docs/` holds every write-up, each LaTeX document in its own subfolder — a
deliberate departure from the flat family-folder layout used elsewhere in
`families/`, because this family alone had accumulated four LaTeX documents
and its own extra notes files.

- `docs/theory/theory.tex` — the reference implementation of the house style
  (`STYLE_RESULTS.md`): the `q=2` large-`n` summary table, the same rows at
  arbitrary `q`, where they come from, and how accurate they are. (Promoted
  2026-09 from `theory_revised.tex`; the previous `theory.tex` — 2875 lines,
  the old skeleton plus an admitted `Mess` tail — is retired, its unique
  content folded into `theory_working_notes.tex` below.)
- `docs/theory_working_notes/theory_working_notes.tex` — everything the
  four-section skeleton above has no room for: the ensemble, symmetries and
  structure (including the mixed sector's `(j,i)` stabiliser chain,
  `sec:stabchain`), what the code computes and how far, the ablation ladder,
  coincidences between notions, assumptions, and open questions.
- `docs/old_pcg_theory_notes/old_pcg_theory_notes.tex` — the pre-"nine
  notions" writeup (second-moment operator, Schur-Weyl, the Koenigs
  linearizer), from before this project's current framing. Superseded, kept
  for its derivations.
- `docs/formulas.md` — the 2026-08-29 per-notion formula compilation (F-I
  through F-VI) that `docs/theory/theory.tex` was distilled from. Likely
  overlaps with it now; not yet reconciled.
- `docs/addstrong_T_equation_notes.md` — a scratch note on one closed form
  (`eq:rv-addstrongexplicit`) in `docs/theory/theory.tex`.
- `docs/optimizations.md` — short summary of what the code does cleverly, and why.
- `docs/working_notes.md` — the long append-only record. Detail goes here, so the
  files above can stay short.
- `docs/auditor_suggestions.md` — correctness and speed findings. Its older
  entries cite line numbers in the now-retired 2875-line `theory.tex`; those
  pointers are stale until swept.
- `results/` — plots and the data behind them; created with the first result.

Scope rule for all of them: family-specific only. Anything that generalises goes
up to `theory/` or the shared `OPTIMIZATIONS.md`, with a pointer left behind
rather than a copy.

## Code

| file | what |
|---|---|
| `ensemble.py` | the layer rule and the route table. `LAYER_RULE` lives here. |
| `oracle.py` | the definitions-only kernel, the Phase 0 gate's independent side |
| `dense.py` | the generic `2^n` route — **family-independent, marked for promotion** to `shared/solvers.py` |
| `deviation.py` | the additive-gauge deviation route — **family-independent, marked for promotion** to `shared/numerics.py` |
| `recursion.py` | the `(n-1)!!`-free one-period layer. **Family-specific and must stay so** — the licence is a property of the *uniform* PM measure, and the measure guard is what enforces it. |
| `spectral.py` | the subdominant modulus via the reversible gauge + ARPACK — **family-independent, marked for promotion** to `shared/notions.py`, alongside (not replacing) `subdominant_modulus` |
| `rows.py` | the nine notions from the `n+1` `S_n`-representative rows. The `rows=` argument on `row_functionals` is **marked for promotion**; the `S_n` licence is family-specific. |
| `lumped.py` | the two lumped chains: the `O(n^2)` pair chain (`n <= 80`) and the `O(n)` shell chain (`n <= 200`). Family-specific by construction. |
| `mixed_chain.py` | the **mixed** sector's two lumped chains: the `O(n)` Pauli-support-size chain and the `O(n)` marked-site `(k, s)` chain, which is the coordinate a PER-LABEL diagonal is visible in. Gated against the full `2^n` route at `n = 4,6,8`. This is where `relative_strong` **and** `additive_strong` / `measurable_strong` are computed; `stage_relative_strong` writes the first on 15 sizes in **both** coordinates, `stage_additive_strong` the second on 16 sizes to `n = 4096`, and `stage_additive_strong_eps` the same at nine `eps` targets. |
| `stab_chain.py` | the **`(j,i)` stabiliser chain**: the mixed sector's EXACT per-label diagonal and per-label row `l1` functional at EVERY Pauli support `h`, in `(h+1)(n-h+1)` states. `mixed_chain`'s `(k,s)` chain is its `h = 1` case. Gated against the dense `2^n` route at every `h`, `n = 8,10,12` (`q = 2,3`) and `n = 14` (`q = 2`), with five deliberate corruptions recorded — four fire, one is structurally blind. This is what turns the strong notions' dominant-label claim from a measurement into an exhaustive search. |
| `anticon.py` | notion #1 end to end: Phase 1 to `n = 1024`, the ablation ladder, the fitted formula, the regime measurement that settles `PATTERN.md` §B's two currencies, and `stage_depth`'s 43-size depth-to-reach |
| `ladder.py` | the ablation ladder, same-sign: one rung per approximation. **The rungs are TVD; the NOTION is `2 x TVD` (`prop:add`), applied through the named constant `NOTION_PER_TVD` at its two sites — `ladder_notion()` and `phase13.py`'s additive stages — so `grep NOTION_PER_TVD` finds them both.** `stage_depth` reads the bottom rung at the two targets §2 quotes, in the notion's unit. |
| `addstrong_deep.py` | `additive_strong` deep in `eps` (to `1e-20`), `n = 4..4096`, **`q = 2, 3, 5`**, in the DEVIATION gauge with per-step mass projection, against the zero-free-parameter row `eq:zero`. Gated on the overlap against `mixed_chain`'s absolute-gauge route. |
| `phase0.py` / `phase1.py` / `phase13.py` / `all_notions.py` | the staged harnesses; every number in `reference/*.json` names the stage that made it. `phase13.py` carries the pair chain's **two** readouts: `sweep` reduces it with `max_C |P/Pi - 1|` (relative weak) and `addgate`/`addteeth`/`addsweep` with `sum_C (P-Pi)^+` in mass coordinates (additive = measurable weak). One propagation, two notions. |

**Reach, measured, all inside the 120 s cap — and stated PER STAGE, because
the four stages hit different walls at different `n`.** A reach recorded as one
number is how this family's wall moved twice without anyone noticing.

| stage | route | reach | what binds | cap-guarded? |
|---|---|---|---|---|
| kernel | `dense_2n` (enumerating) | `n = 10` | `(n-1)!!` matchings x `4^n`; 16 s/sector at `n=10` | yes (loop) |
| kernel | `dense_2n_recursive` | **`n = 14`** | **memory**: `8*4^n` = 2.00 GiB/layer, 16x per size | yes (strided adds, ~0.1 s granularity) |
| depth | `sn_rows` propagation | **`n = 14`** | same memory; `(n+1) x 2^n` blocks are free | yes (GEMM) |
| gap | `notions.subdominant_modulus` (`dgeev`) | `n = 12` | one LAPACK call, 31 s/sector at `n=12`, ~1700-2200 s at `n=14` | **NO** — one atomic call, SF7 |
| gap | `spectral.subdominant_modulus_reversible` | **`n = 14`** | memory | yes (ARPACK matvecs) |
| readout | all nine notions, both sectors, 12 depths | **`n = 14`**, 33.2 s / 2.49 GB | memory | yes |
| — | pair chain, RELATIVE readout (exact `eps_r`, every row), `T <= 40` | **`n = 80`** | the DP's `C(n+3,3)` count vectors — **memory**, not time (1.89 GB at `n = 80`, `n^4.7`; 25 s) | yes |
| — | pair chain, ADDITIVE readout (exact `2 max_b TVD`, every row), `T <= 96` | **`n = 80`** | the same DP; `4..64` / `66..74` / `76..80` are three 120 s windows. A THIRD limit binds only at `T = 1`: the readout's headroom over `eps_mach max_C \|u\|` halves per size step (`1.9e5` at `n = 64`, `4.7e2` at `n = 80`) and would reach 1 near `n ~ 98`; from `T >= 3` there are 13 orders at every size | yes (`predict` + `predict_bytes`) |
| — | shell chain (extremal row only) | **`n = 1024`** | **representation**: `C(n, n/2)` overflows `float64` in `shell_reference`; `n = 1280` raises |
| — | mixed weight / marked-site chains, RATIO readout | **`n = 1024`** | build is `0.5 s` at `n = 1024`; the readout's window is `s <= 0.9 T*`, past which the ratio gauge floors — `diagonal_curve` returns the index where it did | yes |
| — | `(j,i)` chain, ALL `h`, both strong notions, `T <= 40` | **`n = 64`** | the build's `O(n^4)` memo states; 53 s at `n = 64`. Sharing the memo across `h` is 11x faster and needs 1.5 GB — measured, not done | yes |
| — | `(j,i)` chain, ALL `h`, both deviation gauges, `T <= 4n` | **`n = 64`** | same build; the propagation is 6 s of the 71 s | yes |
| — | `(j,i)` chain, `h <= 6` (RESTRICTED), `T <= 3.2n` | **`n = 1024`** | the per-row memo of `base='weight_chain'`; 81 s | yes |
| — | mixed marked chain, `l1` ROW readout (`addstrong_curve`) | **`n = 4096`** | the build: `12.5 s` and `0.50 GB` at `n = 4096`, both `O(n^2)`. The readout's own floor is `2.4e-12` there and is what stops the targets, not the size | yes (`predict` + `predict_bytes`) |

**`n = 16` is out FOR THE DENSE ROUTE, and it is a memory wall** — but the
dense route is no longer what bounds the strong notions' identification.
`stab_chain.py` computes the same two per-label quantities exactly in
`(h+1)(n-h+1)` states, so an exhaustive all-`h` search now runs to `n = 100` at
`T <= 40` and to `n = 80` at `T <= 4n` — two different ranges, and which one a
notion may use is decided by the depth it is read at (below). What the dense route is still needed for is the GATE: it is the
independent construction the chain is checked against, and that check is what
the `n = 8..14` rows below buy.

**`n = 16` is out, and it is a memory wall.** `8 * 4^16` = 32.0 GiB against 24
GiB physical, and because the step is `16x` **no memory fraction moves it**:
any fraction that admits `n = 14` refuses `n = 16`. There is no matrix-free
apply on the recursion route — each summand needs `A_{n-2}` on a *different*
site subset, so recursing on a vector re-expands to `(n-1)!!` — so `8 * 4^n`
bytes is unavoidable here. Past `n = 14` the route is the lumped `pair_chain`,
which trades per-label resolution.

The lumped routes are stated in **mass coordinates** — class multiplicities
appear only in the Haar reference, never in a readout. For a ratio readout the
`sum_C Pi[C] = 1` guard is *not* sufficient; **detailed balance is the guard
that catches a renormalised wrong reference**, and both are asserted before any
number is read. See `docs/working_notes.md` for the corruption table that
demonstrates each guard firing.

## The data behind `docs/theory/theory.tex`'s "Asymptotic forms in full"

Four depth-to-reach panels, all at `q = 2`, all regenerable from a clean
checkout. Two of them were drawn from a scratch directory until 2026-08-31;
`CONVENTIONS.md` §7 forbids that and this table is what closed it.

| panel | stage | reference section | accessor in `figures/pm_series.py` |
|---|---|---|---|
| `lambda_*` | `anticon.py curve` + `lamstar.py residual` | `anticoncentration.json:curve`, `lamstar.json:residual` | `rate` |
| anticoncentration, 43 sizes `n=4..1024` | `anticon.py depth` | `anticoncentration.json:depth` | `anticon_depth` |
| relative weak, 39 sizes `n=4..80` | `phase13.py sweep` | `phase13.json:sweep` | `relweak_depth` |
| additive = measurable weak, 20 sizes `n=4..1024` | `ladder.py depth` | `ladder.json:additive_weak_depth` | `addweak_depth` |
| its dominant-ROW claim, 39 sizes `n=4..80`, all `n+1` weights | `phase13.py addsweep` (gated by `addgate`) | `phase13.json:addsweep` | `addweak_depth()['label_claim_sizes']` |
| additive = measurable strong, 20 sizes `n=4..4096` | `mixed_chain.py additive_strong` | `mixed_chain.json:additive_strong` | `addstrong_depth` |
| the same at nine `eps`, 3 sizes | `mixed_chain.py additive_strong_eps` | `mixed_chain.json:additive_strong_eps` | `addstrong_depth(epss=..., section='additive_strong_eps')` |
| **the zero-parameter row, 14 sizes x 20 targets x `q = 2, 3, 5`** | `addstrong_deep.py sweep{2,3,5}` | `addstrong_deep.json:deep_q{2,3,5}` | `addstrong_zero_depth(q)` |
| relative strong, 18 sizes `n=4..1024` | `mixed_chain.py relative_strong` | `mixed_chain.json:relative_strong` | `relstrong_depth` |

**Two invariants keep those grids honest, and they are keyed on different
things on purpose.** `ensemble.assert_series_covers_label_claim` is keyed on a
series' dominant-LABEL claim: inside that window the recorded value IS the
notion, so a missing size there is a hole in the load-bearing part.
`ensemble.assert_series_covers_small_n_core` is keyed on nothing but the grid —
every series here must carry all of `n = 4, 6, 8, 10, 12, 14, 16`. The second
one exists because the first cannot see `lambda_*`: an eigenvalue of the shell
chain is not a max over labels, so it has no claim to key on, and it was
accordingly the one series still missing `n = 14` (its grid ran
`... 12, 16, 24 ...`) after the 2026-08-31 pass fixed the other six.
`tests/test_pm_depth_series.py` applies the core check by ENUMERATING the
zero-argument accessors of `figures/pm_series.py` rather than listing them, so
a new series is covered the day it is written; two accessors are exempted by
name with their reasons, both large-`n` forms. `n = 14` on the `lambda_*` panel
is a panel point only and is deliberately outside the Richardson fit, like
`n = 4, 6, 10`.

**The unit, and it was recorded wrong until 2026-08-31.** `prop:add` derives
`(1/2)||Phi_E - Phi_Haar||_diamond = max_b TVD`, so the **additive error is
`2 max_b TVD`, the diamond-norm distance** — which is what
`shared/notions.py::additive_error` computes and what `all_notions.json` has
always held. `ladder.py`'s `E0` rung is a TVD, and `stage_depth` recorded its
crossing under `notion='additive_weak'`: short by `ln2` over the curve's local
rate, **`+1.247` layers at `n = 8` and `+0.759` at `n = 1024`** (`q = 2`,
`eps = 1e-2`; the asymptotic `ln2/ln(1/lambda_*) = 0.7565` is the wrong number
to use at small `n`, by half a layer). No check in the family could fire,
because `residuals.py` compared TVD against TVD and was right.

Every record now carries **two** unit fields — `unit` for the unit of `value`
(layers, on a depth row) and `eps_unit` for the unit the *target* is in. One
field cannot express the distinction, and the target's unit is the half that
was wrong. The old TVD values are kept, labelled, under
`ladder.json:additive_weak_depth_tvd` and `residuals.json:additive_tvd`, so
nothing that cites one finds it gone. `tests/test_pm_additive_unit.py` ties the
rung to the shared definition, in both directions.

**The same-sign weak AMPLITUDE has its own verified range and `n = 8` is below
it.** `2 sqrt(gamma n/2pi)` is verified over `n = 32..512` at `q = 2` (ratio
`0.954 -> 0.9965`); at `n = 8` the ratio is **`0.479`**, because the interior
Koenigs value is `4.3x` under-built there. `ladder.AMPLITUDE_EXCEPTIONS` holds
it and `pm_series.addweak_depth()` returns it.

Three things a reader of those numbers needs and will not infer:

- **`diagonal_curve` takes `W`, not `W.T`.** The transpose returns `225.0`
  layers at `n = 128` where the truth is `191.212`, and — the part that
  matters — that wrong answer sits **below its own round-off floor**, so the
  floor guard passes it. The gate that catches it is the four `eps = 1`
  crossings copied out of `docs/theory/theory.tex` `sec:f-relstrong`.
- **A crossing at or past `floored_from` is recorded as `null`, not as a
  number.** Past the floor the ratio gauge returns a flat, plausible, wrong
  constant. On the current sweep nothing is refused, and that emptiness is
  asserted rather than assumed.
- **`measurable_weak` is the same rows as `additive_weak`**, by `prop:meas` at
  `k = 2` — one curve recorded under two notion names, never computed twice.
  Same for `measurable_strong` / `additive_strong`.
- **`additive_weak` / `measurable_weak` past `n = 14` WAS a lower bound; since
  `phase13.py addsweep` the dominant ROW is verified to `n = 80`.** The pair
  chain propagates the whole row from every query weight, so the additive
  readout is the same propagation with a different reduction and the search
  over rows is exhaustive over all `n+1` weights. Measured `q = 2`, every even
  `n = 4..80`, every `T = 1..96`: the argmax is `{h = 0, h = n}` at every
  `n >= 6` and every depth — **one argmax set over all 96 depths**, tie count
  2 in labels — with margin over the runner-up (`h = 1`) of `1.007`–`1.53` at
  `T = 1` and `1.13`–`6.14` at `T = 96`. Tightest cell on the grid: `1.0048`,
  `n = 70`, `T = 1`. **`n = 4` is the exception**: the argmax there is the
  weight-2 class, all `C(4,2) = 6` labels of it. Gated cell by cell against
  the dense `2^n` route (`all_notions.json`) at `n = 4..14`, `T = 1..12` —
  value, argmax weight and LABEL tie count, 72 of 72, worst `7.3e-15`. Past
  `n = 80` the claim is **unchecked**, and those rows say
  `label_claim_holds: null` rather than `true`. `q = 3` is not covered: the
  dense route never ran there for this notion, so a gate would be empty.
- **`additive_strong` past `n = 14` WAS a lower bound; since `stab_chain.py`
  it is the notion out to `n = 100`.** The exhaustive all-`h` search finds
  `h = 1` ATTAINING both strong maxima (attaining, not uniquely: at shallow
  depth many `h` saturate at `TVD = 1` and tie, so every row carries its tie
  count) at every `h = 0..n` and every `q = 2`. **Two ranges, and they are not
  interchangeable:**
  - **shallow, `T <= 40`** — `n = 8, 10, 12, 14, 16, 20, 24, 28, 32, 40, 48,
    64, 80, 88, 96, 100` (`argmax`, `argmax64`, `argmax80`, `argmax88`,
    `argmax96`, `argmax100`). This is the window the additive/measurable-strong
    depths live in: they are `~26` layers at these `n`. `n = 96` is the largest
    PLOTTED size the sweep can reach — `peak_memo_bytes(104) = 9.7 GiB` against
    an 8.0 GiB ceiling — so the top of this range is a memory wall, not a
    choice, and `80`/`88` are run (though not plotted) so the range is
    contiguous rather than `64`-then-`100`.
  - **deep, `T <= 4n`** — `n = 8, 12, 16, 24, 32, 48, 64, 80` (`deep`). This is
    the one `relative_strong` needs, since its crossings sit at `T ~ 1.5n`.
    `n = 100` is `131 s` and over the cap; the split is auditor item SF12.
  - restricted to `h <= 6`, at every `T <= 3.2n` out to `n = 1024` — a
    RESTRICTED max, labelled one in every record.

  The rest of this bullet is the status of the OLDER route and is kept because
  the `mixed_chain.json` rows still carry it.
- **`additive_strong` past `n = 14` is a LOWER BOUND, not the notion.** The
  route propagates one label, the weight-one mixed Pauli. It *equals*
  `additive_strong` only inside that label claim's verified range —
  `q = 2`, `n in {4, 6, 8, 10, 12, 14}`, `T = 1..12`, checked against
  `all_notions.json`'s argmax, tie count and winning sector, with `n = 2` a
  recorded exception. **`n = 10, 12` joined that range on 2026-08-31 without
  any new physics**: they were always inside the dense route's reach, and
  `all_notions.stage_sweep_fast` was replacing its whole section instead of
  merging, so running the sibling `sweep_fast_n14` stage erased them.
  **At `q = 3` and `q = 5` the range is EMPTY** — the `2^n` route never ran
  there — so every `q != 2` value in `addstrong_deep.json` is a lower bound. That claim is the **additive** argmax and is **not**
  `extremal_row.py`'s, which is the relative-strong one; `PATTERN.md` §C 2.1
  says the two do not transfer.
- **The additive route's floor is measured, not modelled**, and an
  `a priori` "chain size x machine epsilon" is wrong by a factor of 22 at
  `n = 4096` — see `docs/working_notes.md`, 2026-08-31. Targets clear it by
  `>= 4.1e7` on the main sweep and `>= 411x` at the tightest cell of the
  `eps` sweep, and a deliberate in-band probe is recorded so the refusal is
  demonstrated.

`tests/test_pm_depth_series.py` pins all of it, plus the corruption controls.

## Notes

