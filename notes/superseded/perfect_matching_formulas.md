# Asymptotic formulas — Perfect matching (PM / PCG)

Compiled 2026-08-29. Scope: every asymptotic formula this project has obtained
for the PM/PCG family, across all nine convergence notions.

**Updated 2026-08-29: the empty row is filled by F-VI.** There are now **five**
complete asymptotic formulas covering **eight** of the nine notions — five
directly, three more through identities that are *proved* rather than observed.
(The formula labels run F-I…F-IV and F-VI; F-V is `relative_strong`'s partial
slope result and is unchanged.)
`relative_strong` remains the one partial result: a **derived depth slope but no
amplitude**.

| | count |
|---|---|
| notions with a **complete** asymptotic formula | **8 of 9** |
| **distinct** formulas behind those eight | **5** |
| notions with a **partial** result (slope, no amplitude) | **0** — `relative_strong`'s amplitude was filled 2026-08-30 (**F-V**) |
| notions with **nothing** | **0** |

**One qualitative fact worth reading before the table.** Eight of the nine
notions converge in `T = Θ(log n)` layers. **`relative_strong` needs
`T = Θ(n)`** — its depth slope is linear, `dT/dn → 1.5130` at `q=2`, against
`dT/d ln n ≈ 2.67` for the next-slowest. Both measured upstream at `n = 36`,
`eps = 0.01`: **`relative_strong` takes 59 layers where `additive_strong` /
`measurable_strong` take 17.** The notions are not variations on one convergence
rate; one of them is in a different complexity class.

Numbering is the project's own (`theory/convergence_notions.tex` §2.2): nine
items, `#2′` not `#2b`. Sizes are `n` sites, `N = n`; depth `T` in **layers**,
and for this family one layer is one period (auditor F23 — no conversion needed
here, unlike `brickwork/*`). `q = 2` unless stated.

---

## The nine at a glance

| # | Notion | Sector | Have a formula? | Status | Free params | Verified range | Whose numbers |
|---|---|---|---|---|---|---|---|
| 1 | `anticoncentration` | same | **Yes** — `A(n) λ_*^T`, `A = cn + d` (**F-VI**) | `[F]` | 2 (`c`, `d`) | `q=2`, `n=64..1024`, `eps∈[1e-3,1e-1]` | ours |
| 2 | `spectral_gap_weak` | same | **Yes** — λ\* (**F-I**) | [C] form, [V] here | none (2-term) | `n=64,200` ours; `N=128..2048` upstream | both |
| 2′ | `spectral_gap_strong` | both | **Yes** — *identical to #2, by theorem* | [D] `prop:sectorsim` | none | all `n`, all `q`, exact | ours |
| 3 | `relative_weak` | same | **Yes** — ε_r (**F-II**) | [D] upstream; rate + amplitude [V] here | none | `48≤N≤4096` upstream; `n=64,200` ours | mostly upstream |
| 4 | `relative_strong` | mixed wins | **Yes** — slope, `ln n` term and amplitude (**F-V**) | [D] slope + mechanism; [V] amplitude | 1 (`a_q`, at order `1/n` only) | `n=128..1024`, `q=2,3`; argmax `n<=10`; upstream's `n=12..64` reproduced | ours + upstream |
| 5 | `additive_weak` | same | **Yes** — erf (**F-III**) | **[D, V]** | **none** | `n=8..200` ours; `16..8192` upstream | **ours + upstream** |
| 6 | `additive_strong` | mixed | **Yes** — erf (**F-IV**) | **[F]** | **κ(q), one** | `n=16..8192` **upstream only** | upstream |
| 7 | `measurable_weak` | same | **Yes** — *identical to #5, k=2* | [D] `prop:meas` | none | diff exactly `0.0`, `n≤8`, `T≤12` | ours |
| 8 | `measurable_strong` | mixed | **Yes** — *identical to #6, k=2* | [D] `prop:meas` | κ(q), inherited | diff exactly `0.0`, `n≤8`, `T≤12` | ours |

`[C]` conjectured · `[F]` fitted · `[D]` derived · `[V]` verified.

**Read the table this way.** Four rows carry a complete formula of their own —
**#2, #3, #5, #6**. Rows **#2′, #7, #8** are those same formulas under a second
name, and the re-labelling is a theorem in each case, so they are genuinely
covered. The last two rows are the interesting ones, and they are short for
*different* reasons:

> **#4's label step is now supplied by a MEASUREMENT, not by a theorem, and
> that distinction is the whole of what is still open.** There is no
> dominant-pair theorem for any family, proved or conjectured. What we have
> instead (2026-08-30) is the argmax *measured exhaustively* over all `2^n x 2^n`
> pairs at `n ≤ 10` — it is the weight-1 mixed diagonal, with tie count 1 — plus
> a lumped chain that evaluates exactly that pair to `n = 1024`. So the reach is
> no longer a `n ≈ 12` memory wall; **the wall moved to the label claim**, which
> is verified to `n ≤ 10` and assumed above it. **The shared theory's "no
> theorem" and F-V's amplitude are both true, and the gap between them is the
> `n ≤ 10` verified range on the argmax — say so whenever the amplitude is
> quoted at `n = 1024`.**
>
> **#1 has a scheme and nobody has run it.** Its label step is *deleted* (the
> label is fixed at `0⃗`), so it is strictly simpler than #3 — it needs only an
> amplitude, `u_1(0⃗)²`, and the `e^D − 1` readout. No PM instantiation exists.
> **The cheapest missing entry in the table.**

**The single most important qualifier here** is the "whose numbers" column on
**#6**. `additive_strong`/`measurable_strong` are the notions that actually set
the strong error at every `n` and `T` measured — and our own mixed-sector
computation reaches only `n ≤ 8` (sector `mixed` at `n = 2,4,6` in `phase0`;
sector `both` at `n ≤ 8` in `all_notions`; nothing above, in any reference file).
Everything that makes **#6** an *asymptotic* statement is inherited.

**A structural caveat that applies to the whole table.** The relative and
additive readouts are one family `D(s) = A·λ_*^s` read at **different
arguments**: `ε_r(t) = e^{D(t)} − 1` against `Err(T) = erf(½√(D(2T)/2))`. *The
measurable error at depth `T` reads the family at depth `2T`.* Writing the two
at the same argument is the available mistake. **The relative readout sees `A`;
the additive one sees `√A`** — which is why `dT_rel/d ln n = 2·dT_add/d ln n`
for **every** amplitude law. The factor 2 is the square root, not a depth
convention and not a property of any family.

---

## F-I · Subdominant eigenvalue — #2, #2′

```
lam_*(N, q) = 2/(q^2 + 1) + 1/(N - 1) + O(N^-2)
```

Evaluable as written; `ladder.py::lam_star`. At `q=2`:
`lam_*(64) = 0.4158730158730159`, `lam_*(200) = 0.40502512562814075`.

Next order — the expansion is in `1/N`, not `1/(N-1)`:

```
lam_1 = 2/(q^2+1) + a_1/N + a_2/N^2 + ...     a_1 = 1 (to 1e-6), a_2 = 1.5238(1)
```

**Status** `[CONJECTURED]` as a form; `[VERIFIED here]` against our own chain.

**Free parameters** None in the two-term form. `a_2 = 1.5238(1)` is **fitted**,
by Richardson extrapolation of the exact lumped size chain over `N = 128..2048`
at `q=2` — an **upstream** fit. **Do not carry `a_2` to `q ≠ 2`**: the residual
coefficient is `q`-dependent (`+0.53 / −0.25 / −0.69` at `q = 2,3,5`), even
though the `1/(N−1)` term itself is `q`-independent.

**Accuracy — relative error on the eigenvalue.** Our shell chain's subdominant
modulus against `lam_*`:

| n | ours | `lam_*`, `1/(N−1)` | ratio | `1/N` |
|---|---|---|---|---|
| 64 | 0.416032679 | 0.415873016 | **1.000384** | 1.00098 |
| 200 | 0.405039163 | 0.405025126 | **1.000035** | — |

Ratio improves like `N^-2`, which is the form's own stated error bar.
`[VERIFIED here]`.

### `1/N` vs `1/(N−1)` — three true statements that have been confused

As *asymptotic* statements the two forms differ by `1/(N(N−1)) = O(N^-2)`,
exactly the order the second already discards, so **they do not conflict at all**
— which is how the discrepancy survived upstream unremarked. At *finite* `N` they
differ, and code must choose. Three separate comparisons exist in the material,
and they have different answers because **they compare different things**:

| comparison | winner | margin |
|---|---|---|
| `1/(N−1)` vs **two-term** `1/N` | **`1/(N−1)`** | 2.9× at `n=64` (ours) |
| `1/(N−1)` vs **three-term** `1/N + a_2/N²` | **three-term `1/N`** | 9× (`N=128`), 33× (512), **131×** (2048) — upstream |
| natural expansion variable | **`1/N`** | `1/(N−1)` implicitly sets `a_2 = 1`, carrying an error `(a_2−1)/N² = 0.524/N²` |

All three are correct. `1/(N−1)` beats the *truncated* `1/N` form because it
absorbs exactly `1` of `a_2 = 1.5238`, leaving `0.524` — which independently
matches the `+0.53` residual measured a completely different way. It **loses** to
the three-term form for exactly the same reason: absorbing `1` when the true
coefficient is `1.5238` leaves `0.524/N²` on the table, which an explicit `a_2`
does not.

> **The operational choice here remains `1/(N−1)`, and not because it is the most
> accurate eigenvalue form.** It is because `gamma(q)` and `kappa(q)` were
> *calibrated against it*. Switching to the three-term form improves the
> eigenvalue and **decalibrates every amplitude downstream**. See trap 1.

*(A third measurement once cited as our evidence — residual × N² of `1.57` at
`n=64` and `1.37` at `n=256` — was **discarded**: that pair is ~3× the other two
and *decreasing* in `n`, which no genuine `c/N²` residual does. The conclusion
did not change; the evidence did.)*

**On `a_2` itself.** `a_2 = 1.5238(1)` (quoted elsewhere upstream with a `2e-4`
uncertainty); `a_3 = 8.4(4)`, poorly determined — its Richardson column drifts.
Two closed-form candidates were checked: `32/21 = 1.523810` sits **inside** the
error bar, `π/6 + 1 = 1.523599` is ~`2e-4` off and **looks excluded**.
**Neither is claimed**, and upstream marks this open — one more digit would
settle it.

### What this notion cannot do

Two limits, both from the shared theory, and both easy to forget because the
formula itself is so clean:

1. **The spectral gap cannot produce another notion's number.** There is no
   label and no amplitude — the amplitude is exactly what this notion discards.
2. **A constant spectral gap certifies only `T = O(n)`**, against the
   `O(log n)` that the additive and measurable notions actually achieve. **The
   `O(log n)` lives in the amplitude, not in the gap.** So F-I is a genuine
   asymptotic formula and it is *not* a convergence-depth result.

**Rests on** **A7** (each sector's kernel has exactly two closed classes; the
Haar limit is the rank-2 projector onto them) — checked, not assumed, by
`subdominant_modulus`'s unit-mode count. **A7 is the weakest column in the
shared coverage table: every entry there is a measurement at `n = 4,5` and none
is a proof.**

### Convention flag — unresolved, do not read past this

`0.546666667` at `n=4` appears in `working_notes.md` as `lambda_2` in §1.1 and
as `lambda_1` in §2.4. **The numeric deliverable is not ambiguous** — the notion
is "largest |eigenvalue| strictly below 1", and `all_notions.json` records
`spectral_gap_weak = 0.5466666666666666` at `n=4` under either reading. Only the
*symbol* is contested.

It matters in exactly one place: the derived quantity
`g_out(1) = 1 − lambda_2/lambda_1`. **If you compute `0.4533` you divided by the
unit eigenvalue; the intended value is `0.5854`.**

**Settled during this compilation — and not the way the hypothesis suggested.**
The Planner and Theorist closed this while this document was being written. The
verdict, recorded in `PATTERN.md` §0.6 item 7 and the planner log:

> **The `0.5854`/`0.4533` symptom is a pure start-index clash.** The user's
> hypothesis that it was about *multiplicity* conventions **does not explain
> that symptom.**

But the hypothesis was productive anyway, and the general rule it produced is
now standing project policy:

> **An index is not a place to put a multiplicity. Report `(value,
> multiplicity)` pairs.** Both conventions list repeats separately, so an index
> tells you *where you are in the list* and says nothing about how many
> eigenvalues share that value — and writing `lambda_0 > lambda_1` strictly
> smuggles in the claim that the unit eigenvalue is **simple**, which is a
> hypothesis (**A7**), not notation. **Three live errors in this project have
> been multiplicity claims in index clothing**: the retracted cross-sector gap
> claim, the rank rule, and that strictness.

Supporting facts gathered here, which are consistent with the verdict:

1. The contested number is **`41/75` exactly, and it is *simple*** —
   multiplicity 1 — in both the same-sign shell kernel and the mixed `h=1`
   kernel at `n=4`. No degeneracy at the subdominant eigenvalue is in play.
2. The doubling is at the **unit** eigenvalue: multiplicity two, one per parity
   class, and **both** must be dropped. Upstream's `subdominant_eigenvalue`
   therefore drops *every* eigenvalue within tolerance of modulus 1, "rather
   than exactly one".
3. Upstream's own naming is fixed and is a third reading again: "`lam_1` =
   dominant non-unit eigenvalue of the size chain = `lam_2` of the same-sign
   even-parity block" — its code restricts to the even block, sorts descending,
   and takes index `[1]`, i.e. *within a block* there is one unit eigenvalue.

So the symbol does different work depending on whether the object is **the
sector kernel** (two unit modes) or **one parity block** (one). **The numeric
deliverable is unaffected either way.**

**Still not swept:** **`shared/notions.py`**, whose module docstring describes
`spectral_gap_weak` as `|lam_2|`. Known and reported; not this file's to change.

**In prose, say "subdominant".** It is the one name no convention can invert,
and it is what the function is already called.

**A rider that is easy to lose.** The strict ordering `1 > lambda_1` holds only
*after* restricting to an ergodic class. On the unrestricted sector kernel
`lambda_1 = 1` — measured on PM at `n=4`, `|eig| = 1, 1, 0.546667, 0.333333, …`
— and any gap-to-error bound **becomes vacuous without erroring**. Index after
you restrict, never before. This has gone wrong four times in this project, each
time with clean-looking residuals.

**Two things not to inherit with #2′ = #2** (see the identity section):
a cross-sector agreement check is now *vacuous*, and the eigen**vector** is not
transportable across sectors even though the eigen**value** is.

---

## F-II · Weak relative error — #3

```
eps_r(t) = exp( gamma(q) * N * lam_*^t ) - 1

t(N, eps) = ln( gamma(q) * N / ln(1 + eps) ) / ln( 1 / lam_* )
```

`gamma(q) = Lam(q)^2/(q^2 − 1)`, `Lam` the Koenigs linearizer of the mean map
`F(v) = (v² + q²)/(q² + 1)` at `v = q`. Computed from `ladder.py::log_Lam`:
**`gamma(2) = 2.159339733126026`**, **`gamma(3) = 5.1570795532410925`** —
matching upstream's independently computed values digit for digit.
`A = gamma(q)·n` is **a `perfect_matching` fact only** — not a shared one.

**`gamma(q)` is a mathematical constant, not a fit** — computed upstream to 25
digits by four equivalent definitions. **It has no known closed form**: a PSLQ
search to 190 digits over degree ≤ 12 with coefficients ≤ `1e12` found nothing.
Do not go looking for one without checking that record first.

**Implementation note.** Upstream's standalone `pcg_formula.py` (stdlib only)
implements *this* formula and its per-label amplitude, and **nothing else** — it
has no notion of sectors, TVD, erf, or `kappa`. Its `Lam` cannot be evaluated
near the repelling fixed point, so **it cannot produce F-IV's mixed-sector
amplitude**. Our `ladder.py::log_Lam` has the same restriction, and raises rather
than returning a wrong number.

**One convention difference to carry across.** `pcg_formula.py` uses `1/N` in
`lam`, while the Family-B pipeline that `kappa` belongs to uses `1/(N−1)`. That
is the pairing rule below, not an inconsistency — but it does mean the two
upstream files disagree on `lam_*` by design.

**Status** `[DERIVED]` upstream; the decay **rate** and the **amplitude** are
each `[VERIFIED here]`, independently.

**Free parameters** None.

**Accuracy — in layers of depth.** `0.018` layers: worst residual of the
crossing depth to `eps = 1e-2` over `48 ≤ N ≤ 4096` at `q = 2`. **Upstream
numbers.**

**The `0.006`-vs-`0.018` clash is closed, and it is a pairing rule, not a
ranking.** Both figures are the same quantity. `0.018` is the formula *as
derived*: `lam_*` with `1/(N−1)` **and** `ln(1+eps)` in the numerator. `0.006`
is the cruder pairing — `lam_*` with `1/N` **and** bare `eps` — which wins by
*error cancellation* against the `O(1/N)` deficit of the amplitude. **Mixing
`1/(N−1)` with bare `eps` takes the accuracy of neither.** The formula is
accurate as a *combination* and must not be decomposed into separately accurate
pieces.

### What is ours

Two things, both on the shell chain at `q = 2`:

1. **The rate.** `eps_r` and `TVD` local rates agree with the subdominant
   modulus to ten digits at `n=64` (`0.416032679`) and `n=200`
   (`0.405039163`). `[VERIFIED here]`.
2. **The amplitude.** We measure `eps_r = c(n)·sqrt(D)` with `D = A·lam_*^{2T}`
   and `c ∝ sqrt(n)`: `c = 11.536` (`n=64`), `20.596` (`n=200`), `T = 12..20`.
   Since `A = gamma(q)N`, that implies an `eps_r` amplitude of
   `c·sqrt(gamma·N)` — **which reproduces upstream's `gamma(q)N` to −1.87% at
   `n=64` and −0.89% at `n=200`**, one-signed and shrinking.

*(That last cross-check was computed during this compilation and is not recorded
elsewhere. It is arithmetic on numbers already in `theory.tex`'s "The two readouts share one exponential" and
`ladder.py` — not a new run — but it does mean F-II's amplitude is no longer
purely inherited.)*

### What is not ours, and the honest caveat

The `0.018`-layer accuracy and the `48 ≤ N ≤ 4096` range are upstream. And on
our own route **the asymptotic regime has not appeared**. Predicted
`dT/d ln n = 1/ln(1/lam_inf) = 1.0914`; measured over `n = 128 → 200`:

| eps | 1e-1 | 1e-2 | 1e-3 |
|---|---|---|---|
| measured `dT/d ln n` | 0.9508 | 0.9162 | 0.8742 |

Monotone in `eps`, rising toward `1.09`, **not yet agreeing to 1%**. On
`PATTERN.md` §1.2's own criterion the asymptotic regime has not fully appeared
at `n = 200` for this notion. The disagreement is now systematic drift rather
than the scatter seen at `n ≤ 10`, but **quoting a converged slope here would be
the easiest available error.**

This is consistent with the shared corollary `dT_rel = 2·dT_add`: the additive
slope *has* converged (`0.543/0.537/0.534` against `0.5457`) while this one has
not. The corollary's own caveat covers exactly this case — where `lam_*` is
still moving in `n`, the relation is *a convergence diagnostic rather than an
identity*. (`theory.tex` prints the prediction as `1.0915`; recomputed it is
`1.0914` — rounding, not a discrepancy.)

**Depth-to-reach is non-monotone in `n`.** Minima near `n = 30–34` on the `1e-2`
and `1e-3` curves. The rate is monotone decreasing from `n=8` onward (`0.5736,
0.4795, 0.4454, 0.4261, …, 0.4050`, toward `2/(q²+1) = 0.4`), so the turnover is
the **amplitude**, not the rate. **A slope read across the minimum is
meaningless.**

**Rests on** F1 (mean map), F2 (dominant-label attainment, with its ranges), F4
(both lumping conditions), F5 (reversibility of the *lumped* chain).

**Open, and named as such.** We have the empirical form `eps_r = c·sqrt(nD)`
and **no derivation of `c`**.

---

## F-III · Additive / measurable, **same-sign** — #5, #7

The family's strongest result, and the only one with **no free parameter
anywhere**.

```
Err_2(T) = erf( (1/2) * sqrt( D(2T) / 2 ) )        D(s) = A * lam_*^s

A = gamma(q) * N        [ = N * Lam(q)^2 / (q^2 - 1) ]
```

Equivalently `D(2T) = A·lam_*^{2T}`, which is how `theory.tex` writes it. Same
`gamma(q)` as F-II. Evaluated at the same-sign extremal label `h = 0`, i.e.
`v = q`, comfortably inside the Koenigs interior branch at `q = 2`.

**Status** **`[DERIVED, VERIFIED]`**. **Free parameters: none.**

**Accuracy — three readouts, do not merge them:**

- *In layers of depth, against the exact chain:* residual **`−0.004` layers** at
  `n = 8192`, shrinking like `N^{-1/2}`, one-signed. **Upstream range**
  (`n = 16..8192`, `eps ∈ [1e-3, 1e-1]`).
- *In `dT/d ln n`:* predicted `1/(2 ln(1/lam_inf)) = 0.5457`; measured
  `0.543, 0.537, 0.534` for `eps = 1e-1, 1e-2, 1e-3`. **Confirmed to better than
  1%** — unlike F-II, this slope *has* converged.
- *Total approximation cost, ours, in layers:* `+0.755` (`n=8`), `+0.133` (32),
  `+0.043` (128), **`+0.032` (200)**.

### The ablation ladder — the deepest thing that is ours

Same-sign, additive readout, extremal row, `eta = 0.05`. Computed here at
`n = 8, 16, 24, 32, 40, 64, 96, 128, 160, 200`.

| n | E0 exact | E1 product | E2 Gaussian | E3 fluid | E4 Koenigs | E5 lam_* | total |
|---|---|---|---|---|---|---|---|
| 8 | 4.9754 | 4.7520 | 4.9910 | 3.7444 | 3.8203 | 5.7302 | **+0.755** |
| 32 | 4.8669 | 4.8006 | 4.8284 | 4.5381 | 4.5767 | 5.0003 | **+0.133** |
| 128 | 5.4061 | 5.4016 | 5.3998 | 5.3144 | 5.3333 | 5.4492 | **+0.043** |
| 200 | 5.6220 | 5.6225 | 5.6193 | 5.5612 | 5.5767 | 5.6537 | **+0.032** |

Each rung adds **exactly one** approximation to the one below, so costs are
differences of adjacent rows and sum to the total. **Nothing is fitted anywhere
in this ladder.** Every rung's increment shrinks in `n` — `PATTERN.md` §2.3's
criterion for a residual that may *legitimately* be fitted later, rather than a
structural error that fitting would hide.

**E3, the fluid closure, is the largest single cost at every size** (`−1.25`
layers at `n=8` falling to `−0.058` at `n=200`), independently reproducing
upstream's own ablation conclusion that the erf readout and the Koenigs
linearisation are free and the closure is not.

**Provenance split, precisely.** E0 and E1 are **computed here** at every size
shown. The functional forms of E2–E5 (`F`, `Lam`, `lam_inf`, `lam_*`, the erf
readout, the amplitude `N·Lam(v)²/(q²−1)`) are **inherited from upstream and
restated, not re-derived**; the numbers they produce are regenerated here.

### The amplitude `A = gamma(q)N` is confirmed on our own chain, to 0.03%

The two readouts stand in the ratio `eps_r/Err → sqrt(2*pi*A)`, flat in `T` —
which is a **parameter-free** prediction, since `A = gamma(q)N` has no free
constant. Against our own measured ratio (`theory.tex`'s "The two readouts share one exponential", same instance, same
depths):

| n | `A = gamma(q)N` | predicted `sqrt(2πA)` | measured `eps_r/TVD` | error |
|---|---|---|---|---|
| 64 | 138.1977 | 29.4673 | 29.46 | **−0.025%** |
| 200 | 431.8679 | 52.0913 | 52.05 | **−0.079%** |

**This is the strongest own-route evidence the family has for `gamma(q)`** —
sharper by two orders of magnitude than the `c(n)` route in F-II (−1.87% /
−0.89%), and it tests the amplitude directly rather than through a depth. Both
figures are one-signed. *(Computed during this compilation, from the ratio
already recorded in `theory.tex`'s "The two readouts share one exponential" and `gamma(2)` from `ladder.py` — arithmetic
on existing numbers, not a new run.)*

**Cross-validation against an independent implementation** — the strongest single
validation the family has. Ours against upstream's, `n = 32, 64, 128`, sharing no
code, differences in layers:

| rung | n=32 | n=64 | n=128 |
|---|---|---|---|
| E0 exact | 3.1e-14 | 1.1e-14 | 1.1e-13 |
| E1 product law | **2.3e-08** | 1.1e-14 | 1.2e-13 |
| E2 Gaussian | **2.4e-08** | 9.8e-15 | 1.2e-13 |
| E3 / E4 / E5 | 0.0 | 0.0 | 0.0 |

**The `n=32` E1/E2 discrepancy of `2.4e-8` layers is open and unchased** — small,
one-sided, and present at `n=32` only.

**Rests on** A1, A1″, A2, A3, A4, A5 — **all hold unconditionally for this
family**, the easiest row in the shared coverage table; A1″ has two independent
proofs. Plus family-specific F1, F2, F3 (the fluid closure, the one modelling
step that is not exact), F4, F5.

**A standing check that is *not* available on this notion.** DEV is a lower
bound for the relative notions but **not** for the additive/measurable ones — it
can over-report, and in the mixed sector it does, by `10^13`. There is no
expansion of `||w_T||_1` as `Σ c_i λ_i^T` with any signs at all, so the sign-rule
check that guards #1/#3/#4 does not apply here.

---

## F-IV · Additive / measurable, **mixed** — #6, #8

Same erf readout, different amplitude — **and this is the sector that sets the
strong error at every `n` and `T` measured**, so this is the operative case, not
F-III.

```
Err_2(T) = erf( (1/2) * sqrt( D(2T) / 2 ) )        D(s) = A * lam_*^s

A = kappa(q) * N * Lam( q^2 * (1 - 1/N) )^2 / (q^2 - 1)
```

The linearizer is evaluated at `v = q²(1 − 1/N)` — the extremal label here is the
**weight-one Pauli**, *approaching the repelling fixed point* `v = q²` of the
mean map (multiplier `2q²/(q²+1)`), not the attracting one. Note
`ladder.py::log_Lam` **raises** for `v > q²/2` and deliberately does not port
upstream's boundary-stable branch, so the same-sign code cannot evaluate this
amplitude as written.

**Status** **`[FITTED]`** — one constant.

**Free parameters** **`kappa(q)`: `20.1` at `q=2` (full precision
`20.08757449614136`), `15.9` at `q=3`.** Fitted on exact chains at `q = 2,3`,
`n = 16..8192`, `eps ∈ [1e-3, 1e-1]`.

**How it was fitted, because the method carries a caveat that the value does
not.** For each `n ≥ 256` and each `eps ∈ {0.1, 0.01, 0.001}`, upstream converts
the depth residual to log-amplitude units,
`resid = (T_meas − T_pred)·2·ln(1/lam_*(n))`, and takes
`log_kappa = mean(resid)` — an unweighted average, all weights 1.0.

> **No uncertainty is quoted for `kappa`, and the reason matters.** The residual
> is flat in `n` (drift `0.005–0.01` layers over `n = 2048 → 8192`) but **it is
> not flat in `eps`**: `+1.225, +1.761, +2.104` layers at `n = 8192` for
> `eps = 0.1, 0.01, 0.001`. Upstream says so explicitly — **one constant cannot
> absorb the whole residual, and the least-squares fit splits the difference
> across the three `eps`.** So `kappa` is not a constant that the data
> determined to some precision; it is a constant that is being asked to cover a
> systematic `eps`-dependence it cannot represent. That is the honest reading of
> the `±0.5 layers` headline.

**`kappa` is the only free parameter in the whole picture.** An upstream ablation
attributes the gap to the **fluid closure during the growth phase** (assumption
F3); the erf readout and the Koenigs linearisation are free.

**Accuracy:**
- *In layers of depth:* with `kappa`, reproduces exact depths to **±0.5 layers**
  over three decades of `eps`.
- *In `dT/d ln n`:* predicted `2.6733`; measured `2.679, 2.669, 2.662`.
  Better than 1%.

**The exponent `p` rests on a dominant-label claim, and that claim now has our
own range.** `p` comes from `delta = q^2/N`, i.e. `v = q^2(1-h/N)` at `h = 1` —
so **a different `h` is a different exponent, not a worse constant.** Measured
here (`extremal_row.py`): exhaustive over all `n+1` weight classes, `q = 2,3`,
even `n = 8,10,12`, `T = 4,8,12`, argmax Pauli support `h = 1` every time, tie
count over all `2^n` labels exactly `n = C(n, n-1)`. Note the label convention
inverts — in the mixed sector `a_i = 1` is the *identity* Pauli, so `h = n - |a|`
and the weight-one Pauli has **Hamming weight `n-1`**. And `delta = q^2/N` is
exact at finite `N`, not asymptotic, by F-VI.

**Verified range — the entry to be careful about.** `n = 16..8192`, `q = 2,3`,
`eps ∈ [1e-3, 1e-1]`. **The amplitude numbers are upstream.** Our own
mixed-sector computation reaches `n ≤ 12` measured (`n ≤ 14` by route), which is
enough for the label claim above and **not** enough for the amplitude.
**Nothing about `kappa` is validated outside the upstream box, and we have not
independently entered it.**

### Rank 2, not rank 1 — and the reason is not degeneracy

The mixed sector's top of spectrum is a **cluster of two**. Gap, by exact
rational arithmetic, roots to 40 digits, `q=2` (**upstream**):

| n | 16 | 24 | 32 | 48 | 64 | 96 |
|---|---|---|---|---|---|---|
| `lam_1 − lam_2` | 1.48e-2 | 3.41e-4 | 3.96e-6 | 2.51e-10 | 1.00e-14 | 8.66e-24 |

The gap is **strictly positive at every `n`: the dominant eigenvalue is simple**,
closing like `q^{-n}`. The gap from this pair down to the rest is `0.20–0.24`,
flat in `n`.

Two upstream code sites describe this pair as "doubly degenerate to `1e-14`" —
correct as `float64` *numbers* at the sizes that code runs, **wrong as a
description**, and the wrong description points at the wrong repair. *Degenerate*
says the ambiguity is a free choice of basis; *clustered* says it is a
**conditioning** statement. It is the second (project item T9a).

Cost of getting the rank wrong, in layers, at `eps = 1e-2`:

| n | 16 | 32 | 48 | 64 |
|---|---|---|---|---|
| rank 1 | +1.99 | +11.51 | +22.31 | +33.41 |
| rank 2 | −0.01 | −0.01 | −0.01 | −0.01 |

**The parity mechanism is confirmed, and a rival is retracted (2026-08-30).**
A third construction — a same-sign *weight* chain built from the matching
combinatorics, independent of PM's shell/pair chains and of the mixed `(h,b)`
chain — matches each doublet member to one parity block's subdominant at `n=16`,
`q=2` **and** `q=3`; whole-multiset agreement `1.6e-14` / `1.3e-11`.

| n=16 | q=2 | q=3 |
|---|---|---|
| same-sign **even** `lam_1` = mixed doublet upper | 0.479546093092 | 0.267207807858 |
| same-sign **odd** `lam_1` = mixed doublet lower | 0.464725536981 | 0.266517316821 |
| splitting at that size | 1.48e-2 | 6.9e-4 |

**The closing RATE is `q^-n`, measured at three `q` (2026-08-30).** Exact
rational arithmetic, 80-digit eigensolve, gated against our float64 chain
wherever float64 reaches (`lamstar.py::stage_parity_split`):

| `lam_1(even) − lam_1(odd)` | n=16 | 24 | 32 | 40 | 48 |
|---|---|---|---|---|---|
| q=2 | 1.482e-2 | 3.410e-4 | 3.958e-6 | 3.428e-8 | 2.510e-10 |
| q=3 | 6.905e-4 | 8.096e-7 | 4.721e-10 | 1.955e-13 | 6.604e-17 |
| q=5 | 8.279e-6 | 3.188e-10 | 5.102e-15 | 5.176e-20 | 3.976e-25 |

**`L = ln q`.** Fit `−ln(split) = nL − a ln n − ln C` on sliding triples, exact
chain, 120-digit eigensolve, n=16..64:

| `L/ln q` on triple | 16,24,32 | 24,32,40 | 32,40,48 | 40,48,56 | 48,56,64 |
|---|---|---|---|---|---|
| q=2 | 1.1050 | 1.0391 | 1.0216 | 1.0141 | 1.0100 |
| q=3 | 1.0415 | 1.0208 | 1.0132 | 1.0093 | 1.0069 |
| q=5 | 1.0242 | 1.0154 | 1.0111 | 1.0085 | 1.0068 |

Residual `L/ln q − 1` decays like `n^-2` (fitted exponent 3.4, 2.7, 2.4, 2.2
across successive windows). **[VERIFIED]**, exact, `16 <= n <= 64`.

> **Read this table down a column, never across the diagonal.** At a *matched*
> top window the three `q` agree to 0.3% — one constant. Three numbers read off
> three *different* windows, one per `q`, look like a `q`-dependent constant and
> are not. An earlier draft of this entry quoted exactly that (1.0216 / 1.0215 /
> 1.0232, largest window each `q` could reach) and the agreement was luck.

**Three `q` is what settles it.** At q=2 the rivals `ln((q+1)/(q−1))` and
`ln(q²−1)` both read 1.0986 and collide; at q=3 and q=5 all three separate and
`ln q` wins each time.

**TRAP — do not quote the raw exponent.** `−ln(split)/n` at the largest usable
`n` is 0.4605 / 0.7316 / 1.0283, i.e. **66.4% / 66.6% / 63.9% of `ln q` — about
a third low and still moving.** At q=2 that 0.4605 sits **0.5% from
`½ln(1/lam_inf) = 0.4581`** and near `½ln(q²−1) = 0.5493`, both of which occur
elsewhere in this problem. A slowly converging exponent invites a wrong closed
form *more* than a noisy one does, because it looks precise.

**A convergence direction is a property of the scheme, and two schemes
straddling a value are NOT a bracket.** Plain `1/n` Richardson on `−ln(split)/n`
comes up from below (0.887×ln q); the same Richardson on the *local* exponent
comes down from above. The first is **mis-specified** — `−ln(split)/n` carries
an `a ln n / n` term a `1/n` model cannot absorb, so it under-corrects by
construction — while `d/dn[−ln split] = L − a/n` makes the second correctly
specified. Under the three-parameter fit the two agree window by window (1.0216
vs 1.0226 at q=2, [32,40,48]).

> **Two schemes straddling a value is not joint evidence when one of them is
> mis-specified — calling it a bracket gives the artefact evidential weight.**
> That is a check that cannot fail, one level up.

**Prefactor NOT identified; `a` must not be quoted.** It drifts 5.81 → 3.73 over
n=16..64 at q=2 and is input-sensitive (4-digit input moves `a` by ~0.05,
`L/ln q` by ~0.001). `C n^a q^-n` is a fitting form, not an established one.
**`[OPEN]`: the rate is measured, not derived.**

**Two floors, three orders apart.** A single splitting is resolvable in float64
while it exceeds `~5e-15`; past that the stage returns noise and then
**negative** values (q=5, n=40,48: `-1.4e-17`, `-1.2e-16` against exact
`5.18e-20`, `3.98e-25`). A sign flip in a quantity positive by construction is a
floor detector that costs one assertion — it compares nothing, so it needs no
reference route, no tolerance and no remembered ceiling.

> **A fired sign test is proof. A passed sign test is not evidence. Detector,
> never a gate — pair it with a magnitude floor.**

An earlier draft of this entry said the test "cannot go vacuously green".
**That is false.** Floor noise is a few ulps of an eigenvalue of size ~0.1 and
lands positive about as often as negative, so on the floor the test is close to
a coin flip: measured over q=2,3,5 × n=32..64 it catches **three of seven** real
failures, and among the four it passes is q=5 n=64, where float64 returns
`+8.3e-17` against a truth of `1.4e-35` — **wrong by 5.9e18 relative, with the
correct sign.** `lamstar.VALUE_FLOOR = 5e-15` is the pairing that gap needs.

**An extrapolation needs three orders more headroom than a value does.** The fit
is `L = c·y` with `max|c| = 0.74, 0.99, 1.24, 1.49, 1.74` across the five
windows, so a 1% error in one splitting moves `L/ln q` by 0.011 → 0.025, while
the signal `L/ln q − 1` is only 0.010 at the top window.

**Demonstrated on two independently built chains at once.** At q=2, n=64 the
exact splitting is `1.0023e-14`; our shell chain reads `8.60e-15` (−14.2%) and
the Theorist's weight chain reads `9.21e-15` (−8.1%). **Both sign-correct, both
clearing the 5e-15 value floor, both wrong** — sharper than either chain alone,
since one route disagreeing with exact arithmetic looks like that route's
defect. Substituted into the [48,56,64] fit with n=48,56 held fixed, the three
values give `L/ln q` = **1.2163 / 1.1246 / 1.0105** against the full-precision
1.0100. The attribution to one input is exact, not plausible: the fit's
coefficient on the n=64 entry is 0.9345 and `0.9345·ln(1/0.858)/ln 2 = 0.206`
is precisely the observed 1.2163 − 1.0105. `lamstar.FIT_FLOOR = 1e-12` is the
separate, stricter gate; with it our route reports fits at q=2 only and refuses
every window at q=3 and q=5.

> **A difference-based extrapolation must be fed full precision and needs
> headroom above the floor, not merely to clear it.** Never extrapolate on a
> printed table.

**Read at `n=16` on purpose:** that is the only size where the pair is still
split enough (1.5e-2) for the identification to discriminate. By `n>=32` the two
members agree with each other to `4e-6` and the comparison is vacuous.
Mechanism `[D]` elsewhere: `prop:sectorsim`'s intertwiner is **site-wise**, hence
`S_n`-equivariant, so it restricts to a similarity between the mixed *size* chain
and the same-sign *weight* chain, whose parity blocks never mix. A competing
"indexed by the label's stabiliser" account was proposed and **retracted**; the
check that licensed it compared the size chain's `lam_1` to both members and
never asked for its `lam_2`, which is the other member.

Rank 1's error **grows roughly linearly in `n`, so it cannot be absorbed into a
fitted constant.** Rank 3 — which breaks the *second* pair — is wrong by `3.9e5`
relative at `n=64`. **Truncate by pairs, never inside one.**

> **Do not carry the rank across sectors or families.** Cluster rank is a
> per-family, **per-sector** spectral fact with no shared assumption label. PM
> same-sign is `r=1` (good to 0.05 layers); PM mixed is `r=2`. **Every other
> family is unchecked and unknown.** A shared implementation that silently
> defaults the rank is not making a simplifying assumption; it is making an
> unrecorded family claim.

**And the exact degeneracies that set a rank floor here do not travel either —
corrected 2026-08-29.** PM's odd-parity block has top-|λ| multiplicities
**3, 6, 1 at `n = 4, 6, 8`**: `n`-dependent, `q`-independent, and **they split
under a generic non-uniform matching distribution**. They are *exchangeability*
degeneracies — what a large symmetry group buys — not a standing symmetry fact.
**A non-exchangeable family reverts to the harder cluster arm, and no rank floor
travels from PM to `graphs/path`.** (The rank must be at least the multiplicity,
and `r=1` is excluded outright wherever the top is exactly degenerate — so this
is a live constraint, not bookkeeping.)

### Why the two amplitudes cannot be written separately

At `T=14`, `n=64`, the two modes taken separately are `1.05e12` each against a
true `8.7e-2` — a cancellation of `1.2e13`. The escape, `[CONJECTURED]` and
flagged upstream as not attempted: the spectral **projector** `P` onto the pair
is the well-conditioned object (`||δP|| ~ 1e-13`, flat in `n`, under a `1e-13`
perturbation, while `u_1` itself rotates by `3.0e-2` at `n=64`), so the target is
`lam_*^T · ||P w_0||` computed by projection. **This is the concrete proposal for
deriving `kappa`.**

**What the eigenvector accuracy does *not* certify.** The Koenigs profile matches
the exact eigenvector to `1 − |cos| ≈ 0.16/N` over `32 ≤ n ≤ 2048`. **That is an
`L²(π)` statement and it certifies nothing about the amplitude**, which is a
pointwise value at a configuration carrying `~1e-29` of the norm; the pointwise
amplification lemma turns that measured `L²` accuracy into a *permitted*
amplitude error of order `1e13` — the same order as the observed cancellation.
**No `L²` check can close this.**

**One more mixed-sector loosening, with its range.** The χ² bridge's overshoot is
nearly saturated and *tightening* in the same-sign sector (`1.0218, 1.0195,
1.0060`) but *looser and loosening* in mixed (`1.3660, 1.5086, 1.7328`).
**`[VERIFIED, q=2, n=4 and n=5 only]` — the trend claim rests on two sizes and
must not be extrapolated.** This is the sector the strong notions live in, so a
loss that may grow with `n` matters here.

---

## F-V · Strong relative error — #4 · **slope, amplitude, and a `ln n` term**

*Rewritten 2026-08-30. Everything below the `Verified range` table used to say
"no amplitude"; the amplitude is now measured and is `1/pi~(1)`. The
superseded text is in `working_notes.md`, 2026-08-30 §5.*

**This notion is in a different complexity class from the other eight.** Its
depth grows **linearly in `n`**, not logarithmically:

```
dT_rel/dn  ->  ln(q^2) / ln( (q^2+1)/2 )  =  1.5130     (q = 2)
```

**Mechanism, and it is the reason this counts as derived rather than fitted.**
The controlling object is the *singleton-survival atom*: the depth at which
`(2mu)^T` falls below `eps · pi({v}) ~ eps · q^{-2n}`, with `2mu = lam_inf =
2/(q²+1)`. Solving gives `dT/dn = 2 ln q / ln(1/lam_inf)`, which is the closed
form above. The mechanism reproduces the constant exactly — this is not a curve
fit that happened to land near a nice number.

**Status** `[DERIVED]` for the slope. **It supersedes a `[FITTED]` `1.384n`,
which upstream calls a short-window artifact** — that fit already under-predicts
`n=64` by 3.5 layers. The fit moves to `1.450n` over `n = 12..64` and `1.484n`
over `n = 28..64`, converging on `1.5130`.

**Free parameters** None in the slope.

**Verified range — `n = 12..36` exhaustively, extended to `n = 48, 64`.
Upstream numbers entirely.** Strong crossings to `eps = 0.01`, in layers:

| n | 12 | 16 | 20 | 24 | 28 | 32 | 36 | 48 | 64 |
|---|---|---|---|---|---|---|---|---|---|
| T | 26 | 31 | 36 | 42 | 48 | 53 | 59 | 77 | 101 |

Two finite-`n` corrections roughly cancel in the local slope — the atom actually
decays at `lam_*(n)` rather than `2mu` (worth `+`), and its amplitude falls like
a power of `n` (worth `−`) — so **the local slope is ≈1.50 already by `n ≈ 50`**
against the `1.5130` asymptote. That near-cancellation is why the slope converges
so much faster here than F-II's does.

**THE AMPLITUDE, and the label it belongs to.**

The strong max sits on a **weight-1 diagonal of the mixed sector** — the pair
`(b,b)` with `b` carrying one non-identity Pauli. Measured as the argmax over
all `2^n x 2^n` label pairs, tie count 1, at `n = 4,6,8,10` (`q=2`) and
`n = 4,6,8` (`q=3`), `T <= 12`. With `pi~(1) = n(q^2-1)/(q^{2n}-1)` the
**class mass** of that class:

```
eps(s)   = C · lam_1(n)^s ,      C · pi~(1) = 1 - a_q/n ,   a_2 = 4.168, a_3 ~ 6.2
T_eps(n) = ln(C/eps) / ln(1/lam_1(n))                                    [exact]
         = 1.512942 n - 1.091357 ln n + 1.091357 ln(1/eps) + 2.9289 + o(1)  [q=2]
         = 1.365212 n - 0.621335 ln n + 0.621335 ln(1/eps) + 2.9492 + o(1)  [q=3]
```

The general form of the last two: slope `ln(q^2)/ln((q^2+1)/2)`, `ln n` and
`ln(1/eps)` coefficients both `1/ln((q^2+1)/2)`, and
`K_q = 2 ln q/(lam_inf ln^2(1/lam_inf)) - ln(q^2-1)/ln(1/lam_inf)`.

**Status** `[VERIFIED here]` for the amplitude and the depth form,
`128 <= n <= 1024`, `q = 2, 3`. **Free parameters:** one, `a_q`. `a_2 = 4.168` is flat to four digits over
`n = 128..1024`; `a_3` is still drifting (`6.03 -> 6.23`) and must be quoted
as `~6.2` with that range. It enters
at order `1/n` only — it does not reach any of the three leading terms above.

**Accuracy**, `eps = 1`, measured against the three-term asymptotic:

| n | 128 | 256 | 512 | 1024 |
|---|---|---|---|---|
| measured `T*`, `q=2` | 191.212 | 384.143 | 770.719 | 1544.601 |
| asymptotic | 191.290 | 384.190 | 770.747 | 1544.616 |

**Three corrections to what this item used to say.**

1. **"No amplitude" is withdrawn.** The reason given for it — a `Θ(n)` row has
   no closed-form amplitude to determine — was about a *Koenigs/`Λ`-type*
   amplitude and remains correct; it does not imply there is no constant. The
   constant is `1/pi~(1)`, i.e. the reciprocal of the extremal label's own
   class mass, and it is not fitted.
2. **The remainder is not `O(1)`.** There is a `-ln n/ln((q^2+1)/2)` term,
   `-7.57` layers at `n = 1024, q = 2`. It is why the measured local slope is
   `1.5117` at `n = 1024` and not `1.512942`, and why the old "two corrections
   roughly cancel" reading of the fast convergence is incomplete: one of the
   two is this `ln n`, which never goes away.
3. **A `ln(1/eps)` coefficient should be quoted after all**, and it is
   `1/ln((q^2+1)/2)` = `1.0915` at `q=2`, `0.6213` at `q=3` — confirmed by the
   `eps = 1e-3` crossings to `0.002` layers at every `n`, independently of the
   slope. **The withdrawal of `1.52`/`1.35`/`1.28` stands unchanged**: those
   were the additive row's constants and a non-separable two-parameter fit
   respectively. `1.28` was wrong, not unquotable.

**THE LOWER BOUND, and the resonance under it.** One layer sends a lone
non-identity Pauli to a lone one with probability exactly `2/(q^2+1) =
lam_inf`, every `n` and `q`: the `k=1` row of the mixed support-size chain is
exactly `(lam_inf, 1-lam_inf, 0, ..., 0)`, and `W[2,1] = lam_inf/(n-1)`.
Measured on the full `2^n` kernel to `4e-15` at `n = 4,6,8,10`, `q = 2,3,5`.
Hence `Pr[weight-1 for T layers] = lam_inf^T` **exactly**, and

```
p_T(P|P) · n(q^2-1) / lam_inf^T  >=  1      at every s <= 4n, n = 32..1024, q = 2,3
```

as a plain inequality, no `1+o(1)` — so `1.512942 n` is a **rigorous lower**
bound on the slope, and with a uniform mixed gap the `Θ(n)` is two-sided with
matching constants. **That ratio does NOT tend to 1**: it dips to `1 + 45/n`
near `s ≈ 2 log2 n` and then grows like `exp(s/(n lam_inf))`, reaching `≈ 42`
at the depth this row is quoted at. Use the inequality; do not quote the limit
without the window `log n << s << n`.

### Why this coexists with "no dominant-pair theorem"

Both statements are true and they are about different things, which is worth
being precise about because they look contradictory:

> "There is no *dominant pair* theorem for any family, proved or conjectured. DL
> has no analogue here, so the label step currently has no approximation at all
> — only exhaustive evaluation, which is why this notion's reach is a memory
> wall at `n ≈ 12`."
> — `theory/approximations.tex`

The shared theory is describing the **approximation scheme**: there is no
*reduction* that lets you skip the max over `2^n` label pairs. Upstream did not
find one. It **evaluated exhaustively** to `n = 64` on a lumped relative route
and then identified the mechanism controlling the answer. That yields an
asymptotic slope without ever supplying the missing label step.

*(Vocabulary trap: this "pair" is a pair of **labels**, unrelated to the
near-degenerate pair of **eigenvalues** in F-IV. Two different open problems, and
conflating them would be easy.)*

**The dominant pair is in fact known empirically for PM**: the argmax is the
mixed sector's weight-one singleton, and `eps_r = w_T(1,0)/pi({v})` read off the
`h=1` deviation trajectory reproduces the lumped route's strong crossings
exactly. That is a per-family fact — precisely the kind the shared theory says
must be a per-family theorem and never a shared assumption.

**And there is a second route, licensed here but not in general.** Wherever the
diagonal collapse holds, **#4 becomes #3 with a sector max** — label step, sign,
and free check all return together. The collapse needs **A1″ + A6 + A7**, and
*all three hold unconditionally for this family*. So for PM the useful question
is not "is there a dominant-pair theorem" but "does A1″ hold in the mixed
sector", and it does.

> **The blocker on #4 for PM is therefore not the label step. It is the
> mixed-sector *relative* amplitude — the same missing object as `kappa` in
> F-IV, in a different readout.** That makes #4 a genuinely reachable target
> here in a way it is not for families where A1″ fails.

*(Two cautions on that route. The shared theory's "never assume the collapse in
the mixed sector" is about a constructed non-PCG witness where A1″ fails, not
about PM. And where the collapse is unlicensed, a diagonal route
**under-reports** — the dangerous direction.)*

### What is ours on this notion: `n ≤ 10` dense, `n ≤ 1024` lumped

- **Dense `2^n`, exact, both sectors, `n ≤ 10`, `T ≤ 12`, `q = 2,3`.** This is
  what establishes *which label* the max sits on — the weight-1 mixed diagonal,
  tie count 1 — and the chain cannot see that.
- **`mixed_chain.py`'s marked-site chain, `n ≤ 1024`.** This is what carries the
  *value*. Gated against the dense route at `n = 4,6,8` (`1.3e-15` on the
  kernel, `1.3e-13` relative on the readout at `n ≤ 10`).
- **It reproduces upstream's nine exhaustive crossings.** `eps = 0.01`,
  `q = 2`: ours `25.37, 30.16, 35.60, 41.28, 47.05, 52.89, 58.76, 76.51,
  100.35` at `n = 12,16,20,24,28,32,36,48,64`, whose ceilings are exactly
  upstream's `26,31,36,42,48,53,59,77,101` — **nine for nine**, from a route
  sharing nothing with upstream's but the definition of the gate. That is the
  strongest single check on this row.
- The **mixed** sector wins at every `n`, `T` and `q` tested, by `8.1x` to
  `7.9e4`.
- **It is the slowest notion by a long way**: `1.303246` at `n=8, T=12`, against
  `5.05e-3` for `relative_weak` at the same point — a factor of **258**.
- **The old sentence "we cannot read an exponential rate off this notion at our
  sizes, let alone an amplitude" was about the dense route and is retired.** It
  was true: the `n=8` local ratio `0.4955 -> 0.5670` over `T = 6..12` is still
  rising. The lumped chain has no such limit — the residual
  `log10 eps - s log10 lam_1` is flat to `2e-10` decades over
  `s in [4 log2 n, 0.9 T*]` at `n = 1024`.

A consistency check between the two scales, worth recording because it confirms
the linear/logarithmic split is real rather than a units artifact: our
`relative_weak` reaches `eps = 0.01` at **11.8 layers at `n = 200`**, while
upstream's `relative_strong` needs **101 layers at `n = 64`**. Same readout
family, same `q`, depths differing by an order of magnitude in opposite
directions in `n`.

---

## #1 · `anticoncentration` — filled 2026-08-29

`anticoncentration` is the all-zeros diagonal entry, `K^T(0⃗,0⃗)/π(0⃗) − 1`. Its
approximation scheme is strictly *simpler* than #3's: the label step is
**deleted**, because the label is fixed at `0⃗`. It needs only an amplitude,
`u_1(0⃗)²`, and the eigenvalue.

**F-VI.**

    AC(n, T)  ≈  A(n) · λ_*(n)^T,     A(n) = c·n + d,     λ_* = 2/(q²+1) + 1/(N−1)

with `c = 2.159056`, `d = −4.0911` at `q = 2`. **`[F]` — two fitted constants,
least squares on the exact amplitudes over `n = 128..1024`.**

**Box: `q = 2`; `n = 64..1024`; `eps ∈ [1e-3, 1e-1]`.** Nothing is validated
outside it. The delivered formula's depth residual is **−0.011 layers at
`n = 128` and −0.007 at `n = 1024`** (`eps = 1e-2`), one-signed and shrinking
in `n`. The two-constant amplitude **breaks down below `n = 64`** — 2.4%
relative at `n = 32`, 4.7% at `n = 16` — and must not be quoted there.

**The ablation names the responsible step** (`theory.tex` §Anticoncentration):
at `n ≥ 256` the rank-1 truncation is the *entire* residual and both the
semi-empirical eigenvalue and the fitted amplitude are free; at `n ≤ 32` the
eigenvalue rung dominates, which is `λ_*`'s `O(N⁻²)` error at small `N`.

**The linear-in-`n` amplitude is measured, not derived, and its `q`-law is
open.** `c = 2.159, 5.156, 14.29` at `q = 2, 3, 5`, so `c/q² = 0.540, 0.573,
0.575` — not a constant. Escalated rather than fitted around.

**Route:** the shell chain's `k = 0` class, which is the single label `a = 0`
with multiplicity `C(n,0) = 1` — the one place in this family where a lumped
route reads a label rather than a class, and why this notion reaches `n = 1024`
where `relative_weak` needs the whole row. Gated against the full `2^n` route at
`n = 4..14` to `2.3e-14` relative.

### It is a one-sided bound on #3, and the regime is now settled

The shared theory is explicit that this is a **lower** bound on the relative
error, never an upper one, and that the gap is exactly the question of whether
`0⃗` is the dominant label. `PATTERN.md` §B recorded the regime in two
**unreconciled currencies** — a depth condition `T ≥ 3`, and a
size-and-gate-count condition `n ≥ 7` with at least 2 gates per site — and asked
for the argmax table. One PM layer is one gate per site, so "2 gates per site"
is `T ≥ 2` here. **Measured** (`anticon.py::regime`), `T*(n)` = the first depth
from which `anticoncentration == relative_weak` at every larger depth:

| n | 4 | 6 | 8 | 10 | 12 | 14 | 16 | 24 | 32 | 48 | 64 |
|---|---|---|---|---|---|---|---|---|---|---|---|
| `T*` | — | 3 | 3 | 3 | 3 | **2** | 2 | 2 | 2 | 2 | 2 |

**They are not the same condition, and each is right on half the range.**
`T ≥ 3` is exact for `6 ≤ n ≤ 12` and conservative for `n ≥ 14`; the gate-count
reading `T ≥ 2` is exact for `n ≥ 14` and **false** for `6 ≤ n ≤ 12`. The size
clause `n ≥ 7` is **too strong** for this family — `n = 6` already has `T* = 3`.
So the conjunction `PATTERN.md` recommends is safe over the whole range and
strictly conservative at both ends. `[VERIFIED here]`, `q=2`, `n=4..64`,
`T ≤ 16`; `n ≤ 14` on the full `2^n` route, `n ≥ 16` on the pair chain over
every query-row weight.

This extends the coincidence recorded below from `n = 6, 8` to `n = 64`, and
sharpens what it certifies: **below `T*` anticoncentration is a strict lower
bound**, so it certifies the extremal-label claim and the diagonal collapse only
at and above `T*`. The earlier per-depth table stands:

| n | T=1 | T=2 | T ≥ 3 |
|---|---|---|---|
| 4 | rel. diff 0.817 | 0.724 | → **0.566**, never equal |
| 6 | 0.773 | 0.245 | **bitwise 0.0**, T = 3..12 |
| 8 | 0.798 | 0.088 | **0.0** at T = 3,4,5,8,9,10; `≤ 2.7e-15` at T = 6,7,11,12 |

**The `n=4` exception, and an unresolved number.** At `n=4` the extremal row is
`0.658535` of the maximum on the weak relative readout at `T=16` — a weight-2 row
wins by **51.9%**, with all six weight-2 labels tied. `[VERIFIED here]`;
`reference/phase13.json` records the deficit as `−0.3414650817849785`.
**`PATTERN.md` §2.1 records this exception with the figure 34%.** We have
reproduced the *exception* and not the *number*, and the two are not assumed to
be the same quantity — §2.1's figure carries no readout or depth, and this
family's readouts differ from one another by factors of exactly this size.
**Recorded as an open discrepancy, not resolved in either direction.**

---

## The three identities that *do* carry

These are why eight notions are covered by five formulas. Each is proved; none
is merely observed. **Contrast the anticoncentration/`relative_weak`
coincidence above, which is none of these — it is a measured argmax agreement
inside a measured regime, and it is one-sided outside it.**

### #7 = #5 and #8 = #6 · `measurable_* ≡ additive_*`

Proposition `prop:meas`, at `k = 2`. Difference measured at **exactly `0.0`** —
bitwise, every `n ∈ {2,4,6,8}`, every `T ∈ {1..12}`, both weak and strong. **A
relabel, not a measurement**: `_measurable_from_additive` applies the identity in
one visible place rather than writing the same expression twice.

**It is not a vacuity.** On a generic objective the adaptive tester cone beats
the parallel one by 33–48%, so the collapse is a theorem about *this particular
objective*, certified independently by solving the tester SDP.

> **It is an accident of the second moment and it fails at `k ≥ 3`.** At `k=3`
> the adaptive cone is `2^n` times larger than the parallel one, and additive ≠
> measurable again. **Never quote "measurable = additive" as a general fact.**
> When a third moment arrives there is exactly one annotated line to change.

Rests on A3 (+A5); #8 additionally on A1, A4.

### #2′ = #2 · `spectral_gap_strong ≡ spectral_gap_weak`

**A theorem** (`prop:sectorsim`; auditor F26), **not** a measurement, and **not
PM-specific**. The two sectors are **similar**, by an explicit conjugation:

```
m(q) = [[1, -1], [q+1, q-1]],   det m = 2q,   M_n = m^{(x)n}

(m (x) m) · edge_kernel(q,'same') = edge_kernel(q,'mixed') · (m (x) m)      exact

=>  K_mixed(W) = M_n · K_same(W) · M_n^-1     for every layer word W          exact
```

Symbolic in `q` (exact zero residual, not a tolerance), for every edge, every
gate set, every convex mixture, every depth, every `n`, ragged or not. Hence the
two sector kernels have **identical spectra with identical algebraic and
geometric multiplicities**, and `#2′ = #2` exactly, for every family in the
taxonomy. The unit-modulus multiplicity is `2` in **both** sectors.

Our numbers — `0.5466666666666666 / 0.5839999999999999 / 0.5736099111219534` at
`n = 4,6,8`, sectors differing by `0.0 / 2.2e-16 / 6.2e-15` — are **round-off
around a theorem**, and must not be read as evidence for it.

**It is unconditional, and here is the hypothesis nonetheless doing work:** the
family's layers must be built from these per-edge kernels with mixing weights
that **do not depend on the sector**. A family whose gate distribution differed
between sectors would fall outside it.

**Two things that must not be inherited with it:**

1. **The sector-agreement check is now vacuous.** `gap_by_sector`'s two entries
   can never disagree. Keep the field for provenance; **never read agreement as
   evidence of anything.**
2. **The eigenvalue is free across sectors; the eigenvector is not.**
   `κ(M_n) = κ(m)^n`, and at `q=2` that is `2.618^n`: `4.7e1` (`n=4`), `2.2e3`
   (8), `4.9e6` (16), `2.4e13` (32), **`5.6e26` (`n=64`)**. The amplitude is
   transportable only below roughly `n ~ 16`. **This is why F-IV cannot be
   lifted from F-III.**

> **A similarity is not an isometry and not positivity-preserving.** Everything
> **spectral** transfers between the sectors and nothing **metric** does — the
> gap is shared; the amplitudes, the rows, the TVDs and their ordering are not.
> *Reading "the sectors are similar" as "the sectors agree" is the available
> error.*

**⚠ Live contradiction in the shared theory, flagged not fixed.**
`theory/approximations.tex` still carries the **retracted** claim "Do not infer
the strong gap from the weak one. The sectors share a spectrum but have different
unit-eigenvalue multiplicities… Compute both." That is exactly what
`theory/convergence_reductions.tex`'s `rem:gapretraction` retracts — the invalid
step being *different unit eigenspaces ⟹ different unit multiplicity*. The
retraction records propagation to `ORDERING.md` but **not** to
`approximations.tex`, which appears unswept. **Anyone reading only
`approximations.tex` will compute both sector gaps for no reason.** Not my file
to change; reported.

---

## Assumptions, by label

**Shared** (`theory/convergence_reductions.tex` §3). PM's row is **the easiest in
the coverage table**: A1, A1″, A2, A3, A5, A6, A7 all hold, plus A4.

| | statement | note for PM |
|---|---|---|
| **A0** | *not an assumption* — a warning that "time-reversal symmetry" names **two** different properties (A1 and A1″), licensing different things by different arguments | read it before using either name |
| **A1** | **transposition invariance** — the reversed architecture has the same distribution | automatic: layers i.i.d. across depth. Licenses "max over two sectors" for #2′, #4, #6, #8 |
| **A1′** | *not an instance of A1/A1″* — the PM label tie `A(h) = A(N−h)` is a **rank collapse** (`FK_M = K_M`), not time-reversal | **the single most repeated caveat in the source material** |
| **A1″** | **PSD vectorization**, `vec(Φ_E − Φ_Haar) ⪰ 0` | holds; **two independent proofs**. A1″ ⇒ A6. Licenses the diagonal collapse |
| **A2** | **layers i.i.d. across depth** | by construction. A2 ⇒ A1, but **not** ⇒ A1″ |
| **A3** | **local invariance** (single-site Haar on both sides) | everything fails without it; **false for fixed gate sets** |
| **A4** | **conjugation invariance of the gate set** | what makes `(0,2)` a relabelling of `(2,0)` rather than a third sector |
| **A5** | **inter-layer local invariance** | distinct from A2 |
| **A6** | **sector reversibility**, `π(a)K^T(a,b) = π(b)K^T(b,a)` | automatic here; **this is what fails for brickwork at even depth** |
| **A7** | **exactly two closed classes per sector**; `K_Haar` is the rank-2 projector onto them | checked by unit-mode count, not assumed. **The weakest column in the shared table — every entry is a measurement at `n=4,5`** |

*A6 holds here for a reason worth stating:* a product of layers is reversible only
when the layer word is a palindrome; PM layers are i.i.d. across depth, so every
word equals its reverse in distribution and the condition is automatic at every
depth. **This is the same property that makes A1 true here — one fact about this
family, not two.**

**Family-specific, not inherited:**

| | statement | which formulas rest on it |
|---|---|---|
| **F1** | the mean map `F(v) = (v² + q²)/(q² + 1)` | **everything asymptotic**. The whole of what is family-specific in the dominant-eigenvector approximation — a different family supplies a different mean map and everything downstream re-runs unchanged |
| **F2** | dominant-label attainment, with its ranges | F-II, F-III, F-IV. **False outside them** |
| **F3** | the fluid closure | F-IV's `kappa`; the largest ablation rung in F-III. **The one modelling step that is not exact** |
| **F4** | *both* lumping conditions — kernel lumpable **and** `π` constant on classes | the second is what licenses a **relative**-error readout off the lumped chain |
| **F5** | reversibility of the *lumped* chain | licenses the ratio gauge `u ↦ Lu` |

**Two hypotheses that deliberately have no shared label**, because they are
per-family theorems rather than assumptions: **DL** (dominant label) and
**cluster rank `r`**. A shared layer that promises to supply DL is promising
something that does not exist.

> **DL-curve vs DL-amp are different claims.** The closed forms in this project
> are built on **DL-amp** (depth-independent); the early-pruning routes use
> DL-curve. **A verified range established for one does not transfer to the
> other.**

**F2's weak link.** The upstream derivation's assumption that the max over labels
is attained at `k = 0` is the one item there that is neither definition nor
proof, and it is **false in the large-depth regime**. Any use of the
dominant-label reduction must state its depth window.

**Dominant-label facts, with ranges** — none is unconditional:

| claim | status | verified range |
|---|---|---|
| same-sign worst row is `h=n`, tied with `h=0` | `[VERIFIED here]` | every even `6 ≤ n ≤ 72` |
| — **`n=4` is an exception** | `[VERIFIED here]` | `n=4` |
| mixed worst row is the weight-one Pauli `h=1` | `[VERIFIED]` upstream | all `h`, even `n ≤ 28`, `T ≤ 25` |
| `max_h A(h)` attained at `h=0` | **`[FITTED]`** | exhaustive **only to `N=44`** |
| `eps_r` diagonal collapse, **global** | `[VERIFIED here]` | `n ≤ 8`, `T ≤ 24`, to `1.2e-15` |
| — the **rowwise** statement | **`[REFUTED here]`** | fails by `0.19` at `n=4` |
| mixed sector dominates the additive error | `[VERIFIED]` | every `n`, `T` measured |

*The `h=0`/`h=n` tie is one row counted twice*, not two competing optima: the
same-sign edge kernel sends `00` and `11` to the same distribution, so
`R_b = R_b̄` identically at every depth. `[DERIVED]`.

*The diagonal collapse is global, not rowwise.* Cauchy–Schwarz gives
`|u(b,a)| ≤ sqrt(D(a)D(b)) ≤ max_b D(b)`, which controls the **global** maximum
and says nothing about any individual row. **Testing the rowwise version and
finding it false is not evidence against the theorem.**

*"Mixed always wins" is not a theorem.* It is measured for PM and for `linear`,
`circle`, `complete`, `star` at every depth tested — but a constructed locally
invariant ensemble has the **same-sign** sector dominating at every depth.
**Anything that assumes "mixed wins" is assuming, not knowing.**

---

## F-VI · The mean map at finite `N` — exact, with a trap on its derivative

Added 2026-08-30. The map `theory.tex` §"the mean map" gives as `F(v)` is the
`N -> oo` limit of an object that is known in closed form at every `N`. In
`v = q^2 (1 - h/N)`, `h` the Pauli support size:

    F_N(v) = F(v) + v (v - q^2) / ((q^2+1)(N-1)),      F(v) = (v^2+q^2)/(q^2+1)

**`[D]` — the Theorist's**, from the matching combinatorics, verified
symbolically by him on an independently built `(h, 1{i0 in A})` lumped chain
(2n−1 states) gated against the full `2^n` route at `n = 4,6,8`, `q = 2,3` to
`4.3e-14`. **Not re-derived here.**

Its three consequences **are** re-derived here (`sympy`, pinned interpreter,
all four identities exact with remainder 0), and each is an equality at every
`N`, not a leading order:

| | value at finite `N` |
|---|---|
| repelling fixed point | `v = q^2` **exactly** (the correction carries a factor `(v−q^2)`) |
| attracting fixed point | `v = (N−1)/N` exactly, not `1` |
| repelling multiplier | `m (1 + 1/(2(N−1)))` exactly, `m = 2q^2/(q^2+1)` |

Consequence downstream: the mixed extremal label `h = 1` sits at
`v = q^2(1 − 1/N)`, i.e. **`delta = q^2/N` exactly** rather than by
identification — which is what F-IV's `n^p` rests on.

**TRAP, and it lands on the most-confused constant in this file.**

    F_N'((N-1)/N) = (2N - q^2 - 2)/((q^2+1)(N-1))
                  = 2/(q^2+1) - q^2/((q^2+1)(N-1)) + O(N^-3)

is **not** `lam_*`. Its finite-`N` correction is *negative* and *`q`-dependent*;
F-I's is `+1/(N−1)`, positive and `q`-independent. `E[h'|h]` is quadratic in
`h`, so the mean is not closed and linearising the mean map does not produce an
eigenvalue. **At `q=2, n=64`: `0.387302` against the measured `lam_* =
0.416033`, 6.9% out** — two plausible `O(1)` numbers, same slot, nothing in the
output to separate them. Same shape as F-I's `1/N`-vs-`1/(N−1)` collision.

## The lumped shell chain's representation ceiling — `n <= 536`

Added 2026-08-30, from audit F30's blast-radius check (`support_audit.py`).
`Pi[k] = C(n,k) pi(k)` is representable far past the size at which its factor
`pi(k) = (q+1)^(n−k)(q−1)^k / Z ~ q^-2n` is. `lumped.shell_reference` now forms
the expression as one big-integer division; the superseded float product
returned **307 of 513 even classes as exactly `0.0` at `n = 1024`**, with 11%
relative error in the 206 survivors, and `keep = Pi > 0` dropped them silently.

`lumped.SHELL_REFERENCE_COMPLETE_TO = 536` is the first size at which a class is
genuinely below the double range (`Pi[n] = 1/Z ~ 2 q^-2n`) and no reordering
helps. **No published number moved**: the anticoncentration curve at
`n = 200, 512, 1024` agrees between the two formations to `2.2e-16` over
`T <= 40`, because the lost classes sit 11.3 s.d. out in the equilibrium weight
distribution (measured mass `1.1e-26`) and the readout is `k = 0`.
**That licenses the `k = 0` readout and nothing else** — a max over classes on
this chain above `n = 536` is F30 exactly; `assert_shell_reference_complete` is
the gate.

## Traps for anyone evaluating these formulas

**1 · Refining `lam_*` decalibrates the amplitudes.** `lam_*` is not a
free-standing constant here: the upstream implementation's own docstring records
that **the amplitudes are calibrated against the `1/(N−1)` choice**. Adding the
newly measured `a_2/N²` term — an unambiguous improvement to the eigenvalue *on
its own terms* — **decalibrates `gamma(q)` and `kappa(q)`**, whose fitted values
absorbed the old truncation error. **Refining `lam_*` and refitting the
amplitudes is one change, not two**, and doing half of it will move the depth
residuals in a way that looks like a bug in the port.

**2 · `PATTERN.md` §0.7's self-check — RESOLVED during this compilation; use the
new one.** The old block gave `eps_r ≈ D` and `Err = erf(sqrt(D/2)/2)` with "the
same `D(t) = A lam_*^{2t}` in both", and said the slope of `ln eps_r` should be
`2 ln lam_*`. **On this family it is `ln lam_*`** — run as written on a *correct*
curve it reported a clean factor of two and directed the reader to fix a
convention that was not broken. §0.7 has since been replaced with three tests
that do not compare a slope to a predicted constant:

1. Both readouts have depth slope `ln lam_*` — **one** power, not two.
2. **`eps_r/Err` is flat in `T`, at `sqrt(2*pi*A)`. Run this one first** — it
   needs no independent value of `lam_*`, so a mis-set depth unit tilts it and
   nothing else does. (This is the test used above to confirm `gamma(q)` to
   0.03%.)
3. The two depth-to-reach slopes stand in the ratio exactly `2`.

The general lesson recorded with it is worth carrying: **a self-check whose
failure branch is "your convention is wrong" is dangerous exactly when its own
prediction is wrong. If a slope is a clean multiple of a prediction, check the
prediction first.**

**3 · `eps_r` cannot certify a strong design.** `additive ≤ relative` holds
**within** a sector (`TVD_b ≤ ½ε_r`, a factor of two better than the imported
"measurable ≤ 2× relative"). **Read across sectors it is false** — the mixed
sector's queries are indefinite in the channel picture, and the weak `ε_r` is
under no obligation to bound the strong error.

**4 · A number that looks reasonable is not a checked number.** Dropping an orbit
from the lumped chain moves `eps_r` by `0.69%` and the depth-to-reach by `0.0000`
layers — the readout is essentially **blind** — while four guards fire loudly.
The number is reasonable to four significant figures and the route is still
wrong.

**5 · On a ratio readout the guard is detailed balance, not normalisation.** An
implementer who drops the class multiplicity `m` and then renormalises `Π` to sum
to 1 **passes** the standing normalisation check (at `4.4e-16`) while
under-reporting `eps_r` by **27%**, i.e. reaching threshold **2.35 layers early**.
**Under-reporting is the direction that manufactures design certificates**, and
no upper-bound assertion can catch it. For the TVD the direction of the error depends on
which corruption it is: summing per-representative values without reweighting
(density coordinates) under-reports, while dropping `m` from the reference only
and renormalising (mass coordinates) over-reports. In a lumped route the failure
mode is a **wrong rate, not a wrong constant**.

**6 · The gauge is what makes the reach, not the lumping.** In *mass* coordinates
the additive gauge's floor is `eps_mach · Π_max/Π_min`: `4.5e-12` (`n=8`),
`2.1e-7` (16), **`1.2e-2` (24)**, `3.9e7` (40). At `n=24` that floor is *above*
the `1e-3` level at which a depth-to-reach is wanted.

**7 · One recorded disagreement, unresolved.** The cross-sector magnitude ratio
is given as `O(1)` (`1.79, 2.79, 3.31, 5.12` at `n = 4,6,8,10`) in
`convergence_notions.tex`, and as `30–500×` in
`theory/claude/additive_vs_measurable_2026-08-29.tex`. The `O(1)` figures are
believed correct; neither has been independently re-run. **Read the disagreement
before quoting any cross-sector magnitude.**

---

## What would move the count

Roughly in order of how much each would change the picture.

1. **Derive `kappa`** (F-IV's one fitted constant) via the spectral-projector
   route: the target is `lam_*^T·||P w_0||` computed by projection onto the top
   **pair**, which is well-conditioned where the individual eigenvectors are not.
   Turns the *operative* formula from `[FITTED]` to `[DERIVED]`. Note that a
   single constant provably cannot absorb the residual's `eps`-dependence, so
   this is not merely a tidier version of the fit — it is the fix for a known
   defect in it.
2. **Compute the mixed sector on our own route past `n = 8`.** #6/#8 are
   currently an entirely inherited asymptotic claim, and they are the notions
   that set the strong error. **The largest provenance hole in the table** — and
   #4's slope is inherited on the same terms.
3. **Instantiate #1.** The scheme exists, the label step is deleted, and it needs
   one amplitude (`u_1(0⃗)²`). **The cheapest missing entry**, and the only way
   to take the "complete formula" count from 7 to 8. It would also settle whether
   the measured `#1 = #3` coincidence survives past `n = 8`.
4. **Finish #4** — get the amplitude, and push far enough that the `ln(1/eps)`
   coefficient converges on `1.0914`. For PM the diagonal collapse *is* licensed
   (A1″ + A6 + A7 all hold), so #4 reduces to #3 with a sector max, leaving the
   mixed-sector relative amplitude as the only missing piece. **That is the same
   object as item 1 in a different readout, so 1 and 4 may be one task.**
5. **Derive `c` in `eps_r = c·sqrt(nD)`** (F-II), and push `n` far enough for
   `dT/d ln n` to actually reach `1.0914`.

A general **dominant-pair theorem** would make #4 *computable* past the `n ≈ 12`
memory wall rather than merely *characterised* — but that is a shared-theory
research item, not a family task, and F-V shows the asymptotics can be reached
without it.

---

## Sources

**Family:** `theory.tex` (its sections "What this repository computes, and how
far", "The ablation ladder", "Coincidences between notions" and "The two
readouts share one exponential" are this repo's own computation),
`working_notes.md` (anchor numbers; **carries a convention banner that is an
unverified appendix, currently with the Theorist**), `auditor_suggestions.md`
F1–F29 (F23, F26, F27, F28 load-bearing above),
`reference/{all_notions,ladder,phase0,phase1,phase13}.json` (the computed
series), `ladder.py` (γ evaluated).
**Shared:** `theory/{convergence_notions,convergence_reductions,approximations,
numerics}.tex`, `shared/notions.py`, `CONVENTIONS.md` §5.
**Upstream, read-only:** `(earlier private prototype) `.

**This document's own rule, inherited from `theory.tex`: if a number does not
name its provenance, that is a defect, not a default.**
