# Asymptotic formulas — Perfect matching (PM / PCG)

Compiled 2026-08-29. Scope: every asymptotic formula this project has obtained
for the PM/PCG family, across all nine convergence notions of
`shared/notions.py` / `CONVENTIONS.md` §5.

**Headline: there are four distinct asymptotic formulas, not nine.** They cover
seven of the nine notions — four directly, three more through identities that
are proved rather than observed. Two notions have no asymptotic formula:
`relative_strong` (nothing, and the shared theory says why) and
`anticoncentration` (an identity that is verified only where it was measured).

Sizes are `n` (sites); `N = n`; depth `T` in **layers**, and for this family one
layer is one period (auditor F23 — no conversion needed here, unlike
`brickwork/*`). Work is `q = 2` unless stated.

---

## The nine at a glance

| # | Notion | Sector | Have a formula? | Status | Free params | Verified range | Whose numbers |
|---|---|---|---|---|---|---|---|
| 1 | `anticoncentration` | same | **No** — identity on #4, only where measured | [V] identity, not asymptotic | — | `n=6,8`; `T=3..12` | ours |
| 2 | `spectral_gap_weak` | same | **Yes** — λ\* (F-I) | [C] form, [V] here | none (2-term) | `n=64,200` ours; `N=128..2048` upstream | both |
| 3 | `spectral_gap_strong` | both | **Yes** — *identical to #2, by theorem* | [D] (auditor F26) | none | all `n`, all `q` (exact conjugation) | ours |
| 4 | `relative_weak` | same | **Yes** — ε_r (F-II) | [D] upstream, rate+amplitude [V] here | none | `48≤N≤4096` upstream; `n=64,200` ours | mostly upstream |
| 5 | `relative_strong` | mixed wins | **No** — no dominant-pair theorem, any family | — | — | exact only, `n≤8`, `T≤12` | ours |
| 6 | `additive_weak` | same | **Yes** — erf, same-sign (F-III) | **[D, V]** | **none** | `n=8..200` ours; `16..8192` upstream | **ours + upstream** |
| 7 | `additive_strong` | mixed | **Yes** — erf, mixed (F-IV) | **[F]** | **κ(q), one** | `n=16..8192` **upstream only** | upstream |
| 8 | `measurable_weak` | same | **Yes** — *identical to #6, k=2 relabel* | [D] Prop. 3 | none | diff exactly `0.0`, `n≤8`, `T≤12` | ours |
| 9 | `measurable_strong` | mixed | **Yes** — *identical to #7, k=2 relabel* | [D] Prop. 3 | κ(q), inherited | diff exactly `0.0`, `n≤8`, `T≤12` | ours |

`[C]` conjectured · `[F]` fitted · `[D]` derived · `[V]` verified.

**Read the table this way.** Four rows carry a formula of their own: **#2, #4,
#6, #7**. Rows **#3, #8, #9** are those formulas under a second name, and the
re-labelling is a theorem in each case, so they are genuinely covered. Row **#1**
is *not* covered — its identity to #4 is a numerical observation at two sizes.
Row **#5** is empty.

**The single most important qualifier in this table** is the "whose numbers"
column on #7. `additive_strong` / `measurable_strong` are the notions that
actually set the strong error at every `n` and `T` measured — and our own
mixed-sector computation reaches only `n ≤ 8`. Everything that makes that
formula an *asymptotic* statement is inherited.

---

## The four formulas

### F-I · Subdominant eigenvalue — `spectral_gap_weak`, `spectral_gap_strong`

```
lam_*(N, q) = 2/(q^2 + 1) + 1/(N - 1) + O(N^-2)
```

Evaluable as written; `families/perfect_matching/ladder.py::lam_star`. At `q=2`:
`lam_*(64) = 0.4158730158730159`, `lam_*(200) = 0.40502512562814075`.

If you want the next order, the expansion is in `1/N`, not `1/(N-1)`:

```
lam_1 = 2/(q^2+1) + a_1/N + a_2/N^2 + ...     a_1 = 1 (to 1e-6), a_2 = 1.5238(1)
```

**Status** `[CONJECTURED]` as a form; `[VERIFIED here]` against our own chain.

**Free parameters** None in the two-term form. `a_2 = 1.5238(1)` is **fitted**,
by Richardson extrapolation of the exact lumped size chain over `N = 128..2048`
at `q = 2` — an **upstream** fit. Do not carry `a_2` to `q ≠ 2`: the residual
coefficient is `q`-dependent (`+0.53 / -0.25 / -0.69` at `q = 2,3,5`), even
though the `1/(N-1)` term itself is `q`-independent.

**Accuracy — in relative error on the eigenvalue.** Our shell chain's
subdominant modulus against `lam_*`:

| n | ours | `lam_*` with `1/(N-1)` | ratio | with `1/N` |
|---|---|---|---|---|
| 64 | 0.416032679 | 0.415873016 | **1.000384** | 1.00098 |
| 200 | 0.405039163 | 0.405025126 | **1.000035** | — |

Ratio improves like `N^-2`, which is the form's own stated error bar.
`[VERIFIED here]`.

**`1/N` vs `1/(N-1)` — both statements are true and they are about different
things.** As *asymptotic* statements the two forms differ by
`1/(N(N-1)) = O(N^-2)`, exactly the order the second already discards, so they
do not conflict. At *finite* `N` they differ, and `1/(N-1)` is **2.9× better**
at `n=64`. It is better because it absorbs exactly `1` of `a_2 = 1.5238`,
leaving `0.524` — which independently matches the `+0.53` residual measured a
different way. **`1/N` remains the natural expansion variable**; `1/(N-1)` is
the better finite-`N` evaluation. Use `1/(N-1)` here, because the amplitudes in
F-III/F-IV were calibrated against that choice (see the decalibration warning
below).

**Rests on** A7 (Haar limit is a rank-2 projector; both sectors carry exactly
two unit modes — checked, not assumed, by `subdominant_modulus`).

**Convention flag, unresolved — do not read past this.** The number
`0.546666667` at `n=4` appears in `working_notes.md` as `lambda_2` in §1.1 and as
`lambda_1` in §2.4. **The numeric deliverable is not ambiguous** — the notion is
"largest |eigenvalue| strictly below 1", and `all_notions.json` records
`spectral_gap_weak = 0.5466666666666666` at `n=4` under either reading. Only the
*symbol* is contested. It matters in exactly one place: the derived quantity
`g_out(1) = 1 - lambda_2/lambda_1`. **If you compute `0.4533` you divided by the
unit eigenvalue; the intended value is `0.5854`.** The working-notes banner
asserting the project convention is §2.4's is the compiler's own unverified
appendix and is with the Theorist; the user has suggested the clash may be about
**multiplicity conventions** rather than indexing. Not resolved here. Note also
that `shared/notions.py`'s module docstring still describes
`spectral_gap_weak` as `|lam_2|`, i.e. in the other convention from §2.4.

**One rider that is easy to lose.** The strict ordering `1 > lambda_1` holds only
*after* restricting to an ergodic class. On the unrestricted kernel both sectors
have two closed classes, so the second eigenvalue is also `1`. Index after you
restrict, never before.

---

### F-II · Weak relative error — `relative_weak`

Upstream's multiplicative form, and its inversion to a depth:

```
eps_r(t) = exp( gamma(q) * N * lam_*^t ) - 1

t(N, eps) = ln( gamma(q) * N / ln(1 + eps) ) / ln( 1 / lam_* )
```

with `gamma(q) = Lam(q)^2 / (q^2 - 1)`, `Lam` the Koenigs linearizer of the mean
map at `v = q`. Computed from `ladder.py::log_Lam`:
**`gamma(2) = 2.159339733126026`**, **`gamma(3) = 5.1570795532410925`**.

**Status** `[DERIVED]` upstream; the decay **rate** and the **amplitude** are
each `[VERIFIED here]`, independently.

**Free parameters** None.

**Accuracy — in layers of depth.** `0.018` layers, worst residual of the crossing
depth to `eps = 1e-2` over `48 ≤ N ≤ 4096` at `q = 2`. **Upstream numbers.**

**The `0.006`-vs-`0.018` clash is closed and is a pairing rule, not a ranking.**
Both figures are the same quantity. `0.018` is the formula *as derived*:
`lam_*` with `1/(N-1)` **and** `ln(1+eps)` in the numerator. `0.006` is the
cruder pairing — `lam_*` with `1/N` **and** bare `eps` — which wins by *error
cancellation* against the `O(1/N)` deficit of the amplitude. **Mixing
`1/(N-1)` with bare `eps` takes the accuracy of neither.** The formula is
accurate as a combination and must not be decomposed into separately accurate
pieces.

**What is ours.** Two things, both on the shell chain at `q=2`:

1. *The rate.* `eps_r` and `TVD` local rates agree with the subdominant modulus
   to ten digits at `n=64` (`0.416032679`) and `n=200` (`0.405039163`).
   `[VERIFIED here]`.
2. *The amplitude.* We measure `eps_r = c(n)·sqrt(D)` with `D = A lam_*^{2T}`,
   `c ∝ sqrt(n)`: `c = 11.536` (`n=64`), `20.596` (`n=200`), `T = 12..20`.
   Since `A = gamma(q)N`, that implies an `eps_r` amplitude of
   `c·sqrt(gamma·N)` — **which reproduces upstream's `gamma(q)N` to −1.87% at
   `n=64` and −0.89% at `n=200`**, one-signed and shrinking. *(This
   cross-check was computed during this compilation and is not recorded
   elsewhere; it is arithmetic on numbers already in `theory.tex` §7 and
   `ladder.py`, not a new run.)* So F-II's amplitude is no longer purely
   inherited.

**What is not ours, and the honest caveat.** The `0.018`-layer accuracy and the
`48≤N≤4096` range are upstream. And on our own route the asymptotic regime has
**not** appeared: predicted `dT/d ln n = 1/ln(1/lam_inf) = 1.0914`, measured over
`n = 128 → 200`:

| eps | 1e-1 | 1e-2 | 1e-3 |
|---|---|---|---|
| measured `dT/d ln n` | 0.9508 | 0.9162 | 0.8742 |

Monotone in `eps`, rising toward `1.09`, **not yet agreeing to 1%**. On
`PATTERN.md` §1.2's own criterion the asymptotic regime has not fully appeared at
`n = 200` for this notion. The disagreement is now systematic drift rather than
the scatter seen at `n ≤ 10`, but **quoting a converged slope here would be the
easiest available error.** (`theory.tex` prints the prediction as `1.0915`;
recomputed it is `1.0914` — a rounding difference, not a discrepancy.)

**Depth-to-reach is non-monotone in `n`.** Minima near `n = 30–34` on the `1e-2`
and `1e-3` curves. The rate `rho` is monotone decreasing from `n=8` onward
(`0.5736, 0.4795, 0.4454, 0.4261, ... , 0.4050` toward `2/(q^2+1) = 0.4`), so
the turnover is the **amplitude**, not the rate. A slope read across the minimum
is meaningless.

**Rests on** F1 (the mean map), F2 (dominant-label attainment, with its ranges),
F4 (both lumping conditions), F5 (reversibility of the *lumped* chain).

**Open, and named as such.** We have the empirical form `eps_r = c·sqrt(nD)` and
**no derivation of `c`**.

---

### F-III · Strong measurable/additive error, **same-sign** — `additive_weak`, `measurable_weak`

This is the family's strongest result and the only one with **no free parameter
anywhere**.

```
Err_2(T) = erf( (1/2) * sqrt( D(T) / 2 ) )

D(T)     = A * lam_*^{2T}
A        = gamma(q) * N          [ = N * Lam(q)^2 / (q^2 - 1) ]
```

Same `gamma(q)` as F-II: `gamma(2) = 2.159339733126026`,
`gamma(3) = 5.1570795532410925`. Evaluated at the same-sign extremal label
`h = 0`, i.e. `v = q`, comfortably inside the Koenigs interior branch at `q = 2`.

**Status** **`[DERIVED, VERIFIED]`**.

**Free parameters** **None.**

**Accuracy — two different readouts, do not merge them:**

- *In layers of depth, against the exact chain:* residual `-0.004` layers at
  `n = 8192`, shrinking like `N^-1/2` and one-signed. **Upstream range**
  (`n = 16..8192`, `eps ∈ [1e-3, 1e-1]`).
- *In `dT/d ln n`:* predicted `1/(2 ln(1/lam_inf)) = 0.5457`; measured
  `0.543, 0.537, 0.534` for `eps = 1e-1, 1e-2, 1e-3`. **Confirmed to better
  than 1%** — unlike F-II, this slope *has* converged.
- *Total approximation cost, ours, in layers:* `+0.755` (`n=8`), `+0.133` (32),
  `+0.043` (128), `+0.032` (200). See the ladder below.

**The factor of ½ in the slope is real and is the amplitude, not a convention.**
`Err ~ sqrt(D)` while `eps_r ~ D`-shaped reasoning would give twice that. Both
readouts share **one** exponential, `lam_*^T`; they differ only through
`sqrt(A)` against `A`. **`PATTERN.md` §0.7's 30-second self-check gets this
wrong for this family** — run as written it reports a clean factor of two on a
*correct* curve and directs the reader to fix a convention that is not broken.
Reported upward; recorded here because the family-level fact is ours.

**Verified range and whose numbers — this is the one row where ours goes deep.**
The ablation ladder is computed here at `n = 8, 16, 24, 32, 40, 64, 96, 128,
160, 200`, same-sign, additive readout, extremal row, `eta = 0.05`.

| n | E0 exact | E1 product | E2 Gaussian | E3 fluid | E4 Koenigs | E5 lam_* | total |
|---|---|---|---|---|---|---|---|
| 8 | 4.9754 | 4.7520 | 4.9910 | 3.7444 | 3.8203 | 5.7302 | **+0.755** |
| 32 | 4.8669 | 4.8006 | 4.8284 | 4.5381 | 4.5767 | 5.0003 | **+0.133** |
| 128 | 5.4061 | 5.4016 | 5.3998 | 5.3144 | 5.3333 | 5.4492 | **+0.043** |
| 200 | 5.6220 | 5.6225 | 5.6193 | 5.5612 | 5.5767 | 5.6537 | **+0.032** |

Each rung adds **exactly one** approximation to the one below, so costs are
differences of adjacent rows and sum to the total. **Nothing is fitted anywhere
in this ladder.** Every rung's increment shrinks in `n` — `PATTERN.md` §2.3's
criterion for a residual that may *legitimately* be fitted later rather than a
structural error that fitting would hide.

**E3, the fluid closure, is the largest single cost at every size** (`-1.25`
layers at `n=8` falling to `-0.058` at `n=200`), independently reproducing
upstream's own ablation conclusion that the erf readout and the Koenigs
linearisation are free and the closure is not.

**Provenance split, precisely.** E0 and E1 are **computed here** at every size
shown. The functional forms of E2–E5 (`F`, `Lam`, `lam_inf`, `lam_*`, the erf
readout, the amplitude `N·Lam(v)^2/(q^2-1)`) are **inherited from upstream and
restated, not re-derived**; the numbers they produce are regenerated here.

**Cross-validation against an independent implementation** — the strongest
single validation the family has. Our ladder against upstream's, `n = 32, 64,
128`, sharing no code:

| rung | n=32 | n=64 | n=128 |
|---|---|---|---|
| E0 exact | 3.1e-14 | 1.1e-14 | 1.1e-13 |
| E1 product law | **2.3e-08** | 1.1e-14 | 1.2e-13 |
| E2 Gaussian | **2.4e-08** | 9.8e-15 | 1.2e-13 |
| E3 / E4 / E5 | 0.0 | 0.0 | 0.0 |

Differences in layers. **The `n=32` E1/E2 discrepancy of `2.4e-8` layers is
open and unchased** — small, one-sided, and present at `n=32` only.

**Rests on** A1, A1″, A2, A3, A4, A5 — **all hold unconditionally for this
family**, the easiest row in the coverage table. A1″ (PSD vectorization) has two
independent proofs. Plus family-specific F1 (mean map), F2, F3 (the fluid
closure — the one modelling step that is not exact), F4, F5.

---

### F-IV · Strong measurable/additive error, **mixed** — `additive_strong`, `measurable_strong`

Same erf readout, different amplitude, and **this is the sector that sets the
strong error at every `n` and `T` measured** — so this is the operative case,
not F-III.

```
Err_2(T) = erf( (1/2) * sqrt( D(T) / 2 ) )

D(T) = A * lam_*^{2T}
A    = kappa(q) * N * Lam( q^2 * (1 - 1/N) )^2 / (q^2 - 1)
```

The Koenigs linearizer is evaluated at `v = q^2(1 - 1/N)` — the extremal label
here is the **weight-one Pauli**, *approaching the repelling fixed point* `v=q^2`
of the mean map, not the attracting one. Note `ladder.py::log_Lam` **raises**
for `v > q^2/2` and deliberately does not port upstream's boundary-stable
branch, so the same-sign code cannot evaluate this amplitude as written.

**Status** **`[FITTED]`** — one constant.

**Free parameters** **`kappa(q)`: `20.1` at `q=2`, `15.9` at `q=3`.** Fitted on
exact chains at `q=2,3`, `n = 16..8192`, `eps ∈ [1e-3, 1e-1]`. `kappa` is
`N`-independent over `n = 2048 → 8192` (drift `0.005` layers). **Without
`kappa` the depth residual is `+1.2` to `+2.1` layers**, flat in `N` from
`n ≳ 2000` — which is what licenses absorbing it into a constant at all.

**`kappa` is the only free parameter in the whole picture.** An upstream ablation
attributes the gap to the **fluid closure during the growth phase** (assumption
F3); the erf readout and the Koenigs linearisation are free. Whether `kappa` is
derivable from first principles is the most interesting open question this
family carries, and there is a concrete proposal for it — see below.

**Accuracy:**
- *In layers of depth:* with `kappa`, reproduces exact depths to **±0.5 layers**
  over three decades of `eps`.
- *In `dT/d ln n`:* predicted `2.6733`; measured `2.679, 2.669, 2.662`.
  Confirmed to better than 1%.

**Verified range — and this is the entry to be careful about.** `n = 16..8192`,
`q = 2, 3`, `eps ∈ [1e-3, 1e-1]`. **These are upstream numbers.** Our own
mixed-sector computation reaches `n ≤ 8` only: `reference/*.json` carries sector
`mixed` at `n = 2, 4, 6` (phase0) and sector `both` at `n ≤ 8` (all_notions),
and nothing above. **Nothing is validated outside the upstream box, and we have
not independently entered it.**

**Rank 2, not rank 1 — and the reason is not degeneracy.** The mixed sector's
top of spectrum is a **cluster of two**, with gap (exact rational arithmetic,
roots to 40 digits, `q=2`, **upstream**):

| n | 16 | 24 | 32 | 48 | 64 | 96 |
|---|---|---|---|---|---|---|
| `lam_1 - lam_2` | 1.48e-2 | 3.41e-4 | 3.96e-6 | 2.51e-10 | 1.00e-14 | 8.66e-24 |

The gap is **strictly positive at every `n`: the dominant eigenvalue is simple**,
closing like `q^-n`. Two upstream code sites describe it as "doubly degenerate to
1e-14" — correct as `float64` *numbers* at the sizes that code runs, **wrong as a
description**, and the wrong description points at the wrong repair. The issue is
**conditioning, not basis ambiguity** (project item T9a).

Cost of getting the rank wrong, in layers, at `eps = 1e-2`:

| n | 16 | 32 | 48 | 64 |
|---|---|---|---|---|
| rank 1 | +1.99 | +11.51 | +22.31 | +33.41 |
| rank 2 | −0.01 | −0.01 | −0.01 | −0.01 |

Rank 1's error **grows roughly linearly in `n`, so it cannot be absorbed into a
fitted constant.** Rank 3 — which breaks the *second* pair — is wrong by
`3.9e5` relative at `n=64`. **Truncate by pairs, never inside one.**

**Why the two amplitudes cannot be written separately.** At `T=14`, `n=64`, the
two modes taken separately are `1.05e12` each against a true `8.7e-2` — a
cancellation of `1.2e13`. The escape, `[CONJECTURED]` and flagged upstream as
not attempted: the spectral **projector** `P` onto the pair is the
well-conditioned object (`||δP|| ~ 1e-13`, flat in `n`, under a `1e-13`
perturbation, while `u_1` itself rotates by `3.0e-2` at `n=64`), so the target is
`lam_*^T · ||P w_0||` computed by projection. **This is the concrete proposal for
deriving `kappa`.**

**What the eigenvector accuracy does *not* certify.** The Koenigs profile matches
the exact eigenvector to `1 - |cos| ≈ 0.16/N` over `32 ≤ n ≤ 2048`. **That is an
`L^2(pi)` statement and it certifies nothing about the amplitude**, which is a
pointwise value at a configuration carrying `~1e-29` of the norm; the pointwise
amplification lemma turns that measured `L^2` accuracy into a *permitted*
amplitude error of order `1e13` — the same order as the observed cancellation.
**No `L^2` check can close this.**

---

## The two notions with no formula

### #5 · `relative_strong` — nothing, and the theory says why

**There is no dominant-pair theorem for `relative_strong` for *any* family.**
The shared theory states this explicitly and names closing it as a research item.
It is not a gap in this family's work; it is a gap in the reduction machinery
that every family's `relative_strong` would have to go through.

What we have instead is an **exact computation at small `n`**, which is not an
asymptotic formula:

- Exactly computed, both sectors, `n ≤ 8`, `T ≤ 12`, `q = 2`, dense `2^n` route.
- The **mixed** sector wins at every `n` and depth tested.
- It is **the slowest notion by a long way**: `1.303246` at `n=8, T=12`, against
  `5.05e-3` for `relative_weak` at the same point — a factor of `258`.
- **Its decay rate has not settled at reachable depths.** The local ratio at
  `n=8` is still *rising* at the edge of the computed window —
  `0.4959, 0.5220, 0.5399, 0.5516, 0.5590, 0.5639, 0.5670` at `T = 6..12` —
  against `relative_weak`, which has plateaued on `lam_1 = 0.5736099` by `T=12`.
  So we cannot even read an exponential rate off this notion, let alone an
  amplitude.

**To be explicit: no formula, no fit, no conjectured form.** The honest entry is
that this notion is computed exactly at `n ≤ 8` and is otherwise open.

### #1 · `anticoncentration` — an identity that is verified only where it was measured

`anticoncentration` is the all-zeros diagonal entry, `K^T(0,0)/pi(0) - 1`. It has
**no asymptotic formula of its own.** What it has is an identity:

> **`anticoncentration == relative_weak` exactly, for `T ≥ 3`, at `n = 6` and
> `n = 8` — and at no depth at all at `n = 4`.**

Verified here on `reference/all_notions.json`. Measured precisely:

| n | T=1 | T=2 | T ≥ 3 |
|---|---|---|---|
| 4 | rel. diff 0.817 | 0.724 | → **0.566**, never equal |
| 6 | 0.773 | 0.245 | **bitwise 0.0**, T=3..12 |
| 8 | 0.798 | 0.088 | **0.0** at T=3,4,5,8,9,10; `≤2.7e-15` absolute at T=6,7,11,12 |

*(The `n=8` entry is float64 round-off, not a failure — but "exactly 0.0", as it
is written elsewhere, is true at `n=6` and true at 6 of 10 depths at `n=8`.)*

**Mechanism.** The relative pair maximum sits on the all-zeros diagonal entry
precisely when the extremal-label claim holds **and** the diagonal collapse
holds. So anticoncentration is a free `O(1)` certificate of both at once, and its
failure at `n=4` is the documented `n=4` exception surfacing in a second,
independent place.

**Why this does not give us a formula.** The identity is a **numerical
observation at two sizes**, not a theorem — unlike the two identities in #3 and
#8/#9, which are proved. Our all-notions route stops at `n = 8`, so the identity
has never been tested where the asymptotics live. Transporting F-II onto
`anticoncentration` for large `n` would be exactly the move this compilation is
meant to avoid.

**The `n=4` exception, and an unresolved number.** At `n=4` the extremal row is
`0.658535` of the maximum on the weak relative readout at `T=16` — a weight-2 row
wins by **51.9%**, with all six weight-2 labels tied. `[VERIFIED here]`;
`reference/phase13.json` records the deficit as `-0.3414650817849785`.
**`PATTERN.md` §2.1 records this exception with the figure 34%.** We have
reproduced the *exception* and not the *number*, and the two are not assumed to
be the same quantity — §2.1's figure carries no readout or depth, and this
family's readouts differ from one another by factors of exactly this size.
**Recorded as an open discrepancy, not resolved in either direction.**

---

## The three identities that *do* carry, and why they are different

These are why seven notions are covered by four formulas. Each is proved; none is
merely observed.

**#8, #9 · `measurable_* ≡ additive_*`.** Proposition 3 at `k = 2`. Difference
measured at **exactly `0.0`** — bitwise, every `n ∈ {2,4,6,8}`, every
`T ∈ {1..12}`, both weak and strong. This is **a relabel, not a measurement**:
`_measurable_from_additive` applies the identity in one visible place rather than
writing the same expression twice. `[DERIVED]` + `[VERIFIED here]`.

> **It is an accident of the second moment and it fails at `k ≥ 3`.** When a
> third moment arrives these two rows stop being free, and there is exactly one
> annotated line to change.

**#3 · `spectral_gap_strong ≡ spectral_gap_weak`.** **This is now a theorem**
(auditor F26), not a measurement, and **not PM-specific** — it holds for every
family built from `edge_kernel`, every `q`, every `n`, every depth. The two
sectors are **similar**, by an explicit conjugation:

```
m(q) = [[1, -1], [q+1, q-1]],   det m = 2q,   M = m^{(x)n}

(m (x) m) · edge_kernel(q,'same') = edge_kernel(q,'mixed') · (m (x) m)      exact

=>  K_mixed(any layer word) = M · K_same(same word) · M^-1                  exact
```

Symbolic in `q` (exact zero residual, not a tolerance). Our numbers —
`0.5466666666666666 / 0.5839999999999999 / 0.5736099111219534` at `n = 4,6,8`,
sectors differing by `0.0 / 2.2e-16 / 6.2e-15` — are **round-off around a
theorem**, and should not be read as evidence for it.

Two riders that must **not** be inherited with it (auditor F27):

1. **The sector-agreement check is vacuous.** `gap_by_sector`'s two entries can
   never disagree. Keep the field for provenance; never read agreement as
   evidence of anything.
2. **The eigenvalue is free across sectors; the eigenvector is not.**
   `kappa(M) = kappa(m)^n`, and at `q=2` that is `2.618^n`: `4.7e1` (`n=4`),
   `2.2e3` (8), `4.9e6` (16), `2.4e13` (32), **`5.6e26` (`n=64`)**. So the
   **amplitude** is transportable only below roughly `n ~ 16` and must be solved
   in its own sector above that. This is why F-IV cannot simply be lifted from
   F-III.

---

## Assumptions, by label

**Inherited from shared theory** (`theory/convergence_reductions.tex` §3), cited
not restated. **All hold unconditionally for this family** — the easiest row in
the coverage table.

| | statement | note |
|---|---|---|
| **A1** | transposition invariance | automatic: PM layers are i.i.d. across depth |
| **A1″** | PSD vectorization | two independent proofs |
| **A2** | i.i.d. layers | by construction |
| **A3** | local invariance | |
| **A4** | conjugation invariance of the gate set | with A1, licenses "max over two sectors is the supremum" for the four STRONG notions |
| **A5** | inter-layer local invariance | |
| **A6** | reversibility of the depth-`T` word | automatic here; **this is what fails for brickwork at even depth** |
| **A7** | Haar limit is a rank-2 projector | checked by `subdominant_modulus`'s unit-mode count, not assumed |

*A6 holds here for a reason worth stating:* a product of layers is reversible
only when the layer word is a palindrome; PM layers are i.i.d. across depth, so
every word equals its reverse in distribution and the condition is automatic at
every depth. This is the same property that makes A1 true here — **one fact
about this family, not two.**

**Family-specific, not inherited:**

| | statement | which formulas rest on it |
|---|---|---|
| **F1** | the mean map `F(v) = (v^2 + q^2)/(q^2 + 1)` | **everything asymptotic**; the whole of what is family-specific in the dominant-eigenvector approximation |
| **F2** | dominant-label attainment, with its ranges | F-II, F-III, F-IV. **False outside them** |
| **F3** | the fluid closure | F-IV's `kappa`; the largest ablation rung in F-III. **The one modelling step that is not exact** |
| **F4** | *both* lumping conditions — kernel lumpable **and** `pi` constant on classes | the second is what licenses a **relative**-error readout off the lumped chain |
| **F5** | reversibility of the *lumped* chain | licenses the ratio gauge `u -> Lu` |

**A6's weak link is F2.** The upstream derivation's assumption that the max over
labels is attained at `k = 0` is the one item there that is neither definition
nor proof, and it is **false in the large-depth regime**. Any use of the
dominant-label reduction must state its depth window.

**Dominant-label facts, with ranges** — none is unconditional:

| claim | status | verified range |
|---|---|---|
| same-sign worst row is `h=n`, tied with `h=0` | `[VERIFIED here]` | every even `6 ≤ n ≤ 72` |
| — **`n=4` is an exception** | `[VERIFIED here]` | `n=4` |
| mixed worst row is the weight-one Pauli `h=1` | `[VERIFIED]` (upstream) | all `h`, even `n ≤ 28`, `T ≤ 25` |
| `max_h A(h)` attained at `h=0` | **`[FITTED]`** | exhaustive **only to `N=44`** |
| `eps_r` diagonal collapse, **global** | `[VERIFIED here]` | `n ≤ 8`, `T ≤ 24`, to `1.2e-15` |
| — the **rowwise** statement | **`[REFUTED here]`** | fails by `0.19` at `n=4` |
| mixed sector dominates the additive error | `[VERIFIED]` | every `n`, `T` measured |

*The `h=0`/`h=n` tie is one row counted twice*, not two competing optima: the
same-sign edge kernel sends `00` and `11` to the same distribution, so
`R_b = R_bbar` identically at every depth. `[DERIVED]`.

*The diagonal collapse is global, not rowwise.* Cauchy–Schwarz gives
`|u(b,a)| ≤ sqrt(D(a)D(b)) ≤ max_b D(b)`, which controls the **global** maximum
and says nothing about any individual row. **Testing the rowwise version and
finding it false is not evidence against the theorem.**

---

## Traps for anyone evaluating these formulas

**1 · Refining `lam_*` decalibrates the amplitudes.** `lam_*` is not a
free-standing constant here: the upstream implementation's own docstring records
that **the amplitudes are calibrated against the `1/(N-1)` choice**. So adding
the newly measured `a_2/N^2` term — an unambiguous improvement to the eigenvalue
*on its own terms* — **decalibrates `gamma(q)` and `kappa(q)`**, whose fitted
values absorbed the old truncation error. **Refining `lam_*` and refitting the
amplitudes is one change, not two**, and doing half of it will move the depth
residuals in a way that looks like a bug in the port.

**2 · `PATTERN.md` §0.7's self-check is wrong for this family.** It gives
`eps_r = e^D - 1 ≈ D` and `Err = erf(sqrt(D/2)/2)` with "the same
`D(t) = A lam_*^{2t}` in both", and says the slope of `ln eps_r` against `T`
should be `2 ln lam_*`. **On this family it is `ln lam_*`.** Both readouts share
one exponential; they differ through `sqrt(A)` against `A`. The two lines cannot
both hold with one `D`. Run as written on a *correct* curve, that self-check
reports a clean factor of two and directs you to fix a convention that is not
broken.

**3 · A number that looks reasonable is not a checked number.** Dropping an orbit
from the lumped chain moves `eps_r` by `0.69%` and the depth-to-reach by
`0.0000` layers — the readout is essentially **blind** — while four guards fire
loudly. The number is reasonable to four significant figures and the route is
still wrong.

**4 · On a ratio readout, the guard is detailed balance, not normalisation.** An
implementer who drops the class multiplicity `m` and then renormalises `Pi` to
sum to 1 **passes** the standing normalisation check (at `4.4e-16`) while
under-reporting `eps_r` by `27%`, i.e. reaching threshold **2.35 layers early**.
**Under-reporting is the direction that manufactures design certificates**, and
no upper-bound assertion can catch it.

**5 · The gauge is what makes the reach, not the lumping.** In *mass*
coordinates the additive gauge's floor is `eps_mach · Pi_max/Pi_min`: `4.5e-12`
(`n=8`), `2.1e-7` (16), **`1.2e-2` (24)**, `3.9e7` (40). At `n=24` that floor is
*above* the `1e-3` level at which a depth-to-reach is wanted.

---

## What would move the count above four

In rough order of how much each would change the picture:

1. **Derive `kappa`** (F-IV's one fitted constant), via the spectral-projector
   route: the target is `lam_*^T · ||P w_0||` computed by projection onto the
   top **pair**, which is well-conditioned where the individual eigenvectors are
   not. Would turn the operative formula from `[FITTED]` to `[DERIVED]`.
2. **Compute the mixed sector on our own route past `n = 8`.** F-IV is currently
   an entirely inherited asymptotic claim, and it is the notion that sets the
   strong error. This is the largest provenance hole in the table.
3. **A dominant-pair theorem for `relative_strong`** — a shared-theory research
   item, not a family task. Would take the count from four formulas / seven
   notions to five / eight.
4. **Test `anticoncentration == relative_weak` above `n = 8`.** Cheap relative to
   the others, and it would either promote #1 to covered or kill the identity.
5. **Derive `c` in `eps_r = c·sqrt(nD)`** (F-II), and push `n` far enough for
   `dT/d ln n` to actually reach `1.0914`.

---

## Sources

Family: `families/perfect_matching/theory.tex` (§§3, 5, 6, 7 are this repo's own
computation), `working_notes.md` (anchor numbers; **carries a convention banner
that is an unverified appendix, currently with the Theorist**),
`auditor_suggestions.md` F1–F29 (F23, F26, F27 are load-bearing above),
`reference/{all_notions,ladder,phase0,phase1,phase13}.json` (the computed
series). Shared: `theory/{convergence_notions,convergence_reductions,
approximations,numerics}.tex`, `shared/notions.py`. Upstream (**read-only**):
`../graph_t2_simplified/`, incl. `pcg_formula.py` and
`pcg_asymptotics_2026-08-29.md`.

**This document's own rule, inherited from `theory.tex`: if a number does not
name its provenance, that is a defect, not a default.**
