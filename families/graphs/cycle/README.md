# Cycle graph

**Status:** Phase 0 + 0b passed; Phase 1 exact to `n = 12` (dense) and `n = 20`
(single row). **Both sectors' spectra AND both dominant eigenvectors are now
solved in closed form**, so every amplitude on this family is derived rather
than fitted. **All eight forms are closed.** `additive_weak`/`measurable_weak`
came from the same-sign eigenvector; `additive_strong`, `measurable_strong` and
`relative_strong` were partial for one shared reason — no closed form for the
mixed sector's dominant eigenvector — and that object now exists
(`mixed_eigenvector.py`). One deliverable carries a refusal rather than a
constant, deliberately: see *the elbow* below.
**Aliases elsewhere:** `circle`

## Definition

Interaction graph is a cycle — a closed ring of nearest-neighbour couplings.
One layer draws a **single edge uniformly from the `n` ring edges** and applies
one Haar two-site gate (`LAYER_RULE = edge_averaged`). Same caveat as `path`:
distinguished from periodic brickwork by scheduling, not by the graph.

**One layer is one gate here**, so the circuit-size variable `s` and the layer
count `T` coincide (`PATTERN.md` §0.7). Depths are therefore `Theta(n log n)`,
and the natural reporting variable is **gates per site, `T/n`**.

## The headline result

Every one of the `2^n` same-sign eigenvalues is
`lambda(W) = 1 - sum_{k in W} eps_k` with `|W|` **even** and
`eps_k = [1 + 2c cos(theta_k)]/n`, `c = q/(q^2+1)` — the momenta periodic for
one parity block and antiperiodic for the other. **The cycle is two
free-fermion rings.** Proved at every `n`, `q` (2026-11-02,
`theory_working_notes.tex`, from the wall grading of the Walsh block of
`theory/gap_lower_bound.tex`), and verified eigenvalue by eigenvalue against the
dense route at `n = 4..12`, `q = 2, 3`, worst deviation `7.1e-15`. Hence

```
lambda_1(n,q) = 1 - 2[1 - 2c cos(pi/n)]/n
lambda_1,odd  = 1 - [(1-2c) + (1 - 2c cos(2 pi/n))]/n    (momentum doublet)
```

and, by the sector similarity, the same number in both sectors. **The
eigensolver is retired on this family.** See `theory.tex`.

The odd doublet has exactly zero amplitude on single-zero labels at even `n`
(proved; F105's open question), so the odd row `b = 1...10` decays at
`1 - (2/n)(1 - 2c cos(2 pi/n))`.

## The second headline result: the dominant eigenvector

Read on the domain walls of `S`, the character basis makes one layer a
**hopping of free walls that can annihilate but never be created**. The
dominant mode is a two-wall state, its coefficient depends on the arc length
only, and wall annihilation is a **Dirichlet condition** — so the profile is a
sine and the eigenvalue is its quantisation condition:

```
u_1(a) = sum_{x != y} sin(pi d(x,y)/n) Z_x(a) Z_y(a) + beta      (|a| even)
Z_x(a) = (-1)^{a_0 + ... + a_{x-1}},   d = cyclic distance
beta   = -2 n c sin(pi/n)/(1 - 2c cos(pi/n))  ->  -2 pi q/(q-1)^2
```

No fitted constant; `beta` is derived twice over and the two agree to `1e-15`.
Exact, not asymptotic: `n x` (componentwise eigenvalue-equation deviation) is
`3e-15`–`2e-13` over `n = 5..16`, `q = 2,3,4,5`, and the pointwise deviation
from the exact eigenvector is `<= 1.2e-11` at **every** label, `n <= 12`,
`q = 2,3,4`. Hence `c_1(b) = u_1(b)^2` at every label and

```
A(n)/n^2  ->  a(q) = 4 s^2/pi^2 = 4(q-1)^2/(pi^2 (q+1)^2),   s = (q-1)/(q+1)
```

`0.04503164` at `q=2`, `0.10132118` at `q=3` — against the fitted
`0.04503 +- 0.00005` and `~0.1013`. **`a` is `[D]`, not `[F]`.** Code
`eigenvector.py`, artifact `reference/eigenvector.json`, 7.4 s.

## The third headline result: the additive amplitude, and a constant that is not `graphs/complete`'s

`PATTERN.md` section C's rank-`r` estimate at `r = 1`: `<pi, u_1> = 0` collapses
the `l1` positive part, so

```
eps_a(T) = lambda_1^T * max_b|u_1(b)| * E_pi|u_1|          [D]
         -> (2 s/pi) kappa * n * lambda_1(n,q)^T,   kappa = 0.6743340
```

`eps_a = 2 max_b TVD_b` (the diamond-norm distance), same-sign, even parity
block, label `0^n`. With the closed-form `u_1` and no fit, the first line
reproduces the exact plateau to **`1.000000`** at `q = 2`, `n = 7..14`, and to
`0.99966` or better at `q = 3` — where the miss is the *exact* side's own
plateau spread, not the form's. The second line is asymptotic and its residual
at `n = 14` is `-4.4` layers (`q = 2`) and `-1.3` (`q = 3`); both are quoted,
not absorbed.

**`kappa` is not `sqrt(2/pi)`, and that is the point.** `graphs/complete`'s
`E_pi|u_1| -> sqrt(2/pi)` holds because its `u_1` is asymptotically Gaussian
under `pi`. **Cycle's is not.** `u_1` is a centred quadratic form in the
domain-wall signs, and its limit law is derived:

```
X = (g^2 - 1) - 2 sum_{k>=1} (E_k - 1)/(4k^2 - 1),   g ~ N(0,1), E_k ~ Exp(1)
Var X = pi^2/4 exactly;   kappa = (2/pi) E|X| = 0.6743340,  and X carries no q
```

The variance identity is what pins it: it reproduces `sd(v) = n/s`, the
normalisation `eigenvector.amplitude_closed_form` computes by an independent
`O(n^3)` character sum. `q`-independence is a prediction of the law and is
measured at `q = 2, 3, 5` to `n = 256`.

**Consequence for the `erf` closure.** The closure is exactly the substitution
`E_pi|u_1| -> sqrt(2/pi)`, so on this family it over-reports by `1.1832`, flat
in `n` — **`+0.42 n` layers at `q = 2`**. By `PATTERN.md` 0.3's own test that
is a *structural* defect, not a calibration one, where the same closure on
`graphs/complete` costs `+0.57` layers flat. It is the section 2.8 ablation
here and is not on the derivation path.

## The fourth headline result: the MIXED sector's dominant eigenvector

The object `relative_strong`, `additive_strong` and `measurable_strong` were
all stopped on. It is exact, not asymptotic, and has no fitted constant.

`working_notes.md` recorded the sector similarity `M K_same M^-1 = K_mixed`
(`M = m^{(x)n}`, `m = [[1,-1],[q+1,q-1]]`, residual `5.9e-16`) and then declined
to use it, because `cond(M) = 2.618^n` makes a *numerical* transport worthless.
That objection is about floating point and nothing else. Done **symbolically**
it is one line, because `M` acts on characters as

```
(M chi_S)(b) = 2^n q^{n-|S|} * 1[ {i : b_i = 0} subset S ]
```

and `u_1^same` is supported on **arcs**. Complementing the arc turns the image
into a sum over arcs of *identity* sites:

```
u_1^mix(b) = sum_{m=1}^{n-1} N_m(b) q^m sin(pi m/n) + beta/2       (b != 1^n)
N_m(b) = # of the n cyclic windows of length m on which b is ALL-IDENTITY
beta   = -2 n c sin(pi/n)/(1 - 2c cos(pi/n))   -- the SAME beta as same-sign
```

`b_i = 1` is the identity on site `i`; the all-ones label is the identity
Pauli, is absorbing, and is not in the eigenvector's domain — the live block is
invariant, which is structure and not a caveat. Read on runs instead of
windows the form is **additive over the gaps** of the Pauli support, which is
what makes every functional of it an `O(n)` or `O(n^3)` object with no `2^n`.

Verified: eigenvalue equation componentwise to `1.6e-14` at `n = 4..16`,
`q = 2,3,4,5`; pointwise against the dense solve to `1.2e-14` at `n = 4..11`,
`q = 2,3,4`; and it reproduces `reference/relative_strong.json`'s recorded
**projector** amplitudes — `c_1(b*) = 97.94670176946121`, `707.7497113099114`,
`5607.637843295524`, `48368.470585549105` — to `1e-13`, from a completely
different route. `lambda_1` is **simple** in this sector, so `r = 1` is a cut
*between* eigenspaces (`PATTERN` 16 / `lem:cutbasis`) and not inside one.

Four functionals follow, all derived, none fitted:

```
max_b|u_1^mix| = u_1^mix(b*)  -> pi q^{n+1}(q+1)/((q-1)^3 n)   b* = single-zero
E_pi[u_1^mix]  = 0                                        exactly, every n, q
E_pi[(u_1^mix)^2]             -> n^2/(2 s^2),   s = (q-1)/(q+1)
c_1(b*)                       -> 2 pi^2 q^2/(q-1)^4 * q^{2n}/n^4
```

**The argmax is derived, not swept.** Every coefficient `q^m sin(pi m/n)` is
strictly positive, so `u_1^mix` is maximised by maximising every `N_m` at once,
and a live label with `k` non-identity sites has `N_m <= n - m` with equality
iff `k = 1`. So `b*` is the single-zero orbit at **every** `n` and `q`, ties
`n` labels / **1** orbit — which is what the old swept range had measured.
Code `mixed_eigenvector.py`, artifact `reference/mixed_eigenvector.json`, 18 s.

## `relative_strong` — DONE, and the constant it said there was none of

Half A remains the theorem it was: `LAYER_RULE = edge_averaged`, so `Phi^T` is
PSD at every `T`, the global pair max sits on a diagonal, and section D's `4^n`
max is a `2^n` one — asserted in both sectors at odd and even depth with the
COE ensemble as a firing negative control. The mixed sector attains the max by
`4.2` to `12.8` nats; the argmax is the single-zero orbit; the rate is free by
sector similarity. All of that is unchanged.

**What is new is the amplitude, and it closes the cell.** `PATTERN` 19's ratio,
pointwise numerator over class-wide denominator:

```
eps_r(T) = c_1(b*) lambda_1^T,   c_1(b*) = u_1^mix(b*)^2 / E_pi[(u_1^mix)^2]
T(n,q,eps) = [ln c_1(b*) + ln(1/eps)] / ln(1/lambda_1)              [D]
           = ln(q)(q^2+1)/(q-1)^2 n^2  -  [4 ln n - ln(2 pi^2 q^2/(q-1)^4)]
                                          / ln(1/lambda_1)  +  ...
```

The leading `n^2` coefficient is unchanged (`3.46574` at `q = 2`) because it
never depended on the amplitude. What is new is the `O(ln n)` term, which was
the quoted-not-fitted residual of `+21` to `+61` layers and is now derived.

**The orbit-mass question is answered.** `working_notes.md` recorded
`c_1(b*) |O| pi_b(b)` as `0.4305, 0.2592, 0.1604, 0.1038` at `n = 6..12`,
*"below the bound and decaying, with no constant to recognise."* The constant is

```
c_1(b*) |O| pi_b(b)  ->  2 pi^2 q^2 (q+1)/((q-1)^3 n^3)   =  236.87/n^3 at q=2
```

Measured `x n^3`: `93.0, 132.7, 160.4, 179.4` at `n = 6..12`, rising toward it
like `1 - O(1/n)`. So Theo's bound `A_C <= r/(|O| pi_b(b))` is not saturated
here and now has a **rate** at which it fails: `n^-3`. `complete` and `star`
saturate; cycle misses by a derived power.

**The depth law's residual is the truncation, and it is on the unsafe side.**
At `eps = 1e-3` the derived form **under**-states the depth by `1.1` to `10.0`
layers over `n = 8..14` — under-stating a depth is the direction that certifies
a design that has not been certified, so it is stated in those words. It is not
a defect in `c_1(b*)`, which matches the projector to `1e-13`: `eps = 1e-3` is
reached at or near the handover depth, where the curve still sits above its own
asymptote. Run deeper and it shrinks at every `n` — `-8.05 -> -4.46` layers at
`n = 14, q = 2` going from `eps = 1e-3` to `1e-6`, and `-1.06 -> -0.05` at
`n = 8` going to `1e-9`. That shrinkage is the discriminating test
(`PATTERN` 22) and it is what is asserted, not the size at any one `eps`.

## `additive_strong` / `measurable_strong` — DONE, with one refusal

`measurable_strong = additive_strong` exactly, at `k = 2` only (`prop:meas`),
applied in `shared.notions._measurable_from_additive` and nowhere else; it
fails at `k >= 3` and the row carries that with it.

**Which sector wins is now derived, not observed.** Both closed forms in hand,
and both sectors share `lambda_1`, so the strong max is a comparison of two
amplitudes: `A_mix/A_same` is `4.3` at `n = 6` and `148` at `n = 16` (`q = 2`),
growing like `q^n` over a power of `n`. The mixed sector, at every `n >= 6`.

```
eps_a(T) = A_mix(n,q) lambda_1(n,q)^T,   b* = the single-zero orbit      [D]
A_mix    = u_1^mix(b*) E_pi|u_1^mix| / E_pi[(u_1^mix)^2]
         = [2 pi q/(q^2-1)] q^n E_pi|u_1^mix| / n^3  (1 + O(1/n))
```

`eps_a = 2 max_b TVD_b`, the diamond-norm distance. Against an **independent
dense eigensolve** the closed form is exact — `1e-13` at `n = 6..12`,
`q = 2,3` — and against the exact depth curve it agrees to within the curve's
own plateau spread at every point (deviation/spread runs `0.0` to `1.34`).

**The refusal, and it is the point of the cell.** `E_pi|u_1^mix|` does not
converge. `Var(u_1^mix)` is `Theta(n^2)` but is carried entirely by arcs of
length `Theta(n)`, i.e. by configurations of probability `q^-n`; the *bulk*
fluctuation comes from identity-runs of length `O(log n)` and vanishes. So

```
A_mix n^3/q^n :   16.6  19.6  21.8  23.1  23.6  23.9     n = 6..16
                  21.9  19.3  16.0  13.3  10.7           n = 32..512
```

The whole reach of the exact route is **inside the elbow**, and the peak is at
`n = 16`. A three-parameter fit on `n <= 16` would have produced
`A_mix ~ 23.7 q^n/n^3` and it would have been wrong by a factor 2.2 by `n=512`
and unboundedly after. The `n^{7/2}(ln n)^{3/2}` law the bulk-fluctuation
argument predicts drifts by only `1.33x` over the same range but is also not
promoted. **`3 < p <= 3.5` with a logarithm; the deliverable is the
three-factor product, which is exact.** `PATTERN` 11 is the bullet, and it only
bites because a closed form can be evaluated outside the exact route's reach.

**The `erf`/CLT closure is a divergence here, not a defect.** The closure is
the substitution `E_pi|u_1| -> sqrt(2/pi) sd`. In the same-sign sector this
family already refused it at a cost of `1.1832` flat (`+0.42 n` layers). In the
mixed sector `E_pi|u_1|/sd` is `0.368, 0.182, 0.079, 0.049, 0.037` at
`n = 8, 16, 32, 48, 60` (`q = 2`) against the Gaussian `0.79788`, so the closure
**over-reports `eps_a` by `x2.2, x4.4, x10.1, x16.4, x21.6` and without bound.**
The mechanism is that the limit law has **tail index 2** — a mixing field is not
enough for `sec:l1l2ratio`'s CLT if the summands have no second moment.
Direction: over-reporting `eps_a` over-states the depth, the *conservative*
side, which is the opposite of `sec:l1l2ratio`'s warning — so direction is
recorded per family **and per sector** and never carried.

## `PATTERN` 19 on the ring — the case `rem:labelsumscope` flagged unchecked

Measured, hypothesis by hypothesis, `n = 8,10,12`, `q = 2,3`:

| 19's hypothesis | on the ring |
|---|---|
| class coordinate a bijection onto a product set | **yes**, trivially: labels *are* `{0,1}^n` |
| `pi` a Markov field in it | **yes, and stronger** — a product measure (site identity w.p. `1/q^2`) conditioned off one point; residual `0.0` to `4.6e-16` |
| `f` affine | **no.** Best `pi`-weighted affine fit explains `25.9%, 16.0%, 10.4%` of `Var_pi f` at `n = 8,10,12`, `q=2` — *falling* with `n`, so affineness is asymptotically empty, not merely inexact |
| `E_pi[f] = 0` fixes the offset (`lem:zeromean`) | **yes, exactly**, residual `<= 3e-16`, and it is what forces `beta` |
| `max_b|f|` an `O(n)` object | **yes, and exact** |
| the class-wide denominator `E_pi[f^2]` | **yes**, `O(n^3)` and exact |
| `E_pi|f|` an `O(n)` object | **no**, and it has no limit |
| the argmax | **exact, not degraded to an upper bound** |

So `rem:labelsumscope` is right that `(H1)` fails and right that the moments
survive, and **wrong that the argmax degrades to an upper bound** — here it
stays exact, because positivity of the coefficients forces the maximiser
combinatorially. The reason the machinery survives at all is that what replaces
affineness is **additivity over the gaps** — a renewal decomposition rather
than a sum of site terms. The right generalisation of bullet 19 on a ring is
*"`f` additive over the gaps of the class coordinate"*, and under it the
machinery delivers **2 of its 3 objects**: `max_b|f|` yes, the denominator yes,
`E_pi|f|` no.

## Files

- `theory.tex` — the asymptotic formulas: the `q=2` large-`n` summary table and
  the same rows written out at arbitrary `q`.
- `theory_working_notes.tex` — the previous `theory.tex`, kept in full: the
  derivations, structural facts, assumptions, open questions and refuted list
  that the two sections above are drawn from.
- `ensemble.py` — what one layer is, and what it is not.
- `phase0.py` — Phase 0 and 0b: the gate against the independent construction,
  and three deliberate corruptions with their margins.
- `spectrum.py` — the closed-form spectrum, gated against the dense `2^n`
  route, with its own teeth.
- `curve.py` — Phase 1.1/1.2/2.1: the exact depth curve over all `2^n` labels,
  the argmax table with tie counts, floor-and-plateau.
- `amplitude.py` — 2.5/2.7: the momentum selection rule, and `A(n)` by
  single-row propagation with closed-form contamination rates.
- `eigenvector.py` — 2.5b: the dominant eigenvector in closed form, checked
  componentwise and pointwise at four `q`, and `A(n)` by evaluation in `O(n^3)`
  with no `2^n`.
- `additive.py` — **`PATTERN.md` section C**: the additive argmax as its own
  claim with tie counts in two named units and each readout's own validity
  depth; floor-and-plateau on `eps_a`; the amplitude derived from `u_1` in
  levels with the `erf` closure ablated; the limit law of `u_1` under `pi` and
  `kappa`; the mixed sector, its shape, and the named place it stops.
- `relative_strong.py` — **`PATTERN.md` section D**: half A with teeth, which
  sector, which diagonal, the amplitude by two independent routes, the
  orbit-mass bound, the depth law, and the reach.
- `reference/*.json` — the artifacts each of the above writes. The JSON is the
  result; the printout is a view.
- `optimizations.md` — what the code does cleverly, and why.
- `working_notes.md` — the long append-only record.
- `auditor_suggestions.md` — correctness and speed findings.

## Reproducing

    /opt/miniconda3/envs/rqc-t2/bin/python families/graphs/cycle/phase0.py
    /opt/miniconda3/envs/rqc-t2/bin/python families/graphs/cycle/spectrum.py
    /opt/miniconda3/envs/rqc-t2/bin/python families/graphs/cycle/curve.py
    /opt/miniconda3/envs/rqc-t2/bin/python families/graphs/cycle/amplitude.py
    /opt/miniconda3/envs/rqc-t2/bin/python families/graphs/cycle/eigenvector.py
    /opt/miniconda3/envs/rqc-t2/bin/python families/graphs/cycle/additive.py
    /opt/miniconda3/envs/rqc-t2/bin/python families/graphs/cycle/relative_strong.py

Longest is `additive.py` at 90 s; `relative_strong.py` is 39 s and the rest are
seconds. Every one prints a cost prediction before it runs anything, and every
one is under the 120 s cap on its own.

## Three things to know before extending this

**There is no per-row symmetry reduction.** `Stab(b)` is trivial for generic `b`
on a ring, so states per row stay `2^n` — measured orbit count at `n = 6` is
64 of 64. The only saving is in the *number* of distinct rows. `complete` and
`star` do reduce; this family does not.

**Rank 1 is sufficient here and asymptotically vacuous, and both halves have to
be quoted.** `g_out(1) ~ 8 pi^2 c/n^3` decays, so there is no legal rank by
`PATTERN.md` §0.3's spectral test — yet the exact curve is a single exponential
to `8e-4` at `n = 10`, because a momentum selection rule makes `c_2` at the
dominant label **exactly zero** — and the eigenvector form now says *why*, and
adds a second rule: only odd `j` in the sine ladder is visible at `0^n`, so the
first contaminant is `j = 3` and `g_eff = 2 g_out(1)` exactly. The plateau spread grows with `n`
(`1.00003` at `n=6` to `1.011` at `n=18`) and the handover depth is `Theta(n^4)`
against a depth-to-reach of `Theta(n log n)`, crossing over near `n = 12`.

**The stabiliser filter is a same-sign fact and does not cross the sector
line.** In the mixed sector the argmax is the single-zero orbit, whose
stabiliser in `D_n` is one reflection, and nothing annihilates the contaminating
modes. So there the top really behaves like the continuum it is: `D(1) ~ 1.8/n`,
and the rank-1 plateau spread — which **is** the accuracy of any amplitude read
off it — runs `6.4e-9` at `n = 6, q = 2` to `2.4e-1` at `n = 16, q = 3`, past
which there is no plateau inside float64's reach at all. Anything read there is
recorded `NOT DETERMINED`, not given a number. **Any claim carried across from
the same-sign sector on this family needs the label's stabiliser rechecked
first.**

## Notes

Upstream calls this family `circle`; the alias is translated on import by
`shared.registry.translate` and never appears in code or filenames here.
