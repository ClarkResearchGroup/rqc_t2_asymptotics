# Cycle graph

**Status:** Phase 0 + 0b passed; Phase 1 exact to `n = 12` (dense) and `n = 20`
(single row); **the same-sign spectrum AND its dominant eigenvector are solved
in closed form**, so the amplitude constant is derived rather than fitted.
**Section C (`additive_weak`/`measurable_weak`) is done** — derived from the
same eigenvector, with no `erf` and no fitted constant — and **section D
(`relative_strong`) has a phase list**, because half A of its reduction is a
theorem for this layer rule. `additive_strong`/`measurable_strong` and
`relative_strong` are **partial**: their shapes are established and both are
missing the same object, the mixed sector's dominant eigenvector.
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
free-fermion rings.** Verified eigenvalue by eigenvalue against the dense route
at `n = 4..12`, `q = 2, 3`, worst deviation `7.1e-15`. Hence

```
lambda_1(n,q) = 1 - 2[1 - 2c cos(pi/n)]/n
```

and, by the sector similarity, the same number in both sectors. **The
eigensolver is retired on this family.** See `theory.tex`.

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

## `relative_strong`, and where it stops

Half A is a theorem for `edge_averaged`: `Phi^T` is PSD at every `T`, so the
global pair max sits on a diagonal and section D's `4^n` max is a `2^n` one.
Asserted in **both sectors** at odd and even depth (`n = 4..10`, `q = 2,3`,
residual `<= 8 eps_mach`), with the `tests/witness.py` COE ensemble as the
negative control that makes the assertion a gate.

The **mixed** sector attains the maximum, by `4.2` to `12.8` nats at every
depth over `n = 6..12`; its argmax is the **single-zero orbit** (tie: `n`
labels, **1** orbit). The rate is free by sector similarity, and

```
T(n,q,eps) = ln(q) (q^2+1)/(q-1)^2 * n^2 * (1 + o(1))     [D]
           = 3.46574 n^2 (q=2),  2.74653 n^2 (q=3)
```

is derived — the undetermined amplitude enters only at `O(ln n)`.
**Do not read `graphs/complete`'s `1.155245 n^2` or the star's `(4/3)ln4` into
this**: same derivation, different gap, different constant.

**What is missing is the amplitude**, and the reason is a theorem rather than a
gap in the code. The Theorist's orbit-mass bound `A_C <= r/(|O| pi_b(b))` is
saturated on `complete` and `star` and **not on cycle**; measured here
independently, `c_1(b*) |O| pi_b(b)` = `0.431, 0.259, 0.160, 0.104` at
`n = 6, 8, 10, 12` — below the bound and decaying, with no constant to
recognise. Supplying it needs the mixed sector's dominant eigenvector, and
`PATTERN.md` 2.5 forbids transporting the same-sign one.

`additive_strong` stops at the same object but **not for `graphs/complete`'s
reason**: cycle's mixed additive curve is a plain `A_mix(n) lambda_1^T` with no
linear-in-`T` factor. The discriminating test — the local rate's approach to
`lambda_1` is geometric at `lambda_2/lambda_1` (`0.9761/0.9884/0.9938` measured
against `0.9695/0.9886/0.9923` at `n = 10/14/16`) and not `1/(T - T_0)` —
**refutes a cancelling cluster here.** There is no `b(n)` or `T_0(n)` to chase.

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
