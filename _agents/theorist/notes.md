# Theorist working notes

Two-tier discipline: conclusions go in the `.tex`. This file holds (a) things
that are family-specific and whose family folder I was not permitted to edit,
and (b) hand-offs. Dead ends go in `log.md`, not here.

---

## T24 (2026-08-31). `graphs/complete` mixed sector: the half-mass fact

**Shared half is written up** in `theory/convergence_reductions.tex`
§`sec:orbitamplitude` (`lem:orbitamp`, `cor:orbitupper`, `prop:orbitsymmetric`,
`lem:orbitescape`, `prop:orbitdeficit`) and `theory/approximations.tex`
`rem:sgin`. **Everything below is family-specific and belongs in
`families/graphs/complete/theory.tex`, which I was told not to edit.** Hand it
to whoever owns that cell.

### The object

Mixed sector, support patterns `x` in `2^[n] \ {0}` (`x_i = 1` iff site `i`
carries a non-identity Pauli), `pi(x) = (q^2-1)^{|x|}/(q^{2n}-1)`. **NB the code
in `chains.py` uses the complementary convention** — its `w = k+l` counts
IDENTITY sites, so its `h = n-1` row is `|x| = 1` here.

**The top cluster is `S_n`-invariant.** Measured on the full `2^n-1` chain,
`n <= 12`, `q = 2,3`: the top two non-unit eigenvalues have multiplicity
`(1, 1)` and the next has multiplicity `n-1`. So the whole cluster lives in the
`n`-state **weight chain**, which is a **birth–death chain** on `s = 1..n`:

    b_s = s(n-s) w0 / E,   d_s = s(s-1) w1 / E,   E = n(n-1)/2,
    w0 = (q^2-1)/(q^2+1),  w1 = 1/(q^2+1),        d_1 = 0.

`pi(s) ∝ C(n,s)(q^2-1)^s`; detailed balance checks by hand.

### The exactly solvable point, which is where everything comes from

Put `alpha = w1/w0 = 1/(q^2-1)` (so `alpha -> 0` as `q -> infinity`). At
`alpha = 0` there are no death moves and the generator is **upper bidiagonal**,
so its spectrum is its diagonal:

    nu_s = gamma s(n-s),  s = 1..n,   gamma = 2 w0 / (n(n-1)).

Verified to `1.1e-16` at `n = 8,16,33`. Three consequences, all exact:

1. `delta_{s=1}` — the normalised **weight-one shell indicator** — is an
   **exact eigenvector**, eigenvalue `nu_1 = b_1 = 2w0/n`. Residual `1.4e-17`.
   So at `q = infinity` the shell carries **exactly** one full unit of mass and
   `A_mix = 1/(n pi_b(b))` is **exact at every `n`**, not asymptotic.
2. **The `r = 2` cluster is `s <-> n-s`**: `nu_s = nu_{n-s}`, so `s=1` (the
   localised shell mode) and `s = n-1` (a bulk mode, mass at `s ≈ n(1-q^-2)`)
   are **exactly degenerate**. The whole slow tower is doubled, `nu_j -> j·2w0/n`
   with `j = 1,2,3,...` each twice — measured `1.1984, 2.3890, 3.5716, 4.7462`
   (times `1/n`) at `n=512, q=2`, i.e. ratios `1, 1.993, 2.980, 3.960`.
   **RETRACTED WITHIN THE HOUR, and it is worth keeping the retraction visible.**
   The first version of this bullet said: *"this is a rank/arithmetic
   coincidence, not a symmetry — the quadratic `s(n-s)` being symmetric on a
   triangular matrix; there is no involution behind it,"* and treated the
   README's parity-block attribution as an unchecked competing claim. **That is
   wrong, and it contradicts a proposition in the document I maintain.**
   `theory/convergence_reductions.tex` `prop:mixedparity` proves
   `spec(K_mixed) = spec(K_same_even) ⊎ spec(K_same_odd)` exactly, with the
   corollary — already written there — that **a near-degeneracy in the mixed
   sector is never a mixed-sector fact**. Checked here on complete's weight
   chains: the mixed top pair equals `{lambda_2(even block), lambda_2(odd
   block)}` **to 3.3e-16 at `n = 8,12,16,24,32`, `q = 2,3`**. So the README's
   attribution is right, the `alpha=0` bidiagonal computation is a *second route
   to the same pairing in the mixed coordinate*, and `g_in` should be diagnosed
   in the two parity blocks, not here.

   Found only because `iggy-cycle-forms` wrote in and made me re-read
   `prop:sectorsim`. **The failure mode was mine and is the one this role exists
   to catch**: I had a correct local computation and reached for "coincidence"
   instead of checking whether my own file already had the mechanism.

   *One thing I asserted and am now withdrawing rather than fixing:* I have
   **not** matched up the two `alpha -> 0` limits (mixed `w1/w0 -> 0` against
   same-sign `p -> 1`), and a quick look suggests they do not correspond in the
   naive way. The finite-`q` measurement above is what carries the claim; do not
   assert the limits line up.
3. `nu_next/nu_1 = 2(n-2)/(n-1) -> 2`, which is the separation
   `prop:orbitdeficit` needs.

`g_in = Theta(q^-n)` is the `alpha`-perturbation lifting (2). Measured by
80-digit Sturm bisection: `g_in q^n` climbs `10.5 -> 225.6` over `n = 8..48` at
`q = 2`, i.e. a prefactor near `n^1.2`. Exponential base confirmed, prefactor is
**not** `O(1)`.

### kappa_q = 2/(q^2-1) is DERIVED, not fitted

Two independent routes, both giving the same answer, both first order in
`alpha`:

**(i) Perturbation theory.** `V u(s) = alpha s(s-1)(u(s-1)-u(s))`, so
`V delta_1 = 2 alpha delta_2`. The left eigenvector of the `alpha=0` bidiagonal
at `Lambda = -(n-1)` has `l_2/l_1 = (n-1)/(n-3)`, so

    eps_n := 1 - nu_1/b_1 = 2 alpha/(n-3) + O(alpha^2) = kappa_q/(n-3).

Measured `n·eps_n` against `2 alpha n/(n-3)`: q=2 `0.7568` vs `0.7356` (n=32),
`0.671485` vs `0.670633` (n=512); q=3 `0.278672` vs `0.275862` (n=32),
`0.251598` vs `0.251470` (n=512). Same agreement at `q = 4, 5`.

**(ii) Self-consistency, which says what the constant *is*.** The shell
indicator's Dirichlet form is `b_1` **exactly** (only one edge leaves `s=1`), so
`sum_j c_j^2 nu_j = b_1` is an exact sum rule. The escaped mass sits at the
`j=2` level (measured `esc_level/b_1 -> 2.0000`), giving `eps_n = m + O(m^2)`;
and the deficit is entirely the `s=2` leak (measured `leak@2/m -> 1.0000`),
giving `m = rho eps_n^2` with `rho = pi(2)/pi(1) = (n-1)(q^2-1)/2`. Solving,
`m = 1/rho`:

    **kappa_q = n · pi(shell_1)/pi(shell_2) -> 2/(q^2-1).**

i.e. **the constant is a ratio of the two lowest Pauli-weight shells' Haar
masses and contains nothing dynamical at all.**

Measured `n·m` against `2/(q^2-1)` at `n = 8192`: q=2 `0.667210` vs `0.666667`;
q=3 `0.250172` vs `0.250000`; q=4 `0.133420` vs `0.133333`; q=5 `0.083386` vs
`0.083333`. Convergence is `1 + O(1/n)`.

**Status: `[D]` at first order in `alpha`, `[V]` at `q = 2,3,4,5`,
`n = 12..8192`. Not a proof** — the two structural inputs in route (ii) (escaped
mass at level `2`, leak confined to `s=2`) are measured to converge, not proved,
and route (i)'s `O(alpha^2)` is uncontrolled and `alpha = 1/3` at `q = 2`. But
it is no longer a recognised decimal.

**The `n`-dependence is not settled beyond leading order.** `kappa_q/n`,
`kappa_q/(n-1)` and `kappa_q/(n-3)` differ at `O(1/n^2)` and the data prefers
`(n-3)` weakly. Quote `kappa_q/n` with an acknowledged `O(1/n^2)`.

### What this does to the row

`A_mix(n) = [1/(n pi_b(b))](1 - kappa_q/n)` is now: leading term **derived**
(orbit-amplitude identity + the `alpha = 0` exact eigenvector), first correction
**derived** (above), remainder `O(1/n^2)` **not** characterised. The `[F]` tag
on `kappa_q` can go to `[D]`. **The half-mass fact is not a finite-`n`
artefact**: it is exact at `q = infinity` and approached at rate
`2/((q^2-1) n)`, so the constant-free claim strengthens with `n` and with `q`.

### Not the same fact as "opposite coefficients at the argmax"

They share a cause — the `r=2` cluster — but they are different statements and
one of them is basis-dependent.

* The half-mass fact is about the **projector** (`sum_i u_i(b)^2`), basis-free,
  `kappa_C = 1`, no cancellation. That is why `relative_strong` has a clean
  constant amplitude.
* "The two members carry nearly opposite coefficients at the argmax" is a
  statement about **individual members**, and past `n ~ 48` at `q = 2` the pair
  is degenerate to float64, so the solver's basis inside the eigenspace is
  arbitrary — `relative_strong.py`'s own docstring says exactly this about the
  amplitude and the same caution applies here. Only the *fitted linear-in-`T`
  shape* is basis-free evidence.
* **A discriminating test, offered and not run.** If the linear-in-`T` shape is
  the cluster-splitting cancellation (`c_1 lam_1^T + c_2 lam_2^T` with
  `c_1 ≈ -c_2`), then necessarily `b(n) = Theta(g_in) = Theta(q^-n)` and
  `T_0 ≈ 0`. If `b(n)` is not exponentially small, that mechanism is **refuted**
  and the shape comes from somewhere else. One measurement decides it.
* A structural asymmetry that probably explains why the two notions behave
  differently: the localised member's `l^1` mass is
  `E_pi|u| = sqrt(pi(shell)) = q^{-Theta(n)}`, while the bulk member's is
  `O(1)`. **An `l^1` readout sees the bulk member; an `L^2` diagonal at a
  low-`pi` label sees the localised one.** Same cluster, two notions, two
  different members. Untested prediction.

### Explicitly out of scope, and why

`b(n)`, `T_0(n)` — the additive-strong constants. Proving the half-mass fact
does **not** unblock them; that cell needs the mixed eigenvector and §2.5
forbids transporting the same-sign one (`cond = 2.618^n`). It is correctly
stopped.

### Reproduction

Scratch scripts (not in the repo): a from-scratch full `2^n-1` mixed chain for
an arbitrary edge list, the `n`-state birth–death weight chain, and an 80-digit
Sturm bisection. Rebuilding them is ~40 lines; the chain is fully specified at
the top of this entry, and it was built deliberately without importing
`families/graphs/complete/chains.py` so that the agreement between the two is
evidence rather than a guard.


---

## T24b (2026-08-31). The `M_n` transport prohibition, narrowed

Raised by `iggy-cycle-forms`, who was right on both halves: `PATTERN.md` §2.5
reads as unconditional and its stated ground (`cond = 2.618^n`) is a
*conditioning* argument, which cannot support an unconditional prohibition.

Written up in `theory/convergence_reductions.tex` `rem:transportscope`, with
`theory/numerics.tex` §2.6 narrowed in place and a propagation list. The three
points, shortest first:

1. `kappa(M_n)` vanishes in exact arithmetic. **A symbolic transport of an
   EXACT closed form is licensed outright**, no crossover needed.
2. The operative condition is on the **input**, not the arithmetic. A
   *leading-order asymptotic* closed form (remainder `O(1/n)`, or a truncated
   mode's `O(q^-n)`) **is not an exact input and is not exempt for being
   written in symbols**. Its remainder is a truncation error, survives exact
   arithmetic, and gets amplified. *Symbolic* is not the licensing property;
   *exact* is.
3. For a **scalar** readout the amplification is closed-form and is **not**
   `kappa(m)^n`:
   `A(b) = 2^{z/2} (2q^2+2)^{(n-z)/2} ||u^same|| / |u^mix(b)|`,
   `z` = zeros in `b`, from `m^T e_0 = (1,-1)`, `m^T e_1 = (q+1,q-1)`.
   Measured on cycle's single-zero label: `A = 4.71, 7.03, 10.69` at
   `n = 6,8,10`, `q = 2`, against `kappa(m)^n = 322, 2207, 15130`. **Three
   orders out at `n=10` and separating** (`~1.23^n` against `2.618^n`).

So cycle's symbolic transport route is live. What it still needs is the
*exactness* of cycle's closed-form same-sign `u_1` — if that form is exact, the
route is clean; if it is asymptotic, carry `A(b) x remainder` as a truncation
error and it may still be fine, since `A(b)` is small.

Scope: the bound is a theorem, the table is one readout on one family at
`n <= 10`, and `1.23^n` is fitted to three points.

---

## T25 (2026-09-01). The orbit-cut remark: a violation whose size is not a number

**Written up in** `theory/convergence_reductions.tex` (`lem:cutbasis`,
`rem:orbitcutinside` rewritten, `rem:gapnotsufficient` new, `rem:orbitreach`
caption corrected, `rem:orbitmulttest` given a safety note) and
`theory/numerics.tex` §`sec:degentol`. **Generator: `tests/orbit_cut.py`,
assertions `tests/test_orbit_cut.py`** — 25 tests, 4 of them `slow`, 5.3 s in
the default suite. Suite 458 -> 500 passed (other agents added tests in the
same window), 10 -> 14 skipped.

### The one thing to carry forward

`lem:cutbasis`. Cut inside a degenerate multiplet `M` (dimension `d`, keeping
`s < d` of its modes on top of a legal cut worth `c`):

* **trace** `tr(1_O Pi_C 1_O) = c + (s/d) t_M` when `M` is `G`-irreducible and
  `O` is a `G`-orbit — Schur makes `Pi_M 1_O Pi_M` scalar, so every orthonormal
  basis vector of `M` carries the same orbit mass. Basis-free, linear in `s`.
* **point** `|O| pi(b) A_C(b)` covers **all** of `[c, c + t_M]`, endpoints
  attained, for every `s` in `1..d-1`, because `Pi_M e_b` spans one line.

So the point side carries no information about the cut, only about LAPACK, and
**the trace's value is interior to the point's range** — there is always a basis
at which the broken identity holds exactly at `b`. Verified: cycle's doublet has
exactly two angles (out of the complete one-parameter family) where the residual
is `5.6e-17`.

Practical consequence for anyone writing a cut guard: **fire on the gap and on
the orbit spread; the one-label identity residual is silenceable.** Measured
over the complete basis family of cycle's doublet, `n=10`, `q=2`: spread stays
in `[0.8095, 0.8507]`, residual crosses zero twice. This refines the auditor's
"the guard could not be silenced" — true of the guard, false of its middle
clause.

### Family-specific residue I could not file (families/ is not mine to edit)

1. **`families/graphs/cycle/relative_strong.py`**, `cut_diagnostics` /
   `assert_cut_closed`. The docstring calls `orbit_spread` and
   `identity_residual` "two consequences ... not redundant". They are not
   equally strong: `identity_residual` is a one-label read and a basis choice
   can zero it (`lem:cutbasis`(2)); `orbit_spread` cannot be zeroed while `M` is
   irreducible. Suggest the docstring say so, and that the residual never be
   used **alone**. Nothing about the code needs to change — it already fires on
   all three.
2. **`families/graphs/star`** uses `np.linalg.eig` in `amplitude.py`,
   `eigenvector.py`, `additive.py`. Its degeneracy noise floor is therefore an
   order worse than an `eigh` route's and **grows with `n`** (`2.0e-15` at
   `n=6` to `3.05e-14` at `n=12`). Any tolerance inherited from a family that
   uses `eigh` has lost a decade. Also: star's mixed third level is
   **`(n-2)`-fold**, so any rank in `3..n-1` is an illegal cut there.
3. **`rem:orbitreach`'s `path` row** is a trace and cannot be read as an
   amplitude: the path's weight-one shell is `ceil(n/2)` reflection orbits. If a
   path amplitude is ever wanted, take `O` to be one reflection pair `{i, n-1-i}`.

### What I did not do

* Did not scan the star's 8-fold basis family (7-dimensional); the "spread is
  bounded below" measurement is complete **only for the cycle's doublet**, where
  the one-parameter rotation exhausts every rank-1 cut. Do not quote a star
  lower bound.
* Did not re-measure C23's `complete`/`perfect_matching` `q^-n` splittings
  (`6.6e-9` at complete `n=16,q=5`; `2.5e-10` at PM `n=48`); they are cited as
  the auditor's in `sec:degentol` and marked as such.
* `prop:orbitsymmetric`, `lem:orbitescape`, `prop:orbitdeficit` were re-read and
  are untouched: all three are projector or Dirichlet-form statements, so none
  of them reads a single label out of a multiplet.

### T25b, same session: where else the distinction bites

Swept `theory/` for statements that read a per-label or per-member quantity out
of a cluster. Two hits, both handled, and nothing else:

* `approximations.tex` `rem:exactdegen` bullet 2 was already right ("only
  `P_r`-measurable quantities are well posed") and is now cross-referenced —
  `lem:cutbasis`(1) **sharpens** it, since a partial trace over an incomplete
  set of modes is not `P_r`-measurable and is well posed anyway.
* `approximations.tex` `rem:sgin`'s `kappa_C` — new clause (3). See the commit;
  the short version is that `kappa_C` is basis-free only where the members are
  resolved, `eq:master`'s non-negative `c_i` is a projector norm and is always
  safe, and the dangerous regime is the numerically-unresolved middle.

`prop:orbitsymmetric`, `lem:orbitescape`, `prop:orbitdeficit`,
`rem:orbitmulttest` are all projector or Dirichlet-form statements and need
nothing. `epsilon_scaling.tex` reads amplitudes, not eigenvector components.

---

## 2026-09-01 — the r=2 splitting step (PATTERN.md §2.5b), and what licenses it

**Landed in the `r > 1` branch:** the missing move (splitting from the canonical
basis, and the `l1` amplitude that follows) and a third failure shape (a fitted
constant that is a property of the `n` grid). Both verified before writing; the
verification changed one thing materially.

**The unconditional core, which is the piece worth remembering.** For any
orthonormal basis `{v_1, v_2}` of a rank-2 cluster's plane, with `d_i` the
diagonals and `V` the off-diagonal of `K` in that basis,

    (lam_1 - lam_2)^2 = (d_1 - d_2)^2 + 4 V^2      identically.

Nothing else is needed: it is the 2x2 compression, whose eigenvalues are the
cluster's. Every "splitting = twice the off-diagonal" claim is this identity plus
`d_1 = d_2`, and `d_1 = d_2` is a property of the **basis**, never of the family.
Three canonical bases now seen on this grid, all three realised:

| basis | `V` | `d_1 - d_2` | splitting |
|---|---|---|---|
| symmetry split (`graphs/path` mixed, reflection parity) | `0` exactly | `0` exactly | `0` — exact doublet, 15 digits |
| localized/smooth (`graphs/complete` mixed) | `Theta(q^-n)` | `O(n V^2)` | `2|V|` |
| two smooth profiles | no canonical basis; projector-only | — | not posed |

**What I had to correct in the report I was handed.** The implementer's reason —
"equal diagonals, and that IS the degeneracy identity `theta_1 = 2 w0`" — gives
the right formula for a reason that does not hold at the precision needed.
`theta_1 = 2 w0` is an identity between two *limits*; between the two finite-`n`
rates it equates it is only leading-order, `O(1/n^2)`. Measured, `q = 2`,
Dirichlet eigenvalue against the **bare** indicator's diagonal `1 - dn[n-1]`:

| n | bare `d_1-d_2` | dressed `d_1-d_2` | `V` |
|---|---|---|---|
| 16 | 4.20e-3 | 9.84e-6 | 3.74e-4 |
| 24 | 1.66e-3 | 1.01e-9 | 2.76e-6 |
| 32 | 8.87e-4 | 4.91e-14 | 1.58e-8 |
| 48 | 3.77e-4 | eps_mach | 3.94e-13 |

Four decades wrong at `n = 32`, eleven at `n = 48`. The condition holds only for
the **dressed** pair (normalised `P e_{n-1}` and its in-plane complement), where
the mismatch is `O(n V^2)` — second order in the coupling, not any order in
`1/n`. Verified by the exact Feshbach/secular route as well: with
`lam - t = s^2 G(lam)` and the `j = 1` pole split off, the residual
`mu - t - s^2 G_reg(mu)` runs `1.1e-5, 1.1e-9, 5.1e-14` at `n = 16, 24, 32`,
i.e. `O(n V^2)`, so the two wells are degenerate **to all polynomial orders in
`1/n`** and not merely to leading order. I could not prove that; it is measured.
**Recorded as unproven** — it is the one load-bearing step here with no proof.

Equivalent and cheaper: `d_1 - d_2 = (lam_1-lam_2) cos 2theta` and
`2V = (lam_1-lam_2) sin 2theta`, so "equal diagonals" *is* "the localized
direction is a balanced 50/50 mixture of the two exact modes" — the tunnelling
doublet, testable on the mass the modes put on the localized support rather than
by comparing two rates. `cos 2theta = -0.014` at `n = 16`, `q = 2`.

**The `l1` payoff, re-derived independently and confirmed.** With the localized
member on the argmax label, `w_T = [(lam_1^T - lam_2^T) u + (lam_1^T + lam_2^T)
t] / (2 sqrt(pi_sh))`; the `l1` functional gives `lam_1^T` times a constant plus
`lam_1^T T (lam_1-lam_2) E_pi|u| / (2 lam_1 sqrt(pi_sh))`, and
`(lam_1-lam_2)/(2 sqrt(pi_sh)) = (K u)(x*)` kills the `sqrt(pi_sh)` exactly. So
`b(n) = (K u)(x*) E_pi|u| / lam_1`, nothing exponential. `c_q` re-derived from
scratch (binomial `pi` with `p = q^-2`, `E|u| -> sqrt(2/pi)`): agrees with
`2 (q^2-1)^{5/2} sqrt(2/pi)/(q^2(q^2+1))`.

**The grid artefact, mechanism attributed.** The modulation is *entirely* in the
`l1` factor: `E_pi|u_bulk|` alone modulates `5.0%` at `q = 4` while the
rate-times-boundary-value factor is smooth to `1e-5`. Amplitude is `Theta(1/n)`
(`n x` peak-to-trough flat at 2.86, 2.61, 2.45 at `n ~ 56, 88, 152`) — **the same
order as the `d/n` term being fitted**, which is why it corrupts the constant
instead of averaging out. Phase extremes for the integral itself: min at
`frac = 0`, max near `1/2`. The fitted `b`'s measured min sits near `frac = 7/8`
instead, and that band is exactly where the `a + bT` fit's own residual jumps
`1e-11 -> 1e-3`; do not read `b`'s phase extremes as the mechanism's.

**Owed to `theory/`, not written (not editable this pass):** the identity and the
three-way basis taxonomy are family-independent and belong beside
`approximations.tex`'s `rem:exactdegen` / `lem:cutbasis`, with the localized/
smooth case's `d_1 = d_2` recorded there as **measured, not proved**.

### The theory pass that followed (same day)

Written on the Manager's instruction. Three landings, and one thing I found on
the way that was not in the assignment.

- **`convergence_reductions.tex`, new `sec:planesplit`** (beside `lem:cutbasis`,
  which answers the neighbouring question about cutting *inside* a multiplet):
  `lem:planesplit` — the identity, **[DERIVED]**, citing **A6** and nothing else;
  `cor:balancedsplit` — the three clauses, with (3) the operative one, stating
  the hypothesis as a bound on the **ratio** `(d_1-d_2)/W` rather than on
  `d_1-d_2`; `rem:baredressed` — the hazard, both directions, with the three
  same-day instances; `rem:balancedunproved` — the `O(nW^2)` kept as measured,
  with an explicit sentence that nothing instructed depends on it;
  `rem:splittingpastwall` — what the lemma buys and for which readouts only.
- **`approximations.tex`, new `rem:planetaxonomy`** beside `rem:exactdegen`: the
  three arms, how to decide which arm you are in from objects you already have,
  and the explicit instruction not to decide it from the individual
  eigenvectors.
- **`theory/README.md`**: both table rows extended; and two cells' literal `|`
  inside code spans (`|O|`, `sum|c_i|`) escaped — pre-existing, same defect class
  as commit *Two literal pipes broke the theory README table row*, and it was
  breaking the rendering of the two rows I was extending.

**The thing that was not in the assignment, and it is a narrowing of an existing
shared claim.** `rem:exactdegen`'s second bullet says the individual eigenvectors
of an exactly degenerate eigenspace are undefined and only `P_r`-measurable
quantities are well posed. **That needs the eigenspace to be isotypic.** Where it
splits into *distinct* characters the isotypic decomposition is canonical and the
members are well posed; the residual freedom is a rotation *within* each
component. Measured on `graphs/path`'s exactly degenerate top mixed plane: the
reflection restricted to the plane has eigenvalues `{+1,-1}`, trace `<= 1.7e-15`
at `n = 6, 8`, `q = 2, 3`. Computed from the dense sector kernel and the
label-reversal permutation, deliberately **not** through `mixed_form.py`, because
that family's closed-form exactness claim is under audit — nothing in the remark
rests on it. This matters practically: the `l1` notions need that plane's members
separately, and `rem:exactdegen` as written forbade it.

**Still owed:** a checked-in generator for `sec:planesplit`'s numbers. They are
tagged `[VERIFIED here]` with the route named and the absence of a generator
stated in the text, which is the honest state but not the standard the
`sec:orbitamplitude` numbers now meet (`tests/orbit_cut.py`). Suite 510/14
after the pass.

---

## T27 (2026-09-01). `families/perfect_matching/theory_revised.tex` §3 written

**Where the work landed.** All six §3 subsections of
`families/perfect_matching/theory_revised.tex` (commit `44766b5`). §§1, 2, 4
untouched — the diff is pure insertion. The one family-independent piece went
up to `theory/approximations.tex` §`sec:resonantinvert` (`lem:resonantdepth`,
`prop:resonantfloor`), commit `2258c08`, with a pointer down to the family doc
rather than a copy.

**The reproduction recipe, because the evidence rests on it.** Everything in
§3.1–§3.4 is measured on a from-scratch same-sign shell chain built for that
section, importing nothing from `lumped.py`/`ladder.py`, so its agreement with
`theory.tex`'s recorded `lambda_1` column is *evidence* and not a guard. It is
~50 lines and fully specified by the following, which is all it uses:

* state `h = |a|`, `a_i = 1` meaning site `i` carries the **antisymmetric** part
  of the two-copy space; `Pi(a) ∝ ((q+1)/2)^(n-h) ((q-1)/2)^h`, a product
  measure, density `u* = (q-1)/(2q)`;
* one layer draws a uniform perfect matching and, **for each matched pair,
  resamples `(a_i, a_j)` from `Pi` conditioned on `a_i XOR a_j`** — that is the
  whole gate rule, and it is forced by the 2-copy twirl commuting with the
  pair's swap. Parity-0 pair emits 2 marked w.p. `p11 = (q-1)^2/(2(q^2+1))`,
  0 otherwise; parity-1 pair emits exactly 1;
* `P(M = k)` for `M` = pairs entirely inside the marked set, by counting:
  `C(h,2k)(2k-1)!! · C(n-h,h-2k)(h-2k)! · (n-2h+2k-1)!! / (n-1)!!`;
* `h' = S + 2·Binom(n/2 - S, p11)`, `S = h - 2M`;
* restrict to even `h` (parity is conserved — two ergodic classes, A7) and
  symmetrise with `diag(sqrt(pi))`.

It reproduces `theory.tex` §`sec:lamstar`'s `lambda_1` column
(`0.4160326787 / 0.4079096734 / 0.4050391633 / 0.4039300064` at
`n = 64/128/200/256`) and its `residual×n^2` column (`0.6540/0.5842/0.5530/
0.5309`) to all printed digits, and `rem:resonancedoublet`'s same-sign even
block `lambda_1 = 0.479546093092` at `n = 16`, `q = 2`. Three independent
confirmations of numbers this project has otherwise been carrying from one
route.

**A sign trap that cost me an hour and would cost anyone else the same.**
`ladder.log_Lam` and `addstrong_deep.log_Lam_boundary` return `log|Lambda|`.
`Lambda(v) < 0` for `v < 1`, which is **half the weight range** — the profile
crosses zero exactly at the stationary density. Using `exp(log_Lam(...))` as
the eigenvector profile gives an overlap with the true `psi_1` of `0.38` at
`n = 64` *decreasing to 0.19 at n = 256*, which looks exactly like a refutation
of the eigenvector claim and is not one. With the sign restored the overlap is
`0.973 / 0.985 / 0.992 / 0.996` and *increasing*. **A plausible falsification
was one `np.sign` away**, and the failing direction (overlap decreasing in `n`)
is the direction that reads as a real asymptotic statement.

**What is new mathematics rather than transcription.** In §3.1:

1. `<phi, K phi>_Pi = lambda_inf` **exactly**, for the centred linear function,
   at every `n` and `q` and every matching (no averaging) — because the layer
   is a conditional expectation given the pair parities and `Pi` is a product
   measure. Hence `lambda_1 >= lambda_inf` unconditionally. Verified to
   `<= 6e-16` at `q = 2,3,5`, `n = 8..128`, on the full chain.
2. The exact finite-`n` mean map in the **same-sign** coordinate,
   `F_n(v) = F(v) + (v^2-q^2)/((q^2+1)(n-1))`, derived from
   `E[S|h] = h(n-h)/(n-1)`. Note it is **not** the mixed one, which is
   `F + v(v-q^2)/((q^2+1)(n-1))` — same `F`, different correction, and only the
   mixed one fixes `v = q^2`.
3. **`eq:rate`'s `+1/n` is derived, and the coefficient `1` is explained.** The
   mean-map linearisation gives `lambda_inf + O(n^-2)` and misses it entirely
   (I checked this twice, in two coordinates, before believing it). The term is
   one mode coupling: the drift is quadratic, so the linear mode leaks into the
   second Hermite mode with
   `<phi_1, K phi_2> = -lambda_inf sqrt((q^2-1)/2n) = -sqrt(lambda_inf(1-lambda_inf)/n)`,
   and second-order perturbation gives
   `lambda_inf + [lambda_inf(1-lambda_inf)/n]/[lambda_inf(1-lambda_inf)] = lambda_inf + 1/n`.
   **The `q`-independence is that cancellation.** Two-mode estimate against
   exact at `q=2`: `0.40799` vs `0.40791` (`n=128`), `0.40395` vs `0.40393`
   (`n=256`).

   *Unproved and flagged as such in the doc:* the two auxiliary limits
   (`<phi_1,K phi_2> sqrt(n) -> -sqrt(lambda_inf(1-lambda_inf))` uses the CLT
   moments of `Pi`, and `<phi_2,K phi_2> -> lambda_inf^2`), and that modes
   `k >= 3` contribute `o(1/n)`. All three are `[V]` at `q = 2,3,5`, `n <= 256`.
   `1/(n-1)` vs `1/n` is a **calibration** choice, not derived.

4. In §3.3, the **exponential** form of the relative-weak row is derived rather
   than inherited: `lambda_k -> lambda_1^k` and `psi_k(0)^2 -> (gamma n)^k/k!`
   sum the spectral series to `exp(D) - 1`. Both limits are `n -> infinity` at
   fixed `k` and are **visibly non-uniform in `k`** — the table is in the doc.
   The two finite-`n` errors have opposite signs, which is why the form works
   well outside the range where either limit does.

5. In §3.4, the `erf` closure is derived: `D_1` **is** the squared standardised
   displacement of the label statistic, and that identity is also why the
   additive readout reads the amplitude at `2T` — the relative readout is
   linear in the rank-one deviation, the additive one quadratic.

**Open, and I did not attempt it.** No odd-parity companion to
`Lambda(q(1-2h/n))` exists (the §2 comment already says so); and the `O(n^-2)`
coefficient `a_2` is `q`-dependent while `a_1` is not, which the mode-coupling
picture should also explain and I did not push to that order.

Suite untouched (no code changed).

---

## T28 — `graphs/path`'s three weak amplitudes, derived from the exact eigenvector

Independent pass, deliberately uncontaminated: the Manager withheld the
candidate constants and I did not open `families/graphs/path/asymptotics.py`,
`theory.tex` or `working_notes.md`. What I did see before starting: the family
`README.md`, which states the *ratio* `A_ac/A_rw = ((S+w)/(S+|w|))^2`,
`S = cot(pi/2n)` — I reproduced that ratio and it agrees; the individual
amplitudes were not in anything I read.

### The results, all at general `q`, both parity blocks of the same-sign sector

Write `theta = pi/n`, `Delta = q^2 - 2q cos theta + 1`, and

```
S     = cot(pi/2n)                       (= sum_{m=1}^{n-1} sin(pi m/n))
|w|   = 2 q sin theta / Delta            (the wall term; w < 0)
kappa = (q^2-1)/Delta
nu    = q^-n
```

**Exact at every finite `n`, not asymptotic** (checked to machine precision
against enumeration, `q=2,3,5`, `n=5..13`, both parities):

```
E_pi[raw_1^2] = (n/2) kappa (1-nu)/(1+nu)      in the even block (w != 0)
              = (n/2) kappa (1+nu)/(1-nu)      in the odd block  (w  = 0)

A_ac = (S-|w|)^2 / [(n/2) kappa (1-nu)/(1+nu)]
A_rw = (S+|w|)^2 / [(n/2) kappa (1-nu)/(1+nu)]      (even block always wins)
A_aw = sqrt(A_rw) * E_pi|u_1|
```

**Large `n`, leading term and first correction:**

```
A_ac = (8/pi^2)((q-1)/(q+1)) n [1 - (pi^2/n^2)(q/(q-1)^2 + 1/6)  + O(n^-4)]
A_rw = (8/pi^2)((q-1)/(q+1)) n [1 + (pi^2/n^2)(3q/(q-1)^2 - 1/6) + O(n^-4)]
A_aw = (4/pi^{3/2}) sqrt(n (q-1)/(q+1)) [1 + (q^2+4q+1)/(8(q^2-1) n) + O(n^-2)]
```

At `q=2`: `A_ac ~ A_rw ~ (8/(3 pi^2)) n = 0.270190 n`, `A_aw ~ 0.414761 sqrt(n)`.

Remainders behave as claimed: relative residual x `n^4` flat at `438.75 /
73.46 / 17.53` (`A_ac`, `q=2,3,5`), and x `n^2` flat at `1.69 / 0.68 / 0.32`
for `A_aw`, over `n = 16..256`.

### The crux, exactly where the Manager said to look

Within one parity block `a -> (sigma_0..sigma_{n-2})` is a bijection onto
`{0,1}^{n-1}`; with `s_j = 1-2 sigma_j`, `pi ∝ ((q-1)/(q+1))^{|a|}` is a
nearest-neighbour Ising chain with **fixed** boundary spins `s_{-1} = +1`,
`s_{n-1} = (-1)^p`. Its two-point function is

```
E[s_j s_l] = (rho^|j-l| + sigma rho^{n-|j-l|})/(1 + sigma rho^n),
             rho = 1/q,  sigma = (-1)^p
```

— one number, `rho = 1/q`, correlation length `1/ln q`. That is the whole
`n`-dependence of all three amplitudes. Two identities fall out of it and both
are worth more than the constants:

1. **`w = -2 alpha` exactly**, where `alpha = q sin theta/Delta` is the
   boundary-magnetisation amplitude, i.e. `w = -E_pi[sum_j phi_j s_j]`. So the
   wall term is *forced* by `E_pi[u_1] = 0`, which is just `u_1 ⊥ 1` in
   `L2(pi)` — reversibility. It is not a fitted constant and needs no
   eigenvector to compute. Promoted to `theory/` as `lem:zeromean`.
2. **The `O(n^-2)` pieces cancel identically in the norm**, which is why
   `E_pi[raw^2]` is `(n/2) kappa` times a purely exponential factor rather than
   carrying a `1/n` series. That cancellation is `w = -2 alpha` again.

### `E_pi|u_1| -> sqrt(2/pi)`: legitimate here, but not for the reason on file

Legitimate, and it is a **different theorem** from the one this repo already
has. `convergence_reductions.tex`'s `eq:overshoot` discussion records a check on
a product of independent two-state chains — "Gaussian by construction" — which
is no evidence for any family. Here `u_1` is a *weighted sum over a mixing
field*: dependent summands, varying weights, and what supplies the CLT is the
exponential decay of `E[s_j s_l]` plus `sum phi_j^2 -> infinity`. It would fail
if the correlation length grew with `n`, and nothing in the amplitude machinery
would signal that.

The first correction is the excess kurtosis, `E|u_1| = sqrt(2/pi)(1 -
gamma_2/24)`; odd cumulants drop out because `|x|` is even. For a two-state
chain `C_2 = A`, `C_4 = A - 3A^3` with `A = e^{2K} = (q+1)/(q-1)`, giving
`gamma_2 = (3/2n)(1/A - 3A) < 0`. **Platykurtic: `E|u_1|` approaches
`sqrt(2/pi)` from above, so substituting the Gaussian value under-reports the
additive amplitude** — the certificate-manufacturing direction. `0.54/n` at
`q=2`. Promoted as `lem:kurtosisratio`.

Side effect: `graphs/path` same-sign is the first family whose `L2/L1` overshoot
ratio is *derived* — `sqrt(pi/2) = 1.2533`, from below — against PM's and
complete's measured `1.02`/`1.006` in the same sector. "Same-sign is nearly
saturated" is not a law.

### The exact-eigenvector claim: I believe it, on my own kernel

I rebuilt the layer kernel from the Weingarten/projector argument rather than
importing the family (`tests/path_label_sum.py`). The 2-site Haar twirl is the
orthogonal projector onto `span{Pi_00+Pi_11, Pi_01+Pi_10}` in the
symmetric/antisymmetric per-site basis, so one gate is: aligned pair -> `00`
w.p. `1/2 + c`, `11` w.p. `1/2 - c`; anti-aligned -> `01`/`10` w.p. `1/2`. That
`c = q/(q^2+1)` is *derived*, and it is the same `c` the closed form's wall term
uses. On that kernel the closed form is an eigenvector at `1 - e_k` to
`<= 2.7e-15` for every one-wall `k`, both parities, `q = 2,3,5`, `n = 4..9`,
with exactly zero leakage across parity. **I have no reservation about the
theorem.**

### Sign hazard, since this object alternates

At `k = 1` every `phi_j = sin(pi(j+1)/n) > 0`, so the argmax is the all-equal
spin pattern and no sign question arises. **At `k >= 2` the profile alternates**
and the argmax label is the sign pattern of `phi`, not the all-equal one.
Carrying "the argmax is `10...01`" up from the top mode is wrong with no
symptom. Recorded as `rem:argmaxsign`.

### Not done / not proved

- The CLT itself is standard and cited, not written out here. The Edgeworth
  step is [DERIVED]; its *coefficient* is confirmed to `n = 256` by the exact
  characteristic function, so it is not fitted, but the CLT's hypotheses are
  asserted from the correlation length rather than checked against a Berry-Esseen
  bound.
- The `O(n^-2)` term of `A_aw` (measured `1.69/0.68/0.32` at `q=2,3,5`) is not
  derived; it needs the second Edgeworth order and the `O(1)` boundary part of
  `kappa_4`.
- Mixed sector untouched: the strong amplitudes are a different object
  (`q^{leading ones}`) and this route does not obviously carry.

---

## T-tree-1 (2026-09-03). `graphs/tree`: rate attempt, no closed form yet

Wrote `families/graphs/tree/theory_rate_attempt.tex` (new file, mine).
Measured $n(1-\lambda_1)\to0.35\pm0.01$ at $q=2$ from both a from-scratch
dense eigensolve ($n=3..10$) and the existing rank8 data ($n=12..21$) — it's
$\Theta(1/n)$ (bottleneck-limited like `path`/`cycle`), NOT $\Theta(1/\log n)$
despite the tree's $O(\log n)$ diameter. Two clean candidate constants
($1-2c=0.2$, $2(1-2c)=0.4$) both rejected by residual. No exact form found;
the wall-hopping generalization needs a line-graph eigenproblem
(dead ends logged in `log.md`, tagged T-tree-1). Family-specific, nothing
promoted to shared `theory/`. `families/graphs/tree/theory.tex` itself
untouched (empty scaffold, not mine to fill).

---

## Gap round, findings F-hc-28/29/30 (2026-10-22)

- F-hc-28 accepted; proved the requested all-n statement as `thm:gbw2` in
  `theory/gap_upper_bound.tex`: weight trial `phi_n = k - 4k(k-1)/(5n)`,
  parity-exact closed form `6/5 - nR = (2/5) N/V` (polys in n, t = +-2^-n).
  The odd `N > 0` for n>=11 by a crude bound, and n=9,10 are two exact numbers.
  The even `N > 0` holds for n>=4, with N=0 at n=3. Code: `gap_theory.py --stage w2`.
  Auditor's "min 1.13736 at n=12" is wrong: the min is 1.134281 at n=14.
- F-hc-29 accepted: `Fact 1'` (A7 <=> supp mu connected, single-edge layers),
  cited in Fact 2, thm:gbdeg1, cor:gbcover, thm:gbweight, prop:gbcommuting;
  bipartite is exempt. `class_spectrum` asserts deflated top < 1 - 1e-9.
- F-hc-30: reproduced; owner coordinator. Also the two-term 6/5-4/(5n) exceeds
  the weight chain (true n^-2 coefficient negative). One guard bullet added.

---

## Gap theory, round 8 findings F-hc-57..67 (2026-10-31)

- F-hc-62 accepted and proved: `prop:glhetero` in `theory/gap_lower_bound.tex`
  (E on `Q_d + H(2,k)`, interlacing for `c(G)`, a trial on `Y` alone). Equality
  `R = 6/5 - c(G)/d` is formal on vertex-transitive graphs only.
- Upper side of `--stage cluster` is now phi-Ritz (`cube_ritz`, `ritz_column`);
  `hybrid` asserts convergence; all 23 cluster rows re-run, peak 2.05 GB.
- `stage_scan` and `stage_cg` compare `seed_used` and rebuild the six F-hc-59
  graphs at the stored seed, so both report 143 graphs.
- Still open, not my files: F-hc-59's `degree_scan.py` side (store edges) and
  F-hc-61's `degree_scan.py` l.548 label.

---

## Hypercube notes sweep after the amplitude and tunnelling rounds (2026-11-01)

- Swept `theory_working_notes.tex` to one statement of current results; family
  lists pending in other files are now `sec:hcpending` only. The `[GUARD]` on
  bounded `c` is stated as false past m=5 in `sec:hctunnel` ("The boundary profile").
- New `cor:glsigneddepth` (F-hc-73); F-hc-72, 74, 80 applied. Re-run in scratch:
  every number in those bundles, including the n=32 rows of 0, all-ones, odd
  weight-1, and the checkerboard limit -0.74046 by my own characteristics solve.
- Differences from the auditor's text, all recomputed: F-hc-80's `+41 of +50`
  is `+39 of +51` (167.5-128.6 against 182.5-131.5); He_2 squared overlap of
  mode 2 at n=32 is 0.52 (auditor 0.484, definition not stated there; mode 4 agrees);
  `c_2/c_1^2` at K_256 is 0.494 (auditor 0.4925); `max(-min F_T)/F_T(0)` at n=8 is 0.607.
- Stale claims removed that no list named: "no n=32 mixed chain" (the Stab mixed
  chain exists, `D_pair = 0.169`), the even-class `c_1` caption conditional on
  F-hc-13, and `r` among the `[GUARD]` items of `sec:hcladder`.

