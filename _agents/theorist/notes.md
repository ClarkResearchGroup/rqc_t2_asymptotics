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
