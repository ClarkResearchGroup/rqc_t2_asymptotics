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
   **CAUTION — this is a rank/arithmetic coincidence, not a symmetry.** It is
   the quadratic `s(n-s)` being symmetric, on a triangular matrix. There is no
   involution of the chain behind it. `README.md` item 3 attributes the pair to
   "the two same-sign parity blocks' `lambda_1`"; that may also be true and is a
   *different* statement — I did not check it and it should not be quoted as the
   mechanism for this pairing.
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
