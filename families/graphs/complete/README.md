# Complete graph

**Status:** Phases 0, 0b, 1 done and gated; section A (spectral gap) complete;
Phase 2.1–2.9 complete for `relative_weak`/`anticoncentration` in the same-sign
sector, **2.5b landed in BOTH sectors** (same-sign `eigenvector.py`, mixed
`mixed_eigenvector.py`), **section C
(`additive_weak` / `additive_strong`, hence `measurable_*` by `prop:meas`) is
done** — the additive amplitude is *derived* from the same eigenvector with no
`erf` closure in it — and **section D (`relative_strong`) is done**, because
half A of its reduction is a theorem for this layer rule. **All nine notions
now have a form, and `additive_strong`'s depth law is now general-`q` code**
(`additive_strong.py`, item 6, 2026-09-02): `gates/site -> K(q) ln(n)`,
`K(q) = 0.75(q^2+1)/(q^2-1)` `[D]`, verified `q = 2,3,4,5`. Open: the `O(1)`
term of the same-sign amplitude, `additive_strong`'s `O(1)` term (`T_0(n)`,
still `[F]`), and one proof (below).
**Aliases elsewhere:** upstream calls it `complete` too. **Do not read
`figure_common.FIGURE_MAX_N['complete'] = 20` as a reach** — it is where an old
cluster run stopped, and it is wrong by more than an order of magnitude.

## Definition

Interaction graph is `K_n`. **One layer draws a single edge uniformly from the
`C(n,2)` edges and applies one Haar two-site gate to it**, i.i.d. across depth,
so the depth-`T` kernel is the `T`-th power of the one-layer kernel. Layer rule
`edge_averaged`.

**The family this is not: `perfect_matching`.** Same graph, same edges; it draws
a whole matching per layer and applies `n/2` gates together. Substituting that
rule moves the kernel by `0.18`–`0.58` (`reference/phase0.json`).

**One layer is one gate**, so `s = T` here and a `perfect_matching` layer is
`n/2` of ours. That single fact drives most of what follows.

## This family is polynomial, not `2^n`

The layer commutes with `S_n` (measured `<= 1.1e-16`), so:

| object | cost | reach demonstrated | what stops it |
|---|---|---|---|
| all `n+1` rows, label-resolved, per depth | `O(n^3)` | `n = 200`, 68 s | time: `n = 250` is 136 s |
| one row (the dominant label) per depth | `O(n)` states | `n = 256`, 30 s | **dynamic range** at `n = 2471` |
| every **distinct** eigenvalue of the `2^n` kernel | one `O(n^2)`-state solve | `n = 80`, 1.5 s | memory |
| `lambda_1` alone (tridiagonal weight chain) | `O(n^2)` | `n = 12000`, 0.9 s | memory: 2.4 GiB there, `n^2` |

The dense `2^n` route exists to **gate** the reduced one, not to produce numbers.

**The last two rows are different routes off the same chain and they do not
share a wall.** The depth-propagated curve is stopped by the representability of
its own answer — `eps_r ~ 10^(0.125 n)` leaves float64 at `n = 2471` — while the
eigensolve builds its gauge from the kernel (`sqrt(W_ij W_ji)`) and never forms
a reference measure at all, so no support test and no reference dynamic range
enters it. They were one entry in `routes()` under one name until 2026-08-30,
and that ambiguity is what made it a question rather than a lookup whether the
`n = 8192` result below sat past a wall found in the curve. It does not.

## The results

1. **`n(1 - lambda_1) = 6/5 - (4/5)/n + O(n^-2)`**, verified `n = 32..8192`. With
   the measured amplitude `A(n) = (3/4)(n+2)`, this makes upstream's conjectured
   gates-per-site slope **`s_inf = 5/6` exactly `1/lim n(1-lambda_1)`** rather
   than an extrapolated fit.

   **Certified, not just computed** (2026-08-30). For a real symmetric `S` the
   nearest true eigenvalue to the Rayleigh quotient of any unit `u` is within
   `||Su - rho u||`, so that residual is a certificate rather than an estimate:
   measured `5.7e-16 / 3.8e-16 / 4.3e-16` at `n = 256 / 4096 / 8192`, which pins
   `n(1-lambda_1)` at `n = 8192` to `3.6e-12`. A second solve in the **other
   gauge and a different solver** — ARPACK on the unsymmetrised stochastic block
   — agrees to `1.6e-12` there. And the third term is resolved: writing
   `n(1-lambda_1) = 6/5 - (4/5)/n + c/n^2`, the fitted `c` runs
   `-3.461, -3.168, -3.045, -2.988, -2.960, -2.947, -2.940, -2.937, -2.936` over
   `n = 32..8192`, converging to `~-2.935`. **Quote the two-term form knowing
   there is a real `-2.94/n^2` under it**, not as a residual of unknown origin.
2. **The `graphs/path` continuum is about connectivity, not the layer rule.**
   Complete's raw `g_out(1)` decays like `0.42/n`, but so does its gap, and the
   scale-free diagnostic `(lam_1-lam_2)/(1-lam_1)` is a **constant** ~0.35 where
   the path's is `~29.6/n^2 -> 0`. In PM's gate units complete's `g_out` is
   `0.19` against PM's `0.20`–`0.24`.
3. **The mixed sector has an exponentially tight top pair**, `g_out(1) =
   Theta(q^-n)` (verified `n <= 48`). `r = 2` required there; `r = 1`
   same-sign. This is `perfect_matching`'s mechanism (ii) confirmed in a second
   family.

   **Two separate facts sit under it and they must not be run together.**
   *(a)* The **mechanism** of the degeneracy is item 4b: a quasi-trap at the
   weight-1 Pauli shell whose escape rate equals the bulk relaxation rate
   identically. *(b)* The recorded **coincidence** `lambda_1(mixed) =
   lambda_1(same,even)`, `lambda_2(mixed) = lambda_1(same,odd)` is the top of a
   whole-spectrum identity — `spec(mixed) u {1} = spec(same,even) u
   spec(same,odd)`, `n` values against `n+1`, measured to `5.6e-16` at
   `q = 2,3`, `n = 8..20` (`mixed_eigenvector.stage_spectral_coincidence`).
   **(b) is unexplained and (a) does not explain it**; (a) accounts for the
   mixed spectrum being *doubly degenerate*, not for the doubled values being
   the two same-sign ladders. **Neither licenses transporting an eigenvector
   between the sectors** — equal eigenvalues, different measures, and the two
   sectors' nodes `ybar` coincide at `q = 2` and nowhere else.

4. **The dominant eigenvector, in closed form** (`PATTERN.md` 2.5b,
   `theory.tex`, "Dominant eigenspace"). With `y = |a|/n`, `s = (q-1)/(q+1)`,
   `ybar = (q-1)/2q`:

       u_1(a) = sqrt(n) G(y),   G(y) = [(y-ybar)/sqrt(ybar(1-ybar))] * Psi(y),
       Psi(y) = (q^2-1)/(q(2y+q-1))          [a degree-1 Krawtchouk mode x a Moebius tilt]

   One approximation, **no fitted constant**. Out of it fall
   `n(1-lambda_j) -> j 2(q^2-1)/(q^2+1)` (= `6/5 j` at `q=2`) and
   `A/n -> 1 - q^-2` (= `3/4`), so **both halves of the deliverable's leading
   order are derived and `s_inf = 5/6` needs no fit**; and the subleading modes
   are `He_j(sqrt(n) G)/sqrt(j!)`. Verified pointwise at `q = 2,3,4,5`,
   `n = 32..1024`, at every label including both extremal ones.
   **Two things it does not do**: the `O(1)` amplitude term (the `+2` in
   `(3/4)(n+2)` is a `q=2` artefact — `(1-q^-2)(n+2)` is refuted at `q=3`), and
   which of the two extremal labels wins — the form makes them degenerate at
   leading order and the margin is `O(1/n)`, measured `1 - 2.68/n` at `q=2`.

4b. **The MIXED sector's dominant eigenspace, in closed form** (`PATTERN.md`
   2.5b, `mixed_eigenvector.py`). It is an `r = 2` cluster and **both members
   are class functions of the Hamming weight** (trivial `S_n`-isotypic, gated
   against the dense `2^n` kernel at `n = 6,8`, `q = 2,3`) — but it is **not one
   profile**. The cluster projector splits canonically as
   `P = |u_bulk><u_bulk| + |u_trap><u_trap|` with, in `y = |a|/n`,

       u_trap(a) = 1{|a| = n-1}/sqrt(pi(shell)),  pi(shell) = n(q^2-1)/(q^{2n}-1)
       u_bulk(a) = sqrt(n) c_q (q^2 y - 1) n/(n-|a|-1),   c_q = sqrt(q^2-1)/q^2

   `u_trap` is the normalised indicator of the **weight-1 Pauli shell** — an
   exact closed form, and an exact basis vector of the plane only to
   `O(n^-1/2)`; it is **not an exact eigenvector** of the chain, killed or
   unkilled, and the bare indicator's angle to the plane is `sqrt(kappa_q/n)`.
   "Exact, no approximation" stood here and was too strong: the distinction
   matters precisely because this is the member read AT the extremal label. `u_bulk` is a degree-1 Krawtchouk mode times a
   Moebius tilt (`ybar = q^-2`) whose pole sits **on** the label range at
   `y = 1`, where the same-sign tilt's pole is at `y = -(q-1)/2`, off it. One
   approximation, no fitted constant.

   **Why the two are degenerate is an identity, not a fit.** The shell
   `m = n-|a| = 1` escapes at rate `2 w0/n` with `w0 = (q^2-1)/(q^2+1)`, and
   `theta_1 = lim n(1-lambda_1) = 2(q^2-1)/(q^2+1) = 2 w0` **exactly at every
   `q`** — the trap's escape rate *is* the bulk rate. It repeats at every level
   (`m = j` escapes at `j theta_1/n`), so the whole mixed top is doubly
   degenerate, measured `j = 1..8`. The `n-|a|-1` is derived from the boundary
   recursion, whose two solutions at level `j = 1` are `1/(m-1)` (the bulk) and
   `delta_{m,1}` (the trap): both members out of one equation.

   Verified `q = 2,3,4,5`, `n = 32..256`, pointwise **down to the extremal live
   shell** `|a| = n-2`, with `n x` deviation flat (`5.5 / 3.4 / 2.8 / 2.5`) and
   the componentwise eigenvalue equation flat too. Two ablations refuted, both
   with `n x` deviation *growing*: the continuum tilt `1/(1-y)` is wrong by a
   factor `m/(m-1)` — **2 at the last live shell, flat in `n`** — and the
   untilted Krawtchouk by `n x = 254` at `n = 256`.
   **What it does not do**: the individual eigenvectors `u_1, u_2` are
   `(u_bulk +- u_trap)/sqrt2` and become basis-dependent once the pair's
   splitting reaches the float64 floor — **measured per `q`, at
   `n = 56 / 40 / 32 / 32` for `q = 2,3,4,5`**
   (`mixed_eigenvector.stage_basis_wall`; a first version of this line said
   `n ~ 32` at `q = 2`, where the splitting is in fact `3.1e-8`, and `n ~ 16`
   at `q >= 4`, where it is `1.3e-7` — both wrong by eight decades, corrected
   2026-09-01, and no published number depended on either). Nothing here is
   read off an individual mode at any `n`. Out of it falls `kappa_q` (item 7),
   twice over: as the cluster's trap-weight deficit `1 - ||P e||^2 = kappa_q/n`
   and, independently, as `sqrt(kappa_q/n)` = the angle between `e_{n-1}` and
   the cluster plane, the latter from a residual norm with no eigensolve in it
   (`0.818/0.501/0.366/0.289` against `sqrt(2/(q^2-1))` at `q = 2,3,4,5`).

5. **The additive amplitude, derived from the same eigenvector**
   (`PATTERN.md` §C, `additive.py`). §C's rank-1 estimate is a scalar times a
   fixed vector, and `<pi, u_1> = 0` collapses its `l1` positive part, so

       eps_a(T) = lambda_1^T * max_b|u_1(b)| * E_pi|u_1|
                -> sqrt( 2 (1-q^-2) n / pi ) * lambda_1(n)^T

   Same-sign, all-zeros label, `eps_a = 2 max_b TVD_b`. The first line
   reproduces the measured plateau to **`1.000000` at `n = 16..128`, `q = 2,3`**
   against two independent routes; the second is the first plus the eigenvector
   form and a Gaussian limit. **The `erf` closure is not on this path** — it is
   provably the same substitution as the Gaussian step, it is ablated rather
   than assumed, and it costs `+0.57` layers flat in `n`.

6. **`additive_strong`'s shape is not `amplitude x lambda^T`, and its slope
   is derived.** The mixed sector attains the max from `T = 1`, and its `r = 2`
   cluster carries nearly opposite coefficients at the argmax, so

       eps_a^mixed(T) = lambda_1(n)^T b(n) (T - T_0(n))       [T << Theta(q^n)]

   fitting to `1e-11` relative at `n >= 32`, every `q`, and confirming the
   independent local-rate identity `rho = lambda(1 + 1/(T-T_0))` to nine
   digits. **No constant amplitude exists** — `eps_a/lambda_1^T` covers a
   factor `1.40` over the fitted window. The depth is `Theta(n log n)`: the
   `1.16 n^2` on record is the *relative* strong error, not this one.

   **`b(n)` is `[D]` as of 2026-09-01**, by two-level tunnelling on the item-4b
   cluster (`mixed_eigenvector.b_tunnelling`). The two members have equal
   diagonals in the effective `2x2` — that is item 4b's degeneracy identity —
   so the splitting is twice the off-diagonal, and `u_bulk` vanishing at the
   trap shell leaves that off-diagonal a single term:

       lambda_1 - lambda_2 = 2 sqrt(pi_sh) dn[n-1] |u_bulk(n-2)|,  dn[n-1] = 2w0/n
       b(n) = dn[n-1] |u_bulk(n-2)| E_pi|u_bulk| / lambda_1
            -> c_q sqrt(n),   c_q = 2 (q^2-1)^{5/2} sqrt(2/pi) / (q^2 (q^2+1))

   `c_q = 1.24378 / 3.20961 / 5.11245 / 6.92763` at `q = 2,3,4,5`, **no fitted
   constant**. `sqrt(pi_sh)` cancels between the two lines, so `b` has nothing
   exponential in it. Verified: the splitting against `eigh` where `eigh` can
   still see it (`q = 2, n <= 48` down to `q = 5, n <= 22`), ratio `1 + 1.4/n`;
   and `b_derived/b_fit = 1 + O(1/n)` at `q = 2,3,4,5`, `n = 24..256`
   (`1.0023` at `q=2, n=256`).

   **Three riders, each of which changes how a number here is read.**

   *(a)* `b(n)/sqrt(n)` is **not monotone**: it carries a modulation exactly
   periodic in `n` with period `q^2`, `5%` peak-to-trough at `q = 4`, locked to
   `frac(n/q^2)`. `pi` peaks at `|a| = n/q^2`, which is where `u_bulk`'s node
   sits, so the `l1` integrand has a kink at the peak of the measure and the
   lattice sum depends where the node falls between shells. `n = 16, 20, ...`
   is one fixed phase at `q = 2` and a pseudo-random one at `q >= 3`, so a
   smooth `sqrt(n)(c + d/n)` fit on that grid has no valid residual at `q >= 3`.

   *(b)* **`c_2` is not `sqrt(pi/2) = 1.25331`**, which sits `0.8%` above it and
   inside such a fit's own residual. The discriminator is flatness of the
   subleading term, not the decimals: `n(1 - b/(c sqrt n))` is flat at
   `7.40 -> 7.17` over `n = 24..256` with `c_2`, and drifts `7.52 -> 9.07` with
   `sqrt(pi/2)`.

   *(c)* **`b` is well conditioned where the splitting inside it is not.** A
   `1e-13` relative kernel perturbation moves `b` by `4e-12` while `eigh`'s
   splitting on the same matrix is free noise (`0.0` to `1.7e-7`, three seeds).
   `b` is measured off a propagation in class-mass coordinates, where nothing
   is exponential; the factorisation into splitting times amplitude is a
   statement about the eigenbasis, not about the route. So **`b` is the
   accessible probe of the splitting, not the other way round** — and do not
   read the `1e-16` rows of `stage_basis_wall` as splittings.

   `T_0(n)` is still `[F]`. It is `-1/b` plus the trap direction's near-shell
   tail — the `O(sqrt(kappa_q/n))` piece `stage_additive_shape` names.

   **The depth law itself is now general-`q` code** (2026-09-02,
   `additive_strong.py`). Solving `eps_a = eps` for `T` self-consistently
   (`ln A = ln b + ln(T-T_0)`, needing only `T_0 = Theta(n log n)` — the same
   order as `T` — not its constant, so `ln(T-T_0) = ln T + O(1)`):

       gates/site(n,q,eps)  ->  K(q) ln(n)  +  O1(q,eps)  +  ln(1/eps)/theta_1(q)
       K(q) = 1.5/theta_1(q) = 0.75 (q^2+1)/(q^2-1)                        [D]

   `1.25 / 0.9375 / 0.85 / 0.8125` at `q = 2,3,4,5`. **`K(q)`'s `q`-dependence
   sits entirely in `theta_1(q)`** — the `1.5` (`0.5` from `ln b`, `1` from
   `ln(T-T_0)`) is a property of powers of `n`, not of `q` — and this is now
   checked, not assumed: the successive-doubling slope of `C(n) ln(n)`
   (`C` the `ln n`-coefficient read backwards off the exact mixed-sector
   curve, after removing the `ln(1/eps)` piece with the EXACT finite-`n`
   `lambda_1`) converges to `K(q)` to `0.3%–0.5%` by `n = 4096`, at every
   `q = 2,3,4,5` (`n = 64..4096`, `eps in {0.1,0.01,0.001}`) — the same
   flatness diagnostic that read `1.25` off the `q=2` data (`working_notes.md`
   2026-09-02), now general.

   **`O1` is not a clean `eps`-independent constant at reachable `n`** —
   new since the `q=2`-only measurement. `(C-K) ln(n)` differs by `5%–10%`
   relative across `eps in {0.1,0.01,0.001}` at fixed `n`, shrinking only
   slowly (roughly `1/ln n`) out to `n = 4096`, at every `q`. The mechanism is
   the same finite-`T_0/T` effect already flagged as "still creeping": the
   ratio's `n -> infinity` limit is `eps`-independent (the `ln(1/eps)` term in
   `T` is subdominant to `1.5 ln n` there), but the rate of approach is not,
   so at reachable `n` the `O1` this file measures is reported *per* `eps`,
   not as one number. At `eps = 1e-2`: `1.64 / 1.64 / 1.70 / 1.76` at
   `q = 2,3,4,5` — creeping up mildly with `q`, unlike `K(q)` itself.
   `predict_T`/`predict_gates_per_site` (`additive_strong.py`) take this `O1`
   as an explicit argument (default `0`, the pure derived asymptote) rather
   than hard-coding it, and `stage_forward_check` calibrates it at the
   largest `n` reached and checks back down the grid: `+1.0%` to `+1.5%`
   relative at `n = 64` closing to `0.00%` at `n = 4096` (by construction, all
   four `q`), i.e. under half a layer of residual at the smallest `n` tested.
   `T_0(n)` itself was not derived by this step and stays `[F]` above.

   **The rank ablation locates the derived asymptote's overshoot** (2026-09-02,
   `rank_ablation.py`, `results/rank_ablation.json`,
   `figures/complete_rank_ablation.png`). Replacing the moment operator with a
   *numerically exact* rank-2 object — top two eigenpairs of
   `mixed_eigenvector.chain_matrix` off `eigh`, no closed form, propagated by
   direct matrix application and read through the same `eps_a = sum|w|`
   functional `additive.mixed_curve` uses — reproduces the exact DEPTH curve
   to **0.002%-0.06%** at `q=2`, `n=4..48`, every `eps in {0.1,0.01,0.001}`.
   Rank-1 fails badly and worsens with `n` (**244% high at `n=48, eps=0.1`**),
   confirming `r=2` is required (item 3) as a number rather than a remembered
   claim. **So the closed-form asymptote's overshoot is not the rank
   truncation** — it sits in the closed-form eigenvector standing in for the
   numerical `u_1,u_2` here, or in `T_0(n)`, still `[F]` above. Stopped at
   `n<=48`: rank-1 and rank-2 as built here read `u_1`, `u_2` apart, and
   `lambda_1-lambda_2=Theta(q^-n)` reaches the float64 floor at `n=56`
   (`q=2`, `stage_basis_wall`) — the ratio to noise is already down to `3.6e3`
   at `n=48`. The exact route alone (no rank restriction) has no such wall
   and reaches `n=8192` in 46s; `n=64` here, as elsewhere in this family, is
   where an old run stopped, not where the route stops.

7. **`relative_strong` is a phase list here, because half A is a theorem.**
   `edge_averaged` makes `Phi^T` PSD at every `T`, so the global pair max sits
   on a diagonal unconditionally (Gram-collapse lemma + gate-rule corollary) and
   §D's `4^n` pair max collapses to `n+1` lumped chains. The mixed sector
   attains the max by `10.7 -> 59.2` nats over `n = 12..48`, its argmax is the
   weight-1 Pauli (tie 1 weight = `n` labels), and

       eps_r^strong(T) = A_mix(n) lambda_1(n)^T,
       A_mix(n) = [1/(n pi_b(b))] (1 - kappa_q/n),  pi_b(b) = (q^2-1)/(q^{2n}-1)

   The leading amplitude has **no fitted constant** — it says the top-2 cluster
   puts one of its two units of `L2(pi)` mass on the `n` weight-1 Paulis —
   verified at `q = 2,3,4,5`, `n = 12..256`. **Both constants now have a
   mechanism** (item 4b): one of the cluster's two directions *is* the weight-1
   Pauli shell's normalised indicator, so it carries one unit of mass exactly,
   and `kappa_q = 2/(q^2-1)` is that direction's second-order leak out of the
   cluster, `2 w1/(w0 n)` — **`[D]` as of 2026-09-01**, `[F]` and recognised at
   four `q` before that. The depth law
   `T = [ln A + ln(1/eps)]/ln(1/lambda_1)` reproduces the exact curve to
   **`0.000%`** at `n = 32, 48, 64`; the leading `1.155245 n^2` alone is `2`–`14%`
   low, and the `4776` previously recorded as its prediction reproduces from
   neither constant. **The wall is dynamic range at `n = 518` (`q = 2`), not
   memory** — half A removes §D's `2^n x 2^n` array.

## Files

- `ensemble.py` — `LAYER_RULE`, `layers(n)`, `routes()`. The registry entry point.
- `chains.py` — **the production route.** The `Stab(b)`-orbit lumped chains,
  carrying class masses, dense and sparse.
- `gate.py` — reduced vs dense `2^n`, plus the multiplicity-dropping corruption.
  **Nothing in `chains.py` may be quoted before this passes.**
- `phase0.py` — Phase 0 / 0b: production vs the independent oracle, and two
  deliberate corruptions with their margins.
- `spectral.py` — section A: gaps within each ergodic class, `g_out(1)`, the
  parity split, and `n(1-lambda_1)` to `n = 8192`.
- `phase1.py` — exact depth curves, the argmax table with tie counts, the
  reprojection and all-ones guards, floor-and-plateau and the amplitude.
- `readouts.py` — `PATTERN.md` §0.7's three-part self-check (all three run; the
  third had never been run anywhere), §C's `chi^2` bridge, and a gate proving
  this family's `eps_r`/`eps_a` are `shared.notions`' definitions.
- `mixed_eigenvector.py` — **`PATTERN.md` 2.5b, MIXED sector**: the cluster
  projector as trap shell plus bulk profile, the degeneracy identity, the
  doubly-degenerate ladder, two refuted ablations, and `kappa_q` out of the
  projector. Nothing in it is transported from the same-sign file; the two
  forms are set side by side once, as a report.
- `eigenvector.py` — **`PATTERN.md` 2.5b**: the closed-form dominant
  eigenvector, its three checks run together, the untilted ablation, and the
  recurrence route that the `eigh` one needs past `n ~ 300` (below).
- `relative_strong.py` — **`PATTERN.md` §D**: half A (the diagonal collapse,
  re-measured and given teeth against `tests/witness.py`), half B (which
  diagonal, unpadded, both sectors at one depth), the cluster-projector
  amplitude, the depth law, and the reach.
- `additive.py` — **`PATTERN.md` §C**: the additive argmax as its own claim
  with tie counts in named units, floor-and-plateau on `eps_a`, the amplitude
  derived from `u_1` in four ablated levels, and the mixed sector's two-mode
  shape. Also carries the `h = n/4+1` retraction as a measurement.
- `amplitude.py` — Phase 2.5–2.9: the amplitude from the dominant eigenvector,
  the amplitude-vs-curve argmax check, and the composed semi-empirical formula
  with its residual in layers.
- `theory.tex` — the asymptotic formulas: the `q=2` large-`n` summary table and
  the same rows written out at arbitrary `q`.
- `theory_working_notes.tex` — the previous `theory.tex`, kept in full: the
  derivations, structural facts, assumptions, open questions and refuted list
  that the two sections above are drawn from.
- `rank_ablation.py` — the numerical rank-1/rank-2 ablation of
  `additive_strong`, mixed sector: replace the moment operator with the top
  `r` eigenpairs of `mixed_eigenvector.chain_matrix` off `eigh`, everything
  else numerically exact, no closed form. `stage_reproduction` gates the
  weight-only reduction against the orbit-chain exact route at the depths the
  ablation reads; `stage_gap` reports `lambda_1-lambda_2` against the float64
  floor. Writes `results/rank_ablation.json`; plotted by
  `figures/complete_rank_ablation.py`.
- `additive_strong.py` — **the depth law, general `q`** (item 6, 2026-09-02):
  solves `eps_a^mixed(T) = eps` for `T` self-consistently to get `gates/site
  -> K(q) ln(n) + O1(q,eps) + ln(1/eps)/theta_1(q)`, `K(q)` `[D]` and
  `q`-independent in its derivation, `O1` `[F]`/measured per `(q,eps)`.
  `stage_depth_law` reads the coefficient backwards off `additive.mixed_curve`
  (EXACT `lambda_1` via `spectral.weight_chain_gap`, ASYMPTOTIC amplitude
  `mixed_eigenvector.c_additive` — `b_tunnelling`'s exact route underflows
  float64 well below the `n` reached here) and asserts the successive-doubling
  slope converges to `K(q)` within `2%`; `stage_forward_check` calibrates
  `predict_T`'s `O1` at the largest `n` and checks it back down the grid.
  Writes `reference/additive_strong.json`.
- `optimizations.md`, `working_notes.md`, `auditor_suggestions.md`,
  `reference/*.json`, `results/*.json`.

`mixed_eigenvector.py` also carries `additive_strong`'s slope: the tunnelling
splitting (`stage_tunnelling`), `b(n)` derived in two ablation levels with the
`sqrt(pi/2)` refutation (`stage_b_derived`), and the period-`q^2` modulation
(`stage_b_oscillation`). `additive.stage_mixed_conditioning` is the check that
the fitted `b` is not rounding noise.

Scope rule: family-specific only. Anything that generalises goes up to `theory/`
or the shared `OPTIMIZATIONS.md`, with a pointer left behind rather than a copy.

## Reproducing

    /opt/miniconda3/envs/rqc-t2/bin/python families/graphs/complete/phase0.py
    /opt/miniconda3/envs/rqc-t2/bin/python families/graphs/complete/gate.py
    /opt/miniconda3/envs/rqc-t2/bin/python families/graphs/complete/spectral.py
    /opt/miniconda3/envs/rqc-t2/bin/python families/graphs/complete/phase1.py 4 6 8 12 16 20 24 32 40 48 64
    /opt/miniconda3/envs/rqc-t2/bin/python families/graphs/complete/amplitude.py
    /opt/miniconda3/envs/rqc-t2/bin/python families/graphs/complete/eigenvector.py
    /opt/miniconda3/envs/rqc-t2/bin/python families/graphs/complete/mixed_eigenvector.py
    /opt/miniconda3/envs/rqc-t2/bin/python families/graphs/complete/readouts.py
    /opt/miniconda3/envs/rqc-t2/bin/python families/graphs/complete/additive.py
    /opt/miniconda3/envs/rqc-t2/bin/python families/graphs/complete/rank_ablation.py
    /opt/miniconda3/envs/rqc-t2/bin/python figures/complete_rank_ablation.py
    /opt/miniconda3/envs/rqc-t2/bin/python families/graphs/complete/relative_strong.py
    /opt/miniconda3/envs/rqc-t2/bin/python families/graphs/complete/additive_strong.py

Longest is `additive_strong.py` at 60 s (measured; a first version that
recomputed the exact curve inside `stage_forward_check` instead of reusing it
took 119 s, against the 120 s cap); `phase1.py` is next at 37 s; the rest are
seconds. Every one prints a cost prediction covering every stage before it
runs anything.

## The deliverable

    eps_r(T) = A(n) lambda_1(n)^T,   A = (3/4)(n+2),   lambda_1 = 1 - 6/(5n) + 4/(5n^2)

same-sign sector, all-zeros label. Residual against exact, **in layers**:
`-0.264` at `eps = 1e-3` and `-0.241` at `1e-8`, at `n = 256`, shrinking in `n`
from `-3.9` at `n = 16`. **The sign is negative at every `n`** — the truncation
is a lower bound, so the formula under-reports the depth required, which is the
direction that certifies a design which has not been certified.

Box: `q = 2`; `n = 32..256` (amplitude) and `n = 32..8192` (eigenvalue);
`eps` in `[1e-8, 1e-3]`. Nothing was fitted on `n <= 20`, which is inside the
pre-asymptotic plateau.

## Two defects found in `PATTERN.md` §0.7, reported not worked around

1. **`Err` (§0.7) and `eps_a` (§C) differ by exactly 2.** Measured here:
   `eps_r/eps_a` is flat in `T` to `7.2e-9` and equals `sqrt(2 pi A)/2`, not
   `sqrt(2 pi A)`. Residual against the halved form is `O(1/n)`.
2. **§0.7 reading 3 (the slope ratio of exactly 2) has no valid instance on any
   one-gate-per-layer family**, because it needs `lambda_*` to have stopped
   moving with `n` and `graphs/*` gaps decay like `1/n` forever. Measured ratio
   1.31, drifting up. A replacement that survives an `n`-dependent `lambda_*` is
   in `working_notes.md` and is `eps`-independent across three decades.

## A third wall, and it is not either of the two above

`amplitude.dominant_mode` reads `v = phi/sqrt(Pi)` off a dense `eigh`, i.e. an
eigenvector entry `O(n)` nats below the vector's own norm — the correctness
audit's class 2. Its refusal bound at the all-zeros component (`q=2`) reads
`3.2e-09` at `n=128`, `2.2e-01` at `n=256` and `inf` at `n=384`, while the true
error against a second route is `2.5e-11 / 1.8e-11 / 1.0`. **The published
`n=256` amplitude is right; `n=384` would have been silently wrong.** The
all-ones component goes first, at `n=64`. `eigenvector.shoot` — the three-term
recurrence run from each end toward the peak of `pi` — has no such wall and
reaches `n=1024`. Neither this nor `weight_chain_curve`'s `n=2470` implies the
other; they are different resources.

## What is not done

- ~~`b(n)` and `T_0(n)` in `additive_strong`'s form are `[F]`~~ — **`b(n)` is
  `[D]`** (item 6, 2026-09-01); `T_0(n)` is still `[F]` and needs the same
  missing third. What follows is the state as of the two-thirds point, kept
  because the off-shell ratio is what `T_0` still needs
  (`mixed_eigenvector.stage_additive_shape`).
  The blocker named here — "this family does not have the mixed eigenvector" —
  is gone (item 4b). Measured, `q = 2`, `n = 12..24`:
  1. **the `r = 2` truncation IS the curve** — `sum_{i<=2} lambda_i^T u_i(a)
     u_i(b)` in `l1` reproduces `additive.mixed_curve` to `1.0000`, so nothing
     below the cluster is involved and the shape is entirely the two members;
  2. **the on-shell half is closed** — `b` is in the trap shell, so that
     shell contributes `lambda_1^T beta_1^2 + lambda_2^T beta_2^2` with
     `beta_i -> 1/sqrt2`, reproduced to `1.0000`; that is the
     `(lambda_1^T + lambda_2^T)/2` half;
  3. **the off-shell half is not closed.** The naive cross term
     `|a_1 beta_1| (lambda_1^T - lambda_2^T) E_pi|u_bulk|/sqrt(pi(shell))` —
     an exponentially small splitting times an exponentially large trap
     amplitude, which is where the linear `T` comes from — over-predicts by
     `0.81`–`0.90` **and the ratio moves with `T`**, so it is not a constant
     to absorb. What is missing is the trap direction's tail: `t = Pe/||Pe||`
     is `e_{n-1}` only to `O(sqrt(kappa_q/n))`, and its spill into the bulk
     shells adds a `(lambda_1^T + lambda_2^T)` piece off-shell that partly
     cancels the cross term inside the `l1`. **Nothing was fitted to close
     it.** `E_pi|u_bulk| -> sqrt(2/pi)` is settled separately (`q = 2,3,5`,
     `n = 16..256`, ratio `0.9972`–`0.9999` at `n = 256`).
- **`additive_strong`'s depth law is now general-`q` code** (2026-09-02,
  `additive_strong.py`) — closing the board's last two yellow form cells
  (`additive_strong`, `measurable_strong` with it by `prop:meas`) — but the
  leading coefficient `K(q)` is all it derives. `T_0(n)`'s missing third above
  is exactly what would turn the measured `O1(q,eps)` this file reports (not
  `eps`-independent at reachable `n`, §item 6) into a derived one.
- The `O(1)` term of the amplitude. Its leading term is derived
  (`A/n -> 1-q^-2`) and `(3/4)(n+2)`'s `+2` is fitted, `q=2`-only.
- ~~The mixed sector's rank-2 scheme: no projector-based amplitude has been
  built.~~ **Built** — `relative_strong.cluster_amplitude`, and the same
  projector is what `additive.py` reads through an `l1` functional. What is left
  there is the *derivation* of the two constants that functional needs, which is
  the mixed-sector eigenvector this family does not have.
- ~~Why the mixed cluster puts **exactly half** its `L2(pi)` mass on the
  weight-1 Pauli shell.~~ **Answered** by item 4b: that shell's indicator *is*
  one of the cluster's two directions, because its escape rate equals the bulk
  relaxation rate identically. Still a mechanism plus a measurement rather than
  a proof — the perturbative step that gives `kappa_q` is not made rigorous.
- **A retraction lives here**: the recorded mixed additive argmax `h = n/4+1`
  was a padding artefact, wrong by up to `2.5e4`; registry `WC8`. The true
  additive argmax agrees with the relative one in **both** sectors.
- `C/A` for the additive notions is not computed — `PATTERN.md` §C 2.3b says the
  theory does not yet license a route to `C`.
