# All eight notions of 2-design-ness from one object

Status: **plan**, 2026-08-29. Canonical path: `ideas/eight_notions_plan.md` —
refer to it by that path. A rendered copy lives as a Claude artifact
(`claude.ai/code/artifact/388593ce-5510-45f0-9dfd-07816de8dbb8`), which is a
convenience for humans only: it is not in the repo and agents cannot read it.
This file is the source of truth.

Section numbers in Part 1 are cited from code docstrings — **do not renumber**
(§1.2 additive, §1.3 relative, §1.4 measurable).

Verification, both reproducible and in-repo:

| script | what it proves |
|---|---|
| `pm_ensemble/strong_designs_code/verify_identities.py` | Propositions 1 and 2 below (additive error, relative error), from scratch, on a deliberately non-PCG ensemble |
| `pm_ensemble/strong_designs_code/tester_sdp.py` | Proposition 3 (measurable = additive at $k=2$) by solving the tester SDP, with the cone validated against the diamond norm |
| `tools/eight_notions_reference.py` | all eight notions from the definitions at small $n$, by invariant theory and full two-copy operators — the Phase B oracle every later route is gated against (`tests/test_eight_notions_reference.py`) |
| `tools/sector_kernels.py` | the one label-kernel API, both sectors: edge kernel (closed form and moment-tensor derivation), Haar rows, stationary measures, the two structural asserts (`tests/test_sector_kernels.py`) |
| `tools/eight_notions.py` | all eight for any architecture on the full $2^n$: `notions_curve`, `argmax_table`, `crossing_depths`, `decay_amplitudes` (`tests/test_eight_notions.py`) |
| `pm_ensemble/.../strong_pcg/reduced_notions.py` | the same eight for PCG on the lumped $(i,j)$ chain, to $n\sim40$ (`tests/test_reduced_notions.py`) |

Status as of 2026-08-29: **Phases A, B, C, D, E and F (for PCG) are done and
gated.** Phase F's fixed-graph orbit quotients, G (the open theory) and H (the
write-up) remain.
Everything runs in seconds except the opt-in tester SDP (`RCC_SLOW_SDP=1`,
9 min) and the opt-in $q=3$ structural check (`RCC_SLOW=1`, 55 s); the default
`pytest tests/` is 420 tests in 53 s and `test_strong_pcg.py` is 22 s.

---

## 0. The claim in one paragraph

Every one of the eight notions is a functional of a single object: the
**label kernel**

$$\mathcal K^{(p,q)}(\vec b,\vec a)\;=\;\frac{\operatorname{Tr}\!\big[\Pi_{\vec a}\,\Phi^{(p,q)}(\Pi_{\vec b})\big]}{\operatorname{Tr}\Pi_{\vec b}},
\qquad \Pi_{\vec c}=\bigotimes_i\Pi_{c_i},$$

a row-stochastic $2^n\times2^n$ Markov kernel indexed by the minimal projectors
of the local commutant. Two sectors at $k=2$: same-sign $(2,0)$ with
$\Pi_0=(I+S)/2$, $\Pi_1=(I-S)/2$, and mixed $(1,1)$ with
$\Pi_1=|\Omega\rangle\langle\Omega|$, $\Pi_0=I-\Pi_1$. Weak = the same-sign
sector alone; strong = the worst over sectors.

The same-sign kernel **is the operator this repo has been computing since day
one** — `tools.multiplicative_errors_t2.kernel_matrix` is its transpose,
verified. The mixed kernel is the support chain of Parella-Dilmé et al., and
lives so far only in `pm_ensemble/strong_designs_code`.

What changes with this note is the read-out. The repo currently keeps one
number per label — the diagonal $\mathcal K^T(\vec b,\vec b)$ — and throws the
rest of the row away. **Keeping the whole row costs nothing and buys the
additive error, which is also the measurable error.** That answers, at $k=2$,
the question left open at the end of `belkin_2designs.tex`: *"whether similar
formulas exist for additive or measurable error."* Yes to both, and they are
the same formula.

---

## Part 1 — The PM code: how it works, and whether it is right

### 1.1 What it does

`pm_ensemble/strong_designs_code/` implements `pcg_measurable_workplan.md` in
seven phases. The architecture is sound and the layering is good:

| module | role |
|---|---|
| `strong_pcg/moments.py` | the only place operators appear. Builds the Haar 4-copy Weingarten tensor for $U(d)$, obtains **both** sector channels as leg permutations of that *same* tensor, and *derives* the two $4\times4$ per-edge kernels from it rather than hand-writing them. |
| `strong_pcg/chain.py` | the full $2^n$ chain; PCG layer as the exact average over all $(n-1)!!$ matchings via a prefix-sharing recursion; Haar reference rows; TVD, $\chi^2$, relative error. |
| `strong_pcg/lumped.py` | the $(i,j)=(|A_T\cap B|,|A_T\setminus B|)$ chain by sequential-exposure DP. Good to $n\sim40$. |
| `strong_pcg/fasth.py` | the $h=1$ (mixed) and $h\in\{0,n\}$ (same-sign) specialisations, $O(n)$ states, good to $n\sim1000$. |
| `production.py`, `figures.py`, `test_strong_pcg.py` | Phase 7 and the 9-second regression suite. |

The whole suite passes (`0 failures in 9.2s`), including every acceptance gate
in the work order: the fifteen $K_3$ reference numbers to $4\times10^{-8}$
(the table's own rounding), the mixed-sector depths $9,11,12,13$ at
$n=4,6,8,10$, the free $\chi^2$ identity
$\max_A\chi^2(T)=\max_A[\mathcal K^{2T}(A,A)/\pi(A)-1]$ to $7\times10^{-12}$,
lumpability, and the $S_n$ collapse to a spread of $10^{-15}$.

Two independent confirmations that the Phase-0 pipeline is right, both already
noted in the write-up: the mixed edge kernel comes out as the familiar
$(3/5,1/5,1/5)$ support rule of Mele et al., and the same-sign one comes out as
`tools.multiplicative_errors_t2.gate_weights` $=(p,r)=(0.9,0.1)$. I re-checked
the second directly: the spectra of `kernel_matrix(edges,q)` and of the
projector-basis same-sign layer agree to $10^{-10}$ on the 6-cycle.

**Verdict on the machinery: correct.** The reservations below are about what
the output is *called*, and one of them turns out to be a false alarm.

### 1.2 Proposition 1 — the quantity computed is the additive error, exactly

> Let $\mathcal E$ be invariant under independent single-site Haar unitaries on
> both sides. Then for each sector,
> $$\tfrac12\big\|\Phi^{(p,q)}_{\mathcal E}-\Phi^{(p,q)}_{\rm Haar}\big\|_\diamond
> \;=\;\max_{\vec b}\ \operatorname{TVD}\!\big(\mathcal K(\vec b,\cdot),\,\mathcal K_{\rm Haar}(\vec b,\cdot)\big).$$

*Proof.* Write $\Delta=\Phi_{\mathcal E}-\Phi_{\rm Haar}$ and let $L$ be the
per-site local twirl, a conditional expectation onto the local commutant with
$L(X)=\sum_{\vec c}\frac{\operatorname{Tr}[\Pi_{\vec c}X]}{\operatorname{Tr}\Pi_{\vec c}}\Pi_{\vec c}$.
Two-sided local invariance gives $\Delta=L\circ\Delta\circ L$. For any state
$\rho$ on $\mathsf Q\otimes\mathsf R$,
$(L\otimes\mathrm{id})(\rho)=\sum_{\vec b}p_{\vec b}\,\frac{\Pi_{\vec b}}{\operatorname{Tr}\Pi_{\vec b}}\otimes\sigma_{\vec b}$,
so
$(\Delta\otimes\mathrm{id})(\rho)=\sum_{\vec a}\frac{\Pi_{\vec a}}{\operatorname{Tr}\Pi_{\vec a}}\otimes\big(\sum_{\vec b}p_{\vec b}d_{\vec b}(\vec a)\sigma_{\vec b}\big)$
with $d_{\vec b}(\vec a)=\mathcal K(\vec b,\vec a)-\mathcal K_{\rm Haar}(\vec b,\vec a)$.
The $\Pi_{\vec a}$ are mutually orthogonal, so the trace norm splits over
$\vec a$, and
$\tfrac12\|(\Delta\otimes\mathrm{id})\rho\|_1\le\sum_{\vec b}p_{\vec b}\operatorname{TVD}_{\vec b}\le\max_{\vec b}\operatorname{TVD}_{\vec b}$.
Equality at $\rho=\Pi_{\vec b^\*}/\operatorname{Tr}\Pi_{\vec b^\*}$. $\square$

Both structural inputs and the achievability are verified to machine precision,
in both sectors, at several depths, on an ensemble that is *not* PCG. The
diamond norm is by definition the supremum over **parallel** experiments with
an arbitrary reference — exactly Mele's additive error. So

$$\varepsilon_a^{\rm sector}\;=\;2\max_{\vec b}\operatorname{TVD}\;=\;2\cdot\big(\text{what this package calls }\operatorname{Err}_2^{\rm sector}\big).$$

### 1.3 Proposition 2 — the relative error is a max over *pairs*

> The generalized spectrum of $J(\Phi_{\mathcal E})$ relative to
> $J(\Phi_{\rm Haar})$ is exactly the multiset of ratios
> $\mathcal K(\vec b,\vec a)/\mathcal K_{\rm Haar}(\vec b,\vec a)$ over pairs
> with $\mathcal K_{\rm Haar}(\vec b,\vec a)>0$. Hence
> $\varepsilon_r=\max_{\vec b,\vec a}\big|\mathcal K(\vec b,\vec a)/\mathcal K_{\rm Haar}(\vec b,\vec a)-1\big|$.

Verified: the distinct generalized eigenvalues and the distinct kernel ratios
coincide exactly, in both sectors, at every depth tested. This is the
projector-basis restatement of Eq. `mult_error_as_eigenvalue_ratio` of
`belkin_2designs.tex` — the $\pm1$ sign vectors $\vec a,\vec b$ there are our
labels, since $\Pi_{\vec c}=\bigotimes_i(I+(-1)^{c_i}S)/2$.

**The collapse to the diagonal is a same-sign statement.** Theorem 1 of
`belkin_2designs.tex` collapses that max to $\vec a=\vec b$. In the mixed
sector it can fail: on the test ensemble the off-diagonal beats the diagonal by
$5.7\times$ at $T=1$ and $5.1\times$ at $T=3$ (it happens to hold at even $T$).
`chain.relative_error` *used to* take the diagonal only, in both sectors;
Phase A.1 repaired it. For **PCG**
this is harmless — diagonal and pairs agree to the last digit at $n=4,6,8$,
$T\le8$, both sectors — but it is not correct in general and must not be ported
as-is.

**Why even $T$: it is hypothesis (ii), not luck.** Theorem 1 of
`belkin_2designs.tex` has *two* hypotheses — local invariance, and a
positive-semidefinite vectorisation $\operatorname{vec}(\Phi_{\mathcal E}
-\Phi_{\rm Haar})\succeq0$. The witness ensemble satisfies the first at every
depth and the second only at even $T$, and the mixed collapse tracks the second
exactly (measured on `verify_identities`'s own ensemble):

| sector | $T$ | $\lambda_{\min}\operatorname{vec}\Delta$ | collapse |
|---|---|---|---|
| same  | 1, 3, 5 | $<0$ | yes |
| same  | 2, 4    | $0$  | yes |
| mixed | 1, 3, 5 | $<0$ | **no** |
| mixed | 2, 4    | $0$  | yes |

So the mixed sector is not where the collapse is *false*; it is where
hypothesis (ii) is *unprotected*. In the same-sign sector it survives even at
odd $T$, so (ii) is sufficient there but not necessary — the parity split gives
more. And $\Phi=(LG)^TL$ is of the form $X^{\dagger}X$ at even $T$ and nothing
in particular at odd $T$, which is the whole of the even/odd pattern.

**For PCG the collapse is a theorem, not an observation.** $\operatorname{vec}$
of a single Haar gate's channel is an *orthogonal projector* in **both**
sectors ($P^2=P=P^{T}$ to $1.4\times10^{-17}$, rank 2 at $q=2$). A PCG layer is
a convex combination over matchings of tensor products of those, hence
symmetric with spectrum in $[0,1]$; layers are i.i.d., so depth $T$ is its
$T$-th power and stays PSD; and $\Phi_{\rm Haar}$ is the orthogonal projection
onto its unit eigenspace, so $\operatorname{vec}\Delta$ has the $1$s zeroed and
everything else in $[0,1]$ — PSD at every $n$, every $T$, both sectors.
Hypothesis (ii) holds for PCG outright, so the diagonal collapse is proved
there, and the $n=4,6,8$, $T\le8$ pin becomes a regression test rather than the
evidence. This does not weaken the $\mathrm{PT}_2$ argument: positivity does
not *transfer* between sectors, but for PCG each sector's vectorisation is
independently a convex combination of projectors.

Secondary consequence: the suite asserts $\operatorname{Err}_2\le\tfrac12\varepsilon_r$
as an *empirical* invariant. With the pairs form it is a one-liner:

$$\operatorname{TVD}_{\vec b}=\tfrac12\sum_{\vec a}\mathcal K_{\rm Haar}(\vec b,\vec a)\Big|\tfrac{\mathcal K(\vec b,\vec a)}{\mathcal K_{\rm Haar}(\vec b,\vec a)}-1\Big|\le\tfrac12\varepsilon_r
\quad\Longrightarrow\quad \varepsilon_a\le\varepsilon_r
\ \text{\emph{within a sector}}.$$

A factor of two better than the imported "measurable $\le2\times$ relative"
(Lemma 6 of Schuster et al.), and now — via Proposition 3 — it *is* the
measurable-vs-relative comparison, not a proxy for it. **Read across sectors it
is false**: the mixed-sector $2\operatorname{TVD}$ exceeds the same-sign
$\varepsilon_r$ — by a factor that is **below $1$ at $T=1$, crosses $1$ at
$T=2$ or $3$, and settles at $1.79$, $2.79$, $3.31$, $5.12$ for
$n=4,6,8,10$** on PCG at $q=2$ (measured, `tests/test_eight_notions.py`). The
earlier figure of $30$–$500\times$ here was wrong: it is inconsistent with this
note's own §5 numbers, which the same route reproduces to the printed digits.
The ratio does grow with $n$, so the conclusion below is unaffected; the
magnitude is $O(1)$ at every size the exact routes reach. The reason is
structural —
$\Phi_{\rm mixed}=\mathrm{PT}_2\circ\Phi_{\rm same}\circ\mathrm{PT}_2$, and a
partial transpose does not preserve positivity
($\mathrm{PT}_2(|\Omega\rangle\langle\Omega|)=S/q$, eigenvalues $\pm1/q$), so
the CP condition behind the multiplicative error does not constrain the mixed
sector's matrix elements. Consequence: $\varepsilon_r$ cannot certify a strong
design. With the *diagonal*
$\varepsilon_r$ the assertion is false in general; the test ensemble violates
it in the mixed sector at odd $T$, so the test currently passes for a reason it
does not state.

### 1.4 Proposition 3 — measurable error = additive error at $k=2$

The measurable error is a supremum over *adaptive* combs, and that supremum is
an SDP over the tester (co-strategy) cone of Chiribella, D'Ariano and
Perinotti — equivalently the Gutoski–Watrous strategy norm. For a fixed word,
with the two strategies given by their comb Choi operators on the legs
$(X_1,Y_1,X_2,Y_2)$,

$$\operatorname{Err}_{\vec s}=\max\ \operatorname{Tr}[T_0(S_{\mathcal E}-S_{\rm Haar})]
\quad\text{s.t.}\quad
\begin{cases}
T_0\succeq0,\ \Theta-T_0\succeq0\\
\Theta=\Xi_1\otimes I_{Y_2},\quad \Xi_1\succeq0\ \text{on}\ (X_1,Y_1,X_2)\\
\operatorname{Tr}_{X_2}\Xi_1=\Xi_0\otimes I_{Y_1},\quad \Xi_0\succeq0\ \text{on}\ X_1\\
\operatorname{Tr}\Xi_0=1
\end{cases}$$

in half trace distance. $\Xi_1$ is the tester's memory, and it is the only
place adaptivity lives. Restricting to $\Xi_1=\xi\otimes I_{Y_1}$ with $\xi$ a
state on $(X_1,X_2)$ gives the **parallel** cone, whose value is Proposition 1.

> **Proposition 3.** For an ensemble invariant under independent single-site
> Haar unitaries on both sides, the $k=2$ adaptive tester cone attains the same
> value as the parallel one. Hence
> $$\operatorname{Err}_2^{\rm full}=\varepsilon_a=2\max_{\vec b}\operatorname{TVD}.$$

*Proof.* Twirl the tester. The cone is convex and invariant under local
unitaries on each leg, and the objective is invariant because
$S_{\mathcal E}-S_{\rm Haar}$ already lies in the commutant, so the group
average of any feasible point is feasible with the same value. Under
$U\mapsto V_2UV_1$ the comb Choi is conjugated by $V_1^{T}$ on every $X$ leg
and $V_2$ on every $Y$ leg. On $\Xi_1$, which lives on $(X_1,Y_1,X_2)$, that
group acts with **two** copies of $V_1^{T}$ (commutant $\mathrm{span}\{I,S\}$
per site) but only **one** copy of $V_2$ (commutant $\mathrm{span}\{I\}$).
Hence $\Xi_1=\xi\otimes I_{Y_1}$, which is exactly the parallel cone.
$\square$

Numerically confirmed at $n=2$, both sectors, several depths: adaptive $=$
parallel $=$ $\max_{\vec b}\operatorname{TVD}$ to $10^{-8}$. Two gates make
that non-vacuous: the cone reproduces
$\tfrac12\|\mathrm{id}-\mathcal D\|_\diamond=0.75$ exactly at $k=1$, and on a
generic Hermitian objective the adaptive cone beats the parallel one by
33–48%, so the code does encode adaptivity.

**This is a $k=2$ accident.** At $k\ge3$ the memory operator carries two $Y$
copies, its $Y$-commutant is $\mathrm{span}\{I,S\}$, and the argument fails.
Do not quote it for higher moments.

Consequences for the PM package:

* Its $\operatorname{Err}_2^{\rm full}$ **is** the strong measurable error, as
  claimed — and simultaneously the strong additive error, because at $k=2$
  they coincide. The depth tables and the fit
  $T_\epsilon^{\rm mixed}\simeq2.630\ln n+1.352\ln(1/\epsilon)$ stand.
* The write-up's normalisation caveat is resolved and can be deleted. The
  same-sign column no longer needs the missing `strong_irrep_reduction` note,
  and no longer needs Mele's composition-lemma route either: it is a theorem
  with a proof and a numerical check.
* The mixed-sector agreement with Schuster's Prop. 2 is now explained rather
  than coincidental — Prop. 2 is the mixed-sector instance of Proposition 3.

### 1.5 Smaller things

* **The derivation is missing.** `pcg_measurable_workplan.md` points at
  `claude/strong_irrep_reduction_2026-08-28.tex`; it is not in the repo, and
  the Phase-7 write-up says it was unavailable to that run too. §1.2–1.4 now
  supply the three identities in a form that is checked in code.
* **The $(0,2)$ sector is never treated.** Legitimate — it is the complex
  conjugate of $(2,0)$ and PCG is conjugation-invariant — but this should be an
  assertion in `moments.py`, not an unstated assumption.
* **$n=4$ same-sign anomaly** ($h=2$ wins, not $h\in\{0,n\}$) is correctly
  documented and correctly walled off. Keep the warning on any same-sign
  production route.
* **The Markov property is an ensemble property.** $\mathcal K^T=(\mathcal K)^T$
  needs local invariance *between* layers. True for every Haar-gate
  architecture here; false for fixed gate sets. Assert it.
* `haar_row` contains a dead line (`keep = (np.arange(N) & 0)`, immediately
  overwritten). Cosmetic.

---

## Part 2 — The eight notions as functionals of $\mathcal K$

Write $R_{\vec b}=\mathcal K^T(\vec b,\cdot)$ for the row and
$\pi_{\vec b}=\mathcal K_{\rm Haar}(\vec b,\cdot)$ for its Haar reference
(mixed: $\pi(\vec a)\propto(q^2-1)^{|\{i:a_i=0\}|}$, independent of $\vec b$;
same-sign: $\propto\operatorname{Tr}\Pi_{\vec a}$ restricted to the parity class
of $|\vec b|$ — two stationary distributions, not one).

| # | notion | formula | needs | status |
|---|---|---|---|---|
| 1 | **anticoncentration** | $R_{\vec 0}(\vec 0)/\pi_{\vec 0}(\vec 0)-1$, same-sign | one entry | **done** — `anticoncentration_curve` |
| 2 | **spectral gap**, weak | $\lambda_2(\mathcal K^{\rm same})$ | eigenvalue | **done** — `parity_t2.subdominant_eigenvalue` |
| 2′ | **spectral gap**, strong | worst sector of $\lambda_2$ | mixed kernel | trivial after Phase C |
| 3 | **relative**, weak | $\max_{\vec b,\vec a}|R_{\vec b}(\vec a)/\pi_{\vec b}(\vec a)-1|$; collapses to $\vec a=\vec b$ | diagonal | **done at scale** — `graph_multerr_fast` |
| 4 | **relative**, strong | same, worst sector; **no diagonal collapse in mixed** | full pair max | new; cheap |
| 5 | **additive**, weak | $2\max_{\vec b}\operatorname{TVD}(R_{\vec b},\pi_{\vec b})$, same-sign | the whole row | new; nearly free |
| 6 | **additive**, strong | same, worst sector | mixed rows | **already computed** ($\times2$) |
| 7 | **measurable**, weak | $=$ #5, by Proposition 3 | nothing extra | **follows** |
| 8 | **measurable**, strong | $=$ #6, by Proposition 3 | nothing extra | **follows** |

**All eight are exactly computable, with no SDP in the production path.** The
tester SDP is now a *validation oracle*, not a solver: it is what certifies
that #7 = #5 and #8 = #6, at small $n$, and it is cheap there.

### Why #5 is nearly free

`tools.multiplicative_errors_t2` is **column-stochastic** (sources are columns;
verified, column sums $=1$). A label's state starts as a delta and stays a
probability vector forever — it *is* $R_{\vec b}$. The existing routes read off
a single component and discard the rest. Keeping the vector and forming
$\sum_{\vec a}(R_{\vec b}-\pi_{\vec b})^+$ adds one $O(2^n)$ reduction per
depth to a step that already costs $O(|E|2^n)$.

---

## Part 3 — The plan

**Correctness first, speed second.** The ordering below reflects that: get every
notion right on the full $2^n$ state space, validated against a brute-force
oracle, before touching any symmetry reduction. The lumped-state and orbit
machinery is a *later* optimisation, and its absence costs only reachable $n$.

Each phase has a gate. Do not start $k+1$ before $k$'s gate is green; keep
every phase alive as a regression oracle.

### Phase A — relabel and repair `strong_designs_code`

1. **done** — `chain.relative_error` now takes the max over pairs, with
   `diagonal_relative_error` kept so the collapse is tested rather than
   assumed, and both the PCG collapse and the counterexample pinned.
2. **done** — `moments.py` asserts conjugation invariance and inter-layer local
   invariance; `verify_identities.py` runs as Phase $-1$ of the suite.
3. **done** — `pcg_measurable_2026-08-28.tex` and the package README carry
   §1.2–1.4; the title is back to *measurable*, now that Proposition 3 makes it
   true in both sectors rather than only the mixed one.
4. **done** — `tester_sdp.py` grew a `run_checks(report, ...)` in the same
   shape as `verify_identities.run_checks`, and `test_strong_pcg.phase_a4`
   folds it in behind `RCC_SLOW_SDP=1`. It skips (loudly, not silently) when
   the flag is off or `cvxpy` is absent. `cvxpy` is now installed here and the
   gate has been run end to end: **adaptive $=$ parallel $=$ $\max_b$ TVD in
   both sectors at $T=1,2$**, with the two non-vacuity gates green (the $k=1$
   cone reproduces $\tfrac12\|\mathrm{id}-\mathcal D\|_\diamond=0.75$
   exactly, and the adaptive cone beats the parallel one by 33–48% on generic
   objectives). Proposition 3 is now certified in-repo rather than asserted.
   Suite with the gate on: 0 failures in 539 s; without it, 22 s.

**Gate.** Suite green; every production number unchanged. *(Met.)*

### Phase B — the small-$n$ exact oracle — **done** (2026-08-29)

`tools/eight_notions_reference.py`, gated by `tests/test_eight_notions_reference.py`
(41 tests, 8 s). Deliberately slow and obviously correct, and — the point —
independent of everything it validates: its twirls come from invariant theory
rather than the Weingarten tensor, its operator route builds $\Pi_b$ on the
full $n$-site two-copy space and pushes it through the circuit gate by gate,
and its Haar reference is the global $n$-site twirl rather than a closed form.

Two routes, cross-checked against each other: `kernel_from_operators`
($n\le5$, assumes no factorisation and no matrix power) and `layer_kernel`
($n\le10$, the factorised route). `eight_notions()` returns all nine entries
(the eight, with the gap split weak/strong).

**Gate — met.** The fifteen $K_3$ numbers to $4\times10^{-8}$ (the table's own
rounding); Propositions 1 and 2 at $n=2$, both sectors, $T\le3$, on the
local-Haar sandwich (at $n=2$ every Haar-*gate* architecture is already exactly
Haar, so a sandwich ensemble is needed to make them non-vacuous) — and the six
TVDs reproduce `verify_identities.py` to all printed digits by a completely
separate route; `strong_designs_code`'s PCG kernels and both functionals at
$n=4,6,8$, $T\le8$, to $10^{-15}$; and `graph_multerr_fast` on the triangle,
the 4-path and the 4-star to a relative $10^{-12}$. Proposition 3 is skipped,
not asserted: it is the tester SDP and `cvxpy` is not installed in this env.

Also checked, because the oracle can and the reduced routes cannot: $K^T=(K)^T$
built two ways ($10^{-15}$), and $\Phi=L\circ\Phi\circ L$ on the sandwich.

**Two bugs it caught, both latent:**

* **The mixed sector's all-ones row.** That label is the *identity* Pauli, which
  the global twirl fixes, so its Haar reference is $\delta_b$ — not
  $\pi_{\rm supp}$. The closed form returns $\pi_{\rm supp}$ there and is
  wrong by exactly $1.0$. Harmless today only because `valid_rows` excludes the
  row everywhere it is used; `strong_pcg.chain.haar_row` has the same hole and
  the same guard. Anything that reads that row directly will get a wrong answer
  quietly, so fix it there before Phase C moves `haar_row` into `tools/`.
* **`K_Haar(b,a) > 0` as a support test.** The reference built from the
  definition computes its zeros as traces and lands on $\pm10^{-17}$; a bare
  `> 0` admits those and the ratio is noise. It produced a spurious
  $\varepsilon_r=1.078$ on PCG at $n=2$, where the true value is exactly $0$.
  Use a relative tolerance (`support_mask`). The closed-form route has exact
  zeros and is safe, so this bites only where the reference is computed.

One clarification the oracle forced, worth carrying into Phase E: the pair
ratio and the generalized spectrum must range over **every** row, not
`valid_rows`. The mixed sector's absorbing row contributes a genuine
generalized eigenvalue $1$, and dropping it makes the multiset disagree with
the Choi spectrum. It contributes $|1-1|=0$ to $\varepsilon_r$, so no error
functional changes.

### Phase C — one kernel API in `tools/` — **done** (2026-08-29)

`tools/sector_kernels.py`, gated by `tests/test_sector_kernels.py` (94 tests,
4 s with the one 55 s check made opt-in behind `RCC_SLOW=1`).
`strong_pcg/moments.py` is now a re-export shim, so the PM package keeps its
import path; `chain.haar_row` / `chain.valid_rows` moved here too.

Three things came out of building it that the plan did not anticipate:

* **`edge_kernel` needed splitting.** `moment_tensor(q^2)` has $(q^2)^8$
  entries — 64 KB at $q=2$, 344 MB at $q=3$, **34 GB at $q=4$** — so the
  derivation cannot be the production path. `edge_kernel_from_moments` is the
  derivation, capped at $q\le3$; `edge_kernel` is the closed form it implies,
  valid at any $q$, and the same-sign entries are taken from `gate_weights`
  rather than recomputed so that every existing curve reproduces *bit for
  bit*. The two are pinned equal at $q=2,3$, and against the Phase B oracle's
  invariant-theory route as well. The structural asserts inherit the $q$ cap
  and **raise** above it rather than quietly passing.
* **The conjugate sector must not get a closed form.** `edge_kernel(q,'conj')`
  raises on purpose: a closed form returning the same array as `'same'` would
  make `conjugation_residual` a tautology. It is derived, at
  `edge_kernel_from_moments`.
* **The two appliers point in opposite directions**, and Phase D walks into it
  if the direction is taken on faith. `multiplicative_errors_t2.kernel_matrix`
  carries **rows** ($K^t(b,\cdot)$, a probability vector);
  `multiplicative_errors_t2.apply_transfer_operator` is its **transpose** and
  carries columns, which are *not* probability vectors. They agree on the
  $b$-th component — all any existing route reads, since
  $\mathrm{diag}(M^t)=\mathrm{diag}((M^T)^t)$ — which is why the difference has
  never mattered and why `tests/test_kernels.py` already pinned it. The new
  general applier is `sector_kernels.apply_row_transfer`, named for the
  direction it carries.

**Gate — met.** `sector='same'` reproduces `kernel_matrix` bit for bit on the
4-path, triangle and 4-star at $q=2,3$; both sectors equal the Phase B oracle's
layer kernel and Haar reference (including the global-twirl route, which is
what catches the mixed absorbing row); PCG reproduces `strong_designs_code` at
$n=4,6,8$; and the shared-spectrum corollary of §5 is a free regression check
that passes as a full multiset match.

Original spec: `SECTORS=('same','mixed')`,
`edge_kernel(q, sector)` (moved from `strong_pcg/moments.py`, still derived
from the moment tensor), `haar_row(n, q, sector, b)`,
`stationary(n, q, sector)`. Then thread `sector='same'` through
`apply_transfer_operator` / `kernel_matrix`.

Structural differences to respect:

| | same-sign | mixed |
|---|---|---|
| conserved | parity of $|\vec b|$ → two blocks | nothing; an **absorbing** state ($\vec a=\vec 1$, the identity Pauli) |
| stationary | $\pi\propto s^{|x|}$, $s=\frac{q-1}{q+1}$, per parity block | $\pi_{\rm supp}\propto(q^2-1)^{|A|}$, single |
| reversible | yes | yes (heat-bath, Mele Lemma 5) |
| extra lumping | none | rows $00,01,10$ are **identical**, so the chain lumps to supports automatically — the mixed sector is strictly *easier* |

**Gate.** `sector='same'` reproduces every current curve bit-for-bit;
`sector='mixed'` on PCG reproduces `strong_designs_code` to $10^{-12}$ at
$n=4,6,8,10$; both agree with Phase B.

### Phase D — all eight notions, full-space routes only — **done** (2026-08-29)

`tools/eight_notions.py` (`notions_curve`, `argmax_table`, `crossing_depths`,
`decay_amplitudes`) and `multiplicative_errors_t2.row_histories`, gated by
`tests/test_eight_notions.py` (72 tests, 30 s). Both gates met: every notion
matches the Phase B oracle at $n\le5$ against **both** its routes, including
the operator one that assumes neither factorisation nor $K^T=(K)^T$; and
$\varepsilon_a\le\varepsilon_r$ holds within each sector at every $n$, family
and depth tested.

Two deviations from the spec, both deliberate. `row_histories` went into
`multiplicative_errors_t2` only, not `fast_histories`: the latter's whole
apparatus — symmetrised basis, parity blocks, early retirement — is
diagonal-specific, and retirement in particular has no per-label monotone key
for a row functional. That is Phase F. And the exhaustive label sweep caps at
$n=12$, not $n\lesssim20$: the max over *all* $2^n$ labels needs the whole
$2^n\times2^n$ matrix, which is 2 GB of live float64 at $n=12$. A single label
still reaches larger $n$ through the sparse `row_histories`.

**The answer to this phase's question: yes, the structure differs, and
decisively.** On every fixed graph the additive/measurable argmax and the
relative argmax disagree over most of the depth range — on the 8-path at $T=6$
the additive error is worst at the weight-2 label `10000001` (the two ends)
while the relative error is worst at weight-5 `10101101`; on the complete graph
at $T=10$ the additive picks all-zeros and the relative all-ones. They converge
only as $T\to\infty$. The mechanism is the one predicted: the TVD weights the
whole row by the Haar measure, the diagonal ratio does not. **PCG is the
exception** — its $S_n$ symmetry leaves the extreme shells as the only
candidates and the two agree.

**Two structural facts the sweep turned up.**

* **PCG's same-sign row TVD is exactly degenerate under $\vec b\to\neg\vec b$**
  (to $0.0$, not to $10^{-15}$), so $h=0$ and $h=n$ always tie and every
  argmax there comes in a pair. A bare `argmax` reports all-zeros here and
  all-ones in `strong_designs_code`'s tables *from identical numbers*.
  `notions_curve` therefore reports a **tie count** alongside the argmax. The
  degeneracy is PCG-specific: every fixed graph breaks it, in both sectors, so
  no reduced route may assume it.
* **The $n=4$ same-sign anomaly, reproduced independently and sharpened.** The
  argmax is a weight-2 label, and the tie count says *all six* weight-2 labels
  attain it — there is no canonical "the" worst label there at all. Keep the
  warning on any same-sign production route.

Original spec: add `row_histories` to `fast_histories` /
`multiplicative_errors_t2`: return
the whole row, hence $\operatorname{TVD}(R_{\vec b},\pi_{\vec b})$ and the pair
ratios, alongside the existing diagonal. Use
$\operatorname{TVD}=\sum(p-\pi)^+$ throughout — no cancellation, so float64 is
safe. Then evaluate all eight for every architecture the full-space route
reaches ($n\lesssim20$): graphs, brickwork, complete, star, PCG.

Do **not** touch `complete_graph_t2`, `bipartite_t2`, `sector_t2` or
`fast_architectures` in this phase. Their lumped states would need class
multiplicities to give a correct TVD, and getting that wrong is the failure
mode that looks plausible. That work is Phase F.

**Gate.** Everything matches Phase B at $n\le8$. $\varepsilon_a\le\varepsilon_r$
**within each sector** (a theorem, §1.3, so a violation there is a bug) — but
*not* across sectors: the mixed-sector $2\operatorname{TVD}$ exceeds the
same-sign $\varepsilon_r$ from $T\ge3$ (§1.3 for the measured factors), because
$\Phi_{\rm mixed}=\mathrm{PT}_2\circ\Phi_{\rm same}\circ\mathrm{PT}_2$ and a
partial transpose does not preserve positivity, so the CP condition behind the
multiplicative error does not constrain the mixed sector's matrix elements.
Consequence worth stating in the paper: $\varepsilon_r$ cannot certify a strong
design. Label retirement, if reused, is re-derived for the TVD rather than
inherited from the diagonal.

**The question this phase answers.** For the multiplicative error the repo's
headline finding is that the optimal experiment is *not* always the collision
one — the star graph separates anticoncentration depth from 2-design depth, and
open-boundary brickwork prefers "entangled boundaries". Does the additive /
measurable error have the same optimal-label structure? The argmax $\vec b$
over depth, per family, per notion, is the figure to make. My prior: it
differs, because the TVD weights the whole row by the Haar measure while the
diagonal ratio does not, and the same-sign row max already sits at
$h\in\{0,n\}$ for PCG where the relative-error max sits at $h=0$ alone.

### Phase E — strong relative error, and the $\Omega(n)$ constant — **done** (2026-08-29)

Both routes are in place and cross-checked: the direct pair max
(`eight_notions.row_functionals`) and the generalized Choi spectrum
(`eight_notions_reference.check_proposition_2`, which is Proposition 2 and is
gated at $n\le3$ where the superoperator is affordable).

**Crossing depths to $\varepsilon=0.01$**, exact, `crossing_depths`:

| family | notion | $n=4$ | $6$ | $8$ | $10$ |
|---|---|---|---|---|---|
| PCG | additive $=$ measurable, strong | 10 | 12 | 13 | 14 |
| PCG | relative, strong | 12 | 18 | 21 | 24 |
| brickwork | additive $=$ measurable, strong | 6 | 10 | 13 | 15 |
| brickwork | relative, strong | 7 | 13 | 20 | 25 |
| complete | additive $=$ measurable, strong | 20 | 39 | 59 | 77 |
| complete | relative, strong | 26 | 58 | 94 | 135 |

(One gate per layer for `complete`, one full matching for PCG, one half-layer
for brickwork — the repo's usual conventions, not a common axis.)

**The finding, and it is sharper than the plan asked for.** A fit to four
crossing depths at $n\le10$ cannot separate $\log n$ from $n$ — both fit. So
don't fit the depths; fit the **amplitude**. The two sectors are similar
($\Phi_{\rm mixed}=\mathrm{PT}_2\Phi_{\rm same}\mathrm{PT}_2$), so they share
a spectrum, and both strong notions decay at **the same rate** $\lambda_2$ —
verified, the plateau of $C(T)=\text{notion}(T)/\lambda_2^T$ holds to
$10^{-3}$ or better. The entire depth separation is therefore in $C$:

$$T_\varepsilon=\frac{\ln C(n)+\ln(1/\varepsilon)}{\ln(1/\lambda_2)}.$$

Measured on PCG at $q=2$:

| $n$ | 4 | 6 | 8 | 10 |
|---|---|---|---|---|
| $C_{\rm additive}$ | 2.71 | 5.16 | 13.2 | 38.8 |
| $C_{\rm relative}$ | 13.7 | 112 | 1000 | 10591 |
| ratio | 5.06 | 21.8 | 76.0 | 272.7 |

$\ln C_{\rm rel}$ is linear in $n$ with slope $1.11$/site (residual $0.08$);
$\ln C_{\rm add}$ grows about **four times more slowly**. With
$\lambda_2=0.549$ that gives

$$T_\varepsilon^{\rm rel}\;\simeq\;1.85\,n+1.67\ln(1/\varepsilon)\quad\text{layers},$$

which reproduces the directly measured crossings ($18,21,24$ at $n=6,8,10$) to
within one to two layers, by a different code path. **This is the constant in
Prop. 3 of Schuster et al., measured.**

*Caveat, stated because the fit invites over-reading.* At $n\le10$ the exact
route alone cannot show $\ln C_{\rm add}\sim\ln n$ rather than $\sim n$; that
the additive notion really is $O(\log n)$ rests on `strong_pcg.fasth` /
`lumped`, which reach $n\sim1000$ and give
$T\simeq2.630\ln n+1.352\ln(1/\varepsilon)$. What the exact route adds is that
the two amplitudes grow at rates differing by $4\times$ per site, so they
cannot share an asymptotic form. Closing this properly is Phase F's job.

**A numerical trap this turned up, worth trap-numbering.** The row TVD
$\sum_a(p-\pi)^+$ has no cancellation *in the sum*, but each term is a
difference of two $O(\pi_a)$ numbers, so the curve is roundoff below
$\sim2^n\varepsilon_{\rm mach}$ ($2\times10^{-13}$ at $n=10$). Worse, roundoff
is not monotone: read deep enough and it drifts back *above* that floor while
being pure noise — at $n=4$, depth 90, the amplitude comes back as
$2.6\times10^{9}$ and passes a floor check. `decay_amplitudes` therefore
enforces **both** the floor and the plateau, and the plateau is the one that
catches it.

### Phase F — restore the symmetry reductions — **done for PCG** (2026-08-29)

`pm_ensemble/strong_designs_code/strong_pcg/reduced_notions.py`, gated by
`tests/test_reduced_notions.py` (31 tests, 55 s). Item 1 (lumped states) and
item 3 (the deep tail) are done; item 2 (orbit quotients for *fixed graphs*) is
not — see below. **Gate met:** every notion agrees with Phase D at
$n=4,6,8,10$, and the TVD additionally reproduces the package's own
`lumped.curve` at every $h$.

**The reduction rests on three things, and all three are tested, not assumed.**

* **Multiplicities cancel — for the ratio.** Trap 12 is about forgetting
  $\binom{h}{i}\binom{n-h}{j}$ in a lumped TVD. For the pair ratio the state
  and the reference carry the *same* factor, so
  $\mathcal K(\vec b,\vec a)/\mathcal K_{\rm Haar}(\vec b,\vec a)=P[i,j]/{\rm ref}[i,j]$
  and the multiplicity never appears. This is what makes $\varepsilon_r$
  lumpable at all. It needs $\mathcal K^t(\vec b,\cdot)$ constant on classes —
  true because the start is $\mathrm{Stab}(B)$-invariant and the PCG layer
  commutes with $S_n$, so it is a statement about *this architecture*.
* **Max over rows is max over $h$**, same source. Checked directly: the
  relative spread of both functionals within an $h$-class is $<10^{-11}$.
* **The lumped chain is reversible** with respect to `haar_ij`. Verified to
  $10^{-14}$, and it is what licences the next item.

**The deep tail, item 3 — and it wanted no logs.** Reversibility turns
$P\mapsto PM$ into $r\mapsto Mr$ for $r=P/{\rm ref}$, and $M\mathbf 1=\mathbf 1$,
so $u=r-1$ evolves as $u'=Mu$. Every notion reads off $u$ directly
($\varepsilon_r=\max|u|$, ${\rm TVD}=\sum{\rm ref}\,u^+$, and the diagonal entry
is the multiplicative error the repo has always computed). *Not* a
cancellation-free scheme — $u$ has mixed signs — but the one subtraction
against the reference happens **once, exactly, in the initial condition**
instead of once per depth against a decayed $P$. Floor measured at $n=12$:
clean from $10^6$ down to $1.6\times10^{-12}$ at depth 60, freezing at
$4.6\times10^{-15}\approx20\,\varepsilon_{\rm mach}$, **independent of $n$** —
against the full-space route's $2^n\varepsilon_{\rm mach}$, which dies near
depth 35. That floor is what made Phase E's amplitude fit possible at all.

**Argmax structure, stable in $n$** (and the licence for item 2's PCG
analogue): same-sign is worst at $h\in\{0,n\}$, always tied; mixed at $h=1$,
always unique; the mixed sector dominates at every $n$ and depth tested. So
`crossing_depths(hs=...)` can hand over to the $O(n)$-state shell chains of
`fasth` / `fastchains` — not needed yet, since all-$h$ reaches $n=36$ in 17 s.
Note the tie count must **not** be read below the floor: every class ties at
roundoff, and a naive count there reports "all $n+1$ classes are optimal".

**What Phase E asked for, now answered decisively.** Crossing depths to
$\varepsilon=0.01$, exact:

| $n$ | 12 | 16 | 20 | 24 | 28 | 32 | 36 |
|---|---|---|---|---|---|---|---|
| additive $=$ measurable, strong | 15 | 15 | 16 | 16 | 17 | 17 | 17 |
| relative, strong | 26 | 31 | 36 | 42 | 48 | 53 | 59 |

Linear fit to the relative row: $1.384\,n+8.93$, max residual **0.61** — inside
the $\pm1$ granularity of an integer crossing — against **2.82** for a $\ln n$
fit. The additive row is the other way round (0.39 for $\ln n$, 1.32 for
linear). Two-parameter, over $n=12..32$ and five $\varepsilon$:

$$T_\varepsilon^{\rm rel}\simeq1.40\,n+1.28\ln(1/\varepsilon)+2.0,\qquad
T_\varepsilon^{\rm add}\simeq2.32\ln n+1.52\ln(1/\varepsilon)+1.9,$$

max residual 1.07 and 0.82 layers. The additive fit is consistent with the
package's independent $2.630\ln n+1.352\ln(1/\varepsilon)$ from $n\sim1000$.

And the mechanism, which is the sharp form: both notions decay at **the same**
rate $\rho$, and over $n=8..36$

$$\ln C_{\rm rel}\simeq1.373\,n-4.28\ (\text{resid }0.39;\ \ln n\ \text{fit }4.11),\qquad
\ln C_{\rm add}\simeq4.80\ln n-7.01\ (\text{resid }0.44;\ n\ \text{fit }1.38).$$

Exponential against polynomial at one and the same rate — so relative is
$\Omega(n)$ and additive is $O(\log n)$, and at $n\le10$ (Phase E) *both* fits
were admissible for each. A free by-product: $\rho$ falls to $0.4293$ at
$n=36$, an independent check on $\lambda_*=2/(q^2+1)+O(1/n)=0.4+O(1/n)$ from
the Koenigs work. Using $\rho\to0.4$ exactly, the asymptotic constants are
$\alpha\to1.373/\ln(1/0.4)=1.50$ and $\beta\to1/\ln(2.5)=1.09$; the finite-$n$
fit above sits below that because $\rho$ is still falling.

*One caution on the $\alpha$ value.* Fractional (interpolated) crossings give
$\alpha=1.402\pm0.03$, integer crossings $1.384$, the amplitude route
$1.373/\ln(1/\rho)$. $2\ln2=1.3863$ sits inside that spread, but the local
slope of $\ln C_{\rm rel}$ at $n=32..36$ is $1.359$ and *falling*, so the
agreement is a coincidence of the small-$n$ window, not an exact value. Do not
quote $2\ln q$.

**Not done.** Item 2 for *fixed graphs* — $\mathrm{Stab}(\text{label})$ orbit
quotients in `sector_t2` / `complete_graph_t2` / `bipartite_t2` /
`fast_architectures`. Everything above is PCG, whose $S_n$ symmetry is what
makes the $(i,j)$ lumping exact; a fixed graph has a much smaller stabiliser
and needs the orbit machinery instead. The Phase D finding that the additive
and relative argmaxes *differ on every fixed graph* means the retirement
heuristic cannot be inherited either, exactly as the Phase D gate warned.

Original spec — one notion at a time, each gated against Phase D's full-space
answer at overlapping $n$:

1. lumped states with class multiplicities — pattern to copy is
   `strong_pcg/lumped.py`, which already carries $\binom{h}{i}\binom{n-h}{j}$;
2. orbit / `Stab(label)` quotients for the row functionals (note the standing
   warning in `sector_t2`: it is $\mathrm{Stab}(\text{label})$, not
   $\mathrm{Aut}(G)$);
3. log-space carriage where the deep tail matters, as `complete_chain_curve`
   already does.

**Gate.** Exact agreement with Phase D wherever both run; no notion promoted to
a reduced route until it has one.

### Phase G — the open theory

* **$k\ge3$.** Proposition 3 fails there, by an identifiable mechanism: the
  memory operator carries two $Y$ copies, so its commutant is
  $\mathrm{span}\{I,S\}$ rather than $\mathrm{span}\{I\}$. Is the adaptive gap
  actually non-zero at $k=3$, and how big? `tester_sdp.py` extends to $k=3$ at
  $n=2$ — a bigger but still small SDP — and it is the natural sequel. A
  non-zero gap there would be the first quantitative statement about how much
  adaptivity is worth against a design.
* **A mixed-sector anticoncentration.** There is no canonical definition.
  Propose $\vec b$ = the weight-one Pauli row, the mixed sector's own worst
  case and the one the production run already uses; say plainly that it is a
  definition, not an import.
* **The gap-to-TVD conversion.** Worth stating once, in the paper: it costs
  $\sqrt{1/\pi_{\min}}\sim2^n$, so a constant gap only certifies $T=O(n)$; the
  $O(\log n)$ truth lives in the *amplitude*. Same moral as `findings.md` §2.5
  and Mele's App. A.2.2, reached independently.

### Phase H — write-up

`claude/eight_notions_<date>.tex`: Propositions 1–3 with their verifications;
the Part 2 table; depth-vs-$n$ for all eight notions on one axis for PCG, the
complete graph, the star and brickwork; the argmax-label structure per notion.
Frame it as the sequel `belkin_2designs.tex` asks for in its own final section —
its open question is answered, and the answer is that additive and measurable
coincide at $k=2$ and are both the row TVD of an object the paper already
computes the diagonal of.

---

## 4. Traps, carried forward and added to

The eight in `pcg_measurable_workplan.md` all still apply. Additions:

9. **Do not port `relative_error` across sectors.** The diagonal collapse is a
   same-sign theorem (§1.3).
10. **Proposition 3 is $k=2$ only.** At $k\ge3$ adaptivity may genuinely help,
    and additive $\ne$ measurable again. Never quote the equality for $t>2$.
11. **The mixed sector has an absorbing state**, the same-sign sector has a
    conserved parity. Neither route's reference row is the other's.
12. **Class multiplicities.** Any lumped route reports a TVD that is wrong by
    the multiplicities if you forget them, and wrong *plausibly*. This is why
    the lumping is Phase F and not Phase D.
13. **$\mathcal K^T\ne(\mathcal K)^T$ without inter-layer local invariance.**
    Fine for every Haar-gate architecture here; a silent disaster for a fixed
    gate set.
14. **$t>2$ is out of scope.** Every reduction in this repo rests on the
    per-site commutant being two-dimensional. At $t>2$ the irreps stop being
    one-dimensional and the Choi matrix is only block-diagonal.

---

## 5. Merged from `theory/claude/additive_vs_measurable_2026-08-29.tex`

That note was written in parallel and reaches Proposition 1 independently (same
statement, different non-PCG test ensemble, agreeing numbers). Its §2 is the
source of the $\mathrm{PT}_2$ result folded into §1.3 above. Five further items
are taken from it, and two corrections go back.

**Taken.**

* **The squeeze.** If $\varepsilon_r<\operatorname{TVD}^{\rm mixed}$ then
  $\varepsilon_m^{\rm same}\le2\varepsilon_r<2\operatorname{TVD}^{\rm mixed}
  =\varepsilon_m^{\rm mixed}$, so the same-sign branch cannot reach the maximum
  whatever its adaptive value is. This gives
  $\varepsilon_m^{\rm strong}=\varepsilon_a^{\rm strong}$ for PCG past a few
  layers **without** the adaptive collapse. Proposition 3 supersedes it — the
  collapse holds for any locally invariant ensemble at any depth — but keep the
  squeeze as an independent cross-check, since it routes around Proposition 3
  entirely.
* **Tier B for $k\ge3$.** Once the tester is twirled, the adaptive optimisation
  is classical, and the object it needs is the *joint two-slot* label kernel
  $P(a_1,a_2\mid b_1,b_2)$ — a finite contraction of the same moment tensor —
  rather than the one-slot $\mathcal K$. Labels per site grow as the number of
  leg pairings, $2,6,24$ at $k=2,3,4$, i.e. $(k!)^n$: the cost degrades in $k$,
  not in $n$. This is the route for Phase G, and it needs no SDP.
* **The adaptive value is cheap even where adaptivity is live.** With
  $b_2=f(a_1)$ the objective separates, $\max_f=\sum_{a_1}\max_{b_2}(\cdots)$ —
  one maximisation per branch, no tree search over strategies. (This computes
  the adaptive *value*; it is not the collapse.)
* **What licenses "max over two sectors".** The supremum runs over $4^k$
  orientation words. Conjugation invariance is automatic for Haar gates;
  transposition invariance holds exactly when the reversed architecture has the
  same distribution — time-reversal symmetry — which is automatic for i.i.d.
  layers. Together they collapse the 16 words at $k=2$ to the two sector
  classes. So time-reversal symmetry is not a speedup; it is what makes
  "$\max$ over two sectors" the genuine supremum.
* **The two sectors share a spectrum.** An immediate corollary of
  $\Phi_{\rm mixed}=\mathrm{PT}_2\circ\Phi_{\rm same}\circ\mathrm{PT}_2$ with
  $\mathrm{PT}_2$ an involution: the layer kernels are similar. **Verified** on
  PCG — the full $2^n$ eigenvalue multisets match exactly at $n=4,6,8$ (5, 7 and
  13 distinct values). Free regression check for Phase C. The $\ln n$ depth gap
  between the notions is therefore entirely a prefactor effect.

**Corrections going back.**

* **The squeeze crossover table is off at small $T$, because it used the
  all-zeros label for $\varepsilon_r$.** The squeeze needs the *max-over-labels*
  weak relative error, which is what Lemma 6 of Schuster et al. bounds against.
  `anticoncentration_curve` carries the all-zeros label only, and that label is
  the argmax just for $T\ge3$. Measured: at $n=6$, $T=2$ the all-zeros label
  gives $0.631<\operatorname{TVD}^{\rm mixed}=0.666$ (squeeze appears to hold)
  while the true $\varepsilon_r=0.836>0.666$ (it does not); the argmax there is
  a weight-2 label. First $T$ with the squeeze is **3** at $n=6$, not 2, and
  **4** at $n=8$. At $n=4$ the squeeze never holds, out to $T=12$ at least — so
  it fails outright at the one $n$ that is already anomalous in the same-sign
  sector.
* **Its open items 1 and 4 are closed by Proposition 3.** Item 4 asks whether
  $\varepsilon_m^{\rm same}=\varepsilon_a^{\rm same}$ can fail for some locally
  invariant ensemble: it cannot, at $k=2$. Its Step 3 correctly identifies the
  asymmetry — mixed-sign queries fuse into one round, same-sign are genuinely
  two — but draws the wrong conclusion from it. Two-roundness does not save
  adaptivity, because the twirl empties the memory: $\Xi_1$ carries only one
  $Y$ copy, so its commutant is $\mathrm{span}\{I\}$. And `cvxpy` installs fine;
  the SDP is solved.

**Not in that note, and worth keeping:** Proposition 2 (relative error as a max
over pairs, equal to the generalized Choi spectrum) and the mixed-sector
counterexample to the diagonal collapse.

### 5.1 All of it, checked in code

`pm_ensemble/strong_designs_code/test_plan_claims.py` — 26 checks, 0.9 s. Two of
them produced results rather than confirmations.

**The $k=2$ accident, made exact.** The $k$-slot tester memory $\Xi_{k-1}$ lives
on $(X_1,Y_1,\dots,X_{k-1},Y_{k-1},X_k)$: $k$ copies of $X$, $k-1$ of $Y$. The
per-site commutant is $\dim_X\cdot\dim_Y$; the parallel cone is the subalgebra
with the $Y$ part forced to $\mathrm{span}\{I\}$, of dimension $\dim_X$. Both are
ranks of Gram matrices of permutation operators, so they are exactly computable
for every $k$:

| $q$ | $k$ | $\dim_X$ | $\dim_Y$ | memory | parallel | collapses? |
|---|---|---|---|---|---|---|
| 2 | 2 | 2 | **1** | 2 | 2 | **yes** |
| 2 | 3 | 5 | 2 | 10 | 5 | no |
| 2 | 4 | 14 | 5 | 70 | 14 | no |
| 3 | 2 | 2 | **1** | 2 | 2 | **yes** |
| 3 | 3 | 6 | 2 | 12 | 6 | no |
| 3 | 4 | 23 | 6 | 138 | 23 | no |

The whole of Proposition 3 turns on $\dim_Y=1$, i.e. on $k-1=1$. The gap opens
by a factor 2 at $k=3$ and 5 at $k=4$, per site — so at $k=3$ the adaptive cone
is $2^n$ times larger than the parallel one, and expecting a gap is reasonable.

**Which sector dominates (trap 18).** The parallel note names the star graph as
the likely counterexample, on the strength of its anticoncentration/2-design
gap. It is not: for `linear`, `circle`, `complete` and `star` at $n=6,8$, one
Haar gate on a uniformly random edge per step, the **mixed sector dominates at
every depth tested** (48 and 64 depths each, no exceptions). But the trap is
still real — the locally invariant, non-PCG witness ensemble of
`verify_identities.py` has the **same-sign** sector dominating at every depth
($7.74\times10^{-2}$ vs $6.51\times10^{-2}$ at $T=1$, and the ordering persists).
So: assume nothing, but do not expect the graph families to be where it bites.

**Also pinned:** $\Phi_{\rm mixed}=\mathrm{PT}_2\circ\Phi_{\rm same}\circ\mathrm{PT}_2$
to $2\times10^{-16}$ at $q=2,3$, with $\mathrm{PT}_2$ shown non-positive; the
shared spectrum as a full multiset match at $n=4,6,8$; the corrected squeeze
crossovers ($n=4$ never, $n=6$ at $T=3$, $n=8$ at $T=4$); and the all-zeros
label under-reporting $\varepsilon_r$ at $T\le2$ and flipping the $n=6$ squeeze
verdict.

### Traps 15–18

15. **$\varepsilon_a\le\varepsilon_r$ is within-sector.** Across sectors it is
    false, because $\mathrm{PT}_2$ breaks positivity — but by an $O(1)$ factor
    at reachable $n$, not by orders of magnitude. Measured on PCG at $q=2$:
    below $1$ at $T=1$, above $1$ from $T=2$–$3$, asymptoting to $1.79$,
    $2.79$, $3.31$, $5.12$ at $n=4,6,8,10$. The direction of the inequality is
    the load-bearing part; the magnitude was overstated and is now pinned.
16. **The squeeze needs the max-over-labels $\varepsilon_r$**, not
    `anticoncentration_curve`. The all-zeros label is the argmax only for
    $T\ge3$, and the crossover lives at exactly those depths.
17. **"$\max$ over two sectors" assumes transposition invariance.** Automatic
    for i.i.d. layers, but PB and PBFE have *correlated* layers — check before
    assuming the 16 words collapse to 2 there.
18. **$\operatorname{TVD}^{\rm mixed}=\tfrac12\varepsilon_a^{\rm strong}$ only
    when the mixed sector dominates.** PCG's production shortcuts do not
    transfer on faith. Measured (§5.1): the mixed sector wins at every depth for
    `linear`, `circle`, `complete` and `star` at $n=6,8$ — the star is *not* the
    counterexample — but an explicit locally invariant witness goes the other
    way, so the check has to be run per architecture, not assumed.
19. **The two appliers point in opposite directions.**
    `multiplicative_errors_t2.kernel_matrix` and
    `sector_kernels.apply_row_transfer` carry ROWS;
    `multiplicative_errors_t2.apply_transfer_operator` is the transpose and
    carries columns, which are not probability vectors. They agree on the
    diagonal — every read-out the repo had before Phase D — so the difference
    is invisible until you keep the whole row, and then a TVD taken against the
    wrong one is meaningless rather than merely wrong.
    (`tests/test_kernels.py::test_kernel_and_slice_agree_on_delta_readouts`.)
20. **The row TVD has a roundoff floor at $\sim2^n\varepsilon_{\rm mach}$**, and
    roundoff is not monotone in depth, so a floor check alone does not catch a
    read taken below it. Check the plateau of
    $\text{notion}(T)/\lambda_2^T$ as well — see Phase E.
21. **`edge_kernel` from the moment tensor is $q\le3$ only.** $(q^2)^8$ is
    34 GB at $q=4$. The closed forms are the production path at any $q$; the
    moment route is the derivation, and the two structural asserts inherit its
    cap and raise above it rather than passing vacuously.
22. **Argmax labels tie, structurally.** PCG's same-sign row TVD is exactly
    invariant under $\vec b\to\neg\vec b$, and at $n=4$ all six weight-2
    labels tie. Report a tie count; a bare `argmax` turns index order into a
    finding.
23. **Multiplicities cancel for the RATIO but not for the TVD.** Trap 12 stands
    for the TVD. For $\varepsilon_r$ the class factor divides out between state
    and reference — which is the only reason the strong relative error is
    lumpable. Do not generalise either statement to the other functional.
24. **Never read a tie count below the numerical floor.** Every class ties at
    roundoff, so the count reports "all $n+1$ classes are optimal" and the
    argmax reports index order. `reduced_notions` returns `below_floor_*`
    flags for this; check them before believing an argmax.
25. **The $u=\mathcal K/\mathcal K_{\rm Haar}-1$ chain is not cancellation-free.**
    $u$ has mixed signs. What it buys is that the subtraction against the
    reference happens once, exactly, at $T=0$ rather than once per depth, so
    the floor is $O(\varepsilon_{\rm mach})$ absolute and *independent of $n$*
    instead of $2^n\varepsilon_{\rm mach}$. Claiming more than that is wrong.
26. **The lumping is an architecture property, not a kernel property.** It
    needs the layer to commute with $S_n$ and the start to be
    $\mathrm{Stab}(B)$-invariant. PCG has both; every fixed graph in this repo
    has neither, and its row functionals are *not* class functions of $|b|$.
19. **The production shortcut fixes $h$, and the sweep behind it stops at
    $n=28$.** `production.py` evaluates the mixed sector at $h=1$ and the
    same-sign sector at $h=n$ out to $n=1024$, on the strength of an all-$h$
    sweep reaching $n\le28$, $T\le25$. Beyond that the reported
    $\varepsilon_a$ is a **lower bound**, exact only while the argmax stays
    put — and the argmax demonstrably can move, since it already does at $n=4$
    in the same-sign sector. Cheapest hardening: one all-$h$ sweep at the
    largest $n$ the lumped route reaches ($\approx40$), at the $T$ near each
    crossing.


---

## 6. Speed: where the cost actually is

Added 29 Aug 2026 after the Phase-A review. Appended rather than merged into
Part 3 because Parts 1–5 are being edited concurrently. **Nothing here is
implemented.** Ordered by value/risk, and the two genuinely open items are
marked as open rather than planned.

### 6.1 Cost model of what exists

| route | state space | per-layer cost | storage | reach | role |
|---|---|---|---|---|---|
| full $2^n$ (`chain.py`) | $2^n$ | $(n-1)!!$ matchings $\times\,2^n$ | $2^n\times2^n$: 8.4 MB at $n{=}10$, 134 MB at $n{=}12$, 2.1 GB at $n{=}14$ | $n\approx12$ | oracle |
| lumped $(i,j)$ (`lumped.py`) | $(h{+}1)(n{-}h{+}1)$ | memo $O(h^2(n{-}h)^2)$ states $\times\,O(n^2)$ poly | small | $n\approx40$ mid-$h$ | all $h$ |
| $h{=}1$ / shell (`fasth.py`) | $O(n)$ | $O(n)$ | negligible | $n\gtrsim10^3$ | production |

The $2^n$ wall is the matching enumeration and the dense kernel, and it should
stay where it is: that route exists to be obviously correct, not fast. Reach
comes from the orbit route. The one number worth improving is the middle row,
because trap 19 lives there.

### 6.2 Four wins, low risk first

1. **Eigendecompose the lumped kernel once, instead of iterating depths.**
   Every notion's depth curve is $\sum_j c_j\lambda_j^T$ for a kernel of size
   $O(n)$–$O(n^2)$. One decomposition gives every $T$ in $O(1)$ and every
   $\epsilon$-crossing by solving rather than scanning, which retires
   `maxdepth=60` and makes $\epsilon\to0$ free. The mixed kernel is reversible
   w.r.t. $\pi_{\rm supp}$ so it symmetrises; the same-sign one should be
   checked, not assumed, and may need a non-symmetric decomposition.

2. **Basis conversion is a butterfly, not a matrix.** Moving between the
   permutation/cobasis representation and the projector-label representation is
   $\bigotimes_i$ of one fixed $2\times2$, since
   $\ket{\Psi(\vec a)}=\bigotimes_i(\ket{\widetilde I}+a_i\ket{\widetilde S})$.
   All $2^n$ label overlaps therefore cost $O(n2^n)$, never $O(4^n)$. Relevant
   to Phase D, where several of the eight notions are row functionals and the
   naive route materialises a kernel matrix to get them.

3. **State the orbit reduction once, for a general symmetry group.** Phase F
   should not be re-derived per architecture. For any group $G$ of site
   permutations preserving the ensemble: the outer maximisation collapses onto
   $G$-orbits of $\vec b$, and the row from $\vec b$ lumps onto
   $\operatorname{Stab}_G(\vec b)$-orbits of $\vec a$. PCG is $G=S_n$, giving
   the weight $h$ and the $(i,j)$ lattice. A graph ensemble is
   $G=\operatorname{Aut}(\Gamma)$: the star collapses to (is the centre marked?)
   $\times$ weight, i.e. $O(n)$ states, while linear and circle have weak
   automorphism groups and stay expensive — which is the real reason those
   families are the costly ones, not anything about their spectra. Write the
   strong-lumpability check generically and assert it per architecture (trap 12
   is exactly what happens when the multiplicities are dropped).

4. **Never enumerate matchings.** The sequential-exposure DP inside `lumped.py`
   is the general device; `pcg_layer` is the last place that enumerates. Only
   worth fixing if the $2^n$ oracle is ever needed past $n=12$, which it
   probably should not be.

### 6.3 Two open problems, not plans

* **Mid-$h$ at large $n$ (closes trap 19).** The $O(n^6)$ is entirely the
  2-variable generating polynomial carried through every memo state. Evaluating
  at a grid of $(z_1,z_2)$ and interpolating removes the polynomial from the
  state at no asymptotic gain but a large constant one, and parallelises
  trivially; a genuine closed form for the one-layer $(i,j)$ kernel would be
  better and is not worked out. The alternative is to **bound rather than
  compute**: any cheap rigorous upper bound on $\max_h\operatorname{TVD}_h$
  sitting below the $h{=}1$ value near the crossing closes trap 19 without
  computing mid-$h$ at all. The obvious candidate — Mele's monotone grand
  coupling, $\operatorname{TVD}\le\sum_i\Pr[A^{(i)}_T\neq A^{\rm full}_T]$ — is
  a union bound over $n$ singletons and so is about a factor $n$ too weak as
  stated. It would have to be sharpened first. Open.

* **$k\ge3$ (Tier B, Phase G).** The joint two-slot kernel has $(k!)^n$ labels,
  but the layer is still a product of per-edge kernels on $(k!)^2$ labels and
  $S_n$ still acts, so §6.2.3 applies verbatim: unmarked states are
  compositions of $n$ into $k!$ parts, $O(n^{k!-1})$, which is $O(n^5)$ at
  $k=3$ and fine. The question is the **marked** refinement — the analogue of
  $(i,j)$ — whose dimension is what decides whether Phase G is a computation or
  a theory project. That estimate should be done on paper before any code, and
  it is the single most useful half-hour available: it determines whether the
  $k\ge3$ adaptivity gap predicted by the $\dim_Y$ table of §5.1 is measurable
  or only arguable.

### 6.4 What not to bother with

Large $T$ is pure $\lambda_*^T$ in every notion, so the informative depths all
sit near the crossing; scanning to $T=60$ buys nothing that §6.2.1 would not
give exactly. And no route here wants an SDP: `tester_sdp.py` earns its keep as
a $k=2$ gate on Proposition 3 and as the negative control, not as a
computational path.
