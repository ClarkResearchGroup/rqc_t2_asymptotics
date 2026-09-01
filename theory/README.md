# Shared theory

Family-independent theory only. The test is simple: if a statement is true only
of one circuit family, it belongs in that family's own doc under `families/`,
not here. Genuinely shared material — the two approximation techniques in
general, time-reversal symmetry, the relations between convergence notions —
stays here.

Getting this boundary right is most of the leverage in the whole project setup,
so when something is borderline, say so explicitly in the document rather than
picking a folder silently.

| File | Covers | Status |
|---|---|---|
| `convergence_notions.tex` | the notions and how they relate — **definitions only** | §§1–3, 5 written; §1 fixes the eigenvalue indexing for all of `theory/` (T13) and now settles **indexing vs multiplicity** (T15); §3.4 carries `cor:sloperatio` and, new (T16), the parameter-free `eps_r/TVD = sqrt(2 pi A)` amplitude check; §3.3 now states the anticoncentration bound as strictly one-sided; T17 adds the sector-blindness half of `prop:meas`'s proof and a new open item on whether "worst sector" is the right definition of a *strong* notion for an *adaptive* tester |
| `convergence_reductions.tex` | the rearranged forms the code evaluates, and the assumptions licensing them | §§1, 2 written (T1); §3 audit by A2a + A6; §5 open; §2.3 rebuilt (T14); §2.2 **retracted and replaced** by `prop:sectorsim`/`prop:mixedparity`, §2.10 gains `lem:lumpreadout` (T15); T16 adds the back-link list and the widened citation rule to `rem:gapretraction`, and scopes the `prop:mixedparity` corollary away from the cycle; **T17** re-verifies `prop:sectorsim` against ragged mixtures over different site subsets, strikes its "any gate set" overreach, adds its missing **A4** citation, adds `rem:gaprecipe` (every gap recipe in live use agrees --- and the per-label in-class `lambda_1` does *not*) and `rem:measstale` (upstream's contradicting code comment, reconciled); **T24** adds §`sec:orbitamplitude` --- the machinery behind a *constant-free* relative-strong amplitude `A = 1/(\|O\| pi_b(b))`. `lem:orbitamp`: `\|O\| pi_b(b) A_C(b)` **is** the cluster's `L2(pi)` mass on the orbit, needing `lem:equivariance` **and** that the cut is a union of **complete** eigenspaces (`rem:orbitcutinside` measures the silent breakage: star `r=3` gives `1.4517` against `0.9745`). The trap the section exists to close: mode-by-mode Bessel gives `<= r`, i.e. **2, not 1**, for a rank-2 cluster --- the measured "half the mass" **is** that missing factor, and `prop:orbitsymmetric` earns it from a **symmetry-type hypothesis** (every cluster mode `G`-invariant) that is **false on cycle and path**. `lem:orbitescape` + `prop:orbitdeficit` then bound the deficit by `(R_O - nu_min)/(nu_next - nu_min)` with `R_O` the orbit's **escape rate**, unconditional at every `n`. Reach measured on four families: **complete and star `-> 1`, cycle and path `-> 0`**, `perfect_matching` **untested, not negative**; **T24b** adds `rem:transportscope`, which **narrows the `M_n` eigenvector-transport prohibition** to what its ground supports (raised by `iggy-cycle-forms`, correctly): `cond(M_n) = 2.618^n` is a **conditioning** ceiling, so it vanishes in exact arithmetic and a symbolic transport of an **exact** closed form is licensed outright. The operative condition is on the **input** — a *leading-order asymptotic* closed form is **not** exempt for being written in symbols, its remainder is a truncation error and is amplified. And for a **scalar** readout the amplification is closed-form and is **not** `kappa(m)^n`: measured on cycle's single-zero label it is `4.71/7.03/10.69` at `n=6,8,10` against `322/2207/15130`, **three orders out and separating**. Also **retracts, in my own notes within the hour**, a "the mixed pair is a coincidence of the quadratic `s(n-s)`, not a symmetry" caution that contradicted `prop:mixedparity` — the pair **is** the two same-sign parity blocks, confirmed to `3.3e-16` at `n=8..32`, `q=2,3`; **T23** adds §`sec:gramcollapse` — `lem:gramcollapse`, the Gram step: under **A1''** the ratio matrix `K^T/pi - 1` IS a Gram matrix in the notion's own normalisation (the `Tr Pi` weights cancel identically, checked), so the **global** pair max **equals** the **global** diagonal max — an equality at every `n`, `q`, `T`, not a bound and therefore not a conservative depth. `cor:gramgaterule` discharges the hypothesis outright for every gate-rule i.i.d. family (`perfect_matching` + all `graphs/*`, five of seven folders; **not** brickwork, which fails A2). Three cautions ride with it: the **per-row** max is an explicit **non-claim** and is false (1013 of 1024 rows attain their row max off-diagonal at `n=10` mixed, while the global max is on a diagonal to the last bit) `rem:rowvsglobal`; `shared/notions.py`'s "no mixed diagonal collapse" docstring is **right for the general case** and simply out of scope here, with the witness's `5x` now given its mechanism by the **even-`T` restoration at fixed ensemble** `rem:witnessreconciled`; and `rem:witnesssamesign` **corrects the auditor's witness table** — its same-sign sector is NOT PSD (the `+8.605e-2` is another eigenvalue of the same matrix; `lam_min` is `-7.8555e-2` in BOTH sectors), so the "eigvalsh separates every case in both directions" claim is withdrawn. **T23b** then takes two corrections from the Auditor's F53/F54, both verified here and both load-bearing: my *deletion* experiment was **confounded by rank** (deleting the POSITIVE eigenvalue restores the collapse too) and is retracted in place — the even-`T` argument never used it; and the vacuity of the `n=2` same-sign blocks is **rank, not constant modulus**, so **both** blocks are vacuous, not one. That generalises to `lem:rankone`/`cor:twostate`: `S_Delta v = 0` for the stationary direction, so `rank u <= (class size) - 1`, and a **two-state class collapses identically for every ensemble** (A6 free there too — every 2-state chain is reversible), which retired `rem:collapse_nonnec`'s entire evidence base. Replaced by `rem:coecontrol`: a symmetric-gate (COE) ensemble at **n=3**, reproduced here from an independent kernel gated against `witness.py` at n=2 — same-sign pair/diag `1.1347` at `T=5`, 8 of 30 gates fail at odd `T`, `1.000000000000` at every even `T` at rank 3 where it **could** fail. That is simultaneously the repo's first same-sign negative control and the first non-vacuous confirmation of `lem:palindrome`(2), and 22 of 30 gates give a real sufficient-but-not-necessary instance. **`n=2` is degenerate, not merely small**: two of the three hypotheses in play are forced there. §`sec:lumped` gains `lem:equivariance`, which **proves the unproved `(b)`**: site equivariance gives the outer `2^n -> n+1` reduction (`extremal_row.py`) and the inner `Stab_G(b)`-orbit **strong lumpability** (`mixed_chain.py`) as one four-line lemma, with the `(j,i)` orbit lattice and the `{b}`-is-a-singleton fact that makes a per-label diagonal readable; **T25** rewrites `rem:orbitcutinside` and gives the whole `sec:orbitamplitude` section a **generator** (`tests/orbit_cut.py`, asserted by `tests/test_orbit_cut.py`) — it previously had none, so a `[VERIFIED]` number could not be re-run and could not go red. The substantive half is new `lem:cutbasis`: **a cut inside a multiplet yields two numbers and only one of them is a number.** The trace `tr(1_O Pi_C 1_O)` is fixed by Schur (`Pi_M 1_O Pi_M` is scalar on a `G`-irreducible multiplet, measured `0.49593988*Id_8` on star and `0.12979854*Id_2` on cycle) and **interpolates linearly**, `c + (s/d) t_M`; the point `\|O\| pi(b) A_C(b)` reads one label and sweeps the **entire** interval between the two legal values bracketing the multiplet, both endpoints attained, for every `s`. So the old remark recorded the size of a violation that has no size. Consequences: the trace is the only quotable number; **the identity can always be restored by a basis choice** (the trace's value is interior — verified, exactly zero residual at two angles of cycle's doublet), so of the three clauses of a cut guard the gap and the **orbit spread** (in `[0.8095, 0.8507]` over the complete basis family) are safe and the **one-label identity residual is not**; C23's three arithmetic corrections all land (star's `0.9745` was a point reading — this generator gives `0.9658`, six relabellings give `1.01`–`2.49`, C23 gives `2.3118`, trace `1.45166406` at every one; star's multiplet is `(n-2)`-fold so the closing rank at `n=10` is **10**, not 4; the cycle clause paired an `r=2` trace with an `r=3` point). `rem:orbitreach` is regenerated and **its caption was wrong on one row**: the tabulated quantity is the **trace**, and on `path` the point differs (`0.8981/0.6389/0.4716` against `0.3658/0.2208/0.1407`) because the path's weight-one shell is `ceil(n/2)` orbits, not one — `lem:orbitamp`'s hypothesis fails there before any degeneracy question, verdict unchanged. Plus `rem:gapnotsufficient`: PM's `n=32` `r=1` cut has a gap of `4e-6` and is wrong by `+11.5` layers anyway; **T28** adds `sec:labelsum` — the step between *having* an exact dominant eigenvector and *having* an asymptotic amplitude, which was written down in no document and in no playbook. The amplitude is a **ratio** whose numerator is pointwise and whose denominator is a sum over the whole closed class, so an eigenvector exact at every label still leaves all the `n`-dependence in a `2^n` sum. `lem:zeromean` (**unconditional given A6+A7**): a non-stationary eigenvector is `pi`-mean-zero, so a closed form's additive constant is **forced**, `w = -E_pi[g]` — not fitted — and "does it integrate to zero" is a gate that does not run back through the kernel construction the claim came from. `lem:labelsum`: if the class has a coordinate that is a **bijection onto a product set**, `pi` pushes forward to a **Markov field**, and the eigenvector is **affine** in that coordinate, then `E_pi[f^2]`, `max_b|f|`, the argmax label and the whole characteristic function are `O(n)` transfer-matrix objects, exactly at finite `n`. Hence **the entire `n`-dependence of every weak amplitude is the field's two-point function contracted with the coefficient profile** — a statement about `pi` alone, with no eigenvector in it, reusable across modes, notions and parities. `rem:argmaxsign` carries the two hazards: the bijection must be **onto** (otherwise the argmax is only an upper bound, at a label that may not exist), and the argmax is read off **`sgn(varphi_j)` per mode** — single-signed at `k=1`, alternating at `k>=2`, so carrying "the argmax is the all-equal label" up from the top mode is wrong with no symptom. `rem:labelsumscope` gives the reach and it is **not** the sector split: the lemma buys **nothing** on `graphs/complete`, `graphs/star`, `perfect_matching` (already `O(n)` shells, and a Krawtchouk profile is not affine in a local coordinate) and everything on the spatially structured families; **`graphs/cycle` is the intermediate and is unchecked** — its wall coordinate is into but not onto (the wall count on a ring is even), so the moments survive and the argmax clause degrades to an upper bound at a label that need not exist. The one factor that is *not* a moment, `E_pi|u_1|`, is deliberately **not** here: it is distributional, it is an approximation, and it is `approximations.tex`'s `lem:kurtosisratio`. Also adds a paragraph to the `eq:overshoot` discussion: `graphs/path` same-sign is the **first derived** value of the `L2/L1` overshoot and it is the Gaussian `1.2533`, which neither contradicts nor extends the measured `1.02`/`1.006` same-sign rows — the sector label is not what decides it; **T26** adds `sec:planesplit` --- the neighbouring question to `lem:cutbasis`, namely what may be read off a rank-2 cluster's own 2x2. `lem:planesplit` is an identity, unconditional given **A6**: in ANY orthonormal basis of the plane the splitting squared is the diagonal difference squared plus four times the off-diagonal squared. So *twice the off-diagonal* is never a fact about a family, only about a basis, and `cor:balancedsplit`(3) states the usable form --- the hypothesis is a bound on the RATIO `(d_1-d_2)/W`, never on `d_1-d_2` alone, because `W` is exponentially small exactly where the clause is worth using. `rem:baredressed` is the hazard it exists to stop, and it is family-independent: the SAME closed-form vector is admissible for `W` (error `O(n^-1/2)`, free) and inadmissible for the diagonals (error is the whole quantity) --- measured on complete's mixed plane, the bare pair's mismatch beats `W` by four decades at `n=32` and eleven at `n=48` while the dressed pair passes, so **exact form is not exact object** and the rule is *say which use*, in both directions. `rem:balancedunproved` keeps the explanation and the warrant apart: that the dressed mismatch is `O(n W^2)` (Feshbach residual `1.13e-5 / 1.08e-9 / 5.10e-14` at `n=16,24,32`) is **measured and unproved**, and nothing instructed depends on it --- the operative test is the ratio. `rem:splittingpastwall` says what the lemma buys: `eigh`'s splitting is `0.0` from `n=64` at `q=2` while `W` is a well-conditioned Dirichlet solve, so on a clustered top the splitting is properly an OUTPUT of the canonical basis. Needed only by the `l1` and signed-linear readouts |
| `numerics.tex` | how to evaluate those forms without the floating point lying to you | written (T8); extended (T11) with the docstring-sweep promotions; **T24b** narrows §2.6's transport paragraph in place — "no route may currently rely on it" is withdrawn as too strong (it reads as a prohibition on the transport rather than on one implementation, and closed off the only route two families have), replaced by the float64-only reading with the exact-input condition and the scalar-readout factor `A(b)` that replaces `kappa(m)^n`; **T20** adds §`sec:signfloor` — asserting the SIGN of a positive-by-construction quantity is the one floor detector needing nothing remembered, but it is **one-sided**: measured, it catches 3 of 7 real failures and passes on one wrong by 5.9e18, so a fired test is proof and a passed test is not evidence. Paired with the headroom rule: an extrapolation needs headroom above the floor, not merely to clear it (two chains 8% and 14% wrong at a point that cleared the value floor, moving a fit from 1.010 to 1.216); **T25** adds §`sec:degentol` — a degeneracy tolerance is a floor **and** a ceiling and both move. Grid-wide the window is **eight decades, not fourteen**: noise `1.4e-15` under `eigh` but `3.1e-14` under `np.linalg.eig` **and growing in `n`** (star `2.0/4.4/8.8/30.5e-15` at `n=6..12`), which matters because `graphs/star`'s amplitude, eigenvector and additive routes all call `eig`; ceiling `5.8e-7` (smallest genuine gap in the top twelve) and `4.6e-6` at an `r=1` cut a route actually uses. On `graphs/complete` and `perfect_matching` the ceiling is **not bounded below** — the mixed pair splits like `q^-n` — so no fixed tolerance works past a size and the guard must be told or must measure. And passing it is **necessary, not sufficient**. Generator `tests/orbit_cut.py::degeneracy_margins` |
| `approximations.tex` | the two approximations — dominant eigenvector, dominant label — what each costs, where each assumption enters, and the scheme for each notion | written (T9/T9a, T10); **T28** adds §`sec:truncexp` — the scale-free truncation exponent `D = ln(lambda_1/lambda_next)/ln(1/lambda_1)`, which `PATTERN.md` 17 cites as the rank-legality test and which nothing here defined. `lem:truncexp`: the residual-to-leading ratio at the depth the leading term reaches `eps` is `(c_next/c_1) eps^D`, and `D` is **exactly invariant under a change of the depth unit** (`lambda -> lambda^alpha` scales numerator and denominator alike), so it is comparable between a one-gate `graphs/*` layer and an `n/2`-gate one where `g_out` is not. `rem:truncnumerator` separates the two numerators in circulation: the **bottom-kept** variant `ln(lambda_r/lambda_next)/...` coincides at `r=1` — the only case measured — but is strictly smaller for `r>1`, so it errs safe as a legality test and errs wrong as a quoted residual (factor 200 at one worked point). Say which you quoted; `C/A` bound corrected (finding 11); `rem:exactdegen` re-measured and given a range, `rem:trichotomy` added — all three top-of-spectrum arms are now live across two families (T15); T16 corrects the retracted strong-gap bullet and adds `lem:kappaeps`/`rem:kappaunc` on what a [FITTED] amplitude constant can absorb; **T28** adds `sec:l1l2ratio` — `lem:kurtosisratio`, the one factor of a weak amplitude that is not a moment. (1) is exact: `E_pi[u_1] = 0` makes `E_pi[u_1^+] = E_pi|u_1|/2`, so the rank-1 additive amplitude **is** `max_b|u_1(b)| * E_pi|u_1|` — that product is a theorem, not a convention. (2) is the approximation: `E_pi|u_1| -> sqrt(2/pi)` with first correction `-gamma_2/24`, `gamma_2` the excess kurtosis; **odd cumulants do not enter** (`|x|` is even). Where `u_1` is affine in a field, `gamma_2 = (C_4/C_2^2) * sum phi^4/(sum phi^2)^2` with `C_2, C_4` read off the tilted transfer matrix's Perron root — for a two-state chain `C_2 = A`, `C_4 = A - 3A^3`, `A = e^{2K}`. **Direction matters and is stated:** a bounded-spin field is platykurtic, so `E_pi|u_1|` approaches `sqrt(2/pi)` **from above** and substituting the Gaussian value **under**-states the additive amplitude — the certificate-manufacturing direction. `rem:cltlegit` is the scope guard: the CLT needed is for a weighted sum over a **mixing** field, a different theorem from the independent-per-site one the repo's existing check verified ("Gaussian by construction"), and it fails where the correlation length grows with `n`. `rem:pathkurt` is the instance, `[VERIFIED]` to `n=256` at `q=2,3,5` against the exact characteristic function; **T25** adds a third defect clause to `rem:sgin`: **`kappa_C` is a per-member quantity and needs the members to exist.** `eq:master`'s `c_i` is a projector norm and is basis-free over complete eigenspaces; the SIGNED coefficients `kappa_C` is about are products `<f,u_i> u_i(b)`, so inside an exact multiplet `sum\|c_i\|` is a solver artefact and `kappa_C` can always be made 1 (consistent — there the single-rate step is exact). The trap is the middle regime: below the eigenvector-resolution floor (complete and PM, mixed pair splitting `q^-n`) a MEASURED `kappa_C`, and equally "the members nearly cancel at the argmax", is a draw from LAPACK's basis. `lem:cutbasis` in the coefficient coordinate; **T18** adds §`sec:koenigsboundary` (the linearizer at the repelling fixed point — where a *power of n* enters an amplitude, with its `O(1/N)` correction derived) and §`sec:remainders` (which rows' remainders vanish: mixed `+O(1)` is a proved floor, relative-weak is now `+o(1)` derived, relative-strong is **not characterised** and two numbers are withdrawn from it); **T19** adds §`sec:koenigsresonance` — the mean map *is* the branching phase's offspring generating function (`lem:pgfconjugacy`), which forces `p_1 = lambda_inf` and makes `E[W^-alpha]` **logarithmically divergent**, so the amplitude on such a row carries a factor `(a tau + b)^2` with `tau = T - log_m N` and `a` in closed form. The family's one [FITTED] constant was that factor read in the middle of its window; substituting the derived form cuts the un-absorbable `eps`-span 8.5x at no cost in fitted parameters. `rem:epsfirstdiverges` records that the **other order of limits diverges**; **T20** adds §`sec:readoutclock` — the linear-in-time amplitude's *origin* is set by the **readout's saturation level**, not by the chain, so a mean-offset readout and an `l^1` readout have origins differing by `ln N/(2 ln(1/lambda_inf))`. Consequences: the `l^1`-law rung is **not a multiplicative constant** (the 2.1/1.75 framing is retired in the same words `kappa = 20.0876` was), the two `b`'s are one constant in two clocks, and `T_eps(n) - (alpha+1/2)ln n/ln(1/lambda_inf)` is a function of **eps alone** — measured drift <= 0.022 layers over n=2048..16384 at q=2 and 0.016 at q=3, against 1.15 and 0.66 in the old clock. `rem:lumpscope` in `convergence_reductions.tex` withdraws the "every fixed graph fails both lumping conditions" false negative; **T24** adds `rem:sgin` and **retracts in place** the claim that the exactly-degenerate-cluster approximation's `s*g_in` cost "at `g_in = Theta(q^-n)` and any polynomial depth is beyond every floor" --- two defects: the `Theta` hides a prefactor near `n^1.2` (measured `g_in*q^n` climbing `10.5 -> 225.6` over `n = 8..48`), so with `s = Theta(n^2)` the product approaches zero **from above one** (`0.37` at `n=16`, `5.3e-3` at `n=24`); and `eq:singlerate`'s error term assumes `c_i >= 0`, so under cancellation the true relative cost is `s*g_in*kappa_C` with `kappa_C = sum\|c_i\|/\|sum c_i\|` **unbounded** --- for an `l1` readout of a cancelling cluster `s*g_in` is the **leading term, not an error on it**. Both clauses must travel together. Also fixes a missing `\newtheorem{corollary}` that had been halting every build of this file; **T20b** adds §`sec:betaG` — the row's last fitted constant now has a DERIVED value, `beta = psi_0/kappa_1 + m_0/C`, readout piece and branching piece separated. The readout piece is **confirmed** (their difference cancels the branching law entirely: predicted 0.5878/0.1299 at q=2/3 against measured 0.594/0.140, and it **excludes** the naive per-trajectory profile by >2x); the branching piece is **neither confirmed nor refuted** at reachable n. **`rem:resonancedoublet` now names the doublet's mechanism --- the two same-sign PARITY blocks transported by `m^(x)n`, confirmed on a third independent weight chain at n=16 where the pair is still resolved --- and `rem:stabiliserretraction` retracts, within the hour, a wrong "stabiliser" mechanism whose evidence compared only `lambda_1` of a sub-multiset containing one of the two members**; **T21** adds §`sec:twoframes` — the attracting and repelling linearizing frames of the SAME map are joined exactly by `chi(varphi(s)) = s^-alpha Pi(log_m s)` (`lem:twoframes`), which proves the ten-digit `C_kappa`-vs-`W`-tail agreement T20b only measured, and sharpens it to a **phase-locked** match (1.2e-13 against a 1.78e-6 oscillation at q=3, degraded to 1.78e-6 by a half-period shift). Three warnings ride with it: `lambda_inf*Lambda_+ = 4c^2` is **Vieta for every quadratic** and identifies nothing (`rem:normalform`); the two log-periodic modulations are **not** the same function but differ by `Gamma(alpha+1+2 pi i k/ln m)`, a factor 1.5e4 at q=3 (`rem:gammafactor`); and the per-trajectory factor is `W^-alpha`, not `W^+alpha` — the sign is the entire resonance, since `E[W^-alpha]` diverges and every positive moment is a finite O(1) (`rem:signofW`). Hence `rem:kappafunctional`: **"express kappa as a functional of the law of W" is ill-posed** — kappa is `(a tau + b)^2`, a property of a fit window — and the moment candidate is refuted at both q (2.738/2.462 against 20.0876/15.9). The well-posed half is already met: `a` IS an explicit functional of `varphi` with nothing fitted; **T26** adds `rem:planetaxonomy` beside `rem:exactdegen` --- a clustered top classified by what its CANONICAL BASIS is, which is the question an `l1` readout asks and which the clustered-vs-degenerate cut does not answer. Three arms, all live: **symmetry split** (off-diagonal zero exactly, splitting is the diagonal difference; `graphs/path`'s mixed plane, where both terms vanish), **localized/smooth split** (diagonals equal, splitting is twice a single matrix element; `graphs/complete`'s mixed plane, where that splitting IS the leading term of the `l1` readout), and **two smooth profiles** (no canonical basis, projector-only). The arm is decided by the projector diagonal and by exhibiting the automorphism --- never by the individual eigenvectors. Also **narrows `rem:exactdegen`'s second bullet**: *the individual eigenvectors are undefined* needs the eigenspace to be isotypic. Where it splits into DISTINCT characters the decomposition is canonical and the members are well posed --- measured on path's exactly degenerate mixed plane, the reflection restricted to it has eigenvalues `+1, -1` (trace `<= 1.7e-15`, `n=6,8`, `q=2,3`), computed from the dense kernel so it does not rest on that family's closed-form claim, which is under audit. The ambiguity inside an exact degeneracy is a rotation within each isotypic component, not within the whole eigenspace; **T27** adds §`sec:resonantinvert` — how to INVERT a resonant row, which `sec:koenigsresonance` and `sec:readoutclock` left implicit. `lem:resonantdepth`: the depth equation of any resonant boundary row is `tau_1 g - ln tau_1 = D`, solved in closed form by `W_{-1}`, and `D` is free of `N` **exactly when `lambda_* -> lambda_inf` is taken first** — which is `cor:ncollapse` made explicit and names the price of the other path. `prop:resonantfloor` is the part worth the section: **truncating that self-consistency at its own leading order leaves an error with NO `N` in it** — closed form `(1/g)ln[ln(1/eps)/(g tau_1*)]`, negative (so it UNDER-reports the depth, the certificate-manufacturing direction), and closing only like `ln ln(1/eps)`. So a formula got by expanding along `n -> infinity` can fail to converge along `n -> infinity`, because a second small parameter was truncated inside it and its error carries no `n`. The diagnostic that follows is general and cheap: a depth residual that **plateaus in `N` at a level that moves with `eps`** is a solved-vs-evaluated self-consistency, and the two neighbouring suspects are excluded by shape (an amplitude constant cannot make an `eps`-dependent residual at all, `lem:kappaeps`; a wrong rate gives one growing in `ln N`). Measured on PM: plateau `-0.323473` at `eps=1e-2` reproduced to six decimals, and the two truncation variants (`lambda_*(n,q)` vs `lambda_inf`) floor at the **same** number, which settles `addstrong_T_equation_notes.md`'s open "could not pin down a relationship between the two floor values" |
| `epsilon_scaling.tex` | **standalone (T22)** — why the PM strong-additive depth residual moves with `eps` and not with `n`, and the fix. Three parts: how the current formula was got; the nine-decade measurement; how the code produces it. Headline: the `eps`-dependence **cannot** come from the amplitude constant (`lem:kappaeps`, contrapositive) and does not come from the rate or the `erf` closure — it is that `A` is not constant in `T`, which is `sec:koenigsresonance`'s `(a tau_1+c)^2` never substituted into the family row. Substituting it: `eps`-spread 1.90 layers -> 0.008 max misfit, two constants. Second finding, methodological: **a depth residual is the log of an amplitude, so do model selection on the amplitude** — in that coordinate the same nine points are affine to 0.28% of range and the derived 2-parameter shape beats the ad-hoc 3-parameter convergent one 5x. Also settles the divergence question as an order-of-limits question (bounded at fixed `n`, at depth `q^n`; unbounded `n->inf` first). Everything numerical is PM/`q=2` and is marked to be **moved** (not copied) to the family doc | written (T22); `q=3` unmeasured, one factor-of-2 open |
| `belkin_2designs_summary.md` | finding aid for the Belkin paper — what we rely on and where it is | written (A2a) |
| `mele_strong_summary.md` | finding aid for Mele et al. — third-party, summary only, never copied | written (A2a) |
| `eight_notions_plan_summary.md` | finding aid for the upstream eight-notions plan; most of its content is already imported above | written (A2a); **source is not in `sources/` and is volatile — see its Handling section** |
| `sources/` | full reference papers, deliberately not first-class | see `sources/README.md` |

Large reference papers live in `sources/` with a short summary one level up. The
summary is what gets read and cited; the full text is for when the summary
points at a specific result. Nobody should have to read a 100-page paper mostly
about other things to work here.

## Two conventions that are fixed here and nowhere else

*(A third thing is settled in `convergence_notions.tex` §1 and is not a
convention: an **index cannot carry a multiplicity**. Both the textbook and our
indexing list repeats separately; neither makes a multiplicity visible, and
three of this project's errors were multiplicity claims dressed as index claims.
Report spectra as (value, multiplicity) pairs.)*

Both are cross-document, so neither can live in the document that happens to use
it most. Changing either is a sweep, not an edit.

- **Eigenvalue indexing.** `convergence_notions.tex` §1: `1 = lambda_0 >
  lambda_1 >= lambda_2 >= ...`, so the non-unit spectrum is indexed from 1 and
  the spectral-gap deliverable is `lambda_1`. **This is not the Markov-chain
  textbook convention**, where the same number is `lambda_2`. In prose prefer
  "subdominant", which no convention can invert. **`theory/` and
  `families/perfect_matching/` are swept.** `PATTERN.md` used to carry the
  textbook reading in prose and this one in its formulas — a live numeric
  ambiguity in its `g_out` step. The 2026-09-01 rewrite (4,435 lines → 119, then narrowed again to 25 bullets)
  deleted the prose that carried it; every surviving use (bullets 6, 15, 24)
  reads `lambda_1` as the subdominant, i.e. this document's convention, and
  `g_out` now appears only in a prohibition. **Checked 2026-09-01 (T28);
  re-check on any PATTERN edit rather than assuming it stays swept.**
- **Depth counts layers, not cycles.** A brickwork "depth 3" is three layers.
  The source paper's odd-depth PSD result counts layers; read as cycles it
  inverts (see `convergence_reductions.tex` §2.3, "what depth counts").

## Which of the four documents does a new fact go in?

The split is only worth having if the next person can place a fact without
asking. Four questions, in order — the first that answers yes wins:

1. **Does it say what a quantity *is*, or how two quantities relate?**
   → `convergence_notions.tex`. Definitions and relations, nothing else.
2. **Does it say what we evaluate *instead of* a definition, and under what
   hypothesis?** → `convergence_reductions.tex`. Every entry there names the
   assumption licensing it, by label.
3. **Is it about an object that is *not equal* to what it stands in for?**
   → `approximations.tex`. An approximation always needs an error term and a
   direction; a reduction with its assumption discharged needs neither. Filing
   an approximation among the reductions is how it acquires the appearance of
   exactness, which is the same failure the notions/reductions split guards
   against, one level down.
4. **Would it still be true for a completely different Markov kernel with the
   same structure?** → `numerics.tex`. Gauges, conditioning, floors,
   cancellation, overflow, and conventions whose violation produces a plausible
   wrong number rather than an error.

Anything true of only one circuit family goes to `families/<f>/theory.tex`
regardless of which box it would otherwise fall in — that test comes first.

The boundary between 3 and 4 in one line: an approximation's error term is
mathematics and survives exact arithmetic; a conditioning ceiling is arithmetic
and vanishes in exact arithmetic. Both can be exponential in `n` and they
**compound** — `approximations.tex`'s "two gaps" subsection works one case through.

The boundary between 2 and 4 in one line: **reductions says *what* we compute
and *why that is allowed*; numerics says *how* to compute it and *when the
arithmetic stops being trustworthy*.** A conditioning ceiling is numerics; the
assumption that licenses the symmetrisation in the first place (A6) is
reductions.

### Why `numerics.tex` restates instead of citing

It is the one document here that deliberately breaks the house "cite, don't
restate" rule, and it does so for the same reason `PATTERN.md` does: its reader
is about to write or debug code, and a three-document tour to find out why
`eigh` is the wrong call at `n = 400` is how the information fails to arrive.
Where it restates, it names the normative source, so a drift is resolvable.

**It exists because burying this material already failed once.** The two-gauge
explanation lived only in a module docstring, got summarised wrongly at one
remove, and the wrong summary was the thing that travelled. Material about how
to compute needs a home of its own or it decays as a footnote in a document
about something else.

## Why notions and reductions are two files

A definition says what a quantity *is*. A reduction says what we *evaluate
instead* — and it equals the definition only under hypotheses. Kept in one
document, a reduction quietly acquires the authority of a definition, at which
point its hypothesis stops being visible and stops being re-checked when a new
family arrives.

So `convergence_reductions.tex` carries a standing rule: **every reduction cites
the assumption that licenses it, by label.** One with no citation is either
unconditional — which must be said explicitly — or unfinished. The assumptions
live in that file rather than with the definitions for exactly this reason.

The case that shows it matters: the relative error's diagonal collapse holds for
PCG and in the same-sign sector, but is false in general, with a known
counterexample beating the diagonal by 5.7×. That is a family theorem in the
shape of a reduction, and the citation rule is what catches it.

**Two extensions of the rule, added 2026-08-29 after it failed to catch
something.** A retracted claim survived in `approximations.tex` for a day after
being swept out of `ORDERING.md` and `PATTERN.md`, and had the two documents
asserting opposite things about the same theorem. Diagnosis and fix:

- **The rule is forward-only.** A reduction names its assumption; no assumption
  names its dependants, and a retraction has to travel backwards. So a retracted
  claim now carries a **"where this propagated" list** at the retraction site
  (`rem:gapretraction` is the worked instance).
- **The rule's scope missed the shape.** It bound "every reduction in
  `convergence_reductions.tex` §2"; the survivor was a *warning* — "do not infer
  X from Y" — in a different file. A negative inference claim is theorem-shaped
  and harder to justify than the implication it forbids, so: **a claim that some
  inference is unavailable cites its ground exactly as a reduction cites its
  assumption, in any file in `theory/`.**

## A check can certify a line of code instead of a theorem

**A check comparing two quantities computed through the same line of code
certifies the line, not the theorem.** Written at two instances rather than
three, on the Manager's call: both are already in the record, the rule is
cheap, and the failure is silent by construction.

The two, and they have *different causes*, which is why one rule is worth more
than two warnings:

- **`measurable_* − additive_* = 0.0`**, PCG, `n ≤ 8`, `T ≤ 12`.
  `shared/notions.py::_measurable_from_additive` is `return value`. The zero is
  a tautology and would survive Prop. 3 being false. Cause: *one expression,
  deliberately routed through one place* — which is the right design, and is
  exactly what makes the check vacuous.
- **The cross-sector spectral-gap agreement check** (`rem:simnotfree`). Cannot
  fail for any family, any `n`, any `q`, because the two sectors' kernels are
  similar. Cause: *a theorem*, proved after the check was written.

Why it is worth a rule and not a note. Both produce the strongest-looking
possible evidence — exact zero, wide range, both sectors — and both are
*designed* to. A vacuous check is not a bug anyone will find by reading the
check; it is found only by asking what would have to be true for it to fail.
So the standing question, asked when a check is written and again when its
result is quoted as evidence:

> **What would have to change for this to fail?** If the answer is "an edit to
> the same line that computes both sides", or "a theorem that is already
> proved", the check is a regression guard on the code and must never be
> reported in an evidence column.

Keep such checks — they are usually free and they do guard the line. Label them
`[GUARD]`, not `[VERIFIED]`.

## On `convergence_notions.tex`

Its purpose is conversion: a rate measured or proved in one notion should
convert to another by substitution, without re-deriving the relation. Section 3
(relations) is the part that earns the document; sections 1–2 exist to make
section 3 statable.

Section 4 is the assumption audit trail — every structural assumption the shared
theory and shared code rely on, where it's used, and what breaks without it. An
assumption live in code but missing from that list is a bug in the list.

Fill the notion enumeration from what already exists in `../graph_t2_simplified`
(its git log references an "eight-notions plan") rather than inventing a
parallel list. Two competing enumerations would be worse than none.
