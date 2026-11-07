# PATTERN archive: the 25-bullet version (2026-09-01 to 2026-11-07)

*Archived on 2026-11-07, when `PATTERN.md` was rewritten as steps S1–S9. A 2026-11-04 review
(`_agents/planner/pattern_review_2026-11-04.json`, gitignored) found factual errors in bullets
3, 7, 12, 14 and 15; the current `PATTERN.md` corrects them. Text below is `git show
8deff18:PATTERN.md`, unedited.*

**Map from these bullets to the current steps:**
1→preamble · 2, 3, 4→S7 · 5, 6, 8→S1 · 7→S3 · 9–12→S2 · 13, 14→S3 · 15, 16, 17→S6 ·
18, 19→S5 · 20→S4, S5 · 21→S7 · 22, 23→S9 · 24→S6 · 25→S9.

---

# PATTERN — the steps to guessing an asymptotic formula

*A procedure for producing a closed form that will land on the exact curve.
Verification is not here: the comparison against exact numerics happens at the
end, and correctness auditing after that. Predecessor archived at
`_agents/planner/PATTERN-archive-2026-09-01.md` (tree `6583a19`); old sections
map through the table below. Cite bullets as `PATTERN 15`.*

## The method

1. **We do not solve the model; we expand it.** Every row comes from an
   expansion in small `eps` and/or large `n` along one path, then quoted as if
   it held everywhere.
2. **Name the path in the claim** — which of `n`, `T`, `eps` went first, and
   what was held fixed. A row without its order of limits is not checkable.
3. **The two orders disagree in shape, not only in constants.**
   `perfect_matching` strong additive: `lim_n lim_eps = inf`, `lim_eps lim_n`
   finite (`rem:epsfirstdiverges`). `graphs/complete`: one order gives a
   prefactor linear in `T`, the other a plain exponential.
4. **Solve self-consistencies; never evaluate them at their own leading order.**
   The error then carries no `n`, so no `n` closes it (`sec:resonantinvert`); it
   shows as a residual flat in `n` but moving with `eps`.

## Set up

5. **Build `K(b,a) = Tr[Pi_a Phi(Pi_b)] / Tr Pi_b` in both sectors** — same-sign
   `(2,0)`, mixed `(1,1)`; weak reads same-sign, strong the worse. Name the
   applier's direction: rows carry probability, columns do not.
6. **Say which `pi` you mean (A7); read spectra inside one class.** `pi_b` is
   the Haar row of `b`'s own class — each sector has two — so "the stationary
   measure" does not denote. On the whole sector `lambda_1` is `1`, and every
   bound is vacuous without erroring.
7. **Split parity, then collapse to the diagonal only under `A1'' + A6 + A7`.**
   Odd-weight labels decay strictly faster: combine as `max(eps_even,
   eps_odd)`. The collapse is the global max over `(b,a)`; rowwise it is false.
8. **List the assumptions your family satisfies, by label**
   (`theory/convergence_reductions.tex` §3). Each step below cites what it
   needs.

## Get exact data

9. **Run the generic route; record its reach in `n` and depth, wall named** —
   time, memory, or dynamic range. Fix gates-per-layer from `LAYER_RULE` before
   comparing a slope across families.
10. **If it does not reach, lump by symmetry** (`lem:equivariance`). Carry
    masses, not representatives, and name the coordinate in any multiplicity
    claim.
11. **Check the asymptotic regime has appeared**: a local decay rate flat to a
    stated tolerance over a stated range. Fitting inside the elbow is the
    default failure.
12. **Carry the deviation, not the state** (`theory/numerics.tex`) — the raw
    gauge floors near chain-size × `1e-16`, the deviation gauge reaches `1e-30`
    in float64.

## Build the formula

13. **Eigenspace step first, label step second** (`prop:order`); label-first
    needs a depth-dependent claim for a worse bound. Never two approximations in
    one step.
14. **Measure the dominant label — or, with a closed form, derive it.** From a
    closed-form eigenvector the argmax is read off the coefficient signs
    (`eq:argmaxsign`), valid at every `n` rather than on a swept range, and
    single-signed only at the top mode. Record the tie count: a degenerate
    argmax multiplies the amplitude.
15. **Fix the truncation rank per sector and per label.** `r` is legal iff
    `D = ln(lambda_1/lambda_next) / ln(1/lambda_1) = Theta(1)` (`lem:truncexp`),
    `lambda_next` the largest discarded eigenvalue with amplitude at your label
    — a mode not fixed by the stabiliser of `a*` has none. If none qualifies,
    the top is a continuum: escalate.
16. **Cut at cluster boundaries, never inside a multiplet**, where the quantity
    is basis-dependent, not a number (`lem:cutbasis`).
17. **At `r > 1`: projector for the amplitude, members' eigenvalues for the
    curve.** One rate is loose on a quadratic readout, fatal on an `l1` one.
    Check `kappa_C = sum|c_i| / |sum c_i|` first.
18. **Get the rate first — the gap alone certifies only `T = O(n)` — then the
    amplitude, the *normalised* eigenvector squared at one label** (A6+A7). It
    needs a pointwise asymptotic valid down to the extremal label; no `L2` bound
    certifies one.
19. **The amplitude is a ratio: pointwise numerator, class-wide denominator.**
    A closed form for `u_1` arrives unnormalised, so
    `c_1(b) = f(b)^2 / E_pi[f^2]`, and all the `n`-dependence sits in that
    denominator's sum over the whole class. Where the class coordinate is a
    bijection onto a product set, `pi` a Markov field in it and `f` affine, the
    sum, `max_b|f|` and `E_pi|f|` are `O(n)` transfer-matrix objects
    (`sec:labelsum`), and `f`'s offset is forced by `E_pi[f] = 0`
    (`lem:zeromean`).
20. **Read the linearizer at the named fixed point; is your label at the
    boundary?** A boundary reading gives a power of `n` (`lem:koenigsboundary`);
    a resonant one makes the amplitude affine in depth
    (`sec:koenigsresonance`).
21. **Declare any readout closure a separate approximation with its own
    error.** The `erf`/CLT closure of an `l1` readout is a third approximation;
    its depth argument is `2T`.

## Reconcile and deliver

22. **Attribute a discrepancy by depth dependence**: geometric is the
    truncation, flat is the label. An unresolved cluster inverts the test — use
    `kappa_C` and the local-rate diagnostic.
23. **Ablate before you fit**, one approximation off at a time against exact
    data; fit only what survives.
24. **Quote the handover depth `s >~ ln(R_r/eta) / ln(lambda_1/lambda_{r+1})`**,
    not "valid at large depth" — that denominator, never `g_out(r)`.
25. **Deliver: the order of limits, the verified `(n, depth, eps)` box, the
    assumption labels, each fitted constant and what it absorbs, the open
    gaps.** The series JSON is the artifact, not the plot.

## Old section numbers

`0.1`→5 · `0.2`→7 · `0.3`→15–19 · `0.5`→13,22 · `0.6`→5,6,10,12 · `0.7`→9 ·
`1.1`–`1.3`→9–11 · `2.1`,`2.2`→14 · `2.3`–`2.5b`→15–19 · `2.6`,`2.7`→18–20 ·
`2.8`,`2.9`→23 · `3`→25 · `A`–`D`→`theory/approximations.tex`
§`sec:othernotions` · `rule N`→22–25.

Verification material formerly here is not lost. `0.4`'s sign rule is
`approximations.tex` `prop:signrule`; `0.8`'s `[GUARD]`/`[VERIFIED]` rule is
`theory/README.md`; `Phase 0`/`0b`'s oracle and corruption gates, and the
route-overlap, curve-floor and vary-`q` gates, are `CONVENTIONS.md` §11. The
rest is in the archive.
