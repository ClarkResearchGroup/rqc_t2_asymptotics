# PATTERN — the steps to an asymptotic formula

*Predecessor archived at `_agents/planner/PATTERN-archive-2026-09-01.md` (tree
`6583a19`); old sections map through the table below. Cite bullets as
`PATTERN 17`.*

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
6. **Gate `K` against an independent construction, then corrupt the route and
   confirm rejection.** The oracle may share the moment tensor, superoperator
   and projectors — never the closed forms, factorisation, or Haar reference;
   one bug corrupts all nine notions.
7. **Say which `pi` you mean (A7); read spectra inside one class.** `pi_b` is
   the Haar row of `b`'s own class — each sector has two — so "the stationary
   measure" does not denote. On the whole sector `lambda_1` is `1`, and every
   bound is vacuous without erroring.
8. **Assert `rank K_Haar = 2`**, and keep the mixed all-ones row in every row
   functional.
9. **Split parity, then collapse to the diagonal only under `A1'' + A6 + A7`.**
   Odd-weight labels decay strictly faster: combine as `max(eps_even,
   eps_odd)`. The collapse is the global max over `(b,a)`; rowwise it is false.
10. **List the assumptions your family satisfies, by label**
    (`theory/convergence_reductions.tex` §3). Each step below cites what it
    needs.

## Get exact data

11. **Run the generic route; record its reach in `n` and depth, wall named** —
    time, memory, or dynamic range. Fix gates-per-layer from `LAYER_RULE` before
    comparing a slope across families.
12. **If it does not reach, lump by symmetry** (`lem:equivariance`), validated
    against the generic route on a non-empty overlap. Carry masses, not
    representatives, and name the coordinate in any multiplicity claim.
13. **Check the asymptotic regime has appeared**: a local decay rate flat to a
    stated tolerance over a stated range. Fitting inside the elbow is the
    default failure.
14. **Carry the deviation, not the state** (`theory/numerics.tex`). Gate every
    curve on floor, plateau and liveness — a too-clean plateau is a symptom.

## Build the formula

15. **Eigenspace step first, label step second** (`prop:order`); label-first
    needs a depth-dependent claim for a worse bound. Never two approximations in
    one step.
16. **Measure the dominant label; never default it.** Claim the amplitude
    argmax, depth-independent, not the curve; record sector, verified range,
    exceptions, tie count and `pi(argmax)/pi_max`.
17. **Fix the truncation rank per sector and per label.** `r` is legal iff
    `D = ln(lambda_1/lambda_next) / ln(1/lambda_1) = Theta(1)` (`lem:truncexp`),
    `lambda_next` the largest discarded eigenvalue with amplitude at your label.
    If none qualifies, the top is a continuum: escalate.
18. **Cut at cluster boundaries, never inside a multiplet**, where the quantity
    is basis-dependent, not a number (`lem:cutbasis`).
19. **Measure `c_i(a*)`; do not infer it from group theory.** A mode not fixed
    by the stabiliser of `a*` has zero amplitude there, so a rank without its
    label is not reusable.
20. **At `r > 1`: projector for the amplitude, members' eigenvalues for the
    curve.** One rate is loose on a quadratic readout, fatal on an `l1` one.
    Check `kappa_C = sum|c_i| / |sum c_i|` first; below the eigenvector floor
    it is LAPACK's basis.
21. **Get the rate first — the gap alone certifies only `T = O(n)` — then the
    amplitude, the eigenvector squared at one label**, `c_i(b) = u_i(b)^2`
    (A6+A7). It needs a pointwise asymptotic valid down to the extremal label;
    no `L2` bound certifies one.
22. **Read the linearizer at the named fixed point; is your label at the
    boundary?** A boundary reading gives a power of `n`
    (`lem:koenigsboundary`); a resonant one makes the amplitude affine in
    depth (`sec:koenigsresonance`).
23. **Declare any readout closure a separate approximation with its own
    error.** The `erf`/CLT closure of an `l1` readout is a third approximation;
    its depth argument is `2T`.

## Check and deliver

24. **Check the sign: on a quadratic readout no truncation can exceed the
    truth.** An estimate above the exact answer is a type error — applier
    direction, reference row, sign convention. Unavailable on
    `additive_*`/`measurable_*`.
25. **Attribute a discrepancy by depth dependence**: geometric is the
    truncation, flat is the label. An unresolved cluster inverts the test — use
    `kappa_C` and the local-rate diagnostic.
26. **Ablate before you fit**, one approximation off at a time against exact
    data; fit only what survives. Vary `q` over three values before adding
    digits.
27. **Quote the handover depth `s >~ ln(R_r/eta) / ln(lambda_1/lambda_{r+1})`**,
    not "valid at large depth" — that denominator, never `g_out(r)`.
28. **Ask of every check what would have to change for it to fail.** If the
    answer is an edit to the line computing both sides, or an already-proved
    theorem, it is `[GUARD]`, never `[VERIFIED]`.
29. **Deliver: the order of limits, the verified `(n, depth, eps)` box, the
    assumption labels, each fitted constant and what it absorbs, the open
    gaps.** The series JSON is the artifact, not the plot; withdraw what rests
    on a withdrawn fact (`_agents/withdrawn-claims.md`).

## Old section numbers

`0.1`→5,6 · `0.2`→9,24 · `0.3`→17–21 · `0.4`→24 · `0.5`→15,25 ·
`0.6`→5,7,8,12,14 · `0.7`→11 · `0.8`→28 · `Phase 0`,`0b`→6 · `1.1`–`1.3`→11–13 ·
`2.1`,`2.2`→16 · `2.3`–`2.5b`→17–21 · `2.6`,`2.7`→21,22 · `2.8`,`2.9`→26 ·
`3`→29 · `A`–`D`→`theory/approximations.tex` · `rule N`→24–29. The rest is in
the archive.
