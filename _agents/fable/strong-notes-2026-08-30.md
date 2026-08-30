# Strong designs for PM: the mixed sector's structure, the resonance, and where κ comes from

*Fable, 2026-08-30. New document — nothing else edited, per the concurrent-agents rule. All numerics re-derived in this session from the (3/5, 1/5, 1/5) per-edge rule; scripts `mixed_sector.py`, `mixed_kappa.py` (session workspace). Everything checked at $q=2$; the algebra is general-$q$.*

## 0. Summary

Three things, in decreasing order of confidence:

1. **The projection structure transfers verbatim to the mixed sector** (Prop A′ below): each PM layer's Pauli-transition kernel is a conditional-expectation orthogonal projection in $\ell^2(\text{uniform})$; everything that followed from Prop A in the same-sign work — PSD, the χ² diagonal identity, diagonal-controls-off-diagonal, the two-matching cycle decomposition and its uniform-gap program — carries over with the wall observable replaced by the touch indicator. Proofs are one paragraph each.
2. **An exact resonance, $p_1 = \lambda_\infty$:** the probability that a lone Pauli stays lone under one layer is $2/(q^2+1) = \lambda_\infty$, exactly, for every $q$. This single identity explains (i) why the mixed top eigenmode is localized at weight 1 (measured: $g(1)/g(2) = (1-\lambda_\infty)\,n\,(1+o(1))$, anchored by an *exact* eigenvalue identity), (ii) why the weight-1 χ²/diagonal readout has amplitude $\sim q^{2n}$ and is therefore the `relative_strong` $\Theta(n)$ notion rather than the κ-amplitude — with a provable two-sided $\Theta(n)$ route, and (iii) why the Dubuc left-tail exponent of the branching martingale $W$ equals the measured $p - 1/2 = \beta$ exactly.
3. **The offspring generating function of the escape branching process is affinely conjugate to the same quadratic $w \mapsto w^2 + c^2$** that generates $\Lambda$ and $\gamma(q)$. So the "full law of $W$" that the κ-derivation needs is the *Poincaré function of the same map at its repelling fixed point* — the analytic partner of the $C_\kappa$ blow-up data. κ should be a functional of the attracting↔repelling connection of one holomorphic object, in the same transcendence class as $\gamma(q)$, with no genuinely new constant.

## 1. Prop A′ and its corollaries (provable today)

Conjugation of a non-identity two-site Pauli by a Haar $U(q^2)$ gate lands uniformly on the $q^4-1$ non-identity two-site Paulis; an identity pair is fixed. So one layer, given $M$, resamples $P$ from the **uniform measure on Pauli strings conditioned on the touch pattern** $w_e = \mathbf 1\{P|_e \ne I\!I\},\ e \in M$:

> **Prop A′.** $K_M^{\text{mix}} = \mathbb E_{\text{unif}}[\,\cdot \mid \sigma(w_e : e \in M)\,]$ — an orthogonal projection in $\ell^2(\text{uniform})$ onto $V'_M$, the touch-measurable functions. Hence $\bar K^{\text{mix} } = \mathbb E_M P'_M$ is symmetric (uniform is stationary; the kernel is doubly stochastic), **PSD**, and $\|\cdot\| \le 1$.

Corollaries, with the same one-line proofs as the same-sign versions:

- **Fixed space** $= \bigcap_M V'_M = \mathrm{span}\{1, \delta_I\}$. (Touch patterns depend on $P$ only through its support, so any all-$M$-measurable $f$ is a support function; and any two *nonempty* supports are connected by moves $x \to x \cup \{i\}$ that preserve every touch pattern for a suitable $M$, so $f$ is constant on nonempty supports.) So the mixed sector has exactly one non-trivial ergodic class with uniform stationary law, matching the auditor's "rank$(K_{\text{Haar}})=2$, δ at the all-ones... " structure.
- **Exact lumping:** after one layer the law of $P$ given its support is uniform, so the **support chain is an exact factor** of the mixed chain from step 1 on, and (by $S_n$) the weight chain is an exact factor for symmetric starts. The class-averaged diagonal identity $\epsilon_P(2T) = \chi^2$ transfers, as does diagonal-domination via PSD Cauchy–Schwarz.
- **Cycle decomposition:** $(\bar K^{\text{mix}})^2 = \mathbb E_{M,M'}[P'_M P'_{M'}]$ factorizes over cycles of $M \cup M'$; the per-cycle principal angles are a finite computation (new dispersion, presumably $c$ replaced by a touch-analog — worth one afternoon of numerics), and the same uniform-gap program applies.
- **Monotonicity:** the support chain is *attractive* — couple two ordered supports with the same matching and identical pair resamples; the OR observable preserves the order. Three lines. This gives worst-start ordering tools (weight-1 states are the minimal nonempty supports) for free.

## 2. The resonance $p_1 = \lambda_\infty$, and what the weight-1 diagonal actually measures

From a weight-1 support, the containing pair is touched and resamples to support 1 with probability $2/(q^2+1)$ (either single-site outcome), support 2 otherwise. So
$$\Pr[\text{lone stays lone}] = \frac{2}{q^2+1} = \lambda_\infty \quad \text{exactly, all } n, q.$$

**(a) Exact eigen-identity.** For any eigenvector $g$ of the weight chain with eigenvalue $\lambda$: the $k=1$ row reads $\lambda g(1) = \lambda_\infty g(1) + (1-\lambda_\infty) g(2)$, i.e.
$$g(1)\,(\lambda - \lambda_\infty) = (1-\lambda_\infty)\,g(2).$$
Measured (my chain, $q=2$): $(\lambda_1 - \lambda_\infty)\,n = 1.0261,\ 1.0124,\ 1.0061,\ 1.0030$ at $n = 64, 128, 256, 512$ (so $\lambda_1^{\text{mix}} = \lambda_\infty + 1/n + \approx 1.55/n^2$ — note *not* identical to same-sign's $\lambda_\infty + 1/(n-1)$), identity residual $\le 2\times 10^{-13}$, and hence $g(1)/g(2) = 0.585n \ldots 0.598n \to (1-\lambda_\infty)n$. **The top mixed eigenmode is weight-1-localized**, hybridized into the continuum at strength $1/n$ — the degenerate-perturbation reading of "the extremal label rides the repelling fixed point."

**(b) The weight-1 χ² diagonal is `relative_strong`, not κ.** Measured: from the weight-1 class, $\epsilon_1(2T) = C\,\lambda_1^{2T}$ *exactly flat from $T=2$ on*, with $C \approx 1/\tilde\pi(1) \sim q^{2n}$ (log₁₀ C/n → 0.60 → $\ln C/n \to \ln 4$ at $q=2$). Mechanism: the diagonal is dominated by never-left-weight-1 paths, $K^{2T}(1,1) \approx \lambda_\infty^{2T}$. Two consequences:

- **A provable two-sided $\Theta(n)$ for `relative_strong`.** Lower: $p_T(P|P) \ge \Pr[\text{stay weight-1}]\cdot \Pr[\text{return to exact } P \mid \text{stayed}] = \lambda_\infty^T \cdot \frac{1+o(1)}{n(q^2-1)}$ (conditioned on staying, the site does a symmetric walk and the type uniformizes), so the relative error stays $\ge 1$ until $T \ge [\,2n\ln q - \ln n - O(1)\,]/\ln(1/\lambda_\infty)$ — **their F-V slope $\ln(q^2)/\ln((q^2+1)/2)$, as a rigorous lower bound.** Upper: every mode amplitude at the weight-1 class is trivially $\le 1/\tilde\pi(1)$ ($\sum_i \hat g_i(1)^2 = 1/\tilde\pi(1)$), so any uniform mixed-sector gap $\lambda_1 \le \bar\lambda < 1$ gives $T \le 2n\ln q/\ln(1/\bar\lambda) + O(\log n)$; the sharp slope follows once $\lambda_1 \le \lambda_\infty + O(1/n)$ is proved (cycle program of §1). This would upgrade F-V from "derived slope, no amplitude" to a theorem with matching slope constants on both sides — and the "no amplitude" is now explained: *the amplitude is $1/\tilde\pi(1)$ itself; there is no $O(n)$ amplitude to find in this notion.*
- **A warning for fitting:** any χ²/diagonal-based extraction at low weight measures the localized physics ($\sim q^{2n}$ amplitudes), not the κ-form. κ lives only in the $\ell^1$/bulk-displacement readout, where the localized mode contributes bare probability $\lambda_\infty^T = n^{-\Theta(1)}$ at the relevant depths and is subdominant.

**(c) The tail exponent identity.** Near weight $O(1)$ the support chain is exactly (up to $O(k^2/n)$) a Galton–Watson process with offspring $1$ or $2$, $p_1 = 2/(q^2+1)$, $p_2 = (q^2-1)/(q^2+1)$, mean $\Lambda_+ = 2q^2/(q^2+1)$ = the repelling multiplier. Dubuc's left-tail exponent for its martingale limit $W$ is $\tau = \ln(1/p_1)/\ln(\text{mean}) = \ln\!\frac{q^2+1}{2}\big/\ln\!\frac{2q^2}{q^2+1} = \beta = p - \tfrac12$ — the measured amplitude exponent, exactly, including its log-periodic modulation (the same 1-periodic structure as the $C_\kappa$ oscillation). Also note $\mathbb E[W^{-\beta}] = \infty$ (log-divergent, precisely at criticality because $\tau = \beta$): the *diagonal* matching functional diverges — one more way of seeing that the χ² diagonal and the κ-amplitude are different objects — while the moments the $\ell^1$ readout needs ($\mathbb E[W^{2\beta}]$ etc.) are finite, since $W$ has all positive moments for bounded offspring.

## 3. One quadratic to rule the sector: where the law of $W$ lives

The three generating structures of this family are affinely the same map:

| object | map | conjugacy |
|---|---|---|
| same-sign mean map | $\phi(x) = 2cx(1-x)+r$ | $w = c(1-2x)$: $\ w \mapsto w^2 + c^2$ |
| mixed support mean map | $x' = (2x - x^2)\,q^2/(q^2+1)$ | $w = \tfrac{q^2(1-x)}{q^2+1}$: $\ w \mapsto w^2 + c^2$ |
| **GW offspring gf** | $f(s) = \lambda_\infty s + (1-\lambda_\infty)s^2$ | $z = (1-\lambda_\infty)s + \tfrac{\lambda_\infty}{2}$: $\ z \mapsto z^2 + \tfrac{\lambda_\infty \Lambda_+}{4} = z^2 + c^2$ |

(The third line uses $\lambda_\infty \Lambda_+ = 4c^2$, an identity; and $s = 1 \mapsto z = \Lambda_+/2 = w_+$, the repelling fixed point.) The Laplace transform of the martingale limit satisfies Poincaré's equation $\varphi(\Lambda_+ u) = f(\varphi(u))$ — i.e. **$\mathbb E[e^{-uW}]$ is the Poincaré function of $w \mapsto w^2 + c^2$ at its repelling fixed point $w_+$**, the analytic-continuation partner of the Koenigs frame that defines $\Lambda$, $\gamma(q)$, and $C_\kappa$. So:

- The "full law of $W$" needed for κ is *not new data*: it is the repelling-frame coordinate of the same holomorphic object. It is computable to machine precision by iterating $\varphi(u) = \lim_T f^{\circ T}(1 - u\Lambda_+^{-T})$, and the rational-series technology built for $\gamma(q)$ (the $\nu_k$ recursion) has a direct analog here.
- Candidate shape of the derivation: in the Koenigs frame, a realized escape is the mean path time-shifted by $\Delta = \log_{\Lambda_+} W$, which multiplies the Koenigs displacement by $\lambda_\infty^{-\Delta} = W^{\beta}$. The bulk-displacement ($\ell^1$/erf) readout then averages over $W$: the fitted single-erf amplitude is a functional of the law of $W^\beta$ — plausibly as simple as an $\mathbb E[W^{2\beta}]$-type moment after the width normalization, with the $C_\kappa$ oscillation and $W$'s log-periodic tail modulation pairing off (they are the same 1-periodic function seen from the two frames). **Falsifiable target: express $20.0876$ (and reproduce $15.9$ at $q=3$) as an explicit functional of $\varphi$; both frames are one-line numerics.**
- If the pairing integral picks up the oscillation's non-constant part, κ inherits a bounded log-periodic wobble in $\ln n$ rather than being a constant — worth one diagnostic: fit κ per-$n$ and plot against $\ln n / \ln \Lambda_+$ mod 1 before averaging.

## 4. Suggested experiments (all cheap)

1. **Mixed-sector cycle angles**: principal angles of $P'_M P'_{M'}$ on $2k$-cycles for the touch observable, $k \le 8$ — the dispersion, the intersection dimension, and the sup over $k$. Feeds the mixed uniform gap exactly as Deneris fed the same-sign one.
2. **Mixed gap correction**: confirm $\lambda_1^{\text{mix}} = \lambda_\infty + 1/n + c_2^{\text{mix}}/n^2$ at larger $n$ and derive the $1/n$ via degree-leakage PT in the Bernoulli($\theta$), $\theta = (q^2-1)/q^2$, Walsh filtration (the same-sign derivation should transfer with $(c, \sigma) \to$ touch-analogs; predicting $c_2^{\text{mix}} \approx 1.55 \ne 1$ would be a sharp check).
3. **$W$-law solver**: iterate the Poincaré equation, tabulate the density (and its log-periodic tail modulation), then scan simple functionals ($\mathbb E[W^{2\beta}]$, $\mathbb E[W^\beta]^2$, ratios with $C_\kappa$, the width normalization $\sqrt{2\pi(q^2-1)}$ already in their prefactor) against κ at $q=2,3$ *simultaneously* — two constants, one candidate formula, no free parameters.
4. **`relative_strong` lower-bound constants**: verify $p_T(P|P)\,n(q^2-1)/\lambda_\infty^T \to 1$ numerically at accessible $n$ (it should be clean), then write the proposition.

## 5. Session numerics (for reproduction)

Mixed weight chain, mass coordinates, $q=2$: from $k$, matching mixes $m$ pairs with the complement (same hypergeometric-matching count as the same-sign chain with $h \to k$), touched $=(k+m)/2$, $k' = \text{touched} + \mathrm{Binom}(\text{touched},\ (q^2-1)/(q^2+1))$; stationary Binomial($n, 3/4$) conditioned $k \ge 1$; reversibility used only through $S = \sqrt{T \circ T^{\mathsf T}}$. Verified: $P(1\to1) = 0.4$ exactly; $P(2\to1) = 0.4/(n-1)$ exactly; eigen-identity to $2\times10^{-13}$; $\epsilon_1(2T)/\lambda_1^{2T}$ flat to 4 decimal places in log₁₀ from $T=2$ to $T=120$ at $n=128..1024$.
