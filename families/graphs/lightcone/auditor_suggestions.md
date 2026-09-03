# Auditor suggestions — lightcone (epidemic cover-time)

*Written by the auditors, worked by the Implementer. Per
`Planning/agent-team-layout.md`.*

Entry format:

> ### [correctness] <short title> — OPEN | APPLIED | REJECTED
> **Where:** file and line.
> **Finding:** what is wrong, and the concrete case that shows it.
> **Suggested fix:** or "unclear — needs discussion".

---

# Review 2026-09-03, Adam Auditor

*Scope: commit `7795aaa` — `families/graphs/lightcone/lightcone_cover.py`,
`analyze.py`, `README.md`, and `results/lightcone_cover.json` (gitignored,
present on disk). `/opt/miniconda3/envs/rqc-t2/bin/python` (numpy 2.5.2). I
did not edit any code; findings only.*

### [correctness] F-lc-1 — `random_regular` is treated as vertex-transitive; it is not, and the family's own docs say so — APPLIED

**Where:** `lightcone_cover.py:182-184` (`pick_sources`), `README.md:19-21`
("Vertex-transitive families ... and each random_regular instance").

**Finding:** `pick_sources` groups `random_regular` with the genuinely
vertex-transitive families (`cycle`, `hypercube`, `complete`, `prism`,
`cayley`) and returns only `[0]`, on the stated license "worst = typical by
symmetry." `families/graphs/random_regular/README.md`'s own "Non-vertex-
transitivity" section directly contradicts this: "a random regular instance
is **not** vertex-transitive in general," and quantifies a site-dependent
spread in the sibling `additive_strong` quantity that "grows to a few
percent by n=16-20." This is exactly the "same graph therefore same object"
error the auditor notes file names as the recurring class — here it is "same
*degree-regularity*, therefore vertex-transitive," which is not even true in
general (random d-regular graphs generically have trivial automorphism
group).

I confirmed this is a real, non-negligible effect on the actual quantity
computed here (cover time, not `additive_strong`), by rerunning the shipped
`cover_stats`/`simulate_infection_times` with **all n sources** tested
(400 samples/source, independent seeds from the production run):

| n | seed | site-0 mean | true worst-site mean | ratio |
|---|---|---|---|---|
| 16 | 0 | 68.74 | 73.54 (site 8) | 1.070 |
| 16 | 1 | 77.73 | 77.82 (site 6) | 1.001 |
| 16 | 2 | 74.47 | 77.35 (site 15) | 1.039 |
| 16 | 3 | 72.16 | 72.64 (site 1) | 1.007 |
| 32 | 0 | 193.22 | 205.68 (site 14) | 1.065 |
| 32 | 1 | 214.17 | 226.50 (site 28) | 1.058 |
| 32 | 2 | 215.41 | 232.48 (site 3) | 1.079 |
| 32 | 3 | 192.63 | 209.09 (site 13) | 1.085 |

The site-0 probe under-reports the true worst-site cover time by up to **8.5%**
at n=32, and the effect is growing with n across the seeds sampled (worst
seed's ratio: 1.070 at n=16 -> 1.085 at n=32). This directly corrupts the
`ln n` fit and the measured/predicted ratio table for `random_regular`: both
`worst_site_cover_mean` in the raw curve and the comparison against
`summary_maxsite.json`'s already-max-over-sites `additive_strong` value use
an under-reported numerator on the lightcone side, so the reported ratio
(falling 4.86 -> 3.38) is biased **low** by a growing amount as n increases —
i.e. part of the "falling ratio" trend documented in the README could be an
artifact of this bug rather than a shrinking multiplicative gap.

**Suggested fix:** for `random_regular`, test a small set of sites per
instance (e.g. a handful of random sites plus site 0, as already done for
`star`/`tree`) rather than assuming symmetry, and take the max — same
pattern the family's own `exact_addstrong.py --maxsite` already uses for
the sibling `additive_strong` quantity. Re-run the sweep and re-fit; note
that the scaling-class conclusion (`ln n`, R²=0.9935) is unlikely to flip
from an 8% correction, but the measured/predicted ratio table for this
family should be regenerated, and the README's vertex-transitivity claim
for `random_regular` should be removed or corrected to reference the
non-vertex-transitivity section of that family's own README.

---

### [correctness] F-lc-2 — the "ln n" scaling class is not distinguished from a slowly-varying power law over the checked range — APPLIED

**Where:** `README.md:50-60` ("Every family with genuine expansion ... has
worst-site cover/n growing like ln n"), `analyze.py:31-53` (`fit_scaling`
only tries `{ln n, sqrt n, n}`, never a free power `n^p`).

**Finding:** I fit `y = a*n^p + b` by least squares over a grid of `p` for
every family classified `ln n` (hypercube, star, complete, tree,
random_regular). For all five, the best-fitting `p` in `[0.02, 1.0]` is at
or near the grid floor `p≈0.02`, with R² **higher than or equal to** the
reported `ln n` fit's R² in every case (e.g. random_regular: `p=0.02`,
R²=0.9932 vs. the reported `ln n` R²=0.9935 — statistically indistinguishable;
tree: `p=0.10`, R²=0.9929 vs. reported `ln n` R²=0.991). This is the expected
degeneracy: `n^p` for small `p` is numerically close to `ln n` over any
finite range, and `n=6..128` is not wide enough (barely 1.3 decades) to
separate them. The README's prose ("grows like ln n," stated as an
established fact about the *functional form*) overstates what a finite-range
R² comparison among three candidate forms can establish — it correctly
picks `ln n` over `sqrt n` and `n`, but "ln n beats two specific
alternatives" is not the same claim as "the data rules out a slow power
law," and the second claim appears nowhere caveated.

**Suggested fix:** either (a) add the free-power fit to `fit_scaling` and
report the best-fit `p` alongside the R² table (cheap — already scripted for
this review), or (b) soften the README's language to state explicitly that
`ln n` was selected among three fixed candidate forms and that the range
tested cannot distinguish it from `n^p`, `p ≲ 0.1`.

---

### What I checked and found correct — recorded so it isn't re-derived

- **Layer rule.** `simulate_infection_times` draws exactly one edge index
  uniformly per layer, per active sample (`rng.integers(0, E, size=m)`,
  `lightcone_cover.py:119`), and infects the susceptible endpoint iff exactly
  one of the two drawn endpoints is infected (`newly_v`/`newly_u`,
  lines 124-129) — matches `edge_averaged` exactly. Depth-counting is correct:
  `layer` increments *before* the update each iteration, and the completing
  event's `layer` value is what gets recorded as that site's infection time,
  so `C(s) = max_j T(s,j)` correctly includes the completing layer, not
  layer-1 or layer+1. Verified analytically (below) rather than by inspection
  alone.
- **Independent samples.** All samples/sources share one `np.random.default_rng`
  stream, drawn sequentially; this gives independent draws across samples
  (no shared random state that couples them), it just means per-cell
  reproducibility depends on sweep order rather than a per-cell seed — a
  reproducibility-of-invocation property, not a statistical-independence bug.
- **Worst-site = max over TESTED sources of the sample MEAN**, not of a
  single sample (`cover_stats`: `per_source_cover_mean[k] = C.mean()`, then
  `worst_k = argmax(...)`) — correct, and matches the additive_strong argmax
  analogy as asked. However: the literal "winner's-curse over n sites"
  framing in the task does not apply to most families as coded, because
  `pick_sources` never tests more than 1-2 candidate sources per family
  (see F-lc-1 for the real problem this hides for `random_regular`; for
  `star`/`tree`, 2 candidates with SEM ~0.3-1% of the mean at n≥16 make any
  winner's-curse bias from picking `max` of 2 noisy means negligible —
  order `SEM/gap`, and the hub/leaf and root/deep-leaf gaps are large
  compared to SEM at the sizes checked).
- **R² fits reproduce exactly.** Independently recomputed `fit_scaling`'s
  three R² values for `cycle` and `random_regular` directly from
  `results/lightcone_cover.json`'s raw curves; matched the stored
  `analysis.families.*.scaling_fit` values to full float precision in both
  cases (cycle: ln=0.8466, sqrt=0.9645, n=0.99998; random_regular:
  ln=0.9935, sqrt=0.9426, n=0.8336).
- **Measured/predicted ratio table: fields and files.** Verified
  `analyze.py`'s readers against the actual JSON schemas on disk:
  `random_regular/results/summary_maxsite.json`'s `mean_T_over_n` is
  "mean over seeds of (max over sites) T/n" — correctly named and correctly
  read as the max-over-sites quantity (independent of F-lc-1, which is a bug
  in the *lightcone* side of this comparison, not the `additive_strong`
  side); `prism/results/exact_addstrong.json` rows carry a `sector` field
  and `measured_prism()` correctly maxes over both sectors per `n`;
  `star/results/additive_strong.json`'s `A_gate` rows and
  `complete/reference/additive_strong.json`'s nested `depth_law -> rows ->
  eps_rows` both contain the exact field names (`T@0.001`, `T_exact` at
  `eps=0.001`) `analyze.py` reads. All four families declare
  `LAYER_RULE = 'edge_averaged'` in their own `ensemble.py`, matching
  lightcone's own layer rule, so the "gates/site" units agree on both sides
  of every ratio — no clean-factor-of-2/n convention drift found.
- **Analytic spot-check, complete graph.** Derived the exact expectation for
  the edge-averaged SI epidemic on K_n: with `s` infected, the probability a
  uniformly-random edge (of `n(n-1)/2` total) connects an infected to a
  susceptible vertex is `s(n-s)/C(n,2)`, so the waiting time to go from `s`
  to `s+1` infected is geometric with mean `n(n-1)/(2s(n-s))`. Summing and
  using `1/(s(n-s)) = (1/n)(1/s + 1/(n-s))` gives the closed form
  **`E[cover] = (n-1)·H_{n-1}`** (`H_m` = the `m`-th harmonic number) — this
  simplifies further than the more general form quoted in the task prompt
  and is exact, not asymptotic. Compared against the MC:

  | n | exact E[C]/n | MC mean/n | MC SEM/n | z-score |
  |---|---|---|---|---|
  | 16 | 3.1108 | 3.1123 | 0.01865 | 0.081 |
  | 64 | 4.6544 | 4.6427 | 0.01998 | -0.587 |

  Both within 1σ. This is strong independent confirmation of the simulation
  core (layer rule, off-by-one, sampling) on a case with a known closed form.

**Bottom line:** the simulation core is correct and independently verified
against a closed-form analytic case. The two findings above are both about
*which sites get tested*, not about the epidemic mechanics: F-lc-1 is a
real, measured (up to 8.5% and growing) under-report for `random_regular`
from an unlicensed vertex-transitivity assumption that the family's own
docs explicitly disclaim; F-lc-2 is an overclaim in the README's prose about
what the `ln n` vs. power-law distinction the finite `n`-range can actually
establish. Neither invalidates the qualitative two-class finding (ring-like
families linear, expander-like families sub-linear), but both should be
fixed before the ratio table or the "grows like ln n" language is relied on
downstream.

---

## Implementer note, 2026-09-03

Both F-lc-1 and F-lc-2 applied. F-lc-1: `pick_sources` now tests every site
for `random_regular` (200 samples/site) and, exhaustively for n<=64 (else
root+leaves+one-per-depth), for `tree`; the five genuinely vertex-transitive
families keep the one-site shortcut but it is now asserted (equal degrees +
explicit allowlist) rather than assumed. Re-ran the full sweep and
`analyze.py`; random_regular's worst-site/n rose (as predicted) by ~4.5% at
n=16 to ~10% at n=64, and the measured/predicted ratio table's
random_regular row fell from 4.86->3.38 to 4.74->3.12 accordingly. Scaling
classification did not flip for any family. F-lc-2: added a free power-law
`n^p` fit to `fit_scaling`, reported alongside ln n/sqrt n/n in the README
table; as the auditor predicted, `p` lands near the grid floor (~0.02-0.08)
for every family classified `ln n`, confirming the degeneracy. README
language softened accordingly. See `README.md` and
`results/lightcone_cover.json` (`analysis.families.*.scaling_fit.power`).
