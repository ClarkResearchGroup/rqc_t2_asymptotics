# Figure scripts

Run a script from the repository root with `python figures/<name>.py`. Two of
them, `star.py` and `formfig.py`, use relative paths and must be run from inside
`figures/`.

Raw run outputs (`families/**/results/`, and the matrix-product points under
`results/overnight_2026-10-07/`) are not in git. They are provided as a separate
release archive, `figure_data.zip`, to be unpacked at the repository root. The
last column says whether a script has its input data in a plain clone:

- **yes**: it runs from the clone alone;
- **partly**: it runs from the clone but leaves out some points;
- **archive**: it needs `figure_data.zip`.

"Depth" means the circuit depth at which an error measure first falls below a
threshold `eps`. Exact, approximate and fitted curves are told apart in each
script's docstring.

| Script | What it shows | Data in repo |
|---|---|---|
| `addstrong_depth_vs_n.py` | Strong additive error: depth per site against `n` for the graph families | archive |
| `brickwork_exact.py` | Brickwork, open and periodic: exact depths for all five error measures | archive |
| `brickwork_forms.py` | Brickwork: exact depths against the asymptotic formulas; the approximate matrix-product points need the archive | partly |
| `compare_addstrong_brick_path.py` | Strong additive depth per site: open and periodic brickwork, path, cycle | archive |
| `complete_rank_ablation.py` | Complete graph, strong additive error: exact against rank-1 and rank-2 truncations | archive |
| `form_complete.py` | Complete graph: one figure per asymptotic formula | yes |
| `form_pm.py` | Random perfect matchings: one figure per asymptotic formula | yes |
| `form_star_additive.py` | Star: amplitude of the weak additive error | archive |
| `form_star_amplitude.py` | Star: amplitude constants of anticoncentration and weak relative error | archive |
| `form_star_depthgap.py` | Star: depth gap between the 2-design depth and the anticoncentration depth | archive |
| `form_tree.py` | Binary tree: rate, amplitude and depth figures | archive |
| `formfig.py` | Star: spectral gap against its asymptotic value | archive |
| `graphs_gap.py` | Path and cycle: spectral gap, closed form against dense eigenvalues | archive |
| `graphs_strong_Tvn_form.py` | Path and cycle: strong error measures, formulas against exact data | archive |
| `graphs_weak_Tvn.py` | Path and cycle: weak error measures, depth per site against `n` | archive |
| `hypercube_rows.py` | Hypercube: spectral gap and five error measures against predictions | archive |
| `lightcone_vs_measured.py` | Measured strong additive depth against a Monte Carlo lightcone estimate with one fitted constant per family | archive |
| `path_rank_r.py` | Path: effect of keeping only `r` eigenpairs | archive |
| `rank_r_addstrong_cayley.py` | Strong additive depth against `n`, exact and rank-8 approximate series | archive |
| `relweak_tree_star_path_q2.py` | Weak relative depth on tree, star and path: data against predictions | archive |
| `star.py` | Star: anticoncentration against weak relative error | archive |
| `star_strong.py` | Star: exact strong-error data against the asymptotic laws | archive |
| `star_tilt.py` | Star: shape of the dominant eigenvector (computed, no stored data) | yes |
| `tn_brickwork.py` | Brickwork: approximate matrix-product results at larger `n` | archive |
| `tn_brickwork_notions.py` | Brickwork: exact and approximate depths side by side | archive |
| `tree_vs_star_vs_path.py` | Strong additive depth on tree, star and path | archive |

The other modules draw nothing on their own: `figstyle.py` (axis style),
`exact_weekend.py`, `complete_series.py`, `pm_series.py` and `tree_series.py`
(data loading).

PNG files are not tracked, apart from those that the `.tex` documents include.
