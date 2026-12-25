# Graph families

Each folder here is a random circuit on a fixed interaction graph. All use the
same step: draw one edge uniformly at random and apply one Haar-random two-site
gate to it. A step is therefore one gate. Parallel schedules on similar graphs
are elsewhere (`../brickwork`, `../perfect_matching`, `../spiral_staircase`).

## Families with asymptotic depth formulas

These appear in `summary_table/`. Each folder's `theory.tex` gives the formulas
and their status. `r = lim n(1 - lambda_1)` is the spectral gap at `q = 2`.

| folder | graph | `r` |
|---|---|---|
| [complete](complete/) | complete graph | 6/5 |
| [hypercube](hypercube/) | hypercube `Q_m` | 6/5 |
| [star](star/) | one hub joined to all other sites | 3/4 |
| [cycle](cycle/) | ring | 2/5 |
| [path](path/) | open chain | 1/5 |
| [tree](tree/) | incomplete binary tree | 0.338 (numerical) |

## Families with partial results

No asymptotic depth formula is given for these.

| folder | graph | what exists |
|---|---|---|
| [cayley](cayley/) | Cayley graphs of symmetric groups | gap at `n = 6, 24`; a few exact depths |
| [clique_path](clique_path/) | row of cliques | gap, with a formal large-clique form; exact depths to `n = 49` |
| [lps](lps/) | LPS Ramanujan graphs | gap and depths at `n = 24` |
| [prism](prism/) | circular ladder | exact gap to `n = 24`; depths to `n = 20` |
| [random_regular](random_regular/) | random regular expanders | gap per instance; depths to `n = 22` |

[lightcone](lightcone/) is not a family: it is a Monte Carlo study of light-cone
cover times across them.

## Scripts that span families

| file | purpose |
|---|---|
| `walsh_consequences.py` | checks the gap theorems of `theory/gap_lower_bound.tex` on these families; results summarised in `walsh_consequences_tight.md` |
| `argmax_check.py` | tests whether a fixed label is the slowest one for the strong additive error |
| `notions_sweep.py` | additive and measurable errors for complete, cycle and path |
| `notions_sweep_check.py` | plots the exact curves of the sweep against their asymptotes |
| `rank_k_reach.py` | truncated-eigenvector depths on path and cycle, and how far they reach |
| `growth_fits.py` | empirical fits of depth per site for random regular, prism and cycle |

A *label* is a bit string with one bit per site; it indexes a state of the Markov
chain that carries the second moment (`theory/convergence_notions.tex`). Scripts
are run from the repository root and write to `results/` folders, which are not
tracked.
