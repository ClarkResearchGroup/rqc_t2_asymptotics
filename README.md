# How fast do random quantum circuits look random?

This repository studies how deep a random quantum circuit must be before its
second moments match those of a Haar-random unitary. It gives asymptotic depth
formulas for ten circuit families and several measures of "close to Haar", with
the exact numerics used to check them. It builds on D. Belkin, J. Allen and
B. K. Clark, *Apparent Universal Behavior in Second Moments of Random Quantum
Circuits* ([arXiv:2510.23726](https://arxiv.org/abs/2510.23726)).

At second order, the circuit average reduces to a Markov chain on bit strings.
The spectral gap of that chain and the weight of its slowest modes set the depth.
Symmetry makes many of these chains small enough to solve exactly, in the best
cases at thousands of sites.

## Main results

Depth at which each family gets close to Haar, in gates per site, for n qubits. Each
entry is the leading term for large n at fixed error. On the graphs, gates come one at
a time, each on a uniformly random edge. Of the others, brickwork has fixed layers, the
spiral staircase goes round the edges of a star in a fixed order, and perfect matching
pairs up all the qubits at random in each layer.

<!-- table:start -->

| family | gap rate | anticoncentration | weak additive | weak relative | strong additive | strong relative |
|---|---|---|---|---|---|---|
| ***Graphs, random edges*** | | | | | | |
| [path](families/graphs/path/) | 0.20 | 5.00 ln n | 2.50 ln n | 5.00 ln n | **1.67 n** | **6.93 n** |
| [cycle](families/graphs/cycle/) | 0.40 | 5.00 ln n | 2.50 ln n | 5.00 ln n | **0.83 n** | **3.47 n** |
| [complete graph](families/graphs/complete/) | 1.20 | 0.83 ln n | 0.42 ln n | 0.83 ln n | 1.25 ln n | **1.16 n** |
| [hypercube](families/graphs/hypercube/) | 1.20 | 0.83 ln n | 0.42 ln n | 0.83 ln n | 1.28 ln n\* | **1.16 n** |
| [star](families/graphs/star/) | 0.75 | 1.33 ln n | 0.67 ln n | 1.33 ln n | 1.00 ln n | **1.85 n** |
| [binary tree](families/graphs/tree/) | 0.34 | 2.46 ln n | 1.23 ln n | 2.46 ln n | 10.66 ln n\* | **3.41 n**\* |
| ***Other gate patterns*** | | | | | | |
| [brickwork, open](families/brickwork/open_boundary/) | 0.45 | 2.24 ln n | 1.12 ln n | 2.24 ln n | **0.83 n** | **3.11 n** |
| [brickwork, periodic](families/brickwork/periodic_boundary/) | 0.89 | 2.24 ln n | 1.12 ln n | 2.24 ln n | **0.42 n** | **1.55 n** |
| [spiral staircase](families/spiral_staircase/) | 0.81 | 2.47 ln n | 1.23 ln n | 2.47 ln n | **0.27 n** | **1.71 n** |
| [perfect matching](families/perfect_matching/) | 1.83 | 0.55 ln n | 0.27 ln n | 0.55 ln n | 1.34 ln n | **0.76 n** |

<!-- table:end -->

Bold: linear in n. \*: not settled. The gap rate is a speed, so larger is faster. "Strong"
means that the circuit's inverse, conjugate or transpose may also be used. The
[full table](summary_table/TABLE.md) defines every measure.

**These are best estimates of the leading term, not theorems, unless marked
otherwise.** The [status page](summary_table/STATUS.md) says for each entry whether
it is proved, derived, numerical or an estimate. The spectral gap is proved for
seven of the ten families. Some leading terms were already known; each family's
page cites the earlier work.

![Strong relative error for random perfect matchings: exact depths against the asymptotic formula](families/perfect_matching/figures/form_pm_relstrong.png)

*Random perfect matchings, strong relative error. Left: computed depths (points)
and the asymptotic formula (lines). Right: their difference, in layers. Faded points
rely on a symmetry reduction that was not checked separately at that n.*

## Surprises: Strong additive is the odd one out

Every other depth in the table scales the same way in all ten families: like ln n for
anticoncentration and the weak errors, like n for strong relative error. Strong additive
depth is logarithmic in five families and linear in the other five. It has to wait for an
operator on a single qubit to spread over the whole system, which the spectral gap does
not measure.

- **Repeating the gate order changes logarithmic depth to linear.** On a star, every
  gate joins the hub to one of the other qubits. Choosing that qubit at random each time
  gives strong additive depth of order ln n. Going round the qubits in the same order
  every sweep, which is the spiral staircase, gives order n.
- **The ranking of families reverses.** On every other measure, random perfect
  matchings beat the complete graph, and the complete graph beats the star. On strong
  additive error the order is exactly the opposite. The reversal is asymptotic: at error
  0.01 the star overtakes the complete graph only beyond a few million qubits, and the
  complete graph overtakes the matchings only beyond about 10^10.
- **The hypercube matches the complete graph on everything else.** Each qubit has only
  log2 n neighbours, yet the leading terms agree in every other column. On strong
  additive error the hypercube is slightly slower (1.28 against 1.25), because the far
  corners of the cube take longer to reach. The value 1.28 is an estimate, and the
  difference is too small to test at the sizes we can compute.

## Try it

```bash
conda env create -f environment.yml
conda activate rqc-t2
python examples/quickstart.py
```

The quickstart takes a few seconds. It computes exact depths for the
perfect-matching circuit up to 512 qubits and prints them beside the formulas.

`python -m pytest` runs the tests (about two minutes), and
`python summary_table/generate_table.py` rebuilds the tables.

## Where things are

| Path | Contents |
|---|---|
| [`summary_table/`](summary_table/) | The results table, its status page, and the script that builds both |
| [`theory/`](theory/) | Definitions, proofs of the spectral-gap bounds, and shared methods. Start with its README |
| [`families/`](families/) | One folder per circuit family: README, `theory.tex`, code, reference values |
| [`shared/`](shared/) | Numerical kernels and solvers used by all families |
| [`figures/`](figures/) | Plotting scripts |
| [`notes/`](notes/) | Working records, kept for transparency and not maintained |
| [`references.bib`](references.bib) | Bibliography |

Build any `.tex` file with `tectonic <file>`. Most figure scripts need the raw run
outputs, which are not in git; [`figures/README.md`](figures/README.md) explains
where they go.

## How this was made

Most of the code, derivations and text were written by AI agents (Anthropic's
Claude), directed by Daniel Belkin. The results are checked by the test suite and by
comparison with exact numerics, but have not been peer reviewed. The git history
keeps the full record of the work, including the agents' own notes; statements in old
commits may be superseded. If you find a
mistake, please open an issue.

## Citing and licence

See [`CITATION.cff`](CITATION.cff). Released under the [MIT licence](LICENSE).
