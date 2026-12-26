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

Leading depth in **gates per site** for qubits, as the number of sites `n` grows
at fixed error:

| circuit family | anticoncentration | additive error | relative error | additive, strong | relative, strong |
|---|---|---|---|---|---|
| random perfect matchings | 0.55 ln n | 0.27 ln n | 0.55 ln n | 1.34 ln n | **0.76 n** |
| complete graph | 0.83 ln n | 0.42 ln n | 0.83 ln n | 1.25 ln n | **1.16 n** |
| star | 1.33 ln n | 0.67 ln n | 1.33 ln n | 1.00 ln n | **1.85 n** |
| cycle | 5.00 ln n | 2.50 ln n | 5.00 ln n | **0.83 n** | **3.47 n** |
| brickwork, periodic | 2.24 ln n | 1.12 ln n | 2.24 ln n | **0.42 n** | **1.55 n** |

"Strong" means that the circuit's inverse, conjugate or transpose may also be
used. The [full table](summary_table/TABLE.md) has all ten families and defines
each measure.

- **The usual measures need depth of order ln n in every family**, one-dimensional
  ones included.
- **Strong additive error separates the families.** It takes order ln n on the
  perfect-matching, complete, star, hypercube and tree circuits, and order n on the
  one-dimensional ones and on the spiral staircase (a star whose spokes fire in a
  fixed order).
- **Strong relative error takes order n in every family.**

**These are best estimates of the leading term, not theorems, unless marked
otherwise.** The [status page](summary_table/STATUS.md) says for each entry whether
it is proved, derived, numerical or an estimate. The spectral gap is proved for
seven of the ten families. Some leading terms were already known; each family's
page cites the earlier work.

![Strong relative error for random perfect matchings: exact depths against the asymptotic formula](families/perfect_matching/figures/form_pm_relstrong.png)

*Random perfect matchings, strong relative error. Left: computed depths (points)
and the asymptotic formula (lines). Right: their difference, in layers. Faded points
rely on a symmetry reduction that was not checked separately at that n.*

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
