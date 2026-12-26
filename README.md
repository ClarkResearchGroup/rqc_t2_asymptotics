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

![Leading depth of ten circuit families for six measures, with four contrasts highlighted; the same numbers are in summary_table/TABLE.md](summary_table/highlights.png)

"Strong" means that the circuit's inverse, conjugate or transpose may also be used.
The [full table](summary_table/TABLE.md) defines every measure. Four results we did not
expect:

1. **Repeating the gate order changes the scaling.** On a star, firing the spokes in
   random order reaches strong additive error in about ln n gates per site. Repeating
   one fixed order every sweep takes a number that grows linearly in n, although its
   spectral gap is larger. In exact data at error 0.01, the random order wins from 14
   qubits on.
2. **The hypercube matches the complete graph**, although each qubit has only log2 n
   neighbours. The approach is slow: the hypercube still needs about 13% more depth
   for relative error at 32 qubits (error 0.001).
3. **A tree beats a ring despite a smaller gap.** Strong additive error takes order ln n
   on the binary tree and order n on the ring. The tree wins from about 25 qubits (error
   0.001).
4. **Closing a chain into a ring doubles the gap but does not change how
   anticoncentration grows with n.** The open chain costs only a constant number of extra
   gates per site.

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
