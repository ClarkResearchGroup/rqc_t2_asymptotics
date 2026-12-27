# RQC 2nd-Moment Convergence-Rate Asymptotics

Semi-empirical asymptotic formulas for how fast random quantum circuit ensembles'
2nd moments converge to Haar. We give scaling and leading-order constants for many circuit families and several notions of convergence. In most cases our results are supported by numerics and believed to be exact, but a few involve curve fits. See [here](https://github.com/ClarkResearchGroup/rqc-lean) for proofs of a few of these results. 

# Summary of results for qubits
[TODO: insert summary table]

Results with an asterisk involve fitted constants. For all other results, formulas for general local dimension can be found in the appropriate [TODO: is this theory.tex]?

# Where these results come from
The first step is determining the optimal distinguishing experiment, following the ideas of [2510.23726](https://arxiv.org/abs/2510.23726). We then try to take the limit of large $n$ and small $\epsilon$ along some path and verify numerically that the same behavior holds for the path of interest (first $n$ large, then $\epsilon$ small). A detailed recipe suitable for LLMs to follow may be found in PATTERN.md

# Surprises: Strong additive error is subtle
Most of these results came out as expected. However, there were a few surprises, all related to strong additive error. [TODO: fill in list/short explanations.]
