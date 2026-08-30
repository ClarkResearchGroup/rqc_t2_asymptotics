# T20 reproduction code — offered for promotion, not a home

Kept here only because the session scratchpad is lost at spawn end and audit
finding C6 says that is how a gated construction disappears. **The natural home
is `families/perfect_matching/`**, which had a live owner when this was written;
routed to that owner rather than landed. Nothing in `shared/` or `tests/`
depends on it.

What each file is, and what it is evidence for:

| file | role |
|---|---|
| `chain.py` | the exact `2n-1`-state lumping of the mixed extremal row to `(h, 1{i0 in A})`. Built from the matching combinatorics here. **This is the measured object.** |
| `gate.py` | gates `chain.py` against `shared/kernels.py`'s full `2^n` route, n=4,6,8, q=2,3: lumped law, TVD and `E[h]` all `<= 4.3e-14`. Run this first; it is the only reason any number below is worth reading. |
| `koenigs.py` | `Lambda`, `C_kappa`, `alpha`, `a` for `F(v)=(v^2+q^2)/(q^2+1)`, boundary-stable `delta`-recursion, written from scratch. Reproduces `C_kappa=35.347247` and `a=0.663855/0.930531`. **Supplies the predictions; touches no chain.** |
| `meanmap.py` | sympy check that `v = q^2(1-h/N)` makes the finite-N mean map exact, with its fixed points and multipliers. |
| `run2.py` | the sweep, in the **deviation gauge**. Use this, not the raw gauge — see the log's trap 1. |
| `depths.py` | the headline test: `T_eps(n) - S ln n` constant in n, against the old clock. |
| `amp.py`, `analyse2.py` | the slope `a` and the clock coefficient, per n. |
| `spec.py` | the `lambda_1(n)` and doublet measurements, and the size-chain sub-multiset check. |

Interpreter: `/opt/miniconda3/envs/rqc-t2/bin/python`. Largest run
(`run2.py <q> 58 ...,16384`) is ~30 s per q, single process, well inside the cap.
