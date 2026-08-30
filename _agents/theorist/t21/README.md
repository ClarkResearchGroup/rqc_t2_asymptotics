# T21 reproduction code — the two frames of one map

Kept here for the same reason as `t20/`: the session scratchpad is lost at spawn
end. Nothing in `shared/`, `tests/` or `families/` depends on it. Several files
`sys.path`-import `../t20/koenigs.py` and `../t20/branch.py`, which supply
`Lambda`/`C_kappa`/`alpha` and `phi(s)=E[e^{-sW}]` respectively; those two are
the objects under test here and were **not** rewritten, deliberately, so this
session's checks bear on the same code the T20b conclusions rest on.

Interpreter `/opt/miniconda3/envs/rqc-t2/bin/python`. Every file is seconds.

| file | what it establishes |
|---|---|
| `conj.py` | sympy. All three quadratics conjugate to `w -> w^2 + c^2`, `c = q/(q^2+1) = gate_coefficient(q)`; fixed points and multipliers; and that `lam*m = 4k` is **Vieta for every quadratic**, hence checks nothing. `rem:normalform`. |
| `tail.py` | Fable's `varphi(u) = lim f^oT(1 - u M^-T)` against our `phi(s) = lim f^ok(exp(-s/m^k))`: agree to `1e-20` over `u = 1e-3..1e8`, so it is the same `W`. Then the left-tail exponent **measured** off `phi` (log-log slope), not assumed: matches `alpha` to `1.3e-11` (q=2), `1.9e-7` (q=3). `E[W]=1` asserted on both forms — the underflow guard. |
| `periodic.py` | the phase-locked test of `lem:twoframes(ii)`: `Pi` in the repelling frame vs the attracting frame, ten phases per period, **with a half-period shift as the discriminator**. |
| `exact.py` | `h(s) s^alpha` at `s, ms, m^2 s, m^3 s` for moderate `s` — verifies `lem:twoframes(i)` as an EXACT statement, not an asymptotic one. |
| `fourier.py` | Fourier coefficients of `Pi` and the `Gamma(alpha+1+2 pi i k/ln m)` factor to `W`'s left-tail modulation. `rem:gammafactor`. |
| `moments2.py` | `E[W^s]` by Mellin continuation, three gates (integer-moment recursion off-integer, direct Laplace for negative `s`, decay of `mu_j/j!`). Supplies the refutation table in `rem:kappafunctional`. |

`moments.py` is **not** kept: its first version put the `[0,1]` Mellin piece
under `mp.quad` on a subtracted integrand, which cancels catastrophically and
returned `E[W^2] = -1.8e31`. The integer-moment gate caught it. The kept version
does that piece analytically. Recorded because the failure is instructive, not
because the file is.
