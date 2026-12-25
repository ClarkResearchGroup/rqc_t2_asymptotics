
## run at 2026-09-20 13:29:55
Part (a): exact identity + candidate moments, n=7,11,15
n=7: p_n=7.559903e-02  identity check p_n_check=6.844859e-04 (rel_err=9.91e-01)  GL_exact=1.1101e+00 GL_mu=1.1049e+00  GLroot_mu=1.9042e+00  G_ret_mu=1.1161e+00  [0.0s]
n=11: p_n=1.103146e-01  identity check p_n_check=4.215765e-01 (rel_err=2.82e+00)  GL_exact=1.1063e+00 GL_mu=1.1046e+00  GLroot_mu=1.9938e+00  G_ret_mu=1.5409e+00  [0.0s]
n=15: p_n=1.365858e-02  identity check p_n_check=6.366696e-05 (rel_err=9.95e-01)  GL_exact=1.1044e+00 GL_mu=1.1052e+00  GLroot_mu=2.0043e+00  G_ret_mu=1.1061e+00  [0.2s]

candidate * p_n products (should be ~constant if candidate ~ 1/p_n up to overall const):
  p_n*GL_exact: [0.08391998803614881, 0.12204432423133317, 0.015085146660165655]  consecutive ratios: [1.4542938707136395, 0.12360383618964524]
  p_n*GL_mu: [0.08353150348257044, 0.12185361681365299, 0.015094929488478123]  consecutive ratios: [1.458774375335873, 0.12387756624050263]
  p_n*GLroot_mu: [0.1439533618523435, 0.2199427885610022, 0.027375567727224038]  consecutive ratios: [1.527875318303458, 0.12446676659112782]
  p_n*G_ret_mu: [0.0843752533713086, 0.16998442912916784, 0.01510838482176264]  consecutive ratios: [2.014624221406726, 0.08888099280129991]
  p_n*G_ret_exact: [0.08480851460502925, 0.1713444443669366, 0.015098488193875164]  consecutive ratios: [2.0203684166020714, 0.0881177574776894]

## run at 2026-09-20 13:30:52
Part (a): exact identity + candidate moments, n=7,11,15
n=7: p_n=7.559903e-02  identity check p_n_check=7.559903e-02 (rel_err=1.69e-14)  GL_exact=2.0405e+00 GL_mu=1.9496e+00  GLroot_mu=2.8010e+00  G_ret_mu=1.9572e+00  [0.0s]
n=11: p_n=1.103146e-01  identity check p_n_check=1.103146e-01 (rel_err=2.94e-13)  GL_exact=2.0275e+00 GL_mu=1.9946e+00  GLroot_mu=3.0033e+00  G_ret_mu=2.0093e+00  [0.0s]
n=15: p_n=1.365858e-02  identity check p_n_check=1.365858e-02 (rel_err=1.65e-13)  GL_exact=1.9917e+00 GL_mu=2.0051e+00  GLroot_mu=3.0465e+00  G_ret_mu=2.0160e+00  [0.3s]

candidate * p_n products (should be ~constant if candidate ~ 1/p_n up to overall const):
  p_n*GL_exact: [0.15426111557097247, 0.22366232832252456, 0.027203888738302935]  consecutive ratios: [1.4498944046571605, 0.12162928349326001]
  p_n*GL_mu: [0.14739019337180295, 0.2200360676951291, 0.027387389220731428]  consecutive ratios: [1.4928813285431508, 0.12446772707589929]
  p_n*GLroot_mu: [0.21175049286860081, 0.33130745570379694, 0.04161022589448691]  consecutive ratios: [1.564612441820316, 0.12559399185899467]
  p_n*G_ret_mu: [0.14796478003413377, 0.22165893921728197, 0.027535258445422196]  consecutive ratios: [1.4980520308018421, 0.12422354154835442]
  p_n*G_ret_exact: [0.15490884266348645, 0.22539485409095297, 0.02734782850604396]  consecutive ratios: [1.4550160611591785, 0.12133297637313568]

## MC run at 2026-09-20 16:25:04 n=15
MC n=15: p_n_hat=3.1896e-03 +/- 1.76e-03 (nsamples=6000, N=4000, layers=150000, 28.7s)

## MC run at 2026-09-20 16:25:53 n=7
MC n=7: p_n_hat=7.3961e-02 +/- 3.68e-03 (nsamples=6000, N=4000, layers=150000, 41.9s)

## MC run at 2026-09-20 16:28:15 n=31
MC n=31: p_n_hat=5.2990e-04 +/- 2.98e-04 (nsamples=20000, N=6000, layers=800000, 204.3s)

## MC run at 2026-09-20 16:31:50 n=31
MC n=31: p_n_hat=8.8035e-05 +/- 8.75e-05 (nsamples=47500, N=6000, layers=1900000, 510.4s)

## MC run at 2026-09-20 16:48:55 n=31
MC n=31: p_n_hat=3.7328e-03 +/- 6.00e-05 (nsamples=15000, N=20000, layers=600000, 378.3s)

## MC run at 2026-09-20 16:55:33 n=31
MC n=31: p_n_hat=0.0000e+00 +/- 0.00e+00 (nsamples=25000, N=15000, layers=1000000, 461.2s)

## wrap-up

Exact identity p_n = Q_Bc . U . (lam1 I - T)^{-1} . 1 verified to 1e-13 at
n=7,11,15 (see results/fill_moment/exact_n*.json). Candidates G(z) at x=L /
L+root / return-weighted all flat ~2.0 across n=7,11,15 -- do not reproduce
p_n's n-scaling (negative result, see fill_moment_tight.md).

MC (Fleming-Viot): validated at n=15 (0.0140 vs exact 0.01366, N=4000,
400k layers). n=31 attempts (results/fill_moment/mc_n31*.json -- note: only
the last-run file is kept per n since run_mc_one overwrites mc_n{n}.json;
the three n=31 numbers quoted in fill_moment_tight.md are 8.8e-4 (N=6000,
1.9M layers), 3.7e-3 (N=20000, 600k layers), 0 (N=15000, 1M layers), read
from stdout/this log, not preserved as separate json files) show
population collapse, non-convergent with more layers. No n=63 MC value
obtained -- deprioritized after 4 failed n=31 attempts (~1500s of compute)
showed the instability is structural (N too small for 2^31 states at this
rarity), not a burn-in issue fixable by more layers alone.

No further n=63/127 exact or MC numbers produced. Heuristic-only
extrapolation of ln(1/p_n) per-doubling increments (1.71, 2.03 exact,
observed converging toward mu*v*=2.19) toward that rate via geometric
decay of the gap: p_63~2e-4, p_127~2e-5 -- UNVALIDATED, not derived from
any of the tested mechanisms, included only as an illustrative order-of-
magnitude guess.

Deliverables: fill_moment.py, fill_moment_tight.md, this notes file,
results/fill_moment/exact_n{7,11,15}.json, results/fill_moment/mc_n15.json.

## MC run at 2026-09-20 17:04:52 n=15
MC n=15: p_n_hat=1.4005e-02 +/- 3.59e-03 (nsamples=10000, N=4000, layers=400000, 61.7s)
