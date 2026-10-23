"""Builds results/amplitude_theory.json['landing_n32'] (2026-10-23) from the fetched n=32
exact dense JSONs, lumped_aut_n32.json and the pre-landing predictions in
amplitude_theory.json / reference/table_entry_draft.json; every number is recomputed
from those files.  `python landing_n32.py` prints the record, `... write` adds it
(refuses if present; leaves every other key byte-identical)."""
import json, math, os, sys
import numpy as np
H = os.path.join(os.path.dirname(os.path.abspath(__file__)), 'results') + '/'
z = json.load(open(H + 'exact_dense/hypercube_zero_same_n32.json'))
p = json.load(open(H + 'exact_dense/hypercube_probe_mixed_n32.json'))
al = json.load(open(H + 'lumped_aut_n32.json'))
am = json.load(open(H + 'amplitude_theory.json'))
lam1 = al['spec']['even']['lam1']
nl = -math.log(lam1)
lc = al['curve']['even_b0']['curve']

def treach(c, key, eps):
    T = np.array(c['T']); y = np.array(c[key])
    if not (y[-1] <= eps):
        return None
    i = int(np.argmax(y <= eps))
    return float(T[i-1] + (math.log(y[i-1]) - math.log(eps)) / (math.log(y[i-1]) - math.log(y[i])) * (T[i] - T[i-1]))

# --- gate F-hc-9 / route overlap, hc_z32 vs exact Aut-lumped
zc = z['curve']; zT = np.array(zc['T'])
assert (np.array(lc['T'])[:len(zT)] == zT).all()
gate = {}
for k in ('L1', 'rel', 'diag'):
    a = np.array(zc[k]); b = np.array(lc[k])[:len(zT)]
    r = np.abs(a - b) / np.abs(b)
    gate[k] = dict(max_rel_diff=float(r.max()), at_T=int(zT[r.argmax()]))
gate_o = dict(T_range=[int(zT[0]), int(zT[-1])], pass_threshold=1e-8, passed=bool(max(g['max_rel_diff'] for g in gate.values()) <= 1e-8), **gate)
EPS = (1e-1, 1e-2, 1e-3, 1e-6)
hcz = dict(job='hc_z32', row='same sector, b = 0 (all-zero)', file='results/exact_dense/hypercube_zero_same_n32.json',
           slurm_job=z['slurm_job'], host=z['host'], threads=z['threads'], wall_s=z['wall_s'], wall_h=z['wall_s']/3600,
           peak_mem_MB=z['peak_mem_MB'], T_final=z['T_final'], reached_stop=z['reached_stop'],
           T_reach_L1={str(e): treach(zc, 'L1', e) for e in EPS},
           T_reach_rel_eq_diag={str(e): treach(zc, 'rel', e) for e in EPS},
           json_T_reach_L1_1em3=z['T_reach_L1']['0.001'], json_T_reach_rel_1em3=z['T_reach_rel']['0.001'],
           gate_F_hc_9=gate_o)
# --- hc_p32
pc = p['curve']; pT = np.array(pc['T'])
def rate(k, t, w=1):
    y = np.array(pc[k]); i = t - 1
    return -(math.log(y[i+w]) - math.log(y[i-w])) / (2*w)
rates = {str(t): dict(rel=rate('rel', t), L1=rate('L1', t)) for t in (800, 1000, 1200, 1400, 1450)}
def gslope(T_star, w=3):
    L = np.array(pc['L1']); T = pT
    g = L / lam1**T
    i = int(round(T_star)) - 1
    sl = (g[i+w] - g[i-w]) / (T[i+w] - T[i-w])
    steps = [float(g[j+1] - g[j]) for j in range(i-w, i+w)]
    return dict(b=float(sl), b_over_sqrt_n=float(sl/math.sqrt(32)), g_at_Tstar=float(g[i]), T0=float(T_star - g[i]/sl),
                step_slope_min=min(steps), step_slope_max=max(steps))
hcp = dict(job='hc_p32', row='mixed sector, single zero b = (1<<32)-2', file='results/exact_dense/hypercube_probe_mixed_n32.json',
           slurm_job=p['slurm_job'], host=p['host'], threads=p['threads'], wall_s=p['wall_s'], wall_h=p['wall_s']/3600,
           peak_mem_MB=p['peak_mem_MB'], T_final=p['T_final'], reached_stop=p['reached_stop'],
           stop_note='stop was L1 < 1e-4 and rel < 1e-4 (cluster/tasks_graphs/hypercube_dense.txt); stop flags not recorded in the JSON (F-hc-2)',
           eps_final=dict(L1=pc['L1'][-1], rel=pc['rel'][-1]),
           T_reach_L1={str(e): treach(pc, 'L1', e) for e in EPS},
           T_reach_rel_eq_diag={str(e): treach(pc, 'rel', e) for e in EPS},
           json_T_reach_L1_1em3=p['T_reach_L1']['0.001'], json_T_reach_rel_1em3=p['T_reach_rel']['0.001'],
           rel_equals_diag_all_T=bool(np.array_equal(np.array(pc['rel']), np.array(pc['diag']))),
           minus_ln_lam1_AutTop=nl, lam1_AutTop=lam1, lam1_status='Aut-invariant top (F-hc-13: class top only conditionally)',
           local_rate=rates,
           local_rate_note='rel rate at T=1400 is 0.033652 vs -ln lam1 = 0.033642 (3e-4 relative), falling toward it; L1 rate 0.03282 still rising (the (T - T0) tunnelling factor). Supports the Aut-invariant top at 3e-4 on the rate; does not resolve the 7.6e-8 pair splitting.')
# --- predictions vs exact
pr = am['tunnel']['n32_estimate']['reach']
cmpd = {}
for e, key in ((1e-3, '0.001'), (1e-6, '1e-06')):
    ex = treach(pc, 'L1', e)
    cmpd[str(e)] = dict(T_exact=ex, T_Kn_transport_rank1=pr[key]['T_Kn_transport'], shift_gates=ex - pr[key]['T_Kn_transport'],
                        theorist_estimate_range=pr[key]['T_est_range'], exact_minus_estimate_range=[ex - pr[key]['T_est_range'][1], ex - pr[key]['T_est_range'][0]],
                        rule_threshold_gates=15.0, rule_fired=bool(ex - pr[key]['T_Kn_transport'] >= 15.0))
rel_pred = am['reach']['mixed_single_zero']['32'] if '32' in am['reach']['mixed_single_zero'] else None
n32p = am['tunnel'].get('n32_estimate')
# strong relative prediction: n32_mixed_predictions lives in the draft JSON
dr = json.load(open(H + '../reference/table_entry_draft.json'))['finite_n_accuracy']['n32_mixed_predictions']['strong_relative_T']
rel_cmp = {}
for e, key in ((1e-3, '0.001'), (1e-6, '1e-06')):
    ex = treach(pc, 'rel', e)
    rel_cmp[str(e)] = dict(T_pred=dr[key], T_exact=ex, diff_gates=(ex - dr[key]) if ex is not None else None,
                           rel_diff=((ex - dr[key]) / ex) if ex is not None else None, status='confirmed' if ex is not None else 'not reached (stop rel<1e-4 at T_final=1454)')
# --- transport diagnostics: local slope b of L1/lam1^T, T0, against K_n
kn = am['tunnel']['kn']['32']
b3 = gslope(cmpd['0.001']['T_exact']); b6 = gslope(cmpd['1e-06']['T_exact'])
q = am['tunnel']['q']
bQ16 = q['16']['0.001']['b_over_sqrt_n']; bQ8 = q['8']['0.001']['b_over_sqrt_n']
diag = dict(
    note='tunnelling form L1 = lam1^T b (T - T0); b = d/dT[L1/lam1^T] at the crossing (central difference, +-3 gates), lam1 = Aut-invariant top; the step slopes are flat over the window (min/max recorded), which is the consistency check on lam1. Method reproduces the n=16 values in tunnel.q (0.7459).',
    b_Q_over_sqrt_n={'8': bQ8, '16': bQ16, '32': b3['b_over_sqrt_n']},
    b_Q_1em3=b3, b_Q_1em6=b6,
    K_n_32_1em3=dict(b=kn['0.001']['b'], b_over_sqrt_n=kn['0.001']['b_over_sqrt_n'], A_eff=kn['0.001']['A_eff'], T0=kn['0.001']['T'] - kn['0.001']['A_eff']/kn['0.001']['b']),
    b_Q_over_b_K_32=b3['b']/kn['0.001']['b'], predicted_b_ratio_range=am['tunnel']['n32_estimate']['R_b_Q_over_b_K'],
    T0_Q_minus_T0_K=b3['T0'] - (kn['0.001']['T'] - kn['0.001']['A_eff']/kn['0.001']['b']),
    reading='b ratio landed inside the predicted 2.07-2.34; the miss of the estimate (448-452 vs exact 445.26) is the shared-T0 assumption: T0_Q is ~50 gates above T0_K (T0 at the 1e-3 crossing; 181.7 vs 131.5). b_Q/sqrt n = 0.005, 0.746, 2.146 is still rising at n=32, K_n saturates at 1.244, so no b ~ sqrt n is visible on Q_m; the 3/2 and hence 1.25 ln n has no support.')
from scipy.optimize import brentq
_T0K = diag['K_n_32_1em3']['T0']
def _tstar(T0, b=b3['b'], eps=1e-3):
    return float(brentq(lambda T: T*math.log(lam1) + math.log(b*(T - T0)) - math.log(eps), 300, 700))
diag['T_star_1e-3_from_tunnel_form'] = dict(
    with_Q_own_b_and_T0=_tstar(b3['T0']), with_Q_b_and_K_n_T0=_tstar(_T0K),
    exact=cmpd['0.001']['T_exact'],
    reading='the tunnel form with Q_m b and T0 returns the exact crossing (error 0.03 gate); swapping in K_n T0 gives 450.96, inside the 448-452 estimate: the whole overshoot of the estimate is the shared-T0 assumption')
rec = dict(
    date='2026-10-23', status='EXACT dense float64 (campus cluster), landed; route: exact dense 2^32 deviation propagation; lam1 in rate comparisons is the Aut-lumped top (conditional, F-hc-13)',
    hc_z32=hcz, hc_p32=hcp,
    strong_additive_vs_prediction=cmpd, strong_relative_vs_prediction=rel_cmp,
    transport_diagnostics=diag,
    verdict=dict(rule='F-hc-37: if exact hc_p32 T_L1(1e-3) >= T_Kn_transport + 15 gates, strong additive -> partial',
                 outcome='FIRED: exact 445.26 vs 424.49 (+20.78 gates; 1e-6: +22.34). strong_additive/strong_measurable -> partial; 1.25 ln n unsupported. strong_relative T(1e-3) prediction confirmed (1384.82 vs 1384.76).'),
    hc_stab32=dict(status='launched 2026-10-23 14:48 UTC on the group computer; NOT touched here', script='cluster/tasks_graphs/hypercube_stab32.sh', log='~/rqc_t2/logs/hc_stab32.log'))
if len(sys.argv) > 1 and sys.argv[1] == 'write':
    f = H + 'amplitude_theory.json'
    s0 = open(f).read(); d = json.loads(s0)
    assert json.dumps(d, indent=1) == s0
    assert 'landing_n32' not in d
    d['landing_n32'] = rec
    open(f, 'w').write(json.dumps(d, indent=1))
    print('written')
else:
    print(json.dumps(rec, indent=1))
