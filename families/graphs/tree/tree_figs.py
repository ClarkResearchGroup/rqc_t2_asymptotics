#!/usr/bin/env python3
"""Tree figures: spectral gap (1a, 1b), weak model (2), relative strong (3), Cayley gap (5).
The path-law strong figures (4) are in tree_figs_path.py.

    python tree_figs.py [rate muq weak relstrong holo ...]   (default: all)

Every panel: DATA (exact / TTN / MC) against PREDICTION with its status named.
"""
import os, re, sys, json, glob
import numpy as np
import mpmath as mp
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D
import tree_figstyle as F
from tree_figstyle import BLUE, ORANGE, AQUA, YELLOW, INK, MUTED, QCOL

HERE = F.HERE
R = lambda *p: os.path.join(HERE, *p)
SQ3 = mp.sqrt(3)


def jload(*p):
    return json.load(open(R(*p)))


# ------------------------------------------------------------------ data
def ttn_gap():
    """{(q,n): E_S} from the highest-chi converged TTN run."""
    best = {}
    for f in glob.glob(R('results', 'ttn_dmrg', 'q*_n*_chi*_t*.json')):
        m = re.search(r'q(\d+)_n(\d+)_chi(\d+)_t(\d+)(.*)\.json', f)
        if m.group(5):
            continue
        q, n, chi, t = map(int, m.groups()[:4])
        d = jload(f)
        if d.get('status') != 'ok':
            continue
        e = d['E_S'][0] if isinstance(d['E_S'], list) else d['E_S']
        if (q, n) not in best or chi > best[(q, n)][0]:
            best[(q, n)] = (chi, e)
    return {k: v[1] for k, v in best.items()}


def lam1_q2():
    """Exact lambda_1(n), q=2 mixed sector, n=4..23.  results/relstrong lam1 (ED, n<=16) and
    lam1_lumped (17-22); n=23 from q_sweep.  (pattern_series.json / reference/mu_series.json
    finite_n_gap_mu_n is NOT used: its Ritz values are off by up to 2% at n=13-15, 20-22.)"""
    a = jload('results', 'relstrong', 'lam1.json')
    b = jload('results', 'relstrong', 'lam1_lumped.json')
    out = {int(n): v[1] for n, v in a.items()}
    out.update({int(n): v['lam'] for n, v in b.items()})
    out[23] = jload('results', 'q_sweep', 'q2_n23_mixed_spectral_site0.json')['arpack_eigs'][0][0]
    return out


def exact_gap_small():
    """Exact (n-1)(1-lambda_1): q=2 n=4..23; q=3,4,8 n=7,15,23 (q_sweep)."""
    out = {2: {n: (n - 1)*(1 - l) for n, l in lam1_q2().items()}, 3: {}, 4: {}, 8: {}}
    for q in (3, 4, 8):
        for n in (7, 15, 23):
            f = R('results', 'q_sweep', 'q%d_n%d_mixed_spectral_site0.json' % (q, n))
            if os.path.exists(f):
                lam = jload('results', 'q_sweep', os.path.basename(f))['arpack_eigs'][0][0]
                out[q][n] = (n - 1) * (1 - lam)
    return out


def mu_pade(qs, K=16):
    c = jload('results', 'museries', 'coeffs.json')['coeffs']
    mp.mp.dps = 50
    cs = [_frac(c['c%d' % k]) for k in range(K + 1)]
    a, b = mp.pade(cs, 8, 8)
    return np.array([float(mp.polyval(a[::-1], q / (q * q + 1)) / mp.polyval(b[::-1], q / (q * q + 1)))
                     for q in qs])


def _frac(s):
    return mp.mpf(s.split('/')[0]) / mp.mpf(s.split('/')[1]) if '/' in s else mp.mpf(s)


def cayley_pade(qs):
    """[4/5] Pade in s = p^2 of the exact Cayley-tree (holo) leaf-mode series."""
    co = jload('results', 'holo', 'coeffs.json')['leaf']['coeffs']
    mp.mp.dps = 50
    cs = []
    for k in range(0, 19, 2):
        c = co[k]
        cs.append(_frac(c) if isinstance(c, str) else _frac(c[0]) + _frac(c[1]) * SQ3)
    a, b = mp.pade(cs, 4, 5)
    return np.array([float(mp.polyval(a[::-1], (q / (q * q + 1)) ** 2) /
                           mp.polyval(b[::-1], (q / (q * q + 1)) ** 2)) for q in qs])


# ------------------------------------------------------------------ fig 1a
def fig_rate():
    T = ttn_gap()
    X = exact_gap_small()
    mu = {2: 0.33777405, 3: 0.55230701, 4: 0.67173073}
    fig, (ax, axr) = plt.subplots(2, 1, figsize=(7.2, 7.4), sharex=True,
                                  gridspec_kw=dict(height_ratios=[3, 1.6], hspace=0.08))
    out = {}
    for q in (2, 3, 4):
        col = QCOL[q]
        ex = sorted(X[q].items())
        tt = sorted((n, e) for (qq, n), e in T.items() if qq == q and n >= 15)
        lim = T[(q, 255)]
        F.dots(ax, np.log2([n for n, _ in ex]), [e/lim for _, e in ex], col, 'exact', alpha=0.9)
        F.dots(ax, np.log2([n for n, _ in tt]), [e/lim for _, e in tt], col, 'ttn', ms=6.5)
        for src, d in (('exact', ex), ('ttn', [t for t in tt if t[0] < 255])):
            d = [(n, e) for n, e in d if (n, e) != (255, lim)]
            axr.plot(np.log2([n for n, _ in d]), np.abs(np.array([e for _, e in d]) - lim) / lim,
                     F.MARK[src], ms=6.5, color=col, mec='white', mew=1.0, ls='none')
        out[q] = dict(exact=ex, ttn=tt)
    ax.axhline(1.0, color=MUTED, lw=1.0)
    ax.set_ylabel(r'$\mu_n\,/\,\mu(q)$,   $\mu_n=(n-1)(1-\lambda_1)$')
    axr.set_yscale('log')
    axr.set_ylabel(r'$|\mu_n-\mu_{255}|\,/\,\mu_{255}$')
    axr.set_xlabel(r'$\log_2 n$')
    ax.set_title(r'Spectral gap of the binary tree, $q=2,3,4$: $\mu_n \to \mu(q)$', fontsize=11)
    h = [Line2D([], [], marker=F.MARK['exact'], color=MUTED, ls='none', ms=6.5, label='exact (ED / lumped Lanczos), $n\\leq 23$'),
         Line2D([], [], marker=F.MARK['ttn'], color=MUTED, ls='none', ms=6.5, label='TTN-DMRG, $n=15\\ldots255$'),
         Line2D([], [], color=MUTED, lw=1.2, label=r'limit $\mu(q)$ (TTN $n=255$ = exact $p$-series)')]
    h += [Line2D([], [], marker='o', color=QCOL[q], ls='none', ms=7, label='$q=%d$' % q) for q in (2, 3, 4)]
    ax.legend(handles=h, frameon=False, fontsize=8.5, loc='lower right', ncol=2)
    F.note(axr, 'residual relative to the TTN $n=255$ value', 'lower left')
    F.note(ax, '$q=2$, $n=4,5$ off scale (1.29, 1.27);  $\\mu=0.33777,\\ 0.55231,\\ 0.67173$ at $q=2,3,4$', 'upper right')
    ax.set_ylim(0.935, 1.045)
    F.style(ax, axr)
    ax.set_xlim(1.9, 8.3)
    F.save(fig, 'form_tree_rate.png')
    return out


# ------------------------------------------------------------------ fig 1b
def fig_muq():
    T = ttn_gap()
    qs = np.linspace(2, 16, 300)
    mu_p = mu_pade(qs)
    ca = cayley_pade(qs[qs >= 3.0])
    rows = jload('results', 'muq', 'summary.json')['rows']
    muTTN = [(r['q'], r['mu']) for r in rows if r['q'] >= 2]
    nu_pts = {}
    for q in (2, 3, 4, 8):
        d = jload('results', 'nu2_gap', 'api_q%d.json' % q)
        nu_pts[q] = (d['estimate'], d['upper_bound'])
    walsh = {2: 0.4061385, 3: 0.6497015, 4: 0.7728875, 8: 0.9317226291}
    fig, (ax, axg) = plt.subplots(1, 2, figsize=(11.6, 4.9), gridspec_kw=dict(wspace=0.22))
    # left: mu and nu2 vs q
    ax.fill_between(qs, mu_p, np.interp(qs, qs[qs >= 3.0], ca, left=np.nan), color=MUTED, alpha=0.10, lw=0)
    F.line(ax, qs, mu_p, BLUE, lw=2.0)
    F.line(ax, qs[qs >= 3.0], ca, ORANGE, lw=2.0)
    F.dots(ax, [q for q, _ in muTTN], [m for _, m in muTTN], BLUE, 'ttn', ms=6.0)
    F.dots(ax, list(walsh), list(walsh.values()), ORANGE, 'exact', ms=7.5)
    ax.set_xlabel('$q$')
    ax.set_ylabel(r'gap rate (per edge, $\times(n-1)$)')
    ax.set_title(r'Binary-tree gap $\mu(q)$ and cherry-band rate $\nu_2(q)$', fontsize=11)
    ax.set_xscale('log', base=2)
    ax.set_xticks([2, 3, 4, 6, 8, 12, 16]); ax.set_xticklabels(['2', '3', '4', '6', '8', '12', '16'])
    ax.set_xlim(1.9, 17)
    ax.set_ylim(0.3, 1.28)
    h = [Line2D([], [], color=BLUE, lw=2, label=r'$\mu$: exact $p$-series, [8/8] Padé (derived)'),
         Line2D([], [], marker='s', color=BLUE, ls='none', ms=6.5, label=r'$\mu$: TTN-DMRG, $n\to\infty$ (data)'),
         Line2D([], [], color=ORANGE, lw=2, label=r'$\nu_2$: exact Cayley-tree $p^2$-series, [4/5] Padé (derived, $q\geq3$)'),
         Line2D([], [], marker='o', color=ORANGE, ls='none', ms=7.5, label=r'$\nu_2$: canopy-tree wall operator, upper bound (computed)')]
    ax.legend(handles=h, frameon=False, fontsize=8.3, loc='upper left')
    # right: nu2 - mu, and relative
    qq = np.array([2, 3, 4, 8], float)
    mu_at = {2: 0.33777405, 3: 0.55230701, 4: 0.67173073, 8: 0.84970774}
    gap = np.array([walsh[int(q)] - mu_at[int(q)] for q in qq])
    qc = qs[qs >= 3.0]
    F.line(axg, qc, ca - mu_pade(qc), ORANGE, lw=2.0)
    F.dots(axg, qq, gap, ORANGE, 'exact', ms=7.5)
    axg.axhline(0, color=MUTED, lw=0.8)
    axg.set_xscale('log', base=2)
    axg.set_xticks([2, 3, 4, 6, 8, 12, 16]); axg.set_xticklabels(['2', '3', '4', '6', '8', '12', '16'])
    axg.set_xlim(1.9, 17)
    axg.set_xlabel('$q$')
    axg.set_ylabel(r'$\nu_2-\mu$')
    axg.set_title(r'Separation of the cherry band from the root mode', fontsize=11)
    h2 = [Line2D([], [], color=ORANGE, lw=2, label=r'derived: Cayley series minus $\mu$ Padé'),
          Line2D([], [], marker='o', color=ORANGE, ls='none', ms=7.5, label=r'computed $\nu_2$ minus measured $\mu$ ($q=2,3,4,8$)')]
    axg.legend(handles=h2, frameon=False, fontsize=8.3, loc='lower left', bbox_to_anchor=(0, 0.08))
    F.style(ax, axg)
    F.save(fig, 'form_tree_muq.png')
    # numbers
    print('mu Pade vs TTN max rel err q>=2:', max(abs(mu_pade([q])[0] / m - 1) for q, m in muTTN if q <= 16))
    print('gap nu2-mu', dict(zip(qq, gap)))


# ------------------------------------------------------------------ fig 2
def _from_curve(r, key, eps):
    ts = {c['t']: c for c in r['curves']}
    tt = np.array(sorted(ts))
    ys = np.array([ts[t][key] for t in tt])
    i = np.flatnonzero(ys <= eps)
    if i.size == 0 or i[0] == 0:
        return None
    i = i[0]
    f = (np.log(ys[i-1]) - np.log(eps)) / (np.log(ys[i-1]) - np.log(ys[i]))
    return float(tt[i-1] + f*(tt[i] - tt[i-1]))      # t = T/(n-1)


def n_cherries(n):
    """Cherries of the heap-ordered binary tree on n vertices."""
    ch = [[c for c in (2*i + 1, 2*i + 2) if c < n] for i in range(n)]
    return sum(1 for c in ch if len(c) == 2 and not ch[c[0]] and not ch[c[1]])


def weak_model_t(q, n, eps, WA, WR, AR, nch=None):
    """Fully a-priori additive-weak two-class model, t = T/(n-1).  Band weight omega_inf * N_cherry
    (N_cherry = (n+1)/4 on complete trees; actual count if nch is given)."""
    lR = np.log1p(-WA.MU[q]/(n - 1))*(n - 1)
    lB = np.log1p(-WA.NU2[q]/(n - 1))*(n - 1)
    W = WA.OMEGA[q]*(n + 1)/4 if nch is None else WA.OMEGA[q]*nch
    f = lambda t: np.sqrt((AR[q]*np.exp(lR*t))**2 + WA.CZ**2*W*np.exp(2*lB*t))
    return WA.solve(f, eps)


def fig_weak():
    import weak_asym as WA
    summ = jload('results', 'root_local', 'summary.json')
    WR = {int(k): v['w'] for k, v in summ['inf'].items()}
    AR = {int(k): v['a_R'] for k, v in summ['inf'].items()}
    exact = {(r['n'], r['q']): r['crossing'] for r in jload('results', 'notions', 'task2_same_sign_extra.json')}
    EPS = (1e-2, 1e-3, 1e-4)
    fig, axs = plt.subplots(2, 3, figsize=(12.6, 7.4), sharex='col',
                            gridspec_kw=dict(height_ratios=[3, 1.3], hspace=0.08, wspace=0.26))
    res = {}
    for j, q in enumerate((2, 3, 4)):
        ax, axr = axs[0, j], axs[1, j]
        ns = sorted(n for (n, qq) in exact if qq == q)
        nm = np.arange(7, 160)
        for ie, eps in enumerate(EPS):
            col = F.CAT[ie]
            pts = []
            for n in ns:
                if n < 7:
                    continue
                ex = exact[(n, q)]['additive_weak'].get(str(eps))
                if ex is not None:
                    pts.append((n, ex/(n - 1), 'x'))
                else:
                    f = R('results', 'weak', 'anatomy_n%d_q%d.json' % (n, q))
                    if os.path.exists(f):
                        t = _from_curve(jload('results', 'weak', os.path.basename(f)), 'L1', eps)
                        if t is not None:
                            pts.append((n, t, 'm'))
            xs = np.log2([p[0] for p in pts]); ys = np.array([p[1] for p in pts])
            mod = np.array([weak_model_t(q, n, eps, WA, WR, AR) for n in nm])
            ax.plot(np.log2(nm), mod, '-', color=col, lw=2.0,
                    label=r'$\varepsilon=10^{%d}$ model' % round(np.log10(eps)))
            F.dots(ax, xs, ys, col, 'exact', label=r'$\varepsilon=10^{%d}$ exact' % round(np.log10(eps)))
            pm = np.array([weak_model_t(q, p[0], eps, WA, WR, AR) for p in pts])
            keep = np.array([p[0] >= 11 for p in pts])
            axr.plot(xs[keep], 100*(pm[keep]/ys[keep] - 1), 'o-', ms=5.5, lw=1.2, color=col, mec='white', mew=0.8)
            res[(q, eps)] = (100*(pm[keep]/ys[keep] - 1)).tolist()
        axr.axhline(0, color=MUTED, lw=0.8)
        ax.set_title(r'$q=%d$' % q, fontsize=11)
        axr.set_xlabel(r'$\log_2 n$')
        F.style(ax, axr)
        ax.set_xlim(2.6, 7.3)
        axr.set_ylim(-7, 7)
    axs[0, 0].set_ylabel(r'$T(\varepsilon)\,/\,(n-1)$, additive weak')
    axs[1, 0].set_ylabel('model/exact $-1$ (%)')
    h = [Line2D([], [], color=F.CAT[i], lw=2.5, label=r'$\varepsilon=10^{%d}$' % round(np.log10(e))) for i, e in enumerate(EPS)]
    h += [Line2D([], [], marker='o', color=MUTED, ls='none', ms=6.5, label='exact data, $n\\leq31$'),
          Line2D([], [], color=MUTED, lw=2, label='a-priori two-class model')]
    fig.legend(handles=h, frameon=False, fontsize=9, loc='lower center', ncol=5, bbox_to_anchor=(0.5, -0.02))
    fig.text(0.5, 0.945, r'model $=\sqrt{a_R^2\lambda_\mu^{2T}+\frac{2}{\pi}W_B\lambda_{\nu_2}^{2T}}$,  $W_B=\omega_\infty\frac{n+1}{4}$;  '
             r'$\mu,\nu_2,\omega_\infty,w_R,a_R$ are $n\to\infty$ constants (a priori);  curve beyond $n=31$ is extrapolation',
             ha='center', fontsize=8.5, color=MUTED)
    fig.suptitle('Additive weak error: exact vs fully a-priori two-class model', fontsize=11.5, y=0.985)
    fig.subplots_adjust(top=0.89)
    F.save(fig, 'form_tree_addweak.png')
    for k, v in res.items():
        print(k, 'resid pct: mean %.2f max %.2f' % (np.mean(np.abs(v)), np.max(np.abs(v))))


# ------------------------------------------------------------------ fig 3
def relstrong_data():
    idt = {r['n']: r for r in jload('results', 'relstrong', 'identity_table.json')}
    lam = lam1_q2()
    cross = {(r['q'], r['n']): r['relative_strong'] for r in jload('reference', 'notions.json')['crossings']
             if r.get('relative_strong')}
    rows = []
    for n in sorted(idt):
        r = idt[n]
        if 'twolnf1' not in r:
            continue
        rows.append(dict(n=n, B=r['ln_inv_m'] + r['two_lnQ'], delta=r['delta'], dlead=r['delta_lead'],
                         lam=lam[n], T=cross[(2, n)] if (2, n) in cross else None,
                         pair=r.get('ln_pair_factor')))
    return rows


def Bn_other_q():
    out = {}
    for q in (2, 3, 4):
        for n in (7, 15):
            d = jload('results', 'mn_arity', 'route_a_q%d_n%d.json' % (q, n))
            out[(q, n)] = -np.log(d['m_n']) + 2*np.log(d['Qhat_leaf'])
    return out


def fig_relstrong():
    rows = relstrong_data()
    MU = 0.33777405
    fig = plt.figure(figsize=(13.2, 5.8))
    gs = fig.add_gridspec(2, 3, height_ratios=[3, 1.25], hspace=0.08, wspace=0.27)
    axA, axAr = fig.add_subplot(gs[0, 0]), fig.add_subplot(gs[1, 0])
    axB, axBr = fig.add_subplot(gs[0, 1]), fig.add_subplot(gs[1, 1])
    axC = fig.add_subplot(gs[:, 2])
    n = np.array([r['n'] for r in rows])
    # (a) identity: delta = 2 ln f1(b_v) - n ln q - B_n  against its leading term 2/(q^n m_n)
    d = np.array([r['delta'] for r in rows]); dl = np.array([r['dlead'] for r in rows])
    sel = n <= 16
    F.line(axA, n[sel], dl[sel], ORANGE, lw=2.0)
    axA.plot(n[~sel], dl[~sel], 'D', color=ORANGE, ms=4)
    F.dots(axA, n, d, BLUE, 'exact', ms=7)
    axA.set_yscale('log')
    axA.set_ylabel(r'$\delta=2\ln f_1(b_v)-n\ln q-B_n$')
    axA.set_title(r'Identity $2\ln f_1(b_v)=n\ln q+B_n+\delta$', fontsize=10.5)
    axAr.axhline(0, color=MUTED, lw=0.8)
    axAr.plot(n[sel], 100*(dl/d - 1)[sel], 'o-', ms=5.5, lw=1.2, color=ORANGE, mec='white', mew=0.8)
    axAr.plot(n[~sel], 100*(dl/d - 1)[~sel], 'o', ms=5.5, color=ORANGE, mec='white', mew=0.8)
    axAr.set_ylabel('lead/exact $-1$ (%)')
    axAr.set_xlabel('$n$ ($q=2$)')
    h = [Line2D([], [], marker='o', color=BLUE, ls='none', ms=7, label=r"exact $\delta$"),
         Line2D([], [], color=ORANGE, lw=2, label=r'derived: $\delta\approx 2/(q^n m_n)$')]
    axA.legend(handles=h, frameon=False, fontsize=8.2, loc='lower left')
    # (b) T against (n-1)/mu [ln(1/eps) + n ln q + ln 2 + B_n]
    EPS = (1e-1, 1e-2, 1e-3)
    nT = np.array([r['n'] for r in rows if r['T']])
    summ = {}
    for ie, eps in enumerate(EPS):
        col = F.CAT[ie]
        rr = [r for r in rows if r['T']]
        Tex = np.array([r['T'][str(eps)] for r in rr])
        pred = np.array([(nn - 1)/MU*(np.log(1/eps) + nn*np.log(2) + np.log(2) + r['B']) for nn, r in zip(nT, rr)])
        predL = np.array([(np.log(1/eps) + nn*np.log(2) + np.log(2) + r['B'])/(-np.log(r['lam'])) for nn, r in zip(nT, rr)])
        sl = nT <= 16
        F.line(axB, nT[sl], (pred/(nT - 1))[sl], col, lw=1.6)
        axB.plot(nT[~sl], (pred/(nT - 1))[~sl], 'D', color=col, ms=4)
        F.dots(axB, nT, Tex/(nT - 1), col, 'exact', ms=6.5)
        axBr.plot(nT[sl], 100*(pred/Tex - 1)[sl], 'o-', ms=5.5, lw=1.2, color=col, mec='white', mew=0.8)
        axBr.plot(nT[~sl], 100*(pred/Tex - 1)[~sl], 'o', ms=5.5, color=col, mec='white', mew=0.8)
        summ[eps] = (np.abs(100*(pred/Tex - 1)).max(), np.abs(100*(predL/Tex - 1)).max())
    axBr.axhline(0, color=MUTED, lw=0.8)
    axB.set_ylabel(r'$T(\varepsilon)\,/\,(n-1)$, relative strong')
    axB.set_title(r'$T=\frac{n-1}{\mu}\,[\ln\frac{1}{\varepsilon}+n\ln q+\ln2+B_n]$,  $B_n$ measured', fontsize=10.5)
    axBr.set_ylabel('model/exact $-1$ (%)')
    axBr.set_xlabel('$n$ ($q=2$)')
    hb = [Line2D([], [], color=F.CAT[i], lw=2.5, label=r'$\varepsilon=10^{%d}$' % round(np.log10(e))) for i, e in enumerate(EPS)]
    hb += [Line2D([], [], marker='o', color=MUTED, ls='none', ms=6.5, label='exact $T$'),
           Line2D([], [], color=MUTED, lw=1.8, label=r'formula, $\mu=0.33777$ (derived given $B_n$)')]
    axB.legend(handles=hb, frameon=False, fontsize=8.2, loc='upper left')
    # (c) B_n vs log2 n
    Bq = Bn_other_q()
    for q in (2, 3, 4):
        col = QCOL[q]
        if q == 2:
            inc = [(r['n'], r['B']) for r in rows]
            B31 = 10.1009 + 2*np.log(0.12084)
            allp = inc + [(31, B31)]
            comp = {7, 15, 31}
            x = np.log2([a for a, _ in allp]); y = np.array([b for _, b in allp])
            iscomp = np.array([a in comp for a, _ in allp])
            F.dots(axC, x[~iscomp], y[~iscomp], col, 'exact', ms=5.5, alpha=0.5)
            axC.plot(x[iscomp], y[iscomp], '-', color=col, lw=1.6)
            F.dots(axC, x[iscomp], y[iscomp], col, 'exact', ms=9)
        else:
            xs = np.log2([7, 15]); ys = [Bq[(q, 7)], Bq[(q, 15)]]
            axC.plot(xs, ys, '-', color=col, lw=1.6)
            F.dots(axC, xs, ys, col, 'exact', ms=9)
    axC.set_xlabel('$\\log_2 n$\n' + r'exact enumeration ($n\leq16$), lumped Lanczos ($n=23,31$); $q=3,4$: $n=7,15$ only', fontsize=8.5)
    axC.set_ylabel(r'$B_n=\ln(1/m_n)+2\ln Q(v\notin S)$  (deepest leaf)')
    axC.set_title(r'Measured $B_n$: polylog growth', fontsize=10.5)
    hc = [Line2D([], [], marker='o', color=QCOL[q], ls='none', ms=8, label='$q=%d$' % q) for q in (2, 3, 4)]
    hc += [Line2D([], [], marker='o', color=MUTED, ls='none', ms=9, label='complete tree $n=7,15,31$'),
           Line2D([], [], marker='o', color=MUTED, alpha=0.5, ls='none', ms=5.5, label='incomplete tree, $q=2$')]
    axC.legend(handles=hc, frameon=False, fontsize=8.2, loc='upper left')
    F.style(axA, axAr, axB, axBr, axC)
    axA.tick_params(labelbottom=False); axB.tick_params(labelbottom=False)
    fig.suptitle(r'Relative strong error, $q=2$: exact identity and $T$ against the single-mode formula', fontsize=11.5, y=0.99)
    F.save(fig, 'form_tree_relstrong.png')
    print('max |T err| % (mu form, exact-lambda1 form):', {e: tuple(round(x, 2) for x in v) for e, v in summ.items()})
    print('delta/delta_lead - 1 (%):', np.round(100*(d/dl - 1), 1))


# ------------------------------------------------------------------ fig 5
def fig_holo():
    """Gap of the degree-3 holographic Cayley tree (n = 3*2^h - 2) against n, q = 2, 3, 8, 16."""
    ed = {r_['n']: {r['q']: r['mu'] for r in r_['rows']} for r_ in
          (jload('results', 'holo', 'ed_h2.json'), jload('results', 'holo', 'ed_h3.json'))}
    walsh = {2: 0.4061385, 3: 0.6497015, 8: 0.9317226291}
    co = jload('results', 'holo', 'coeffs.json')['leaf']['coeffs']
    mp.mp.dps = 30
    def series(q):
        p = mp.mpf(q)/(q*q + 1)
        tot = mp.mpf(0)
        for k in range(0, 19, 2):
            c = co[k]
            tot += (_frac(c) if isinstance(c, str) else _frac(c[0]) + _frac(c[1])*SQ3)*p**k
        return float(tot)
    lim = dict(walsh); lim[16] = series(16)
    qs = (2, 3, 8, 16)
    fig, axr = plt.subplots(figsize=(6.4, 4.6))
    for q, col in zip(qs, F.CAT):
        ns = [10, 22]
        y = [ed[n][float(q)] for n in ns]
        F.dots(axr, ns, [abs(v/lim[q] - 1) for v in y], col, 'exact', ms=8, label='$q=%d$' % q)
        axr.plot(ns, [abs(v/lim[q] - 1) for v in y], '-', lw=1.5, color=col)
    axr.set_yscale('log')
    axr.set_xscale('log', base=2)
    axr.set_xticks([10, 22]); axr.set_xticklabels(['10', '22']); axr.set_xlim(8, 28)
    axr.set_xlabel('$n$  (holographic Cayley tree, $n=3\\cdot2^h-2$, $h=2,3$)')
    axr.set_ylabel(r'$|\mu_n^{\rm Cayley}/\nu_2-1|$')
    axr.set_title(r'Degree-3 Cayley-tree gap: exact diagonalisation vs limit $\nu_2(q)$', fontsize=10.5)
    axr.set_ylim(1e-15, 1e2)
    axr.legend(frameon=False, fontsize=8.5, loc='lower left')
    F.note(axr, r'prediction $\nu_2$: canopy-tree wall operator ($q=2,3,8$, upper bound; $q=2$ good to $10^{-4}$),' '\nexact series through $p^{18}$ ($q=16$)', 'upper right', 7.5)
    F.style(axr)
    F.save(fig, 'form_tree_holo.png')
    for q in qs:
        print('holo q=%d: n=10 %.3e  n=22 %.3e' % (q, abs(ed[10][float(q)]/lim[q] - 1), abs(ed[22][float(q)]/lim[q] - 1)))


# ------------------------------------------------------------------ amplitude (R1)
def fig_amplitude():
    """ln A1, the additive-strong R1 amplitude.  Left: q=2, effective amplitude from exact T(1e-3)
    against the exact rank-1 A1.  Middle/right: ln A1 of complete trees, root and deepest leaf, q=2,3,4."""
    lam = lam1_q2()
    rows = {r['n']: r for r in jload('results', 'shape_lumped_merged.json')['rows'] if r['sector'] == 'mixed'}
    amp = jload('reference', 'amplitude.json')['rows']
    ln1000 = np.log(1000.0)
    ns = sorted(n for n in lam if n in rows and 4 <= n <= 23)
    root = lambda n: [p for p in rows[n]['per_site'] if p['role'] == 'root'][0]['T_reach_0_001']
    leaf = lambda n: rows[n]['T_reach_max_over_single_zero_sites']
    eff_root = np.array([root(n)*np.log(1/lam[n]) - ln1000 for n in ns])
    eff_leaf = np.array([leaf(n)*np.log(1/lam[n]) - ln1000 for n in ns])
    a2 = {r['n']: r for r in amp if r['q'] == 2}
    fig, (ax, axm, axl) = plt.subplots(1, 3, figsize=(14.2, 4.9), gridspec_kw=dict(wspace=0.27))
    ns_a = np.array(ns)
    F.dots(ax, np.log2(ns_a), eff_root, BLUE, 'exact', ms=5.5, alpha=0.6)
    F.dots(ax, np.log2(ns_a), eff_leaf, ORANGE, 'exact', ms=5.5, alpha=0.6)
    for nn in sorted(a2):
        if nn > 24:
            continue
        for key, col in (('ln_A1_root', BLUE), ('ln_A1_leaf', ORANGE)):
            ax.plot(np.log2(nn), a2[nn][key], 'D', ms=9, mfc='none', mec=col, mew=1.6)
    ax.set_xlabel(r'$\log_2 n$')
    ax.set_ylabel(r'$\ln A$ ($q=2$)')
    ax.set_title(r'$q=2$: effective amplitude at $\varepsilon=10^{-3}$ vs exact $A_1$', fontsize=10.2)
    h = [Line2D([], [], marker='o', color=BLUE, ls='none', ms=6, label=r'root: $T\ln(1/\lambda_1)-\ln10^3$ (exact $T$)'),
         Line2D([], [], marker='o', color=ORANGE, ls='none', ms=6, label=r'argmax leaf: same'),
         Line2D([], [], marker='D', mfc='none', mec=MUTED, color=MUTED, ls='none', ms=8, label=r'exact $\ln A_1$ (enumeration / Lanczos), prediction')]
    ax.legend(handles=h, frameon=False, fontsize=8.0, loc='upper left')
    # q = 2,3,4 complete trees
    ttn = {(3, 31, 'root'): 5.958, (3, 31, 'leaf'): 10.589, (4, 7, 'root'): 2.161, (4, 15, 'root'): 4.555,
           (4, 31, 'root'): 6.754, (4, 7, 'leaf'): 4.272, (4, 15, 'leaf'): 8.381, (4, 31, 'leaf'): 12.301}
    ex = {}
    for r in amp:
        if r['n'] in (7, 15, 31) and r['q'] in (2, 3):
            ex[(r['q'], r['n'], 'root')] = r['ln_A1_root']; ex[(r['q'], r['n'], 'leaf')] = r['ln_A1_leaf']
    fits = {}
    for axx, which in ((axm, 'root'), (axl, 'leaf')):
        for q in (2, 3, 4):
            col = QCOL[q]
            pts = {}
            for n in (7, 15, 31):
                if (q, n, which) in ex:
                    pts[n] = (ex[(q, n, which)], 'exact')
                elif (q, n, which) in ttn:
                    pts[n] = (ttn[(q, n, which)], 'ttn' if n == 31 else 'exact')
            x = np.log2(list(pts)); y = np.array([v[0] for v in pts.values()])
            sl, ic = np.polyfit(x, y, 1)
            fits[(q, which)] = sl
            xx = np.linspace(2.6, 6.2, 20)
            axx.plot(xx, sl*xx + ic, '-', color=col, lw=1.4, alpha=0.55)
            for xi, (yi, src) in zip(x, pts.values()):
                F.dots(axx, [xi], [yi], col, src, ms=8)
            if q == 2:
                lo, hi = (7.02, 7.13) if which == 'root' else (10.90, 11.08)
                axx.plot([6, 6], [lo, hi], '-', color=col, lw=4, alpha=0.5, solid_capstyle='round')
        axx.set_xlabel(r'$\log_2 n$')
        axx.set_xlim(2.5, 6.4)
        axx.set_title(r'$\ln A_1$, complete trees: %s' % ('root' if which == 'root' else 'deepest leaf'), fontsize=10.2)
    axm.set_ylabel(r'$\ln A_1$')
    hh = [Line2D([], [], marker='o', color=QCOL[q], ls='none', ms=7, label='$q=%d$' % q) for q in (2, 3, 4)]
    hh += [Line2D([], [], marker='o', color=MUTED, ls='none', ms=7, label='exact (enumeration $n=7,15$; $q=2$ Lanczos $n=31$)'),
           Line2D([], [], marker='s', color=MUTED, ls='none', ms=7, label='TTN-DMRG, $n=31$'),
           Line2D([], [], color=MUTED, lw=4, alpha=0.5, label=r'TTN $n=63$, $q=2$: unconverged range'),
           Line2D([], [], color=MUTED, lw=1.4, alpha=0.6, label=r'fitted $s\log_2 n+c$ through $n=7,15,31$ (no prediction)')]
    fig.legend(handles=hh, frameon=False, fontsize=8.5, loc='lower center', ncol=4, bbox_to_anchor=(0.68, -0.14))
    F.style(ax, axm, axl)
    F.save(fig, 'form_tree_amplitude.png')
    print('fitted slopes s (per doubling):', {k: round(v, 2) for k, v in fits.items()})
    print('q=2 eff - exact lnA1 (root, leaf) at n=7,15,23:',
          [(n, round(eff_root[ns.index(n)] - a2[n]['ln_A1_root'], 2), round(eff_leaf[ns.index(n)] - a2[n]['ln_A1_leaf'], 2)) for n in (7, 11, 15, 23)])


# ------------------------------------------------------------------ main
if __name__ == '__main__':
    names = sys.argv[1:] or ['rate', 'muq', 'weak', 'relstrong', 'amplitude', 'holo']
    for nm in names:
        globals()['fig_' + nm]()
