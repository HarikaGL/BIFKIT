"""Post-process LHS results: bifurcation features, biological regimes, parameter influence.
Usage: python analyse_lhs.py KEY  (reads every lhs_KEY_*.pkl of python/data/autophagy/lhs_KEY/ and merges; writes an_KEY.pkl there)
Authors: Alka Singh, Guturu L. Harika, Krishnamachari Sriram
"""
import sys, glob, pickle, json, re, numpy as np
from math import erfc, sqrt
from scipy.stats import rankdata, spearmanr
sys.path.insert(0, __import__('os').path.dirname(__import__('os').path.abspath(__file__))); import folders   # folders of the study; finds bifkit.py
from roles import ROLES, DEATH_VAR, VARS, DEATH_THR

def load(key):
    S, X, names, prange = [], [], None, None
    for f in sorted(glob.glob(folders.data(key, 'lhs_%s_*.pkl' % key))):
        d = pickle.load(open(f, 'rb'))
        if d['n_samples'] < 10: continue                       # timing test files
        names, prange = d['names'], d['prange']
        for s, x in zip(d['samples'], d['X']): S.append(s); X.append(x)
    o = np.argsort([s['index'] for s in S]); S = [S[i] for i in o]; X = np.array(X)[o]
    _, u = np.unique([s['index'] for s in S], return_index=True)   # blocks must not overlap, but be safe
    return [S[i] for i in u], X[u], names, prange

def stable_states(s, grid):
    """Stable physical states at each grid value, deduplicated across overlapping branches."""
    out = [[] for _ in grid]
    for b in s['branches']:
        lam, x, st, ph = b['lam'], b['x'], np.asarray(b['stable']), np.asarray(b['physical'])
        ok = st & ph
        for i in range(len(lam) - 1):
            if not (ok[i] and ok[i + 1]): continue
            a, c = sorted((lam[i], lam[i + 1]))
            for g in np.where((grid >= a) & (grid <= c))[0]:
                w = 0 if lam[i + 1] == lam[i] else (grid[g] - lam[i]) / (lam[i + 1] - lam[i])
                xs = x[i] + w * (x[i + 1] - x[i])
                if not any(np.linalg.norm(xs - y) < 1e-3 * (1 + np.linalg.norm(y)) for y in out[g]): out[g].append(xs)
    return out

def features(key, s, prange):
    lo, hi = prange; logp = lo > 0
    grid = np.geomspace(lo, hi, 400) if logp else np.linspace(lo, hi, 600)
    j = VARS[key].index(DEATH_VAR[key])
    f = dict(index=s['index'], error=bool(s['error']), label_raw=s['label'], shape=s['shape_label'])
    if s['error']: return f
    span = np.log(hi / lo) if logp else hi - lo
    dist = (lambda a, b: abs(np.log(a / b)) / span) if logp else (lambda a, b: abs(a - b) / span)
    # --- events (duplicates removed)
    ev = [e for e in s['events']]
    hb = [e for e in ev if e['type'] in ('HB_super', 'HB_sub')]
    lp = sorted({round(e['lam'], 5) for e in ev if e['type'] == 'LP'})
    lpc = lpc_all = [e for e in ev if e['type'] == 'LPC']     # every fold of cycles found by bifkit is kept
    pd = [e for e in ev if e['type'] == 'PD' and all(dist(e['lam'], c['lam']) > 1e-3 for c in lpc_all)]
    ns = [e for e in ev if e['type'] == 'NS' and all(dist(e['lam'], c['lam']) > 1e-3 for c in lpc_all)]
    def uniq(es): return sorted({round(e['lam'], 4) for e in es})
    f.update(nLP=len(lp), LP=lp, HB_super=uniq([e for e in hb if e['type'] == 'HB_super']), HB_sub=uniq([e for e in hb if e['type'] == 'HB_sub']),
             LPC=uniq(lpc), PD=uniq(pd), NS=uniq(ns), SNIPER=uniq([e for e in ev if e['type'] == 'SNIPER']),
             HOM=uniq([e for e in ev if e['type'] == 'HOM']))
    parts = [t for t in ('LP', 'HB_super', 'HB_sub', 'LPC', 'PD', 'NS', 'SNIPER', 'HOM') if (f['nLP'] if t == 'LP' else len(f[t]))]
    f['label'] = '+'.join(parts) if parts else 'non-singular'
    sl = s['shape_label'] or ''
    f['isola'] = 'isola' in sl or (s['n_isolas'] or 0) > 0
    f['detached'] = re.search(r'detached: (?!no fold)', sl) is not None   # any detached piece that has a fold
    f['mushroom'] = 'mushroom' in sl
    # --- stable states on the grid
    st = stable_states(s, grid)
    nst = np.array([len(v) for v in st])
    thr = DEATH_THR[key]
    dead = [[y[j] > thr for y in v] for v in st]
    nd = np.array([sum(v) for v in dead]); ns_ = nst - nd
    i0 = np.argmin(np.abs(grid - (0 if not logp else lo)))      # baseline: stress 0 (C, D) or lowest value (A, B)
    pos = grid >= (0 if not logp else lo)
    f['max_stable'] = int(nst.max()) if len(nst) else 0
    f['multistable'] = bool((nst[pos] >= 2).any())
    f['tristable'] = bool((nst[pos] >= 3).any())
    f['two_survival_states'] = bool((ns_[pos] >= 2).any())
    f['two_death_states'] = bool((nd[pos] >= 2).any())
    f['surv0'], f['death0'] = bool(ns_[i0] > 0), bool(nd[i0] > 0)
    surv_l = grid[pos & (ns_ > 0)]; death_l = grid[pos & (nd > 0)]
    f['lam_surv_lost'] = float(surv_l.max()) if len(surv_l) and surv_l.max() < grid[-1] * 0.999 else (np.inf if len(surv_l) else np.nan)
    f['lam_death_on'] = float(death_l.min()) if len(death_l) else np.nan
    coex = pos & (ns_ > 0) & (nd > 0)
    f['coexist'] = bool(coex.any())
    f['no_state'] = bool((nst[pos] == 0).any())                  # range where no stable steady state: oscillation only
    # --- cycles (amplitude of the death variable)
    cyc = [a for a in s['amplitude'] if len(a['lam'])]
    stab = [(a['lam'][a['stable']], a['xmin'][a['stable']], a['xmax'][a['stable']]) for a in cyc]
    f['stable_cycles'] = any(len(l) for l, _, _ in stab)
    f['death_swing'] = any(len(l) and (mx > DEATH_THR[key]).any() and (mn < DEATH_THR[key]).any() for l, mn, mx in stab)
    f['osc_with_death'] = False
    for l, mn, mx in stab:
        for lam_c in l:
            g = np.argmin(np.abs(grid - lam_c))
            if nd[g] > 0: f['osc_with_death'] = True; break
    # --- biological regime
    if not f['death0'] and np.isnan(f['lam_death_on']) and f['surv0']:
        r = 'survival only (no death state)'
    elif not f['surv0']:
        r = 'dead or oscillating at baseline'
    elif f['death0']:
        r = 'irreversible switch'
    elif f['coexist']:
        r = 'reversible switch (hysteresis)'
    else:
        r = 'graded / monostable death threshold'
    f['regime'] = r
    return f

def bh_q(p):
    """Benjamini-Hochberg q values of a list of p values."""
    p = np.asarray(p, float); m = len(p); o = np.argsort(p, kind='stable')
    q = np.empty(m); q[o] = np.minimum(np.minimum.accumulate((p[o] * m / np.arange(1, m + 1))[::-1])[::-1], 1.0)
    return q

def influence(F, X, names, feats):
    """Mann-Whitney AUC of log10(parameter / nominal) between samples with and without each feature.
    p value: normal approximation of the rank sum (mid-ranks for ties), two-sided."""
    out = {}
    L = np.log10(X / np.sqrt(X.min(0) * X.max(0)))               # 0 at the published value
    for ft in feats:
        y = np.array([bool(f.get(ft)) for f in F])
        if y.sum() < 4 or (~y).sum() < 4: continue
        rows = []
        for k, nm in enumerate(names):
            n1, n0 = int(y.sum()), int((~y).sum())
            u = rankdata(L[:, k])[y].sum() - n1 * (n1 + 1) / 2          # rank sum statistic of the samples with the feature
            p = erfc(abs((u - n1 * n0 / 2) / sqrt(n1 * n0 * (n1 + n0 + 1) / 12)) / sqrt(2))
            rows.append((nm, u / (n1 * n0), p, float(np.median(L[y, k]))))
        out[ft] = dict(n=int(y.sum()), rows=rows)
    return out

if __name__ == '__main__':
    key = sys.argv[1]
    folders.model(key, 'analyse_lhs')                      # saves the console output
    S, X, names, prange = load(key)
    F = [features(key, s, prange) for s in S]
    ok = [i for i, f in enumerate(F) if not f['error']]
    Fo, Xo = [F[i] for i in ok], X[ok]
    feats = ['multistable', 'tristable', 'two_survival_states', 'two_death_states', 'death0', 'coexist', 'stable_cycles',
             'death_swing', 'osc_with_death', 'isola', 'detached', 'mushroom', 'no_state']
    for t in ('HB_super', 'HB_sub', 'LPC', 'PD', 'NS', 'SNIPER', 'HOM'):
        for f in Fo: f['has_' + t] = bool(f[t])
        feats.append('has_' + t)
    for r in sorted({f['regime'] for f in Fo}):
        for f in Fo: f['reg_' + r] = f['regime'] == r
        feats.append('reg_' + r)
    inf = influence(Fo, Xo, names, feats)
    # continuous: survival threshold
    lam = np.array([f['lam_surv_lost'] for f in Fo]); m = np.isfinite(lam)
    L = np.log10(Xo / np.sqrt(Xo.min(0) * Xo.max(0)))
    thr = [(nm, *spearmanr(L[m, k], np.log10(np.maximum(lam[m], 1e-3)) if prange[0] > 0 else lam[m])) for k, nm in enumerate(names)] if m.sum() > 8 else []
    from collections import Counter
    summ = dict(key=key, n=len(F), n_err=len(F) - len(Fo), prange=prange, names=names,
                labels=Counter(f['label'] for f in Fo).most_common(), raw_labels=Counter(f['label_raw'] for f in Fo).most_common(),
                regimes=Counter(f['regime'] for f in Fo).most_common(),
                counts={ft: int(sum(bool(f.get(ft)) for f in Fo)) for ft in feats},
                shapes=Counter(f['shape'] for f in Fo).most_common(12))
    print(json.dumps(summ, indent=1, default=str))
    # significant = Benjamini-Hochberg q < 0.05 over the parameters of one feature
    for ft, d in inf.items():
        q = bh_q([r[2] for r in d['rows']])
        top = sorted([r for r, qq in zip(d['rows'], q) if qq < 0.05], key=lambda r: -abs(r[1] - 0.5))[:6]
        if top: print('%-40s n=%3d  ' % (ft, d['n']) + '  '.join('%s %s%.2f' % (r[0], ROLES[key][r[0]][0] + ':', r[1]) for r in top))
    if thr:
        q = bh_q([t[2] for t in thr])
        print('survival threshold (Spearman, q<0.05):', ['%s %.2f' % (t[0], t[1]) for t, qq in sorted(zip(thr, q), key=lambda z: -abs(z[0][1])) if qq < 0.05][:8])
    pickle.dump(dict(F=F, X=X, names=names, prange=prange, inf=inf, thr=thr, summ=summ), open(folders.data(key, 'an_%s.pkl' % key), 'wb'))
