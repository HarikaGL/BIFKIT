"""Summary figures of the LHS study: prevalence, parameter-influence heatmaps, simulation checks.
Reads an_KEY.pkl of every model (python/data/autophagy/lhs_KEY/); writes python/figures/autophagy/lhs_all_models/.
No titles on the figures: what each panel shows is in its axis labels and in the console log.
Authors: Alka Singh, Guturu L. Harika, Krishnamachari Sriram
"""
import sys, pickle, json, numpy as np
sys.path.insert(0, __import__('os').path.dirname(__import__('os').path.abspath(__file__))); import folders   # folders of the study; finds bifkit.py
import matplotlib; matplotlib.use('Agg'); import matplotlib.pyplot as plt
from matplotlib.colors import TwoSlopeNorm
from roles import ROLES, VARS
import os
EX = folders.all_models('figs_lhs')                         # folders figures/, data/, logs/; saves the console output
K = os.environ.get('KEYS', 'A,B,C,D,E,F,H1,H2,H3').split(',')   # the models of run_lhs_figures.m
KI = os.environ.get('INFL_KEYS', ','.join(K)).split(',')
SUF = os.environ.get('SUF', '')
NAME = dict(A='A  NRF2 2018', B='B  general 2021', C='C  ER stress 2025', D='D  Bcl2 switch 2013', E='E  cisplatin 2015', F='F  ULK1 oscillator 2023', H1='H1 direct loop 2020', H2='H2 extra element 2020', H3='H3 multiphosph. 2020')
NK = len(K)
AN = {k: pickle.load(open(folders.data(k, 'an_%s.pkl' % k), 'rb')) for k in set(K) | set(KI)}
FO = {k: [f for f in AN[k]['F'] if not f['error']] for k in AN}
# ---------- 1. prevalence
REG = ['survival only (no death state)', 'graded / monostable death threshold', 'reversible switch (hysteresis)',
       'irreversible switch', 'dead or oscillating at baseline']
RLAB = ['death never reached', 'graded', 'reversible switch', 'irreversible switch', 'dead / oscillating at baseline']
RCOL = ['#9ecae1', '#c7e9c0', '#1f4e79', '#c0504d', '#7f7f7f']
FEAT = [('multistable', 'bistability'), ('tristable', 'tristability'), ('two_survival_states', 'two survival states'),
        ('detached', 'detached branch'), ('isola', 'isola'), ('mushroom', 'mushroom'), ('HB_super', 'supercritical Hopf'),
        ('HB_sub', 'subcritical Hopf'), ('stable_cycles', 'stable oscillation'), ('no_state', 'no stable steady state'),
        ('LPC', 'fold of cycles'), ('PD', 'period doubling'), ('HOM', 'homoclinic'), ('SNIPER', 'SNIPER')]
fig, (a1, a2) = plt.subplots(1, 2, figsize=(13, 1.0 * NK + 1.2), gridspec_kw=dict(width_ratios=[1, 1.25]))
for i, k in enumerate(K):
    n = len(FO[k]); left = 0
    for r, lab, c in zip(REG, RLAB, RCOL):
        v = 100 * sum(f['regime'] == r for f in FO[k]) / n
        a1.barh(NK - 1 - i, v, left=left, color=c, label=lab if i == 0 else None, edgecolor='w')
        if v > 6: a1.text(left + v / 2, NK - 1 - i, '%.0f' % v, ha='center', va='center', fontsize=11, color='w' if c in ('#1f4e79', '#c0504d', '#7f7f7f') else 'k')
        left += v
a1.set_yticks(range(NK)); a1.set_yticklabels(['%s\n(n=%d)' % (NAME[k], len(FO[k])) for k in K][::-1], fontsize=11)
a1.set_xlim(0, 100); a1.set_xlabel('% of samples in each biological regime across the stress axis'); a1.legend(fontsize=11, ncol=3, loc='upper center', bbox_to_anchor=(0.5, -0.17), frameon=False)
M = np.array([[100 * sum(bool(f[ft]) for f in FO[k]) / len(FO[k]) for ft, _ in FEAT] for k in K])
im = a2.imshow(M, cmap='Blues', vmin=0, vmax=60, aspect='auto')
a2.grid(False)                                                # no grid lines across the numbers of the cells
for i in range(NK):
    for j in range(len(FEAT)):
        cnt = sum(bool(FO[K[i]][q][FEAT[j][0]]) for q in range(len(FO[K[i]])))
        a2.text(j, i, '%d' % cnt if cnt else '·', ha='center', va='center', fontsize=11, color='w' if M[i, j] > 35 else 'k')
a2.set_xticks(range(len(FEAT))); a2.set_xticklabels([l for _, l in FEAT], rotation=50, ha='right', fontsize=11)
a2.set_yticks(range(NK)); a2.set_yticklabels([NAME[k] for k in K], fontsize=11)
a2.set_ylabel('number of samples with the feature (shade = %)', fontsize=11)
fig.tight_layout(); fig.savefig(EX.file('figures', 'lhs_prevalence%s.png' % SUF), dpi=500); plt.close(fig)

# ---------- 2. influence heatmaps
FS = [('multistable', 'bistability'), ('death0', 'death at baseline'), ('reg_reversible switch (hysteresis)', 'reversible switch'),
      ('reg_irreversible switch', 'irreversible switch'), ('reg_survival only (no death state)', 'death never reached'),
      ('tristable', 'tristability'), ('detached', 'detached branch'), ('isola', 'isola'), ('stable_cycles', 'stable oscillation'),
      ('has_HB_super', 'Hopf (super)'), ('no_state', 'no stable state')]
LOOPORD = ['IN', 'MI', 'PF', 'NF', 'FF', 'BA']
LOOPCOL = dict(IN='#8c564b', MI='#c0504d', PF='#ff7f0e', NF='#2e8b57', FF='#1f77b4', BA='#7f7f7f')
fig, axs = plt.subplots(len(KI), 1, figsize=(13, 3.9 * len(KI)))
for ax, k in zip(axs, KI):
    names = AN[k]['names']; inf = AN[k]['inf']
    order = sorted(range(len(names)), key=lambda c: (LOOPORD.index(ROLES[k][names[c]][0]), names[c]))
    rows = [(ft, lab) for ft, lab in FS if ft in inf]
    Z = np.full((len(rows), len(names)), np.nan); Q = np.ones_like(Z)
    for r, (ft, _) in enumerate(rows):
        d = inf[ft]; ps = np.array([x[2] for x in d['rows']]); m = len(ps); o = np.argsort(ps)
        q = np.empty(m); q[o] = np.minimum.accumulate((ps[o] * m / np.arange(1, m + 1))[::-1])[::-1]
        for c, x in enumerate(d['rows']): Z[r, c] = x[1] - 0.5; Q[r, c] = q[c]
    Zs = np.where(Q < 0.05, Z, 0)[:, order]
    ax.imshow(Zs, cmap='RdBu_r', norm=TwoSlopeNorm(0, -0.45, 0.45), aspect='auto')
    for r in range(len(rows)):
        for c in range(len(names)):
            z, qq = Z[r, order[c]], Q[r, order[c]]
            if qq < 0.05: ax.text(c, r, '%+.2f' % z, ha='center', va='center', fontsize=11)
            elif qq < 0.2: ax.text(c, r, '·', ha='center', va='center', fontsize=11, color='0.5')
    ax.set_yticks(range(len(rows))); ax.set_yticklabels(['%s (%d)' % (lab, inf[ft]['n']) for ft, lab in rows], fontsize=11)
    ax.set_xticks(range(len(names))); ax.set_xticklabels([names[c] for c in order], rotation=60, ha='right', fontsize=11)
    for t, c in zip(ax.get_xticklabels(), order): t.set_color(LOOPCOL[ROLES[k][names[c]][0]])
    ax.set_xlabel('Model %s: parameter' % NAME[k], fontsize=11)
from matplotlib.patches import Patch
axs[0].legend(handles=[Patch(color=LOOPCOL[l], label=t) for l, t in zip(LOOPORD, ['input (stress)', 'mutual inhibition', 'positive feedback', 'negative feedback', 'forward link', 'basal / turnover'])],
              ncol=6, fontsize=11, loc='lower center', bbox_to_anchor=(0.5, 1.12), frameon=False, title='parameter label colour = loop')
fig.tight_layout(); fig.savefig(EX.file('figures', 'lhs_influence%s.png' % SUF), dpi=500); plt.close(fig)
print('lhs_influence: each cell = AUC - 0.5 of log(parameter) between samples with and without the feature (shown where BH q < 0.05; a dot where q < 0.2)')

# ---------- 3. simulation checks of unusual samples (as section 4 of run_lhs_figures.m): the first sample of
# Model A with no stable steady state (two stress values), the first sample of Model A with a period doubling
# (two stress values) and the first sample of Model C with a supercritical Hopf point, picked from this run
import glob
import bifkit as bk, bkmodels as M


def sample_parameters(key, idx):
    """Parameter values of sample idx of the study of model key (from its saved result)."""
    for fn in glob.glob(folders.data(key, 'lhs_%s_*.pkl' % key)):
        d = pickle.load(open(fn, 'rb'))
        if d['n_samples'] >= 10:
            for s_ in d['samples']:
                if s_['index'] == idx:
                    return dict(zip(d['names'], s_['params']))
    raise SystemExit('sample %d of Model %s is not in the saved result' % (idx, key))


def simulate_sample(key, idx, stress, t_end, window=None, max_evals=1e7):
    """Simulates one sample at one stress value from the resting state and characterises the attractor
    (as bk_autophagy_lhs_simulate.m): first half discarded, or only the last 'window' of time kept.
    max_evals: limit of the work of each time course, as in bk.simulate (1e7 here: the fast oscillation of
    Model C needs more than the default)."""
    p = sample_parameters(key, idx); p['stress'] = stress
    # model [BIFKIT]
    m = bk.Model.from_text(getattr(M, key))
    if window is None:
        t, X = bk.simulate(m, t_end=t_end, parameters=p, n_points=60000, max_evals=max_evals)
        keep = t > t_end / 2
    else:
        _, X1 = bk.simulate(m, t_end=t_end - window, parameters=p, n_points=2000, max_evals=max_evals)
        t, X = bk.simulate(m, x0=X1[-1], t_end=window, parameters=p, n_points=40000, max_evals=max_evals)
        t = t + t_end - window; keep = np.ones(len(t), bool)
    t, X = t[keep], X[keep]
    print('Model %s sample #%d, stress %g:' % (key, idx, stress))
    for v, nm in enumerate(VARS[key]):
        z = X[:, v]; amp = z.max() - z.min()
        mid = z[1:-1]
        pk = np.where((mid > z[:-2]) & (mid >= z[2:]) & (mid > z.min() + 0.01 * max(amp, np.finfo(float).eps)))[0] + 1
        per = np.diff(t[pk]).mean() if len(pk) > 2 else np.nan
        nh = len(np.unique(np.round(z[pk[-40:]], 3)))
        print('  %-6s min %.4f  max %.4f  peaks %4d  period %8.3f  distinct peak heights %d' % (nm, z.min(), z.max(), len(pk), per, nh))
    return t, X


CHECKS = []                                       # (key, sample index, stress, t_end, window)
if 'A' in FO and not os.environ.get('NODYN'):
    i_ns = next((f['index'] for f in FO['A'] if f['no_state']), None)
    i_pd = next((f['index'] for f in FO['A'] if f['PD']), None)
    if i_ns is not None: CHECKS += [('A', i_ns, 0.05, 8000, None), ('A', i_ns, 20, 8000, None)]
    if i_pd is not None: CHECKS += [('A', i_pd, 0.02, 3000, None), ('A', i_pd, 0.04, 3000, None)]
if 'C' in FO and not os.environ.get('NODYN'):
    i_hb = next((f['index'] for f in FO['C'] if f['HB_super']), None)
    if i_hb is not None: CHECKS += [('C', i_hb, 0.03, 1000, 10)]
if not CHECKS:
    print('ok (no sample with the features of the simulation checks in this run: no simulation figure)'); sys.exit()
nrow = (len(CHECKS) + 1) // 2
fig, axs = plt.subplots(nrow, 2, figsize=(13, 3.5 * nrow), squeeze=False)
for q, (key, idx, stress, t_end, window) in enumerate(CHECKS):
    ax = axs.flat[q]
    t, X = simulate_sample(key, idx, stress, t_end, window)
    w = t > t[-1] - min(200, t[-1] - t[0])        # the last 200 time units (or the whole window)
    for v, nm in enumerate(VARS[key]):
        ax.plot(t[w], X[w, v], lw=2.25, label=nm)
    ax.set_xlabel('time'); ax.set_ylabel('activity')
    # every panel has its own legend: the panels show different models and variables [BIFKIT]
    ax.legend(fontsize=9, ncol=4, loc='upper center', bbox_to_anchor=(0.5, -0.22), frameon=False)
    bk.panel_label(ax, '(%s)' % 'abcdefgh'[q])
    print('lhs_simulation panel (%s): Model %s sample #%d, stress = %g' % ('abcdefgh'[q], key, idx, stress))
for ax in axs.flat[len(CHECKS):]:
    ax.set_visible(False)
fig.tight_layout(); fig.savefig(EX.file('figures', 'lhs_simulation.png'), dpi=500); plt.close(fig)
print('ok')
