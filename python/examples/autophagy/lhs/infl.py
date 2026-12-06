"""Which feedback parameters drive each bifurcation feature: Mann-Whitney AUC, Benjamini-Hochberg q < 0.05.
AUC > 0.5: the feature is commoner when the parameter is high. usage: python infl.py KEY
Authors: Alka Singh, Guturu L. Harika, Krishnamachari Sriram
"""
import os
import sys, pickle, json, numpy as np
sys.path.insert(0, __import__('os').path.dirname(__import__('os').path.abspath(__file__))); import folders   # folders of the study; finds bifkit.py
from roles import ROLES
key = sys.argv[1]
folders.model(key, 'infl')                                 # saves the console output
A = pickle.load(open(folders.data(key, 'an_%s.pkl' % key), 'rb'))
FEATS = {'multistable': 'bistability (any)', 'coexist': 'survival and death coexist', 'death0': 'death state already at baseline',
         'reg_reversible switch (hysteresis)': 'reversible switch', 'reg_irreversible switch': 'irreversible switch',
         'reg_survival only (no death state)': 'death never reached', 'reg_graded / monostable death threshold': 'graded response',
         'reg_dead or oscillating at baseline': 'dead/oscillating at baseline', 'tristable': 'tristability',
         'two_survival_states': 'two survival states', 'detached': 'detached branch', 'isola': 'isola',
         'stable_cycles': 'stable oscillation', 'no_state': 'no stable steady state', 'has_HB_super': 'supercritical Hopf',
         'has_HB_sub': 'subcritical Hopf'}
rows = []
for ft, lab in FEATS.items():
    d = A['inf'].get(ft)
    if not d: continue
    ps = np.array([r[2] for r in d['rows']]); m = len(ps); o = np.argsort(ps)
    q = np.empty(m); q[o] = np.minimum.accumulate((ps[o] * m / np.arange(1, m + 1))[::-1])[::-1]
    sig = [(r[0], r[1], qq) for r, qq in zip(d['rows'], q) if qq < 0.05]
    sig.sort(key=lambda t: -abs(t[1] - 0.5))
    rows.append(dict(feature=ft, label=lab, n=d['n'], drivers=[dict(par=p, auc=round(a, 2), q=float('%.2g' % qq), loop=ROLES[key][p][0], role=ROLES[key][p][1]) for p, a, qq in sig[:6]]))
    print('%-32s n=%3d  ' % (lab, d['n']) + ';  '.join('%s[%s] %s %.2f' % (s['par'], s['loop'], '+' if s['auc'] > 0.5 else '-', s['auc']) for s in rows[-1]['drivers']))
json.dump(rows, open(folders.data(key, 'infl_%s.json' % key), 'w', encoding="utf-8"), indent=1)
