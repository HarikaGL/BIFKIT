"""Autophagy LHS study: simulation check of one saved sample at one stress value; prints minimum, maximum,
number of peaks and period of every variable.
usage: python simcheck2.py KEY INDEX STRESS T_END   (not part of run_all.py)
Authors: Alka Singh, Guturu L. Harika, Krishnamachari Sriram
"""
import os
import sys, glob, pickle, numpy as np
sys.path.insert(0, __import__('os').path.dirname(__import__('os').path.abspath(__file__))); import folders   # folders of the study; finds bifkit.py
import bifkit as bk, bkmodels as M
from roles import VARS
from scipy.signal import find_peaks
key, idx, lam, T = sys.argv[1], int(sys.argv[2]), float(sys.argv[3]), float(sys.argv[4])
for fn in glob.glob(folders.data(key, 'lhs_%s_*.pkl' % key)):
    d = pickle.load(open(fn, 'rb'))
    if d['n_samples'] >= 10:
        for s in d['samples']:
            if s['index'] == idx: p = dict(zip(d['names'], s['params']))
# model [BIFKIT]
p['stress'] = lam; m = bk.Model.from_text(getattr(M, key))
t, y = bk.simulate(m, t_end=T, parameters=p, n_points=60000)
h = t > T / 2
for v, nm in enumerate(VARS[key]):
    z = y[h, v]; pk, _ = find_peaks(z, prominence=0.01)
    per = np.diff(t[h][pk]).mean() if len(pk) > 2 else np.nan
    hts = np.round(z[pk][-40:], 3); nd = len(np.unique(hts)) if len(pk) > 4 else 0
    print('%-6s min %.4f max %.4f  peaks %3d  period %.2f  distinct peak heights (last 40) %d %s' % (nm, z.min(), z.max(), len(pk), per, nd, np.unique(hts)[:4]))
np.save(folders.data(key, 'sim_%s_%d_%g.npy' % (key, idx, lam)), np.c_[t, y])
