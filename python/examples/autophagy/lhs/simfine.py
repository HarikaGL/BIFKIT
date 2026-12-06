"""Autophagy LHS study: fine simulation of one saved sample at one stress value over the last window W of the
time T_END; prints minimum, maximum, number of peaks, period and spread of the peak heights of every variable.
usage: python simfine.py KEY INDEX STRESS T_END W   (not part of run_all.py)
Authors: Alka Singh, Guturu L. Harika, Krishnamachari Sriram
"""
import os
import sys, glob, pickle, numpy as np
sys.path.insert(0, __import__('os').path.dirname(__import__('os').path.abspath(__file__))); import folders   # folders of the study; finds bifkit.py
import bifkit as bk, bkmodels as M
from roles import VARS
from scipy.integrate import solve_ivp
from scipy.signal import find_peaks
key, idx, lam, T, W = sys.argv[1], int(sys.argv[2]), float(sys.argv[3]), float(sys.argv[4]), float(sys.argv[5])
for fn in glob.glob(folders.data(key, 'lhs_%s_*.pkl' % key)):
    d = pickle.load(open(fn, 'rb'))
    if d['n_samples'] >= 10:
        for s in d['samples']:
            if s['index'] == idx: p = dict(zip(d['names'], s['params']))
# model [BIFKIT]
p['stress'] = lam; m = bk.Model.from_text(getattr(M, key)); num = bk._Numeric(m, None, p)
f = lambda t, x: num.f(x, None); J = lambda t, x: num.J(x, None)
s1 = solve_ivp(f, (0, T - W), m.initial, method='LSODA', jac=J, rtol=1e-9, atol=1e-12)
te = np.linspace(T - W, T, 40000)
s2 = solve_ivp(f, (T - W, T), s1.y[:, -1], method='LSODA', jac=J, rtol=1e-10, atol=1e-13, t_eval=te)
y = s2.y.T
for v, nm in enumerate(VARS[key]):
    z = y[:, v]; pk, _ = find_peaks(z, prominence=1e-3 * (z.max() - z.min() + 1e-12))
    hts = z[pk]; per = np.diff(te[pk]).mean() if len(pk) > 2 else np.nan
    print('%-6s min %.4f max %.4f peaks %4d period %.4f  peak-height spread %.2e' % (nm, z.min(), z.max(), len(pk), per, hts.std() if len(hts) > 1 else 0))
np.save(folders.data(key, 'fine_%s_%d_%g.npy' % (key, idx, lam)), np.c_[te, y])
