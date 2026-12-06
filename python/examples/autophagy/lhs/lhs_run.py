"""LHS + codimension-1 classification of one autophagy model with bifkit.
usage: python lhs_run.py KEY N first last out.pkl [n_jobs [long|short]]   (short: at most 600 s of limit cycles per set)
out.pkl: a file name; it is written in python/data/autophagy/lhs_KEY/ (a full path is used as given).
Authors: Alka Singh, Guturu L. Harika, Krishnamachari Sriram
"""
import sys, re, time, os; sys.path.insert(0, __import__('os').path.dirname(__import__('os').path.abspath(__file__))); import folders   # folders of the study; finds bifkit.py
import numpy as np, bifkit as bk, bkmodels as M0, bkmodels_EF as M1, bkmodels_H as M2
class _M: pass
M = _M()
for _mod in (M0, M1, M2):
    for _k in ('A', 'B', 'C', 'D', 'E', 'F', 'H1', 'H2', 'H3', 'H2m', 'H3m'):
        if hasattr(_mod, _k): setattr(M, _k, getattr(_mod, _k))
M.CONSTRAINTS = dict(M0.CONSTRAINTS, **M1.CONSTRAINTS, **M2.CONSTRAINTS)
TOTALS = {'BCL2ER','CaT','IP3RT','BECN1T','ULK1T','REGT','NRF2T','mRNAT','AMPKT','mTORT','AUUT','AUCOT','pAUINT','AUINT','mtoT','AUEXT','BaxT','AUTT','APOT','Baxt','Caspt','Bect'}
DRUG = {'alfa', 'beta', 'TG','kaua1','kaui2','kapa3','kbau','kbau1','kbau2'}      # thapsigargin / unused terms in Model C
RANGE = dict(A=(0.01, 50), B=(0.01, 100), C=(0.01, 300), D=(0.001, 100), E=(0.01, 1000), F=(0.001, 100), H1=(0.001, 100), H2=(0.001, 100), H3=(0.001, 100), H2m=(0.01, 1), H3m=(0.01, 1))
SHAPE_FIXED = re.compile(r'^(w[A-Z]0|r[A-Z])$')      # Model E: sigmoid offsets and steepness held fixed (like J)
def spec_for(k):
    pars = {}
    for line in getattr(M, k).splitlines():
        if line.startswith('par '):
            for a in line[4:].split(','):
                n, v = a.split('='); pars[n.strip()] = float(v)
    sp = [(n, (0.1 * v, 10 * v), 'log') for n, v in pars.items() if n != 'stress' and v > 0 and n not in TOTALS and n not in DRUG and not n.startswith('J') and not SHAPE_FIXED.match(n)]  # Michaelis constants held fixed
    return sp, pars
N_SAMPLES = {'A': 120, 'B': 80, 'C': 300, 'D': 300, 'E': 300, 'F': 300, 'H1': 100, 'H2': 100, 'H3': 100, 'H2m': 80, 'H3m': 80}   # E and F 300, as MATLAB run_lhs_modelE.m / run_lhs_modelF.m
AMP_VAR = dict(A='DEATH', B='DEATH', C='APOA', D='Casp', E='BH3', F='ULK1', H1='ATG', H2='ATG', H3='ATG', H2m='ATG', H3m='ATG')
CYCLE_OPTIONS = dict(A=dict(max_steps=150), B=dict(max_steps=120), E=dict(max_steps=100), F=dict(max_steps=150), H1=dict(max_steps=150), H2=dict(max_steps=150), H3=dict(max_steps=150))   # step limits only, as bk_autophagy_lhs.m
def classify_samples(k, N, indices, n_jobs=1, cycle_time='long', save_file=None, csv_file=None, verbose=True):
    """The LHS run of model k (N-point design, seed 2026) for the given design indices; also used by
    plot_sample.py to recompute one sample when no saved block is there."""
    spec, pars = spec_for(k)
    # model [BIFKIT]
    m = bk.Model.from_text(getattr(M, k), name='Model ' + k)
    return bk.lhs_classify(m, 'stress', RANGE[k], spec, n_samples=N, seed=2026, indices=indices,
                           # n_grid, n_starts, n_roots: the search of a single diagram (the lighter LHS default can miss a detached branch)
                           bif_options=dict(constraints=M.CONSTRAINTS[k], log_parameter=True, n_grid=12, n_starts=20, n_roots=6),
                           cycles=(k in ('A', 'B', 'E', 'F', 'H1', 'H2', 'H3')), cycle_options=CYCLE_OPTIONS.get(k, {}), amplitude_var=AMP_VAR[k],
                           n_jobs=n_jobs, store_branches=True, save_file=save_file, csv_file=csv_file, verbose=verbose,
                           cycle_time=cycle_time)   # 'short': at most 600 s of cycles per set
if __name__ == '__main__':
    k, N, a, b, out = sys.argv[1], int(sys.argv[2]), int(sys.argv[3]), int(sys.argv[4]), sys.argv[5]
    EX = folders.model(k, 'lhs_run')                       # folders of this model; saves the console output
    out = out if os.path.isabs(out) else EX.file('data', out)
    # a run of the whole design also writes lhs_KEY_samples.csv (with _events and _parameters), as the MATLAB study does
    csv = EX.file('data', 'lhs_%s_samples.csv' % k) if (a == 1 and b == N) else None
    r = classify_samples(k, N, range(a, b + 1), n_jobs=int(sys.argv[6]) if len(sys.argv) > 6 else 1, save_file=out, csv_file=csv,
                         cycle_time=sys.argv[7] if len(sys.argv) > 7 else 'long')
