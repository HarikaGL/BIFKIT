"""MAPK benchmark, step 2: bifkit on the 300 parameter sets of gen_exact.py.
Run:    python run_bifkit.py [set numbers]     (after python gen_exact.py)
Reads python/data/benchmarks/mapk/P.txt; writes mapk_bifkit_results.json there (with set numbers
mapk_bifkit_sub.json), with the same fields as matlab/benchmarks/mapk/run_bifkit.m. Console output: python/logs/benchmarks/mapk/.
Authors: Alka Singh, Guturu L. Harika, Krishnamachari Sriram
"""
import sys, time, json, warnings
sys.path.insert(0, __import__('os').path.join(__import__('os').path.dirname(__import__('os').path.abspath(__file__)), '..', '..')); warnings.simplefilter('ignore')   # bifkit.py is in python/
import numpy as np, bifkit as bk
from multiprocessing import Pool
names = ['ATOT','KTOT','PTOT','k1','k11','k2','k3','k33','k4','k5','k55','k6','k7','k77','k8']
TXT = """
A = ATOT - (x1 + x2 + x3 + x4 + x5 + x6)
K = KTOT - (x3 + x4)
P = PTOT - (x5 + x6)
v1 = k1*A*K - k11*x3
v2 = k2*x3
v3 = k3*x1*K - k33*x4
v4 = k4*x4
v5 = k5*x2*P - k55*x5
v6 = k6*x5
v7 = k7*x1*P - k77*x6
v8 = k8*x6
x1' = v2 - v3 + v6 - v7
x2' = v4 - v5
x3' = v1 - v2
x4' = v3 - v4
x5' = v5 - v6
x6' = v7 - v8
par ATOT=0.1, KTOT=100, PTOT=100, k1=0.02, k11=1, k2=0.01, k3=0.0024, k33=1, k4=0.21, k5=0.198, k55=1, k6=0.01, k7=0.0024, k77=1, k8=0.2
init x1=0, x2=0, x3=0, x4=0, x5=0, x6=0
"""
LO, HI = 1e-2, 1e4
# model [BIFKIT]
model = bk.Model.from_text(TXT, name='MAPK')

def classify(r):
    LP, BP = [], []
    lo_reach = []
    for k, b in enumerate(r.branches):
        ph = b.physical
        lo_reach.append(ph.any() and b.lam[ph].min() <= 2 * LO)
    for e in r.events:
        if not (LO <= e.lam <= HI) or not r.sys.physical(e.x, e.lam):
            continue
        if e.kind == 'LP':
            vert = any(b.kind == 'BP' and abs(b.lam - e.lam) < 1e-4 * e.lam and bk._same_state(b.x, e.x) for b in r.events)
            if vert: continue
            LP.append((e.lam, e.x[1], 'main' if lo_reach[e.branch] else 'detached'))
        elif e.kind == 'BP':
            BP.append((e.lam, e.x[1]))
    lpm = [p for p in LP if p[2] == 'main']; lpd = [p for p in LP if p[2] == 'detached']
    if BP and LP:
        c = 4 if np.mean([p[1] for p in LP]) > np.mean([b[1] for b in BP]) else 5
    elif BP: c = 3
    elif len(lpm) >= 2:
        s = sorted(lpm); c = 1 if s[0][1] > s[1][1] else 2
    elif lpd and not lpm: c = 7
    elif LP: c = 9
    else:
        c = 8
        for k, b in enumerate(r.branches):
            if not lo_reach[k]: continue
            sel = b.physical & (b.lam >= LO) & (b.lam <= HI)
            a, x2 = b.lam[sel], b.x[sel, 1]
            o = np.argsort(a); x2 = x2[o]; d = np.diff(x2); d = d[np.abs(d) > 1e-9 * np.abs(x2).max()]
            nmax = int(np.sum((d[:-1] > 0) & (d[1:] < 0)))
            c = 6 if nmax == 1 else 8
            break
    return c, sorted([p[0] for p in LP]), [p[2] for p in sorted(LP)], sorted([b[0] for b in BP])

def one(args):
    i, p = args
    pars = dict(zip(names[1:], p[1:]))
    t = time.time()
    try:
        # bifurcation diagram [BIFKIT]
        r = bk.bifurcation(model, 'ATOT', (LO, HI), parameters=pars, constraints=['A', 'K', 'P'])
        c, lp, lpt, bp = classify(r)
        rc = getattr(r, 'root_check', [])
        return dict(idx=i + 1, cls=c, LP=lp, LPt=lpt, BP=bp, t=time.time() - t, nb=len(r.branches), ex=getattr(r, 'exhaustive', False), roots=sum(a for _, a, _ in rc), onbr=sum(b for _, _, b in rc))
    except Exception as err:
        return dict(idx=i + 1, cls=-1, err=str(err), t=time.time() - t)

if __name__ == '__main__':
    EX = bk.example('benchmarks', 'mapk', log='run_bifkit')
    P = np.loadtxt(EX.file('data', 'P.txt'), delimiter=',')   # written by gen_exact.py
    args = sys.argv[1:]
    sel = range(len(P)) if not args else [int(a) - 1 for a in args]
    # one worker process per core this run may use (the environment variable BIFKIT_JOBS sets a smaller number), [BIFKIT]
    # as the parfor loop of the MATLAB version; every parameter set is computed on its own, so the results do not
    # depend on the number of workers
    nw = bk.available_cores(); t0 = time.time()
    with Pool(nw) as pool:
        out = pool.map(one, [(i, P[i]) for i in sel], chunksize=1)
    bk._runlog_add(time.time() - t0, sum(o['t'] for o in out), nw)
    json.dump(out, open(EX.file('data', 'mapk_bifkit_results.json' if not args else 'mapk_bifkit_sub.json'), 'w', encoding="utf-8"))
    print('done', sum(o['t'] for o in out) / len(out), 's/sample')
