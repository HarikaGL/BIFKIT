"""MAPK benchmark, step 3: bifkit (run_bifkit.py) against the exact labels (gen_exact.py).
Run:    python compare.py [file.json]     (default: mapk_bifkit_results.json; files in python/data/benchmarks/mapk/)
Authors: Alka Singh, Guturu L. Harika, Krishnamachari Sriram
"""
import json, csv, numpy as np, collections, os, sys
sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), '..', '..'))   # the python/ folder (it holds the bifkit folder)
import bifkit as _bk
EX = _bk.example('benchmarks', 'mapk', log='compare')   # folders data/, logs/ of the benchmark; saves the console output
names = {1:'LP_ONLY_S-shaped',2:'LP_ONLY_Z-shaped',3:'BP_ONLY',4:'LP_BP_LPgreaterBP',5:'LP_BP_LPlessBP',6:'NO_SING_biphasic',7:'LP_DETACHED',8:'NO_SING_monotone',9:'OTHER',-1:'ERROR'}
ex = {int(r['idx']): r for r in csv.DictReader(open(EX.file('data', 'exact.csv'), encoding="utf-8"))}   # written by gen_exact.py
_f = sys.argv[1] if len(sys.argv) > 1 else 'mapk_bifkit_results.json'
bk = {o['idx']: o for o in json.load(open(_f if os.path.isabs(_f) else EX.file('data', _f), encoding="utf-8"))}
def nums(s): return sorted(float(v) for v in s.split(';') if v.strip())
agree = collections.Counter(); tot = collections.Counter(); conf = collections.Counter()
lp_ok = 0; lp_n = 0; det_ok = det_n = 0; bad = []
for i, e in ex.items():
    b = bk[i]; st = e['set']
    ce = int(e['class']); cb = b['cls']
    tot[st] += 1; agree[st] += ce == cb; conf[(names[ce], names[cb])] += 1
    le = [v for v in nums(e['LP_ATOT']) if 1e-2 <= v <= 1e4]; lb = b.get('LP', [])
    lp_n += 1
    if len(le) == len(lb) and all(abs(a - c) <= 1e-4 * max(a, 1) for a, c in zip(le, sorted(lb))): lp_ok += 1
    else: bad.append((i, st, names[ce], names[cb], le, lb))
    if e['has_detached'] == '1':
        det_n += 1; det_ok += 'detached' in b.get('LPt', [])
print('class agreement:', {k: f'{agree[k]}/{tot[k]}' for k in tot}, 'total', sum(agree.values()), '/', sum(tot.values()))
print('fold positions identical (count and ATOT to 1e-4):', lp_ok, '/', lp_n)
print('detached branches found:', det_ok, '/', det_n)
print('confusion (exact -> bifkit):')
for (a, c), n in sorted(conf.items()): print(f'  {a:20s} -> {c:20s} {n}')
print('mismatches:')
for x in bad[:30]: print(' ', x)
print('mean time', np.mean([o['t'] for o in bk.values()]))
