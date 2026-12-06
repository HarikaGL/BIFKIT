"""Per-sample table of the analysed LHS results: python write_csv.py KEY  (needs an_KEY.pkl)
Writes lhs_KEY_features.csv: label, regime, shape, counts of the bifurcation points and the features of
every sample (the same columns as the file written by bk_autophagy_lhs_analyse in the MATLAB study).
Authors: Alka Singh, Guturu L. Harika, Krishnamachari Sriram
"""
import sys, pickle, math
sys.path.insert(0, __import__('os').path.dirname(__import__('os').path.abspath(__file__))); import folders   # folders of the study; finds bifkit.py
k = sys.argv[1]; folders.model(k, 'write_csv'); A = pickle.load(open(folders.data(k, 'an_%s.pkl' % k), 'rb'))
cols = ['nLP', 'HB_super', 'HB_sub', 'LPC', 'PD', 'NS', 'SNIPER', 'HOM', 'multistable', 'tristable', 'two_survival_states',
        'two_death_states', 'coexist', 'death0', 'stable_cycles', 'death_swing', 'osc_with_death', 'no_state', 'isola',
        'detached', 'mushroom', 'lam_surv_lost']
def num(v):
    if isinstance(v, (list, tuple)): v = len(v)          # lists of locations are written as counts
    v = float(v)
    return 'NaN' if math.isnan(v) else (('Inf' if v > 0 else '-Inf') if math.isinf(v) else '%.10g' % v)
with open(folders.data(k, 'lhs_%s_features.csv' % k), 'w', newline='\n', encoding="utf-8") as fh:
    fh.write('index,label,regime,shape,' + ','.join(cols) + '\n')
    for f in A['F']:
        err = bool(f.get('error'))
        fh.write('%d,"%s","%s","%s"' % (f['index'], 'error' if err else f['label'], f.get('regime', ''), (f.get('shape') or '').replace('"', '""')))
        fh.write(''.join(',' if err else ',' + num(f[c]) for c in cols) + '\n')
print('wrote', k)
