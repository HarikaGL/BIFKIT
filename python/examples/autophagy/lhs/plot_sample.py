"""Plot the bifurcation diagram of ONE LHS sample: read from the saved block, or recomputed when it is not saved.

usage:  python plot_sample.py KEY INDEX [--var NAME] [--xlim LO HI] [--dpi N]
        e.g. python plot_sample.py H3 47
             python plot_sample.py H3 47 --xlim 0.03 1     (zoom on the cycles; writes lhs_H3_sample_47_zoom.*)

KEY   = model key used by lhs_run.py (A, B, C, D, E, F, H1, H2, H3, H2m, H3m)
INDEX = sample number (column 'index' of lhs_KEY_samples.csv)
--xlim = zoom on a stress range (log axis); y axis follows matplotlib autoscale
--var = variable on the y axis (default: the variable the cycles were stored for,
        i.e. the 'amplitude_var' of the LHS run; cycle max/min are only drawn for that variable)

Reads the saved blocks lhs_KEY_*.pkl of python/data/autophagy/lhs_KEY/. If the sample is not in any saved block (or
--recompute is given), it is recomputed with the same design (seed 2026, N points = N_SAMPLES of lhs_run.py;
--n to change N) and options as lhs_run.py, which gives the same sample. Writes
  python/figures/autophagy/lhs_KEY/lhs_KEY_sample_INDEX.png  (the figure, 500 dpi, no title)
  python/data/autophagy/lhs_KEY/lhs_KEY_sample_INDEX.txt     (caption + the numbers read from the file: events, cycle start/end, max/min)
Line styles are those of gallery.py: stable steady states solid blue (thick), unstable dashed red;
stable cycles = green solid lines, unstable cycles = green dotted lines (one line for the maximum
and one for the minimum of the variable over the cycle; a small dot marks each computed cycle); fold (LP) = thin
black vertical line, Hopf (HB) = magenta dotted vertical line.
Authors: Alka Singh, Guturu L. Harika, Krishnamachari Sriram
"""
import os, sys, glob, pickle, argparse
import numpy as np
HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE); import folders   # folders of the study; finds bifkit (needed to unpickle)
import matplotlib; matplotlib.use('Agg'); import matplotlib.pyplot as plt

ap = argparse.ArgumentParser()
ap.add_argument('key'); ap.add_argument('index', type=int)
ap.add_argument('--var', default=None); ap.add_argument('--dpi', type=int, default=500)
ap.add_argument('--xlim', nargs=2, type=float, default=None, help='zoom: stress range to show (default: the LHS range)')
ap.add_argument('--dir', default=None, help='folder holding lhs_KEY_*.pkl (default: python/data/autophagy/lhs_KEY)')
ap.add_argument('--recompute', action='store_true', help='recompute the sample even if a saved block has it')
ap.add_argument('--n', type=int, default=None, help='number of points of the design (default: as in RUN_STEPS.md)')
a = ap.parse_args()
EX = folders.model(a.key, 'plot_sample')                   # folders of this model; saves the console output
a.dir = a.dir or EX.data

# ---- find the sample in the saved blocks ----
run, s = None, None
for fn in ([] if a.recompute else sorted(glob.glob(os.path.join(a.dir, 'lhs_%s_*.pkl' % a.key)))):
    d = pickle.load(open(fn, 'rb'))
    for smp in d['samples']:
        if smp['index'] == a.index:
            run, s, src = d, smp, fn
            break
    if s is not None:
        break
if s is None:                     # not saved: recompute this one sample (same design and options as lhs_run.py)
    sys.path.insert(0, HERE)
    import lhs_run
    N = a.n or lhs_run.N_SAMPLES[a.key]
    print('sample %d of model %s not in a saved block: recomputing it (design of %d points, seed 2026)' % (a.index, a.key, N))
    run = lhs_run.classify_samples(a.key, N, [a.index], verbose=False)
    s, src = run['samples'][0], 'a recomputation (lhs_run.classify_samples)'
if s.get('error'):
    sys.exit('sample %d of model %s has an error stored: %s' % (a.index, a.key, s['error']))

amp_var = run['amplitude_var']
var = a.var or amp_var
# variable names: take them from roles.py (same table gallery.py uses)
sys.path.insert(0, HERE)
from roles import VARS
names = VARS[a.key]
if var not in names:
    sys.exit('variable %s not in model %s: %s' % (var, a.key, names))
jj = names.index(var)
lo, hi = run['prange']

fig, ax = plt.subplots(figsize=(6.5, 4.5))
# ---- steady-state branches (stored points only) ----
for b in s['branches']:
    lam, x = np.asarray(b['lam']), np.asarray(b['x'])
    st, ph = np.asarray(b['stable'], bool), np.asarray(b['physical'], bool)
    y = x[:, jj]
    for mask, ls in ((st & ph, '-'), (~st & ph, '--')):
        ax.plot(lam, np.where(mask, y, np.nan), ls, color=(0, 0.447, 0.741) if ls == '-' else (0.85, 0.1, 0.1),
                lw=3 if ls == '-' else 1.5)
# ---- limit cycles: stored max / min of the variable over each computed cycle ----
cyc_lines = []
for c in s['amplitude'] or []:
    l = np.asarray(c['lam'])
    if not len(l) or var != amp_var:
        continue
    stb = np.asarray(c['stable'], bool)
    xmax, xmin, per = np.asarray(c['xmax']), np.asarray(c['xmin']), np.asarray(c['period'])
    # lines along the cycle branch as in gallery.py: stable solid, unstable dotted, both green;
    # a small dot marks each computed cycle
    for m, col, ls, lw in ((stb, (0.13, 0.55, 0.13), '-', 2.0), (~stb, (0.13, 0.55, 0.13), ':', 1.5)):
        for yv in (xmax.astype(float), xmin.astype(float)):
            ax.plot(l, np.where(m, yv, np.nan), ls, color=col, lw=lw, marker='o', ms=2)
    cyc_lines.append('cycle family from Hopf at %.6g: %d computed cycles, stress %.6g to %.6g'
                     % (float(c['hopf_lam']), len(l), l.min(), l.max()))
    cyc_lines.append('  first cycle: stress %.6g, %s, %s min %.4g max %.4g, period %.4g'
                     % (l[0], 'stable' if stb[0] else 'unstable', var, xmin[0], xmax[0], per[0]))
    if stb.any():
        cyc_lines.append('  stable cycles for stress %.6g to %.6g; over them %s min %.4g, max %.4g'
                         % (l[stb].min(), l[stb].max(), var, xmin[stb].min(), xmax[stb].max()))
    k = int(np.argmax(l))
    cyc_lines.append('  right-most cycle: stress %.6g, %s min %.4g max %.4g, period %.4g'
                     % (l[k], var, xmin[k], xmax[k], per[k]))
    cyc_lines.append('  last cycle: stress %.6g, %s, %s min %.4g max %.4g, period %.4g'
                     % (l[-1], 'stable' if stb[-1] else 'unstable', var, xmin[-1], xmax[-1], per[-1]))
    cyc_lines.append('  continuation stopped: %s; end type: %s' % (c.get('end', ''), c.get('end_type', '')))
# ---- event lines (as gallery.py: LP thin black, HB magenta dotted) ----
for e in s['events']:
    if e['type'] == 'LP':
        ax.axvline(e['lam'], color='k', lw=0.8, zorder=0)
    if e['type'] in ('HB_super', 'HB_sub'):
        ax.axvline(e['lam'], color=(1, 0, 1), lw=1.5, ls=':', zorder=0)
ax.set_xscale('log'); ax.set_xlim(*(a.xlim or (lo, hi)))
if a.xlim:   # y range from what is visible in the zoom window
    ys = [ln.get_ydata()[(np.asarray(ln.get_xdata()) >= a.xlim[0]) & (np.asarray(ln.get_xdata()) <= a.xlim[1])]
          for ln in ax.get_lines() if len(np.atleast_1d(ln.get_xdata())) > 2]
    ys = np.concatenate([np.asarray(y, float) for y in ys]) if ys else np.array([])
    ys = ys[np.isfinite(ys)]
    if len(ys):
        pad = 0.05 * (ys.max() - ys.min() or 1.0); ax.set_ylim(ys.min() - pad, ys.max() + pad)
ax.set_xlabel('total mTORC1 (mTORT)' if a.key.endswith('m') else ('cisplatin C' if a.key == 'E' else 'stress'), fontsize=11)
ax.set_ylabel(var, fontsize=11)
ax.ticklabel_format(axis='y', useOffset=False, style='plain')
fig.tight_layout()
out = 'lhs_%s_sample_%d' % (a.key, a.index) + ('_zoom' if a.xlim else '')
fig.savefig(EX.file('figures', out + '.png'), dpi=a.dpi)

# ---- caption + numbers (to the .txt file and the screen, not into the figure) ----
caption = ('Bifurcation diagram of model %s, LHS sample #%d (%s), read from %s. '
           'x axis: %s (log scale); y axis: %s. Solid thick blue lines: stable steady states; '
           'dashed red lines: unstable steady states. Green lines: maximum and minimum of %s over one period of '
           'the limit cycles (green solid = stable cycles, green dotted = unstable cycles); each computed cycle gives '
           'one upper and one lower small dot at the same stress. Thin black vertical lines: folds (LP); magenta dotted '
           'vertical lines: Hopf points (HB).'
           % (a.key, a.index, s['label'], os.path.basename(src), ax.get_xlabel(), var, var))
lines = [caption, '', 'events stored for this sample:']
for e in s['events']:
    lines.append('  %-7s stress %.6g%s' % (e['type'], float(e['lam']),
                 ('  (l1 = %.4g, period at Hopf = %.4g)' % (e['l1'], e['period'])) if 'l1' in e else ''))
lines += cyc_lines + ['cycle_ends: %s' % s.get('cycle_ends')]
txt = '\n'.join(lines)
open(EX.file('data', out + '.txt'), 'w', encoding='utf-8').write(txt + '\n')
print(txt); print('wrote %s and %s' % (EX.file('figures', out + '.png'), EX.file('data', out + '.txt')))
