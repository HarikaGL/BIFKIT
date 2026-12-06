"""Gallery of distinct bifurcation-diagram classes found by LHS.
usage: python gallery.py KEY   (needs an_KEY.pkl from analyse_lhs.py and the lhs_KEY_*.pkl blocks)
Writes python/figures/autophagy/lhs_KEY/lhs_KEY_gallery.png and python/data/autophagy/lhs_KEY/gal_KEY.json.
The panels carry letters (a), (b), ...; which class and which sample each letter shows is printed (console
log) and saved in gal_KEY.json (no titles on figures). One legend below the panels names every kind of line
that appears. The sample drawn for a class is the first sample of that class (lowest sample number) that
was not drawn for an earlier class, the same rule as the MATLAB version.
Authors: Alka Singh, Guturu L. Harika, Krishnamachari Sriram
"""
import sys, glob, json, pickle, textwrap, numpy as np
sys.path.insert(0, __import__('os').path.dirname(__import__('os').path.abspath(__file__))); import folders   # folders of the study; finds bifkit.py
import bifkit as bk
import matplotlib; matplotlib.use('Agg'); import matplotlib.pyplot as plt
from roles import DEATH_VAR, VARS
key = sys.argv[1]
EX = folders.model(key, 'gallery')                         # folders of this model; saves the console output
A = pickle.load(open(folders.data(key, 'an_%s.pkl' % key), 'rb')); F = {f['index']: f for f in A['F'] if not f['error']}
S = {}
for fn in glob.glob(folders.data(key, 'lhs_%s_*.pkl' % key)):
    d = pickle.load(open(fn, 'rb'))
    if d['n_samples'] < 10: continue
    for s in d['samples']: S[s['index']] = s
AUTT = 2 if key == 'C' else 1
AUT_VAR = dict(A='AUTA', B='AUEX', C='AUTA', D='Beca', E='ATPHG', F='AMPK', H1='ULK1', H2='ULK1', H3='AMPK', H2m='ULK1', H3m='AMPK')
j = VARS[key].index(DEATH_VAR[key]); ja = VARS[key].index(AUT_VAR[key]); lo, hi = A['prange']

# classes in order of interest; each is (title, test)
CLASSES = [
 ('Published-like: reversible S-switch', lambda f: f['regime'].startswith('reversible') and f['nLP'] == 2 and not f['detached'] and not f['isola'] and not f['stable_cycles']),
 ('Irreversible switch (death at baseline coexists)', lambda f: f['regime'] == 'irreversible switch' and not f['stable_cycles']),
 ('Graded, monostable death threshold', lambda f: f['regime'].startswith('graded') and f['nLP'] == 0),
 ('Survival only: death never reached', lambda f: f['regime'].startswith('survival only')),
 ('Detached bistable branch', lambda f: f['detached'] and not f['isola'], 'aut'),
 ('Isola (closed branch)', lambda f: f['isola']),
 ('Mushroom', lambda f: f['mushroom']),
 ('Tristability', lambda f: f['tristable'], 'aut'),
 ('Two survival states (autophagy-low / -high)', lambda f: f['two_survival_states'] and not f['tristable'], 'aut'),
 ('Supercritical Hopf: stable oscillation', lambda f: f['HB_super'] and f['stable_cycles'] and not f['HOM'] and not f['SNIPER']),
 ('Subcritical Hopf with fold of cycles', lambda f: f['HB_sub'] and f['LPC']),
 ('Subcritical Hopf (hard onset)', lambda f: f['HB_sub'] and not f['LPC']),
 ('Homoclinic end of cycles', lambda f: f['HOM']),
 ('SNIPER (infinite-period onset)', lambda f: f['SNIPER']),
 ('Period doubling', lambda f: f['PD']),
 ('No stable steady state (oscillation only)', lambda f: f['no_state']),
]

def best_var(s):
    # variable that best separates the stable states (largest spread of stable values at a common stress)
    grid = np.geomspace(lo, hi, 200); best, bj = -1, ja
    for v in range(len(VARS[key])):
        if key == 'E' and VARS[key][v] == 'S': continue
        spread = 0
        for g in grid:
            vals = []
            for b in s['branches']:
                lam, x, ok = np.asarray(b['lam']), np.asarray(b['x']), np.asarray(b['stable']) & np.asarray(b['physical'])
                for i in range(len(lam) - 1):
                    if ok[i] and ok[i + 1] and min(lam[i], lam[i + 1]) <= g <= max(lam[i], lam[i + 1]): vals.append(x[i, v])
            if len(vals) > 1: spread = max(spread, (max(vals) - min(vals)) / (2 if key == 'C' and VARS[key][v].startswith('AUT') else 1))
        if spread > best: best, bj = spread, v
    return bj

SEEN = set()
def name(text, shown=True):
    # legend text of a kind of line: given once, to the first line of that kind that has points
    if not shown or text in SEEN: return None
    SEEN.add(text); return text

def plot(ax, s, f, title, var='death'):
    jj = best_var(s) if var == 'aut' else j
    for b in s['branches']:
        lam, x, st, ph = np.asarray(b['lam']), np.asarray(b['x']), np.asarray(b['stable']), np.asarray(b['physical'])
        y = x[:, jj]
        for mask, ls in ((st & ph, '-'), (~st & ph, '--')):
            yy = np.where(mask, y, np.nan)
            ax.plot(lam, yy, ls, color=(0, 0.447, 0.741) if ls == '-' else (0.85, 0.1, 0.1), lw=3 if ls == '-' else 1.5,
                    label=name('stable steady state' if ls == '-' else 'unstable steady state', np.any(mask)))
    for a in s['amplitude'] or []:
        l = np.asarray(a['lam'])
        if not len(l): continue
        stb = np.asarray(a['stable'])
        if var == 'aut': continue
        # maximum and minimum of the limit cycles as lines along the cycle branch, as in the other figures:
        # stable solid, unstable dotted, both green; a small dot marks each computed cycle
        for m, c, ls, lw, txt in ((stb, (0.13, 0.55, 0.13), '-', 2.0, 'stable limit cycle (min, max)'), (~stb, (0.13, 0.55, 0.13), ':', 1.5, 'unstable limit cycle (min, max)')):
            for yv in (np.asarray(a['xmax'], float), np.asarray(a['xmin'], float)):
                ax.plot(l, np.where(m, yv, np.nan), ls, color=c, lw=lw, marker='o', ms=2, label=name(txt, np.any(m)))
    for e in s['events']:
        if e['type'] == 'LP': ax.axvline(e['lam'], color='k', lw=0.8, zorder=0, label=name('LP (fold): parameter value'))
    hb = f['HB_super'] + f['HB_sub']
    for h in hb: ax.axvline(h, color=(1, 0, 1), lw=1.5, ls=':', zorder=0, label=name('HB (Hopf): parameter value'))
    ax.set_xscale('log'); ax.set_xlim(lo, hi)
    if key not in ('E', 'F', 'H1', 'H2', 'H3', 'H2m', 'H3m'): ax.set_ylim(-0.03, 1.03 * (AUTT if VARS[key][jj].startswith('AUT') and key == 'C' else (5.2 if VARS[key][jj] == 'Bcl2t' else 1)))
    ax.set_ylabel(VARS[key][jj], fontsize=11, color='#b8860b' if var == 'aut' else 'k')
    ax.set_title(title)                                    # replaced by the panel letter and printed when the figure is saved
    ax.tick_params(labelsize=8); ax.ticklabel_format(axis='y', useOffset=False, style='plain')

picked = []
used = set()
for c in CLASSES:
    title, test = c[0], c[1]; var = c[2] if len(c) > 2 else 'death'
    cand = [i for i, f in sorted(F.items()) if test(f)]
    if not cand: continue
    n_class = len(cand)
    cand = [i for i in cand if len(S[i]['branches'])] or cand
    fresh = [i for i in cand if i not in used] or cand
    # the first sample of the class (lowest sample number) not yet drawn for an earlier class [BIFKIT]
    i = fresh[0]
    used.add(i); picked.append(dict(var=var, cls=title, index=i, n=n_class, label=F[i]['label'], shape=F[i]['shape']))
n = len(picked); nc = 4; nr = int(np.ceil(n / nc))
fig, axs = plt.subplots(nr, nc, figsize=(13, 3.4 * nr), squeeze=False)
for q, (ax, p) in enumerate(zip(axs.flat, picked)):
    t = p['cls']; p['panel'] = '(%s)' % (chr(97 + q) if q < 26 else chr(97 + q // 26 - 1) + chr(97 + q % 26))
    if key in ('H1', 'H2', 'H3', 'H2m', 'H3m'): t = t.replace('death never reached', 'autophagy never induced').replace('death at baseline', 'autophagy on at baseline').replace('death threshold', 'ATG induction').replace('Two survival states (autophagy-low / -high)', 'Two ATG-low states')
    if key == 'F': t = t.replace('death never reached', 'ULK1 never induced').replace('death at baseline', 'ULK1 on at baseline').replace('death threshold', 'ULK1 induction').replace('Two survival states (autophagy-low / -high)', 'Two ULK1-low states (rest / primed)')
    if key == 'E': t = t.replace('Two survival states (autophagy-low / -high)', 'Two survival states')
    p['shown_as'] = t
    plot(ax, S[p['index']], F[p['index']], '%s  (%d/%d) | #%d  %s' % (t, p['n'], len(F), p['index'], p['label']), p['var'])
for ax in list(axs.flat)[n:]: ax.axis('off')
for ax in [list(axs.flat)[max(q for q in range(n) if q % nc == c)] for c in range(min(nc, n))]: ax.set_xlabel(   # the lowest panel of every column
    'cisplatin C' if key == 'E' else ('total mTORC1 (mTORT)' if key.endswith('m') else 'stress'), fontsize=11)
print('Model %s: classes of bifurcation diagram across %d LHS samples (rate constants 0.1-10x)%s' % (key, len(F), ', axis = total mTORC1' if key.endswith('m') else ''))
fig.tight_layout(h_pad=2.0)
bk.savefig(fig, EX.file('figures', 'lhs_%s_gallery.png' % key), close=True)
json.dump(picked, open(folders.data(key, 'gal_%s.json' % key), 'w', encoding="utf-8"), indent=1)
for p in picked: print('%-5s %-48s n=%3d  #%-4d %s' % (p['panel'], p['shown_as'], p['n'], p['index'], p['label']))
