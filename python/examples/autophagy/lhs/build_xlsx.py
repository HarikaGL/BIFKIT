"""All LHS samples (parameters + labels) and the gallery representatives in one Excel workbook.
Authors: Alka Singh, Guturu L. Harika, Krishnamachari Sriram
"""
import sys, json, pickle, numpy as np
sys.path.insert(0, __import__('os').path.dirname(__import__('os').path.abspath(__file__))); import folders   # folders of the study; finds bifkit.py
import lhs_run, roles
folders.all_models('build_xlsx')                           # saves the console output
from openpyxl import Workbook
from openpyxl.styles import Font, PatternFill, Alignment, Border, Side
from openpyxl.utils import get_column_letter
K = ['A', 'B', 'C', 'D', 'E', 'F', 'H1', 'H2', 'H3', 'H2m', 'H3m']
NAME = dict(A='Model A, NRF2-AMPK-mTOR (Kapuy 2018)', B='Model B, general induction network (Kapuy 2021)',
            C='Model C, ER stress (Holczer 2025)', D='Model D, Bcl2-Beclin1-caspase switch (Kapuy 2013)',
            E='Model E, cisplatin autophagy-apoptosis (Tavassoly 2015)', F='Model F, ULK1 oscillator (Hajdu 2023)',
            H1='Model H1, direct AMPK-ULK1 loop (Holczer 2020)', H2='Model H2, extra element Prot (Holczer 2020)',
            H3='Model H3, ULK1 multiphosphorylation (Holczer 2020)',
            H2m='Model H2 along total mTORC1 (rapamycin axis)', H3m='Model H3 along total mTORC1 (rapamycin axis)')
AXIS = dict(A='stress', B='stress', C='stress', D='stress', E='cisplatin C', F='starvation STARV', H1='starvation STARV',
            H2='starvation STARV', H3='starvation STARV', H2m='total mTORC1 (mTORT)', H3m='total mTORC1 (mTORT)')
READ = dict(A='DEATH > 0.5', B='DEATH > 0.5', C='APO-A > 0.5', D='caspases > 0.5', E='BH3 > 0.12 (commitment)',
            F='ULK1 > 0.5 (autophagy induced)', H1='ATG > 0.5 (autophagy induced)', H2='ATG > 0.5 (autophagy induced)',
            H3='ATG > 0.5 (autophagy induced)', H2m='ATG > 0.5', H3m='ATG > 0.5')
CLASSES = [
 ('Published-like: reversible S-switch', lambda f: f['regime'].startswith('reversible') and f['nLP'] == 2 and not f['detached'] and not f['isola'] and not f['stable_cycles']),
 ('Irreversible switch', lambda f: f['regime'] == 'irreversible switch' and not f['stable_cycles']),
 ('Graded, monostable threshold', lambda f: f['regime'].startswith('graded') and f['nLP'] == 0),
 ('Read-out never switched on', lambda f: f['regime'].startswith('survival only')),
 ('Detached bistable branch', lambda f: f['detached'] and not f['isola']),
 ('Isola (closed branch)', lambda f: f['isola']),
 ('Mushroom', lambda f: f['mushroom']),
 ('Tristability', lambda f: f['tristable']),
 ('Two low-read-out states', lambda f: f['two_survival_states'] and not f['tristable']),
 ('Supercritical Hopf: stable oscillation', lambda f: bool(f['HB_super']) and f['stable_cycles'] and not f['HOM'] and not f['SNIPER']),
 ('Subcritical Hopf with fold of cycles', lambda f: bool(f['HB_sub']) and bool(f['LPC'])),
 ('Subcritical Hopf (hard onset)', lambda f: bool(f['HB_sub']) and not f['LPC']),
 ('Homoclinic end of cycles', lambda f: bool(f['HOM'])),
 ('SNIPER (infinite-period onset)', lambda f: bool(f['SNIPER'])),
 ('Period doubling', lambda f: bool(f['PD'])),
 ('No stable steady state', lambda f: f['no_state']),
]
REGIME = {'survival only (no death state)': 'read-out never switched on', 'graded / monostable death threshold': 'graded threshold',
          'reversible switch (hysteresis)': 'reversible switch (hysteresis)', 'irreversible switch': 'irreversible switch',
          'dead or oscillating at baseline': 'switched on (or oscillating) at the lowest stress'}
AR = 'Arial'; HF = Font(name=AR, bold=True, color='FFFFFF'); HFILL = PatternFill('solid', fgColor='1F4E79')
PUB = PatternFill('solid', fgColor='E2EFDA'); REP = PatternFill('solid', fgColor='FFF2CC'); BF = Font(name=AR); BB = Font(name=AR, bold=True)
thin = Side(style='thin', color='BFBFBF')
def hdr(ws, r, vals, c0=1):
    for j, v in enumerate(vals):
        c = ws.cell(r, c0 + j, v); c.font = HF; c.fill = HFILL; c.alignment = Alignment(wrap_text=True, vertical='center')
def ev(v):
    return '; '.join('%.4g' % x for x in v) if isinstance(v, (list, tuple)) and len(v) else ''
def fnum(v):
    return None if v is None or (isinstance(v, float) and (np.isnan(v))) else ('inf' if v == np.inf else float(v))
wb = Workbook(); wr = wb.active; wr.title = 'README'
gal = wb.create_sheet('Gallery'); par = wb.create_sheet('Parameters')
sumrows = []
gr = 1
hdr(par, 1, ['Model', 'Parameter', 'Published value', 'LHS lower (0.1x)', 'LHS upper (10x)', 'Loop', 'Biological role'])
pr = 2
for k in K:
    A = pickle.load(open(folders.data(k, 'an_%s.pkl' % k), 'rb')); names = list(A['names']); X = A['X']; F = A['F']
    spec, pub = lhs_run.spec_for(k)
    gj = json.load(open(folders.data(k, 'gal_%s.json' % k), encoding="utf-8")); rep = {}
    for p in gj: rep.setdefault(p['index'], []).append(p['cls'])
    for n in names:
        lp, desc = roles.ROLES[k][n]
        for j, v in enumerate([k, n, pub[n], 0.1 * pub[n], 10 * pub[n], lp, desc]):
            c = par.cell(pr, 1 + j, v); c.font = BF
        pr += 1
    ws = wb.create_sheet(k)
    ws.cell(1, 1, '%s. Bifurcation axis: %s, range %g-%g. Read-out of the regime: %s. %d samples, %d sampled rate constants (log-uniform 0.1x-10x).'
            % (NAME[k], AXIS[k], A['prange'][0], A['prange'][1], READ[k], len(F), len(names))).font = BB
    cols = ['Sample', 'Codim-1 label', 'Biological regime', 'Shape of the diagram', 'Gallery classes (all that apply)', 'Gallery panel (this sample drawn)',
            'Folds (n)', 'Hopf super (axis value)', 'Hopf sub', 'LPC', 'PD', 'SNIPER', 'HOM',
            'Multistable', 'Tristable', 'Two low states', 'Detached', 'Isola', 'Mushroom', 'Stable cycles', 'No stable steady state',
            'Read-out first on at', 'Low state last exists at']
    nfix = len(cols)
    hdr(ws, 2, cols + names)
    ws.cell(3, 1, 'Published').font = BB
    for j, n in enumerate(names):
        c = ws.cell(3, nfix + 1 + j, pub[n]); c.font = BB; c.fill = PUB
    for c in range(1, nfix + 1): ws.cell(3, c).fill = PUB
    ws.cell(3, 2, 'centre of each LHS range').font = Font(name=AR, italic=True)
    cnt = {c[0]: 0 for c in CLASSES}
    for i, (f, x) in enumerate(zip(F, X)):
        r = 4 + i
        cls = [c[0] for c in CLASSES if c[1](f)]
        for c in cls: cnt[c] += 1
        vals = [f['index'], f['label'], REGIME.get(f['regime'], f['regime']), f['shape'], '; '.join(cls), '; '.join(rep.get(f['index'], [])),
                f['nLP'], ev(f['HB_super']), ev(f['HB_sub']), ev(f['LPC']), ev(f['PD']), ev(f['SNIPER']), ev(f['HOM']),
                f['multistable'], f['tristable'], f['two_survival_states'], f['detached'], f['isola'], f['mushroom'], f['stable_cycles'], f['no_state'],
                fnum(f.get('lam_death_on')), fnum(f.get('lam_surv_lost'))]
        for j, v in enumerate(vals):
            c = ws.cell(r, 1 + j, v if not isinstance(v, (np.bool_,)) else bool(v)); c.font = BF
            if f['index'] in rep: c.fill = REP
        for j, v in enumerate(x):
            c = ws.cell(r, nfix + 1 + j, float(v)); c.font = BF; c.number_format = '0.000E+00'
            if f['index'] in rep: c.fill = REP
    for j in range(len(names)): ws.cell(3, nfix + 1 + j).number_format = '0.000E+00'
    widths = [8, 22, 30, 40, 44, 34] + [9] * 17 + [12] * len(names)
    for j, w in enumerate(widths): ws.column_dimensions[get_column_letter(j + 1)].width = w
    ws.row_dimensions[2].height = 45; ws.freeze_panes = 'B4'
    ws.auto_filter.ref = 'A2:%s%d' % (get_column_letter(nfix + len(names)), 3 + len(F))
    # gallery block
    gal.cell(gr, 1, NAME[k]).font = Font(name=AR, bold=True, size=12); gr += 1
    hdr(gal, gr, ['Gallery panel (class)', 'Samples in class', 'Sample drawn', 'Codim-1 label', 'Regime', 'Shape'] + names); gr += 1
    c0 = gal.cell(gr, 1, 'Published values'); c0.font = BB
    for j, n in enumerate(names):
        c = gal.cell(gr, 7 + j, pub[n]); c.font = BB; c.fill = PUB; c.number_format = '0.000E+00'
    gr += 1
    byidx = {f['index']: (f, x) for f, x in zip(F, X)}
    for p in gj:
        f, x = byidx[p['index']]
        for j, v in enumerate([p['cls'], p['n'], p['index'], f['label'], REGIME.get(f['regime'], f['regime']), f['shape']]):
            gal.cell(gr, 1 + j, v).font = BF
        for j, v in enumerate(x):
            c = gal.cell(gr, 7 + j, float(v)); c.font = BF; c.number_format = '0.000E+00'
        gr += 1
    gr += 1
    sumrows.append((k, NAME[k], len(F), sum(f['error'] for f in F), len(names), len(gj)))
for j, w in enumerate([40, 10, 10, 26, 30, 40] + [12] * 30): gal.column_dimensions[get_column_letter(j + 1)].width = w
for j, w in enumerate([8, 12, 14, 14, 14, 7, 70]): par.column_dimensions[get_column_letter(j + 1)].width = w
par.freeze_panes = 'A2'
# README
lines = [('LHS samples of the autophagy models: parameters and labels', BB),
         ('Every sample of the Latin hypercube study (report section on LHS), one sheet per model. Each row is one parameter set: its labels, then the value of every sampled rate constant.', BF),
         ('Design: rate constants log-uniform between 0.1x and 10x the published value (row 3 of each model sheet, green); Michaelis constants, totals, stress and drug terms fixed. Seed 2026, maximin design. Python bifkit lhs_classify.', BF),
         ('Labels: Codim-1 label = bifurcations found along the axis (LP fold, HB_super / HB_sub Hopf, LPC fold of cycles, PD period doubling, SNIPER, HOM homoclinic). Biological regime from the stable states of the read-out. Shape = BIFKIT branch shape (S-shaped, detached, isola, mushroom). Gallery classes = every gallery class the sample belongs to (a sample can be in several).', BF),
         ('Yellow rows = the sample drawn in the gallery figure of the report; the "Gallery panel" column names the panel(s). The Gallery sheet repeats those samples with all their parameter values.', BF),
         ('Event columns give the axis values of the bifurcation points (several separated by ";"). "Read-out first on at" = lowest axis value with an "on" state; "Low state last exists at" = highest axis value with a low (off) state ("inf" = still present at the end of the range).', BF),
         ('Model G (hybrid, event-driven) was not sampled. H2m and H3m are the rapamycin-axis runs (total mTORC1 as the bifurcation parameter; limit cycles not continued).', BF),
         ('', BF)]
for i, (t, fnt) in enumerate(lines):
    c = wr.cell(1 + i, 1, t); c.font = fnt; c.alignment = Alignment(wrap_text=True, vertical='top')
r0 = len(lines) + 1
hdr(wr, r0, ['Sheet', 'Model', 'Samples', 'Failed', 'Sampled parameters', 'Gallery panels'])
for i, row in enumerate(sumrows):
    for j, v in enumerate(row): wr.cell(r0 + 1 + i, 1 + j, v).font = BF
rt = r0 + 1 + len(sumrows)
wr.cell(rt, 1, 'Total').font = BB
for col in (3, 4):
    L = get_column_letter(col); c = wr.cell(rt, col, '=SUM(%s%d:%s%d)' % (L, r0 + 1, L, rt - 1)); c.font = BB
wr.column_dimensions['A'].width = 12; wr.column_dimensions['B'].width = 52
for L in 'CDEF': wr.column_dimensions[L].width = 14
for i in range(1, len(lines) + 1): wr.merge_cells(start_row=i, start_column=1, end_row=i, end_column=6); wr.row_dimensions[i].height = 48 if i > 1 else 20
_out = folders.all_models().file('data', 'LHS_samples_all_models.xlsx'); wb.save(_out); print('saved %s' % _out)
