"""Autophagy LHS study: table of all parameters of the models with their roles, written as a LaTeX table
(data/autophagy/lhs_all_models/param_table.tex).
Authors: Alka Singh, Guturu L. Harika, Krishnamachari Sriram
"""
import sys, re; sys.path.insert(0, __import__('os').path.dirname(__import__('os').path.abspath(__file__))); import folders   # folders of the study; finds bifkit.py
import bkmodels as M0, bkmodels_EF as M1, bkmodels_H as M2
from roles import ROLES
TOT = {'NRF2T','mRNAT','AMPKT','mTORT','AUUT','AUCOT','pAUINT','AUINT','mtoT','AUEXT','BaxT','AUTT','APOT','Baxt','Caspt','Bect','BCL2ER','CaT','IP3RT','BECN1T','ULK1T','REGT'}
DRUG = {'alfa','beta','RAP','TG','kaua1','kaui2','kapa3','kbau','kbau1','kbau2'}
DRUGTXT = {'alfa':'mTORC1 inhibition by fully phosphorylated ULK1 (activity weight)','beta':'mTORC1 inhibition by partly phosphorylated ULK1 (activity weight)','RAP':'rapamycin term (0)','TG':'thapsigargin dose (0 = tunicamycin-like)','kaua1':'TG activation of AUT-I $\\to$ AUT-A','kaui2':'TG inactivation of AUT-A','kapa3':'TG activation of APO','kbau':'basal BCL-2 complex dissociation (set to 0)','kbau1':'stress-enhanced complex dissociation (set to 0)','kbau2':'caspase-enhanced complex dissociation (set to 0)'}
JTXT = {'Jnrf':'NRF2','Jampk':'AMPK','Jau':'autophagy inducer','Jdea':'death inducer','JAUCO':'AUCO','JAUIN':'AUIN','JAUEX':'AUEX','Jap':'APO','Jcp':'caspases','Julk':'ULK1','Jreg':'REG'}
LOOP = {'IN':'input','MI':'mutual inh.','PF':'pos.\\ feedback','NF':'neg.\\ feedback','FF':'forward','BA':'basal'}
NAME = dict(A='A (NRF2 2018)', B='B (general 2021)', C='C (ER stress 2025)', D='D (Bcl2 switch 2013)', E='E (cisplatin, Tavassoly 2015)', F='F (ULK1 oscillator, Hajd\\\'u 2023)', H1='H1 (direct loop, Holczer 2020)', H2='H2 (extra element, Holczer 2020)', H3='H3 (multiphosphorylation, Holczer 2020)')
SHAPE = re.compile(r'^(w[A-Z]0|r[A-Z])$')
def fmt(v):
    if v == 0: return '0'
    s = '%.4g' % v
    if 'e' in s: b, e = s.split('e'); s = '%s\\times10^{%d}' % (b, int(e))
    return '$' + s + '$'
rows = []
for k in ('A', 'B', 'C', 'D', 'E', 'F', 'H1', 'H2', 'H3'):
    txt = getattr(M0, k) if hasattr(M0, k) else (getattr(M1, k) if hasattr(M1, k) else getattr(M2, k))
    pars = []
    for line in txt.splitlines():
        if line.startswith('par '):
            for a in line[4:].split(','):
                n, v = a.split('='); pars.append((n.strip(), float(v)))
    rows.append('\\midrule\\multicolumn{4}{@{}l}{\\textbf{Model %s} --- %d parameters, %d sampled}\\\\' % (NAME[k], len(pars), sum(1 for n, v in pars if n in ROLES[k])))
    for n, v in pars:
        if n in ROLES[k]:
            lp, desc = ROLES[k][n]; rng = '%s -- %s' % (fmt(0.1 * v), fmt(10 * v)); role = '%s (%s)' % (desc, LOOP[lp])
        elif n == 'stress': rng = 'bifurcation axis'; role = 'cisplatin level $C$' if k == 'E' else ('starvation stress STARV' if k in ('F', 'H1', 'H2', 'H3') else 'stress input')
        elif n in TOT: rng = 'fixed'; role = 'conserved total' + (' (BCL-2 in ER)' if n == 'BCL2ER' else '')
        elif n in DRUG: rng = 'fixed'; role = DRUGTXT[n]
        elif n.startswith('J'): rng = 'fixed'; role = 'Michaelis constant, %s switch' % JTXT.get(n, '')
        elif SHAPE.match(n): rng = 'fixed'; role = ('sigmoid offset $w_{%s,0}$' % n[1]) if n.startswith('w') else ('sigmoid steepness $\\sigma_%s$' % n[1])
        elif v == 0: rng = 'fixed'; role = 'inactive term (0 in the published model)'
        else: rng = 'fixed'; role = '?'
        role = role.replace('->', '$\\to$').replace('-|', '$\\dashv$').replace('_', '\\_') if '$' not in role else role.replace('->', '$\\to$').replace('-|', '$\\dashv$')
        nm = n.replace('_', '\\_')
        rows.append('\\texttt{%s} & %s & %s & %s\\\\' % (nm, fmt(v), rng, role))
out = r"""\begin{small}\setlength{\tabcolsep}{4pt}
\begin{longtable}{@{}l r l p{0.5\textwidth}@{}}
\caption{All published parameters of the network models A--F and H1--H3 and the LHS range used. Each sampled parameter was drawn log-uniformly between $0.1\times$ and $10\times$ its published value, which is the centre (geometric mean) of its range. ``Fixed'' parameters kept their published value in every sample (for Model E this includes the sigmoid offsets and steepnesses, the analogue of the Michaelis constants of the other models). The loop label in brackets is the one used in Fig.~\ref{fig:lhsinf}. Model G (hybrid, event-driven) was not sampled. In Model H the ATG read-out constants were sampled and the activity weights $\alpha$, $\beta$ of H3 were fixed. Values are those of \texttt{model\_kapuy2018.m}, \texttt{model\_kapuy2021.m}, \texttt{model\_holczer2025.m}, \texttt{model\_kapuy2013.m}, \texttt{model\_tavassoly2015.m}, \texttt{model\_hajdu2023.m} and \texttt{model\_holczer2020.m}; the ranges are printed by \texttt{bifkit/bk\_autophagy\_param\_table.m} and used by \texttt{bifkit/bk\_autophagy\_lhs.m}.}\label{tab:lhspar}\\
\toprule Parameter & Published & LHS range & Role (loop)\\\midrule
\endfirsthead
\toprule Parameter & Published & LHS range & Role (loop)\\\midrule
\endhead
\bottomrule\endfoot
""" + '\n'.join(rows)[len('\\midrule'):] + "\n\\end{longtable}\\end{small}\n"
open(folders.all_models('gen_param_table').file('data', 'param_table.tex'), 'w', encoding="utf-8").write(out)
print(out.count('& ?'), 'unknown roles;', out.count('\\\\'), 'rows')
