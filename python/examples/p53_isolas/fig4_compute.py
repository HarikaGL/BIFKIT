"""Fig 4 of Xu et al. (2026): isolas of limit cycles in the (alpha0, gamma3) plane - computation.
(1) Hopf locus: Hopf points in alpha0 for gamma3 on a log grid (scan_loci).
(2) Cycle branches in gamma3 at fixed alpha0: from every Hopf point, and from every simulation that
    kept oscillating and is not on a branch already traced (isolas of cycles have no Hopf point;
    bk.limit_cycles detects that the branch closes and traces it once). The folds of cycles (LPC)
    give points of the SNLC curve. Results are saved per alpha0 and the script resumes.
The same computation as fig4_compute.m of the MATLAB version.
Output: python/data|logs/p53_isolas/p53_study/
Authors: Alka Singh, Guturu L. Harika, Krishnamachari Sriram
"""
import os, time
import numpy as np
from p53_common import bk, p53_model2, scan_loci, physical_events, save, load, vec

EX = bk.example("p53_isolas", "p53_study", log="fig4_compute")
m = p53_model2(); base = dict(a1=3)
# (2) cycle branches [BIFKIT]
f2 = EX.file("data", "fig4_cycles.pkl")
D = load(f2) if os.path.exists(f2) else []          # list of dict(a0, res, cycles, source)
for a0 in [0.052, 0.053, 0.054, 0.0545, 0.0535, 0.0525, 0.0518, 0.0512, 0.0505, 0.049, 0.047]:
    if any(abs(d["a0"] - a0) < 1e-12 for d in D):
        continue
    t = time.time()
    r = bk.bifurcation(m, "g3", (5e-5, 0.25), parameters=dict(base, a0=a0), n_grid=30)
    cyc, src, done_hb = [], [], []
    for e in physical_events(r, ("HB",)):
        if any(abs(h - e.lam) < 1e-3 * e.lam for h in done_hb):          # end point of a branch already traced
            continue
        # limit cycles from the Hopf point; small steps: near a subcritical Hopf point the stable and
        # unstable sheets lie close together (no time limit)
        cy = bk.limit_cycles(r, e, max_steps=1500, ds_max=0.02)
        if not len(cy.lam):
            continue
        cyc.append(cy); src.append("HB %.5g" % e.lam)
        if cy.end.startswith("amplitude returned"):                      # mark the Hopf point it reached
            hl = np.array([q.lam for q in r.events if q.kind == "HB"])
            done_hb.append(float(hl[np.argmin(np.abs(hl - cy.lam[-1]))]))
    more = bk._more_cycles(r, cyc, dict(max_steps=400), 3)
    for cy in more:
        h = cy.hopf; cyc.append(cy); src.append("simulation at %.5g" % (h["lam"] if isinstance(h, dict) else h.lam))
    D.append(dict(a0=a0, res=r, cycles=cyc, source=src))
    save(f2, D)
    print("a0 = %.4g: %d cycle branches (%.0f s)" % (a0, len(cyc), time.time() - t))
    for cy, s in zip(cyc, src):
        lp = [e[1] for e in cy.events if e[0] == "LPC"]              # cycle events are (kind, parameter value)
        print("   from %s: g3 %.5g..%.5g, LPC at %s; %s" % (s, np.min(cy.lam), np.max(cy.lam), vec(lp), cy.end))
# (1) Hopf locus
L = scan_loci(m, "a0", (0.02, 0.1), "g3", np.logspace(np.log10(5e-5), np.log10(0.25), 50), base,
              EX.file("data", "fig4_hopf.pkl"), simulate_seeds=False)
print("Hopf locus: %d points" % np.sum(L[:, 1] == 2))
