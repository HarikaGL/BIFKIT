"""Refinements (run after fig35689_compute.py): finer scans near codimension-2 points, Fig 3(b) grid points
re-checked on a wider alpha0 range, and a densely sampled alpha0 = 0.052 isola of cycles for the
multipliers at A and B. The same computation as refine_compute.m of the MATLAB version.
Authors: Alka Singh, Guturu L. Harika, Krishnamachari Sriram
"""
import os
import numpy as np
from p53_common import bk, p53_model2, scan_loci, save, load

EX = bk.example("p53_isolas", "p53_study", log="refine_compute")
m2 = p53_model2(); ns = dict(simulate_seeds=False)
# Fig 6: near CP/BT2/GH1, GH2 and BT1 [BIFKIT]
a2v = np.r_[np.round(np.arange(3.2, 3.7 + 1e-9, 0.02), 10), np.round(np.arange(1.8, 2.2 + 1e-9, 0.05), 10), np.round(np.arange(12.5, 13.5 + 1e-9, 0.1), 10)]
scan_loci(m2, "a0", (1e-3, 0.5), "a2", a2v, {}, EX.file("data", "fig6.pkl"), **ns)
print("fig6 refined")
# Fig 5(c): near the isola centres
scan_loci(m2, "a0", (1e-3, 3), "g3", np.round(np.arange(0.136, 0.146 + 1e-9, 0.001), 10), dict(a1=2), EX.file("data", "fig5c_a1_2.pkl"), **ns)
scan_loci(m2, "a0", (1e-3, 3), "g3", np.round(np.arange(0.074, 0.082 + 1e-9, 0.001), 10), dict(a1=1.5), EX.file("data", "fig5c_a1_1.5.pkl"), **ns)
print("fig5c refined")
# Fig 8: computed at alpha0 = 0.038222 in fig35689_compute.py (implied by the values listed in the article)
# Fig 3(b): points whose fold pair did not close inside alpha0 <= 3
f = EX.file("data", "fig3b.pkl"); G = load(f)
if G.shape[1] < 4:
    G = np.column_stack([G, G[:, 2]])
for i in np.where((G[:, 2] == 3) & (G[:, 3] == 3))[0]:
    r = bk.bifurcation(m2, "a0", (1e-3, 100), parameters=dict(a1=G[i, 1], g3=G[i, 0]), **ns)
    lab = r.shapes("x")[1]
    G[i, 3] = 1 if "isola" in lab else 2 if "mushroom" in lab else 3
    save(f, G); print("fig3b recheck g3=%g a1=%g: %s" % (G[i, 0], G[i, 1], lab))
save(f, G)
# Fig 4: dense isola at alpha0 = 0.052
f = EX.file("data", "fig4_dense052.pkl")
if not os.path.exists(f):
    r = bk.bifurcation(m2, "g3", (0.002, 0.1), parameters=dict(a0=0.052, a1=3))
    o = r.oscillations; k = int(np.argmin([abs(q["lam"] - 0.02) for q in o]))
    cy = bk.limit_cycles(r, o[k], max_steps=2000, ds_max=0.01)
    save(f, cy); print("dense isola: %d orbits, %s" % (len(cy.lam), cy.end))
