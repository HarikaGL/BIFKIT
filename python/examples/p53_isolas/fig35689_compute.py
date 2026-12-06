"""Figs 3, 5, 6, 8, 9 of Xu et al. (2026) - computation (results saved in python/data/p53_isolas/p53_study/,
resumable). The same computation as fig35689_compute.m of the MATLAB version.
Authors: Alka Singh, Guturu L. Harika, Krishnamachari Sriram
"""
import os
import numpy as np
from p53_common import bk, p53_model2, p53_model3, scan_loci, physical_events, shape_code, save, load

EX = bk.example("p53_isolas", "p53_study", log="fig35689_compute")
m2, m3 = p53_model2(), p53_model3()
ns = dict(simulate_seeds=False)
# ---- Fig 5(a,b): alpha0 diagrams, alpha1 = 2, gamma3 = 0.05 ... 0.09 [BIFKIT]
f = EX.file("data", "fig5ab.pkl")
if not os.path.exists(f):
    g3s = [0.05, 0.06, 0.07, 0.08, 0.09]
    R5 = [bk.bifurcation(m2, "a0", (1e-3, 3), parameters=dict(a1=2, g3=g3)) for g3 in g3s]
    save(f, dict(R5=R5, g3s=g3s)); print("fig5ab done")
# ---- Fig 5(c): fold loci in (alpha0, gamma3) for alpha1 = 1.5 and 2
for a1 in (1.5, 2):
    scan_loci(m2, "a0", (1e-3, 3), "g3", np.r_[np.round(np.arange(0.002, 0.03 + 1e-9, 0.004), 10), np.round(np.arange(0.035, 0.16 + 1e-9, 0.005), 10)],
              dict(a1=a1), EX.file("data", "fig5c_a1_%g.pkl" % a1), **ns)
print("fig5c done")
# ---- Fig 3(a): alpha0 diagrams at gamma3 = 0.095 and 0.105; alpha1 = 3 (set (6)) and alpha1 = 2.3
f = EX.file("data", "fig3a.pkl")
if not os.path.exists(f):
    R3, C3 = [], []; cases = [(3, 0.095), (3, 0.105), (2.3, 0.095), (2.3, 0.105)]
    for a1, g3 in cases:
        r = bk.bifurcation(m2, "a0", (1e-3, 3), parameters=dict(a1=a1, g3=g3))
        cyc = []
        for e in physical_events(r, ("HB",)):
            cy = bk.limit_cycles(r, e, max_steps=300)
            if len(cy.lam):
                cyc.append(cy)
        R3.append(r); C3.append(cyc)
    save(f, dict(R3=R3, C3=C3, cases=cases)); print("fig3a done")
# ---- Fig 3(b): bifkit check of the isola region in the (gamma3, alpha1) plane
f = EX.file("data", "fig3b.pkl")
G = load(f) if os.path.exists(f) else np.zeros((0, 3))          # rows [gamma3, alpha1, code]
for a1 in (1.2, 1.6, 2.0, 2.4, 2.8, 3.2):
    for g3 in (0.005, 0.02, 0.04, 0.06, 0.08, 0.10, 0.12, 0.15):
        if len(G) and np.any((np.abs(G[:, 0] - g3) < 1e-12) & (np.abs(G[:, 1] - a1) < 1e-12)):
            continue
        r = bk.bifurcation(m2, "a0", (1e-3, 3), parameters=dict(a1=a1, g3=g3), **ns)
        lab = r.shapes("x")[1]
        row = np.zeros(G.shape[1]); row[:3] = [g3, a1, shape_code(r, lab)]; row[3:] = row[2]
        G = np.vstack([G, row]); save(f, G)
        print("fig3b g3=%g a1=%g: %s" % (g3, a1, lab))
# ---- Fig 6: fold and Hopf loci in (alpha0, alpha2), set (6)
scan_loci(m2, "a0", (1e-3, 0.5), "a2", np.linspace(0.5, 15, 59), {}, EX.file("data", "fig6.pkl"), **ns)
print("fig6 done")
# ---- Fig 8: 3D model, k5 diagrams for several alpha0
f = EX.file("data", "fig8.pkl")
if not os.path.exists(f):
    a0s = [0.038222, 0.1, 0.4, 1.0]
    R8 = [bk.bifurcation(m3, "k5", (0.01, 1), parameters=dict(a0=a0), constraints=["w"]) for a0 in a0s]
    save(f, dict(R8=R8, a0s=a0s)); print("fig8 done")
# ---- Fig 9(c,d): alpha0 diagram at k5 = 0.4 and k5 = 0.461867
f = EX.file("data", "fig9cd.pkl")
if not os.path.exists(f):
    k5s = [0.4, 0.461867]
    R9 = [bk.bifurcation(m3, "a0", (1e-4, 1), parameters=dict(k5=k5), constraints=["w"]) for k5 in k5s]
    save(f, dict(R9=R9, k5s=k5s)); print("fig9cd done")
# ---- Fig 9(a,b): fold and Hopf loci in (alpha0, k5)
k5v = np.r_[0.1, 0.13, 0.14, 0.142, 0.143, 0.145, np.round(np.arange(0.15, 0.6 + 1e-9, 0.025), 10), 0.605, 0.61, 0.615, 0.617, 0.618, 0.62, 0.63]
scan_loci(m3, "a0", (1e-4, 30), "k5", k5v, {}, EX.file("data", "fig9ab.pkl"), constraints=["w"], **ns)
print("fig9ab done")
