"""BIFKIT analysis of Models H1-H3: Holczer et al. 2020 (Sci Rep 10:17803), the AMPK-ULK1-mTORC1 triangle.
For each of the three models (as run_bifkit_modelH.m of the MATLAB version):
  the starvation axis (full analysis against stress), and
  the rapamycin axis: total mTORC1 (mTORT) as the bifurcation parameter at stress = 0, with the limit
  cycles from every physical Hopf point and the class of the diagram.
Output: python/data|figures|logs/autophagy/run_bifkit_modelH/
Authors: Alka Singh, Guturu L. Harika, Krishnamachari Sriram
"""
import os, sys
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import matplotlib.pyplot as plt
from autophagy_analyse import bk, autophagy_analyse, autophagy_model

EX = bk.example("autophagy", "run_bifkit_modelH")
for key in ("H1", "H2", "H3"):
    # starvation axis [BIFKIT]
    res, cy, c = autophagy_analyse(key, csv=EX.file("data", "run_bifkit_modelH_%s_STARV.csv" % key), tag="STARV")
    # rapamycin axis: mTORT as the bifurcation parameter, STARV = 0
    model, constraints, _ = autophagy_model(key)
    resM = bk.bifurcation(model, "mTORT", (0.01, 1), constraints=constraints, log_parameter=False, n_grid=30)
    cyM = [bk.limit_cycles(resM, e) for e in resM.events if e.kind == "HB" and resM.sys.physical(e.x, e.lam)]
    cM = bk.classify(resM, cyM)
    print("\n%s, mTORT axis: %s | %s" % (key, cM["label"], cM["shape_label"]))
    v = model.var_names[-2]             # AMPK
    # H2 and H3: the rest state lies on a detached branch that starts at a fold close to the bottom of the
    # diagram; a second panel zooms on that fold (the physical fold with the largest mTORT)
    folds = [e for e in resM.events if e.kind == "LP" and resM.sys.physical(e.x, e.lam)]
    zoom = key in ("H2", "H3") and len(folds) > 0
    fig, axs = plt.subplots(1, 2 if zoom else 1, figsize=(13, 4.8) if zoom else None, squeeze=False)
    for ax in axs.flat:
        resM.plot(v, ax=ax, show_nonphysical=False, title="%s vs mTORT: %s" % (key, cM["label"]))
        for cyc in cyM:
            if len(cyc.lam):
                cyc.plot(resM, v, ax=ax)
    if zoom:
        fold = max(folds, key=lambda e: e.lam)
        y_fold = fold.x[model.var_names.index(v)]
        axs[0, 1].set_xlim(fold.lam - 0.05, 1); axs[0, 1].set_ylim(0, 4.5 * y_fold)
        bk.panel_label(axs[0, 0], "(a)"); bk.panel_label(axs[0, 1], "(b)")
        print("%s, mTORT axis: panel (a) whole diagram, panel (b) zoom on the fold at mTORT = %.4g (%s = %.3g), "
              "where the detached branch of the rest state starts" % (key, fold.lam, v, y_fold))
bk.savefigs(EX)
