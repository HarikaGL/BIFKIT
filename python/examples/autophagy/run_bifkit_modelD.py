"""BIFKIT analysis of Model D: Kapuy et al. 2013 (Mol BioSyst 9:296), Bcl2-Beclin1-caspase switch.
Full analysis against stress, then the feedback perturbations (Figs 4-6 of the article): class and folds
of each case and the diagram of Casp (as run_bifkit_modelD.m of the MATLAB version).
Output: python/data|figures|logs/autophagy/run_bifkit_modelD/
Authors: Alka Singh, Guturu L. Harika, Krishnamachari Sriram
"""
import os, sys
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import numpy as np
import matplotlib.pyplot as plt
from autophagy_analyse import bk, autophagy_analyse, autophagy_model

EX = bk.example("autophagy", "run_bifkit_modelD")

# full analysis of the model
resD, _, cD = autophagy_analyse("D", csv=EX.file("data", "run_bifkit_modelD.csv"))

# feedback perturbations [BIFKIT]
model, constraints, _ = autophagy_model("D")
cases = [("control", {}), ("kibc1 = 0", {"kibc1": 0}), ("kibc1 = 10", {"kibc1": 10}), ("kicp1 = 0", {"kicp1": 0}),
         ("kicp1 = 0.7", {"kicp1": 0.7}), ("kdb22 = 0", {"kdb22": 0}), ("kdb22 = 0.2", {"kdb22": 0.2}),
         ("no feedback", {"kibc1": 0, "kdb22": 0, "kicp1": 0.15})]
fig, axs = plt.subplots(2, 4, figsize=(15, 6))
for ax, (name, par) in zip(axs.ravel(), cases):
    res = bk.bifurcation(model, "stress", (-0.5, 3), parameters=par, constraints=constraints, log_parameter=False, n_grid=30)
    c = bk.classify(res)
    lp = sorted(set(round(float(e["lam"]), 4) for e in c["events"] if e["type"] == "LP"))
    print("%-12s %-14s folds at stress %s" % (name, c["label"], lp))
    res.plot("Casp", ax=ax, xlim=(-0.5, 2), ylim=(0, 1.05), show_nonphysical=False, title=name)
fig.tight_layout()
bk.savefigs(EX)
