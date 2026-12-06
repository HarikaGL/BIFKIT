"""BIFKIT analysis of Model C: Holczer et al. 2025 (IJMS 26:10961), ER stress, BCL-2/BAX/AUT/APO.
Five treatments, each a diagram against stress (as run_bifkit_modelC.m of the MATLAB version): the class
of the diagram, the folds, and the diagrams of APOA and AUTA.
Output: python/figures|logs/autophagy/run_bifkit_modelC/
Authors: Alka Singh, Guturu L. Harika, Krishnamachari Sriram
"""
import os, sys
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import matplotlib.pyplot as plt
from autophagy_analyse import bk, autophagy_model

EX = bk.example("autophagy", "run_bifkit_modelC")
# model [BIFKIT]
model, constraints, _ = autophagy_model("C")

cases = [("tunicamycin (TG = 0)", {}), ("thapsigargin TG = 0.1", {"TG": 0.1}), ("thapsigargin TG = 0.25", {"TG": 0.25}),
         ("DTT (kapa = 5)", {"kapa": 5}), ("autophagy inducer kaua = 10", {"kaua": 10})]
fig, axs = plt.subplots(2, 5, figsize=(15, 6))
for j, (name, par) in enumerate(cases):
    rng = (-0.4, 60) if j == 4 else (-0.4, 30)
    # bifurcation diagram [BIFKIT]
    res = bk.bifurcation(model, "stress", rng, parameters=par, constraints=constraints, log_parameter=False, n_grid=30)
    c = bk.classify(res)
    print("\n%s: %s | %s" % (name, c["label"], c["shape_label"]))
    for row in res.events_table(physical_only=True):
        if row["type"] == "LP":
            print("   fold at stress %.4f" % row["stress"])
    res.plot("APOA", ax=axs[0, j], xlim=(-0.4, 20), show_nonphysical=False, title=name)
    res.plot("AUTA", ax=axs[1, j], xlim=(-0.4, 20), show_nonphysical=False, title="AUT-A")
fig.tight_layout()
bk.savefigs(EX)
