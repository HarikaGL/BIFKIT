"""BIFKIT analysis of Model B: Kapuy et al. 2021 (Cell Death Dis 12:309), general AUCO/AUIN/mTORC1/AUEX model.
The same steps as run_bifkit_modelB.m of the MATLAB version:
  1. full analysis against stress (diagram, cycles from every Hopf point, class);
  2. the end of the cycle branch from the subcritical Hopf point: SNIPER or homoclinic (period scaling);
  3. simulation check of the coexisting oscillation at stress = 4.5 from three initial states.
Output: python/data|figures|logs/autophagy/run_bifkit_modelB/
Authors: Alka Singh, Guturu L. Harika, Krishnamachari Sriram
"""
import os, sys
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import matplotlib.pyplot as plt
from autophagy_analyse import bk, autophagy_analyse, autophagy_model

EX = bk.example("autophagy", "run_bifkit_modelB")

# full analysis of the model
resB, cyB, cB = autophagy_analyse("B", csv=EX.file("data", "run_bifkit_modelB.csv"))

# 2. end of the cycle branch from the subcritical Hopf point: SNIPER or homoclinic? [BIFKIT]
for cy in cyB:
    if cy.end_type and cy.end_type != "Hopf-Hopf connection":
        bk.plot_cycle_scaling(cy)
        print("cycles from HB %.4g end at stress %.4g: %s (%s)" % (cy.hopf.lam, cy.end_info["lam_end"], cy.end_type, cy.end_info["basis"]))

# 3. simulation check of the coexisting oscillation (stress = 4.5) [BIFKIT]
modelB = autophagy_model("B")[0]        # state order: AUCO pAUIN AUIN mTOR AUEX DEATH
iD, iA = modelB.var_names.index("DEATH"), modelB.var_names.index("AUEX")
starts = [[0.5] * 6, [1e-4, 0.07, 0.04, 0.6, 0.002, 0.004], [0.9, 0.05, 0.9, 0.02, 0.9, 0.9]]
fig, axs = plt.subplots(1, 3, figsize=(11, 3.6))
for j, (ax, x0) in enumerate(zip(axs, starts)):
    t, x = bk.simulate(modelB, x0=x0, t_end=600, parameters={"stress": 4.5}, n_points=6000)
    ax.plot(t, x[:, iD], "k", lw=2.25, label="DEATH"); ax.plot(t, x[:, iA], "b", lw=2.25, label="AUEX")
    ax.set_xlabel("time (min)"); ax.set_ylabel("activity"); ax.legend(); ax.set_title("stress 4.5, start %d" % (j + 1))
fig.tight_layout()
bk.savefigs(EX)
