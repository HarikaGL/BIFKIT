"""BIFKIT analysis of Model E: Tavassoly et al. 2015 (CPT PSP 4:263), autophagy-apoptosis under cisplatin.
Full analysis against the cisplatin dose, a check with denser seeding (n_grid = 30), and the diagrams of
BH3 (apoptosis at 0.12) and calpain (as run_bifkit_modelE.m of the MATLAB version).
Output: python/data|figures|logs/autophagy/run_bifkit_modelE/
Authors: Alka Singh, Guturu L. Harika, Krishnamachari Sriram
"""
import os, sys
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import matplotlib.pyplot as plt
from autophagy_analyse import bk, autophagy_analyse, autophagy_model

EX = bk.example("autophagy", "run_bifkit_modelE")
# full analysis of the model [BIFKIT]
resE, cyE, cE = autophagy_analyse("E", csv=EX.file("data", "run_bifkit_modelE.csv"))
# denser seeding check
model, constraints, _ = autophagy_model("E")
res30 = bk.bifurcation(model, "stress", (0.01, 1000), constraints=constraints, log_parameter=True, n_grid=30)
res30.summary()
fig, axs = plt.subplots(1, 2, figsize=(10, 3.8))
resE.plot("BH3", ax=axs[0], logx=True, show_nonphysical=False, title="BH3 (apoptosis at 0.12)")
# the level of BH3 above which the model switches to apoptosis (named, so that the legend lists it)
axs[0].axhline(0.12, ls=":", color="k", lw=1.5, label="apoptosis threshold (BH3 = 0.12)")
resE.plot("CALP", ax=axs[1], logx=True, show_nonphysical=False, title="calpain")
fig.tight_layout()
bk.savefigs(EX)
