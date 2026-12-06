"""BIFKIT analysis of Model A: Kapuy et al. 2018 (Antioxidants 7:39), NRF2-AMPK-mTOR.
Expected (the same equations and options as run_bifkit_modelA.m of the MATLAB version):
  HB_super  stress = 0.1803 (l1 = -2.8)   and 1.3991 (l1 = -9.3)
  the two Hopf points are joined by one branch of stable cycles (Hopf-Hopf connection), period 3.7..10.9
  LP        stress = 2.2638, 2.9376, 3.9975, 4.4612   (one S-shaped curve folded three times)
  stable states: autophagy (to 4.461), death-intermediate (2.264..4.461), death (from 2.938)
  -> bistable 2.264..2.938, TRISTABLE 2.938..4.461
Output: python/data|figures|logs/autophagy/run_bifkit_modelA/
Authors: Alka Singh, Guturu L. Harika, Krishnamachari Sriram
"""
import os, sys
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import matplotlib.pyplot as plt
from autophagy_analyse import bk, autophagy_analyse

EX = bk.example("autophagy", "run_bifkit_modelA")

# full analysis of the model
resA, cyA, cA = autophagy_analyse("A", csv=EX.file("data", "run_bifkit_modelA.csv"))

# Period along the branch of limit cycles. Both Hopf points are supercritical (l1 = -2.8 and -9.3) and
# every cycle on the branch is stable: one branch of cycles runs from one Hopf point to the other, with
# no fold of cycles.
for cy in cyA:
    fig, ax = plt.subplots()
    ax.plot(cy.lam, cy.period, ".-", color=(0.13, 0.55, 0.13)); ax.set_xlabel("stress"); ax.set_ylabel("period")
    ax.set_title("Model A: cycles from the Hopf point at %.4g" % cy.hopf.lam)

# close-up of the folded death branch (tristability 2.94..4.46)
fig, axs = plt.subplots(1, 2, figsize=(10, 4))
resA.plot("DEATH", ax=axs[0], xlim=(2, 5), show_nonphysical=False, title="DEATH")
resA.plot("AUTA", ax=axs[1], xlim=(2, 5), show_nonphysical=False, title="autophagy inducer")
fig.tight_layout()

# phase portrait between the two Hopf points (stress = 0.7), projected on the plane (AMPK, mTOR): the model [BIFKIT]
# has six variables, so the trajectories start with the other four at their steady-state values
fig, ax = plt.subplots(figsize=(5.6, 4.8))
bk.phase_portrait(resA, "AMPK", "mTOR", 0.7, cycles=cyA, ax=ax)
fig.tight_layout()
bk.savefigs(EX)
