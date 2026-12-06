"""BIFKIT analysis of Model F: Hajdu et al. 2023 (IJMS 24:7671), AMPK-mTORC1-ULK1-REG oscillator.
Full analysis against stress and the period along each branch of limit cycles (as run_bifkit_modelF.m
of the MATLAB version).
Output: python/data|figures|logs/autophagy/run_bifkit_modelF/
Authors: Alka Singh, Guturu L. Harika, Krishnamachari Sriram
"""
import os, sys
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import matplotlib.pyplot as plt
from autophagy_analyse import bk, autophagy_analyse

EX = bk.example("autophagy", "run_bifkit_modelF")
# full analysis of the model [BIFKIT]
resF, cyF, cF = autophagy_analyse("F", csv=EX.file("data", "run_bifkit_modelF.csv"))
for cy in cyF:
    if len(cy.lam):
        fig, ax = plt.subplots()
        ax.plot(cy.lam, cy.period, ".-", color=(0.13, 0.55, 0.13)); ax.set_xscale("log")
        ax.set_xlabel("stress"); ax.set_ylabel("period"); ax.set_title("Model F: cycles from the Hopf point at %.4g" % cy.hopf.lam)
bk.savefigs(EX)
