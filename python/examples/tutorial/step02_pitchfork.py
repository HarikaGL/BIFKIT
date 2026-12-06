"""
Tutorial step 2 - a pitchfork: branch points (BP), automatic branch switching, signed variables.

Model (Python dict form):
    x' = mu*x - x^3        y' = -y + x^2
For mu < 0 only x = 0 exists; at mu = 0 two new branches x = +-sqrt(mu) are born (supercritical
pitchfork). The variables can be negative, so we pass positive=False.
Model reference: pitchfork normal form, Strogatz, Nonlinear Dynamics and Chaos, 2nd ed. (2015), Sec. 3.4
Authors: Alka Singh, Guturu L. Harika, Krishnamachari Sriram
"""
import os, sys
sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", ".."))   # the python/ folder (it holds the bifkit folder)
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import bifkit as bk
EX = bk.example("tutorial", "step02_pitchfork")

HERE = os.path.dirname(os.path.abspath(__file__))

# the same model can be given as a Python dict instead of text [BIFKIT]
model = bk.Model({"x": "mu*x - x**3", "y": "-y + x**2"},
                 parameters={"mu": 0.5}, initial={"x": 0.0, "y": 0.0}, name="pitchfork")

res = bk.bifurcation(model, "mu", (-1, 1), positive=False)
# summary of the result [BIFKIT]
res.summary()

bp = [e for e in res.events if e.kind == "BP"]
print("branch point at mu =", round(bp[0].lam, 8), "(exact: 0)")
for b in res.branches:                                       # the switched branch is x = +-sqrt(mu)
    up = b.lam > 0.2
    if up.any() and np.abs(b.x[up, 0]).min() > 0.1:
        err = np.max(np.abs(np.abs(b.x[up, 0]) - np.sqrt(b.lam[up])))
        print("max | |x| - sqrt(mu) | on the new branch:", f"{err:.1e}")
# character of a branch point: pitchfork (super- or subcritical) or transcritical [BIFKIT]
print("criticality of the branch point:", bk.pitchfork_type(res, bp[0]))

fig, ax = plt.subplots(figsize=(5.5, 4.2))
# plot the diagram [BIFKIT]
res.plot("x", ax=ax)
fig.tight_layout(); bk.savefig(fig, EX)   # save the figure

# phase portraits in the (x, y) plane, before and after the branch point [BIFKIT]
# phase portrait at one parameter value: trajectories, steady states (stable filled, unstable open) and nullclines
fig, axs = plt.subplots(1, 2, figsize=(11, 4.6))
win = dict(xlim=(-1.5, 1.5), ylim=(-0.5, 1.5))        # the same window in both panels (x can be negative)
bk.phase_portrait(res, "x", "y", -0.5, ax=axs[0], **win)
bk.phase_portrait(res, "x", "y", 0.5, ax=axs[1], **win)
print("phase portraits: (a) mu = -0.5, (b) mu = 0.5")
fig.tight_layout(); bk.savefig(fig, EX, "phase_portrait")   # save the figure
