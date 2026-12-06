"""
Tutorial step 1 - a bistable switch: limit points (folds), hysteresis window, CSV output.

Model: positive feedback on y through a Hill function, driven by a signal s.
    x' = a0 + s - d1*x + b1*y^4/(1 + y^4)
    y' = x - y
Exact answer: steady states satisfy s = y - a0 - b1*y^4/(1+y^4) (with d1 = 1), and the folds sit where
ds/dy = 0, i.e. 1 = b1*4y^3/(1+y^4)^2. We compare bifkit with that.
Model reference: constructed teaching example (no published source)
Authors: Alka Singh, Guturu L. Harika, Krishnamachari Sriram
"""
import os, sys
sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", ".."))   # the python/ folder (it holds the bifkit folder)
import numpy as np
import matplotlib
matplotlib.use("Agg")                     # remove this line to see windows pop up
import matplotlib.pyplot as plt
from scipy.optimize import brentq
import bifkit as bk
EX = bk.example("tutorial", "step01_fold_switch")

HERE = os.path.dirname(os.path.abspath(__file__))

# 1. write the model as text: one equation per line, then parameters and initial values [BIFKIT]
model = bk.Model.from_text("""
x' = a0 + s - d1*x + b1*y^4/(1 + y^4)
y' = x - y
par a0=0.05, d1=1, b1=1.5, s=0.2
init x=0.1, y=0.1
""", name="positive-feedback switch")

# 2. one call: parameter name and range [BIFKIT]
res = bk.bifurcation(model, "s", (0, 1))

# 3. read the result [BIFKIT]
res.summary()
print(res.events_table())
print("windows with >= 2 stable states:", res.windows())

# 4. check against the exact folds
g = lambda y: 1 - 1.5 * 4 * y**3 / (1 + y**4)**2
exact = sorted(y - 0.05 - 1.5 * y**4 / (1 + y**4) for y in (brentq(g, 0.3, 0.9), brentq(g, 0.9, 2)))
found = sorted(e.lam for e in res.events if e.kind == "LP")
print("folds found :", np.round(found, 6))
print("folds exact :", np.round(exact, 6))

# 5. plot and save [BIFKIT]
fig, axs = plt.subplots(1, 2, figsize=(11, 4.2))
res.plot("y", ax=axs[0])
res.plot("x", ax=axs[1])
fig.tight_layout(); bk.savefig(fig, EX)   # save the figure
res.to_csv(EX.file("data", "step01_fold_switch.csv"))

# 6. phase portraits in the (x, y) plane: below, inside and above the bistable window [BIFKIT]
# phase portrait at one parameter value: trajectories, steady states (stable filled, unstable open) and nullclines
fig, axs = plt.subplots(1, 3, figsize=(16, 4.6))
bk.phase_portrait(res, "x", "y", 0.05, ax=axs[0])
bk.phase_portrait(res, "x", "y", 0.25, ax=axs[1])
bk.phase_portrait(res, "x", "y", 0.60, ax=axs[2])
print("phase portraits: (a) s = 0.05, (b) s = 0.25, (c) s = 0.6")
fig.tight_layout(); bk.savefig(fig, EX, "phase_portrait")   # save the figure

# 7. (optional) two-parameter continuation of the folds: how the window changes with b1 [BIFKIT]
pts = bk.two_parameter_scan(model, "s", (-0.6, 1.5), "b1", np.linspace(0.9, 2.0, 12))
ax = bk.plot_two_parameter(pts, "s", "b1")
bk.savefig(ax.figure, EX, "two_parameter")   # save the figure
