"""
Tutorial step 4 - conservation laws: detected automatically, and declared totals used as the
bifurcation parameter.

Autocatalytic interconversion A <-> B (A + B is conserved):
    A' = -k0*A - k1*A*B^2/(1+B^2) + k2*B,     B' = -A'
(a) vary k0: bifkit finds the law A + B = const itself and takes its value from the initial state.
(b) declare 'total Tot = A + B' and vary Tot itself (e.g. total substrate, total enzyme).
Exact: at steady state Tot = B + k2*B/(k0 + k1*B^2/(1+B^2)); folds where dTot/dB = 0.
Model reference: constructed teaching example (no published source)
Authors: Alka Singh, Guturu L. Harika, Krishnamachari Sriram
"""
import os, sys
sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", ".."))   # the python/ folder (it holds the bifkit folder)
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import bifkit as bk
EX = bk.example("tutorial", "step04_conservation_totals")

HERE = os.path.dirname(os.path.abspath(__file__))
text = """
A' = -k0*A - k1*A*B^2/(1+B^2) + k2*B
B' =  k0*A + k1*A*B^2/(1+B^2) - k2*B
total Tot = A + B
par k0=0.05, k1=1, k2=1, Tot=3.1
init A=3, B=0.1
"""
# model [BIFKIT]
model = bk.Model.from_text(text, name="conserved switch")

# (a) a rate constant as parameter; the total stays at Tot = 3.1 [BIFKIT]
ra = bk.bifurcation(model, "k0", (0.001, 0.5), log_parameter=False)
ra.summary()

# (b) the conserved total itself as parameter [BIFKIT]
rb = bk.bifurcation(model, "Tot", (0.1, 10))
rb.summary()
B = np.linspace(1e-4, 10, 2000001)
Tot = B + 1 * B / (0.05 + 1 * B**2 / (1 + B**2))
d = np.diff(Tot); i = np.where(np.sign(d[:-1]) != np.sign(d[1:]))[0]
print("folds in Tot, found:", np.round(sorted(e.lam for e in rb.events if e.kind == "LP"), 5),
      " exact:", np.round(np.sort(Tot[i + 1]), 5))

fig, axs = plt.subplots(1, 2, figsize=(11, 4.2))
# plot the diagram [BIFKIT]
ra.plot("B", ax=axs[0])
rb.plot("B", ax=axs[1])
fig.tight_layout(); bk.savefig(fig, EX)   # save the figure
