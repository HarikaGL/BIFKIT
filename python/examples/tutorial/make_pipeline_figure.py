"""Draws the bifkit pipeline diagram used in the guide (figures/tutorial/pipeline/pipeline.png).
Authors: Alka Singh, Guturu L. Harika, Krishnamachari Sriram
"""
import os, sys
sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", ".."))   # the python/ folder (it holds the bifkit folder)
import bifkit as bk
EX = bk.example("tutorial", "pipeline")
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.patches import FancyBboxPatch

steps = [("1  Model", "text / dict / XPP .ode\nsympy: exact f and Jacobian"),
         ("2  Conservation", "laws c·f = 0 found;\ndeclared totals; manifold\nx = x_p(λ) + N·y"),
         ("3  Seeds", "simulations on a grid\n+ deflated Newton\n(many roots per λ)"),
         ("4  Continuation", "pseudo-arclength\nin z = asinh(x/s);\nclosure/retrace checks"),
         ("5  Events", "LP: tangent dλ sign\nHB: 2 eigenvalues cross\nBP: bordered det sign"),
         ("6  Classify", "stability, windows,\nshape text, l1 (Hopf),\nbranch switching at BP")]
extras = [("limit_cycles", "shooting + Floquet:\nmin/max, period, LPC/PD/NS"),
          ("symmetry_analysis", "eigenvector parity:\npitchfork vs fold,\nsym. vs sym.-breaking Hopf"),
          ("orbit_diagram /\ntwo_parameter_scan", "simulated envelopes;\nfold/Hopf loci in 2 params")]
fig, ax = plt.subplots(figsize=(15, 5.2)); ax.set_xlim(0, 15); ax.set_ylim(0, 5.2); ax.axis("off")
w, h = 2.2, 1.9
for i, (t, d) in enumerate(steps):
    x = 0.2 + i * 2.45
    ax.add_patch(FancyBboxPatch((x, 2.9), w, h, boxstyle="round,pad=0.05", fc="#e8f0fb", ec="#2b5c9e", lw=3))
    ax.text(x + w / 2, 2.9 + h - 0.3, t, ha="center", va="center", fontsize=13, weight="bold", color="#1d3f6e")
    ax.text(x + w / 2, 2.9 + 0.75, d, ha="center", va="center", fontsize=12)
    if i < len(steps) - 1:
        ax.annotate("", xy=(x + w + 0.25, 3.85), xytext=(x + w + 0.02, 3.85),
                    arrowprops=dict(arrowstyle="-|>", color="#2b5c9e", lw=3))
ax.text(7.5, 2.55, "Result: branches, stability, events, windows, describe(), plot(), to_csv()", ha="center",
        fontsize=13, style="italic")
for j, (t, d) in enumerate(extras):
    x = 2.0 + j * 4.0
    ax.add_patch(FancyBboxPatch((x, 0.2), 3.3, 1.8, boxstyle="round,pad=0.05", fc="#eef7ee", ec="#3b8a3e", lw=3))
    ax.text(x + 1.65, 1.65, t, ha="center", va="center", fontsize=13, weight="bold", color="#2a632c")
    ax.text(x + 1.65, 0.85, d, ha="center", va="center", fontsize=12)
    ax.annotate("", xy=(x + 1.65, 2.05), xytext=(x + 1.65, 2.4), arrowprops=dict(arrowstyle="-|>", color="#3b8a3e"))
fig.tight_layout()
# save the figure [BIFKIT]
bk.savefig(fig, EX)
