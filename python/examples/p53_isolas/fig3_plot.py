"""Fig 3 of Xu et al. (2026) from the bifkit results (run fig35689_compute.py first).
The same figure as fig3_plot.m of the MATLAB version.
Authors: Alka Singh, Guturu L. Harika, Krishnamachari Sriram
"""
import os
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from p53_common import bk, load

EX = bk.example("p53_isolas", "p53_study", log="fig3_plot")
S = load(EX.file("data", "fig3a.pkl"))
fig, axs = plt.subplots(1, 3, figsize=(15, 4.6))
cols = [(0.45, 0.45, 0.45), (0.90, 0.55, 0.0)]      # one colour per gamma3 (stability: solid / dashed)
for pnl in range(2):
    ax = axs[pnl]
    a1 = S["cases"][2 * pnl + 1][0]
    qs = [q for q, c in enumerate(S["cases"]) if c[0] == a1]
    for j, q in enumerate(qs):
        r = S["R3"][q]
        # plot the diagram [BIFKIT]
        r.plot("x", ax=ax, logx=True, logy=True, xlim=(1e-3, 3), color=cols[j], show_nonphysical=False,
               label=r"$\gamma_3$ = %.3f" % S["cases"][q][1])
        for cy in S["C3"][q]:
            cy.plot(r, "x", ax=ax, color=cols[j], fill=False)
        print("gamma_3 = %.3f: %s" % (S["cases"][q][1], r.shapes("x")[1]))
    ax.set_title(r"(a) $\alpha_1$ = %g, $\gamma_3$ = 0.095 (grey), 0.105 (orange)" % a1)
    ax.set_xlabel(r"$\alpha_0$"); ax.set_ylabel("x  (p53)")
# (b) isola set I, eq. (5) of the article, and bifkit's classification of alpha0-diagrams on a grid
ax = axs[2]
y = np.linspace(np.sqrt(2) + 1e-6, 40, 4000)
a1 = 13.1447 * y ** 5 / ((y ** 2 + 2) ** (9 / 4) * (y ** 2 - 0.285714) ** (3 / 4))
g3 = 5.75082 * (y ** 2 - 2) * (y ** 2 - 0.285714) ** (1 / 4) / (y ** 2 + 2) ** (9 / 4)
ax.plot(g3, a1, "k-", lw=3, label="published: isola set I, eq. (5)")
ic = int(np.argmax(g3))
ax.plot(g3[ic], a1[ic], "kx", ms=10, mew=3, label=r"published: largest $\gamma_3$ on I (%.3g, %.3g)" % (g3[ic], a1[ic]))
fb = EX.file("data", "fig3b.pkl")
if os.path.exists(fb):
    G = load(fb); code = G[:, -1]                     # last column: rechecked on alpha0 <= 100
    mk = ["o", "*", "d", "s"]; cc = [(0.6, 0.6, 0.6), (0, 0.45, 0.74), (0.93, 0.69, 0.13), (0.47, 0.67, 0.19)]
    nm = ["BIFKIT: no fold", "BIFKIT: isola", "BIFKIT: mushroom", r"BIFKIT: Z/S-shaped, or far fold beyond $\alpha_0$ = 100"]
    for c in range(4):
        s = code == c
        if np.any(s):
            ax.plot(G[s, 0], G[s, 1], mk[c], color=cc[c], ms=8, label=nm[c])
ax.set_xlabel(r"$\gamma_3$"); ax.set_ylabel(r"$\alpha_1$")
ax.legend(loc="upper right", fontsize=11)
ax.set_title(r"(b) isola variety in the ($\gamma_3$, $\alpha_1$) plane")
bk.savefig(fig, EX.file("figures", "fig3_mushroom_and_isola_set.png"))   # save the figure
