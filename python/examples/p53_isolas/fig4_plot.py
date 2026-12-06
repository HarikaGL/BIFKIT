"""Fig 4(a,b) of Xu et al. (2026): Hopf locus, folds of cycles, nested isolas of limit cycles
(run fig4_compute.py and refine_compute.py first). The same figure as fig4_plot.m of the MATLAB version.
Authors: Alka Singh, Guturu L. Harika, Krishnamachari Sriram
"""
import os
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from p53_common import bk, load, interp_mult, stab_word, vec

EX = bk.example("p53_isolas", "p53_study", log="fig4_plot")
D = load(EX.file("data", "fig4_cycles.pkl"))
fd = EX.file("data", "fig4_dense052.pkl")            # alpha0 = 0.052 traced with ds_max = 0.01 (for A and B)
if os.path.exists(fd):
    for d in D:
        if abs(d["a0"] - 0.052) < 1e-12:
            d["cycles"] = [load(fd)]


def good(cy):
    return len(cy.lam) >= 3 and np.max(cy.xmax[:, 1] - cy.xmin[:, 1]) > 1e-3


fig, axs = plt.subplots(1, 2, figsize=(13, 5))
# (a) two-parameter plane: gamma3 horizontal, alpha0 vertical [BIFKIT]
ax = axs[0]
fh = EX.file("data", "fig4_hopf.pkl")
if os.path.exists(fh):
    L = load(fh)["L"]; hb = L[L[:, 1] == 2]
    ax.plot(hb[hb[:, 3] < 0, 0], hb[hb[:, 3] < 0, 2], "s", color=(1, 0, 1), ms=8, label="HB, supercritical")
    ax.plot(hb[hb[:, 3] >= 0, 0], hb[hb[:, 3] >= 0, 2], "s", color=(1, 0, 1), mfc="none", ms=8, label="HB, subcritical")
lpc = []
for d in D:
    hl = np.array([q.lam for q in d["res"].events if q.kind == "HB"])
    for cy in d["cycles"]:
        if not good(cy):
            continue
        for kind, lam in (e[:2] for e in cy.events):             # cycle events are (kind, parameter value)
            if kind != "LPC" or not (5e-5 < lam < 0.25):
                continue
            if len(hl) and np.min(np.abs(hl - lam)) < 5e-3 * lam:        # a 'fold' at a Hopf end (amplitude through zero)
                continue
            if any(abs(p[0] - lam) < 1e-3 * lam and p[1] == d["a0"] for p in lpc):   # repeats
                continue
            lpc.append((lam, d["a0"]))
lpc = np.array(lpc).reshape(-1, 2)
ax.plot(lpc[:, 0], lpc[:, 1], "D", color="k", mfc="white", ms=8, mew=2.5, label="LPC (fold of cycles)")
ax.plot([1.45876e-4, 0.152596], [0.0490968, 0.0456287], "kx", ms=10, mew=3, label=r"published: GH$_1$, GH$_2$")
ax.plot(0.036, 0.0545, "k+", ms=13, mew=3, label="published: centre of the isola")
for a0 in (0.052, 0.053, 0.054):
    ax.plot([5e-5, 0.25], [a0, a0], "k:")
ax.set_xscale("log"); ax.set_xlim(5e-5, 0.25); ax.set_ylim(0.044, 0.056)
ax.set_xlabel(r"$\gamma_3$"); ax.set_ylabel(r"$\alpha_0$")
ax.legend(loc="lower left", fontsize=11)
ax.set_title("(a) Hopf locus and folds of limit cycles")
# (b) nested isolas of limit cycles at alpha0 = 0.052, 0.053, 0.054
ax = axs[1]; cols = [(0.13, 0.55, 0.13), (0.90, 0.55, 0.0), (0.1, 0.1, 0.1)]
a0s = [0.052, 0.053, 0.054]
ft = EX.file("data", "fig4_isolas.txt")              # path of a file in the data folder of this example
with open(ft, "w") as fid:
    for q, a0 in enumerate(a0s):
        d = [d for d in D if abs(d["a0"] - a0) < 1e-12][0]
        for cy in d["cycles"]:
            if not good(cy):
                continue
            st = np.asarray(cy.stable, bool)
            for v in (cy.xmax[:, 1], cy.xmin[:, 1]):
                ax.plot(cy.lam, np.where(st, v, np.nan), "-", color=cols[q], lw=3)
                ax.plot(cy.lam, np.where(st, np.nan, v), ":", color=cols[q], lw=2.25)
            lp = [e[1] for e in cy.events if e[0] == "LPC"]
            for l in lp:
                i = int(np.argmin(np.abs(cy.lam - l)))
                ax.plot(l, cy.xmax[i, 1], "D", color="k", mfc="white", ms=8, mew=2.5)
            ax.plot(np.nan, np.nan, "-", color=cols[q], lw=3, label=r"$\alpha_0$ = %g" % a0)
            fid.write("alpha0 = %g: isola of limit cycles, LPC at gamma3 = %s, period %.4g..%.4g, %s\n"
                      % (a0, vec(lp), np.min(cy.period), np.max(cy.period), cy.end))
            if q == 0:
                for pt in (0.0141589, 0.0242801):
                    for stv in (False, True):
                        mu, T, _ = interp_mult(cy, pt, stv)
                        if not np.isnan(mu):
                            fid.write("   gamma3 = %.6g, %s cycle: nontrivial multiplier %.6g, period %.5g\n" % (pt, stab_word(stv), mu, T))
    # points A and B of the article on the largest isola
    cy = [d for d in D if abs(d["a0"] - 0.052) < 1e-12][0]["cycles"][0]
    for pt, stv, name in ((0.0141589, False, "A"), (0.0242801, True, "B")):
        mu, _, ym = interp_mult(cy, pt, stv)
        ax.plot(pt, ym, "kx", ms=10, mew=3)
        ax.annotate(name, (pt, ym), xytext=(6, 6), textcoords="offset points", fontsize=13)
        fid.write("point %s: gamma3 = %.6g, |mu| = %.4g\n" % (name, pt, mu))   # written to the text file, not drawn
ax.plot(np.nan, np.nan, "D", color="k", mfc="white", ms=8, mew=2.5, label="LPC (fold of cycles)")
ax.plot(np.nan, np.nan, "kx", ms=10, mew=3, label=r"published $\gamma_3$ of points A and B")
ax.set_xlabel(r"$\gamma_3$"); ax.set_ylabel("max / min of y (Mdm2) over the cycle")
ax.legend(loc="upper right")
ax.set_title("(b) nested isolas of limit cycles (solid stable, dotted unstable)")
bk.savefig(fig, EX.file("figures", "fig4_isolas_of_limit_cycles.png"))   # save the figure
print(open(ft).read())
