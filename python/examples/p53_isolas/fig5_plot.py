"""Fig 5 of Xu et al. (2026) from the bifkit results (run fig35689_compute.py first).
The same figure as fig5_plot.m of the MATLAB version.
Authors: Alka Singh, Guturu L. Harika, Krishnamachari Sriram
"""
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from p53_common import bk, load, physical_events, l1_of

EX = bk.example("p53_isolas", "p53_study", log="fig5_plot")
S = load(EX.file("data", "fig5ab.pkl"))
fig, axs = plt.subplots(1, 3, figsize=(15, 4.6))
# (a) gamma3 = 0.05: isola + main branch [BIFKIT]
ax = axs[0]
S["R5"][0].plot("x", ax=ax, logx=True, logy=True, xlim=(1e-3, 3), legend=True, show_nonphysical=False)
ax.set_title(r"(a) $\alpha_1$ = 2, $\gamma_3$ = 0.05"); ax.set_xlabel(r"$\alpha_0$"); ax.set_ylabel("x  (p53)")
# (b) nested isolas
ax = axs[1]
cols = [(0, 0.4470, 0.7410), (0.8500, 0.3250, 0.0980), (0.9290, 0.6940, 0.1250), (0.4940, 0.1840, 0.5560), (0.4660, 0.6740, 0.1880)]
for q, r in enumerate(S["R5"]):
    for b in r.branches:
        if not b.closed:
            continue
        st = b.stable & b.physical
        ax.plot(b.lam, np.where(st, b.x[:, 0], np.nan), "-", color=cols[q], lw=3)
        ax.plot(b.lam, np.where(st, np.nan, b.x[:, 0]), "--", color=cols[q], lw=1.5)
    ax.plot(np.nan, np.nan, "-", color=cols[q], lw=3, label=r"$\gamma_3$ = %.2f" % S["g3s"][q])
    for e in physical_events(r):
        if e.kind == "LP":
            ax.plot(e.lam, e.x[0], "ko", ms=8)
        if e.kind == "HB":
            ax.plot(e.lam, e.x[0], "s", color=(1, 0, 1), ms=8)
ax.plot(np.nan, np.nan, "ko", ms=8, label="LP (fold)")
ax.plot(np.nan, np.nan, "s", color=(1, 0, 1), ms=8, label="HB (Hopf)")
ax.set_xscale("log"); ax.set_xlim(3e-2, 3); ax.legend(loc="upper left")
ax.set_xlabel(r"$\alpha_0$"); ax.set_ylabel("x  (p53)"); ax.set_title(r"(b) nested isolas of equilibria, $\alpha_1$ = 2")
# (c) LP and HB in the (alpha0, gamma3) plane for alpha1 = 1.5 (light) and 2 (full colour)
ax = axs[2]
c_lp = [(0.6, 0.6, 0.6), (0, 0, 0)]; c_hb = [(1, 0.6, 1), (1, 0, 1)]
for q, a1 in enumerate((1.5, 2)):
    L = load(EX.file("data", "fig5c_a1_%g.pkl" % a1))["L"]
    lp = L[L[:, 1] == 1]; hb = L[L[:, 1] == 2]
    ax.plot(lp[:, 2], lp[:, 0], "o", color=c_lp[q], ms=8, label=r"LP, $\alpha_1$ = %g" % a1)
    ax.plot(hb[:, 2], hb[:, 0], "s", color=c_hb[q], ms=8, label=r"HB, $\alpha_1$ = %g" % a1)
    # the isola disappears at the largest gamma3 with a pair of folds on it
    g = np.unique(lp[:, 0]); two = [v for v in g if np.sum(lp[:, 0] == v) >= 2]
    gtop = max(two); above = g[g > gtop]; gnext = above.min() if len(above) else gtop
    xc = float(np.mean(lp[lp[:, 0] == gtop, 2])); yc = (gtop + gnext) / 2
    ax.plot(xc, yc, "+", color=c_lp[q], ms=13, mew=3, label="isola disappears near (%.3g, %.3g)" % (xc, yc))
ax.set_xscale("log"); ax.set_xlim(1e-2, 3); ax.legend(loc="upper left", fontsize=11)
ax.set_xlabel(r"$\alpha_0$"); ax.set_ylabel(r"$\gamma_3$"); ax.set_title("(c) LP and HB in the two-parameter plane")
bk.savefig(fig, EX.file("figures", "fig5_isolas_of_equilibria.png"))   # save the figure
# table of events (compare with the article, section 2.3)
ft = EX.file("data", "fig5_events.txt")              # path of a file in the data folder of this example
with open(ft, "w") as fid:
    for q, r in enumerate(S["R5"]):
        fid.write("gamma3 = %.2f   (%s)\n" % (S["g3s"][q], r.shapes("x")[1]))
        for e in physical_events(r):
            fid.write("   %-2s alpha0 = %-12.6g x = %-9.6g y = %-9.6g%s\n" % (e.kind, e.lam, e.x[0], e.x[1],
                                                                         " l1 = %.3g" % l1_of(e) if e.kind == "HB" else ""))
print(open(ft).read())
