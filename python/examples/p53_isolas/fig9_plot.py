"""Fig 9 of Xu et al. (2026): bidirectional isola region of system (11) in the (alpha0, k5) plane
(run fig35689_compute.py first). The same figure as fig9_plot.m of the MATLAB version.
Authors: Alka Singh, Guturu L. Harika, Krishnamachari Sriram
"""
import os
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from p53_common import bk, load, physical_events, l1_of

EX = bk.example("p53_isolas", "p53_study", log="fig9_plot")
fig, axs = plt.subplots(2, 3, figsize=(15, 9)); axs = axs.ravel()
# codimension-2 points of the article: name, alpha0, k5 [BIFKIT]
P = [(r"DSN$_1$", 1.04231e-3, 0.142865), (r"DSN$_2$", 26.9992, 0.618175), (r"DSN$_3$", 3.99689e-2, 0.142865),
     (r"DSN$_4$", 0.704097, 0.618175), (r"ZH$_1$", 1.43065e-3, 0.142865), (r"ZH$_2$", 0.966412, 0.618175)]
fl = EX.file("data", "fig9ab.pkl")
if os.path.exists(fl):
    L = load(fl)["L"]; lp = L[L[:, 1] == 1]; hb = L[L[:, 1] == 2]
    for pnl in range(2):
        ax = axs[pnl]
        if pnl == 0:
            lo = lp[:, 4] < 4                         # fold on the low-p53 side / high-p53 side of the isola
            ax.plot(lp[lo, 2], lp[lo, 0], "ko", ms=8, label="LP, low p53 side (x < 4)")
            ax.plot(lp[~lo, 2], lp[~lo, 0], "o", color="k", mfc="white", ms=8, mew=2, label="LP, high p53 side (x > 4)")
            ax.set_title("(a) LP in the two-parameter plane")
        else:
            ax.plot(hb[hb[:, 3] < 0, 2], hb[hb[:, 3] < 0, 0], "s", color=(1, 0, 1), ms=8, label=r"HB, supercritical ($l_1$ < 0)")
            ax.plot(hb[hb[:, 3] >= 0, 2], hb[hb[:, 3] >= 0, 0], "s", color=(1, 0, 1), mfc="none", ms=8, label=r"HB, subcritical ($l_1$ > 0)")
            ax.plot(lp[:, 2], lp[:, 0], "k.", label="LP (fold)")
            ax.set_title("(b) HB in the two-parameter plane")
        for name, a0, k5 in P:
            if (pnl == 0) == name.startswith("DSN"):
                ax.plot(a0, k5, "kx", ms=10, mew=3, zorder=6)
                ax.text(a0 * 1.15, k5 + 0.012, name, fontsize=11, clip_on=True)
        ax.plot(np.nan, np.nan, "kx", ms=10, mew=3, label="published: DSN, ZH")
        ax.plot([1e-4, 30], [0.4, 0.4], "k:")
        ax.set_xscale("log"); ax.set_xlim(1e-4, 30); ax.set_ylim(0.08, 0.66)
        ax.set_xlabel(r"$\alpha_0$"); ax.set_ylabel(r"$k_5$")
        ax.legend(loc="lower right", fontsize=11)
# (c, d) alpha0-diagrams at k5 = 0.4 and 0.461867
S = load(EX.file("data", "fig9cd.pkl"))
ft = EX.file("data", "fig9_events.txt")              # path of a file in the data folder of this example
slots = [(2, 3), (4, 5)]
with open(ft, "w") as fid:
    for q, r in enumerate(S["R9"]):
        for v, var in enumerate(("x", "z")):
            ax = axs[slots[q][v]]
            r.plot(var, ax=ax, logx=True, logy=(v == 0), show_nonphysical=False, xlim=(1e-4, 1))
            ax.set_xlabel(r"$\alpha_0$"); ax.set_ylabel("x (p53)" if var == "x" else var)
            ax.set_title(r"$k_5$ = %g: %s vs $\alpha_0$" % (S["k5s"][q], var))
        fid.write("k5 = %g   (%s)\n" % (S["k5s"][q], r.shapes("z")[1]))
        for b in r.branches:
            if np.any(b.physical):
                fid.write("   branch (physical part): closed %d, alpha0 %.4g..%.4g, z %.4g..%.4g\n"
                          % (b.closed, np.min(b.lam), np.max(b.lam), np.min(b.x[:, 2]), np.max(b.x[:, 2])))
        for e in physical_events(r):
            fid.write("   %-2s alpha0 = %-11.6g x = %-9.6g y = %-9.6g z = %-9.6g%s\n"
                      % (e.kind, e.lam, e.x[0], e.x[1], e.x[2], " l1 = %.3g" % l1_of(e) if e.kind == "HB" else ""))
bk.savefig(fig, EX.file("figures", "fig9_alpha0_k5.png"))   # save the figure
print(open(ft).read())
