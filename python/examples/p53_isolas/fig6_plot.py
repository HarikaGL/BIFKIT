"""Fig 6 of Xu et al. (2026): fold and Hopf loci in the (alpha0, alpha2) plane, parameter set (6)
(run fig35689_compute.py and refine_compute.py first). The same figure as fig6_plot.m of the MATLAB version.
Authors: Alka Singh, Guturu L. Harika, Krishnamachari Sriram
"""
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from p53_common import bk, load, vec

EX = bk.example("p53_isolas", "p53_study", log="fig6_plot")
L = load(EX.file("data", "fig6.pkl"))["L"]
lp = L[L[:, 1] == 1]; hb = L[L[:, 1] == 2]
sub = hb[:, 3] > 0; sup = hb[:, 3] < 0
# codimension-2 points reported in the article: name, alpha0, alpha2 [BIFKIT]
P = [(r"BT$_1$", 0.173832, 12.9394), (r"BT$_2$", 0.0294804, 3.41721), (r"GH$_1$", 0.0268135, 3.36347),
     (r"GH$_2$", 0.0414581, 1.93607), ("CP", 0.0237192, 3.61787)]
fig, axs = plt.subplots(1, 2, figsize=(12, 4.8))
for pnl, ax in enumerate(axs):
    ax.plot(lp[:, 2], lp[:, 0], "ko", ms=8, label="LP (fold)")
    ax.plot(hb[sup, 2], hb[sup, 0], "s", color=(1, 0, 1), ms=8, label=r"HB, supercritical ($l_1$ < 0)")
    ax.plot(hb[sub, 2], hb[sub, 0], "s", color=(1, 0, 1), mfc="none", ms=8, label=r"HB, subcritical ($l_1$ > 0)")
    if pnl == 0:
        ax.set_xscale("log"); ax.set_xlim(1e-3, 0.5); ax.set_title(r"(a) LP and HB in the ($\alpha_0$, $\alpha_2$) plane")
    else:
        ax.set_xlim(0.015, 0.06); ax.set_ylim(1, 5); ax.set_title("(b) enlargement")
    for name, a0, a2 in P:
        ax.plot(a0, a2, "kx", ms=10, mew=3, zorder=6)
        if pnl == 1 or name in (r"BT$_1$", r"GH$_2$"):       # the three close points are named in the enlargement only
            ax.text(a0 * 1.04, a2 + (-0.3 if name == r"BT$_2$" else 0.15), name, color="k", fontsize=11, clip_on=True)
    ax.plot(np.nan, np.nan, "kx", ms=10, mew=3, label="published: BT, GH, CP")
    ax.set_xlabel(r"$\alpha_0$"); ax.set_ylabel(r"$\alpha_2$")
    if pnl == 0:
        ax.legend(loc="upper left", fontsize=11)
bk.savefig(fig, EX.file("figures", "fig6_alpha0_alpha2_loci.png"))   # save the figure
# codimension-2 estimates from the scan
ft = EX.file("data", "fig6_codim2.txt")              # path of a file in the data folder of this example
with open(ft, "w") as fid:
    v = np.unique(hb[:, 0])
    for k in range(len(v) - 1):                       # GH: l1 changes sign between consecutive alpha2 on one Hopf branch
        a = hb[hb[:, 0] == v[k]]; b = hb[hb[:, 0] == v[k + 1]]
        for i in range(len(a)):
            dist = np.abs(np.log(b[:, 2]) - np.log(a[i, 2])); j = int(np.argmin(dist))
            if dist[j] < 0.08 and np.sign(a[i, 3]) != np.sign(b[j, 3]):
                w = a[i, 3] / (a[i, 3] - b[j, 3])
                fid.write("GH  ~ alpha0 = %.5g, alpha2 = %.5g  (l1 changes sign)\n"
                          % (a[i, 2] + w * (b[j, 2] - a[i, 2]), v[k] + w * (v[k + 1] - v[k])))
    for k in range(len(v) - 1):                       # BT: a Hopf point disappears into a fold between consecutive alpha2
        a = hb[hb[:, 0] == v[k]]; b = hb[hb[:, 0] == v[k + 1]]
        if len(a) != len(b):
            fid.write("BT  between alpha2 = %.4g and %.4g (number of Hopf points %d -> %d), alpha0 ~ %s\n"
                      % (v[k], v[k + 1], len(a), len(b), vec(a[:, 2], 4)))
    vl = np.unique(lp[:, 0]); nl = [int(np.sum(lp[:, 0] == q)) for q in vl]
    fid.write("number of folds per alpha2: [%s;%s]\n" % (" ".join("%.4g" % q for q in vl), " ".join("%d" % q for q in nl)))
print(open(ft).read())
