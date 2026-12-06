"""Fig 8 of Xu et al. (2026): deformed isolas of system (11) with respect to k5 (run fig35689_compute.py
first). The same figure as fig8_plot.m of the MATLAB version.
Authors: Alka Singh, Guturu L. Harika, Krishnamachari Sriram
"""
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from p53_common import bk, load, physical_events

EX = bk.example("p53_isolas", "p53_study", log="fig8_plot")
S = load(EX.file("data", "fig8.pkl"))
cols = [(0, 0.4470, 0.7410), (0.8500, 0.3250, 0.0980), (0.9290, 0.6940, 0.1250), (0.4940, 0.1840, 0.5560)]
fig, axs = plt.subplots(1, 2, figsize=(12, 4.8))
for pnl, (ax, var) in enumerate(zip(axs, ("x", "z"))):
    for q, r in enumerate(S["R8"]):
        # plot the diagram [BIFKIT]
        r.plot(var, ax=ax, color=cols[q], show_nonphysical=False, logy=(pnl == 0), xlim=(0, 1),
               label=r"$\alpha_0$ = %g" % S["a0s"][q])
    ax.set_xlabel(r"$k_5$"); ax.set_ylabel("x (p53)" if var == "x" else var)
    if pnl == 0:
        ax.legend(loc="upper right")
    ax.set_title(r"(%s) %s vs DNA damage $k_5$" % ("ab"[pnl], var))
ft = EX.file("data", "fig8_events.txt")              # path of a file in the data folder of this example
with open(ft, "w") as fid:
    for q, r in enumerate(S["R8"]):
        fid.write("alpha0 = %g   (%s)\n" % (S["a0s"][q], r.shapes("z")[1]))
        for e in physical_events(r):
            fid.write("   %-2s k5 = %-10.6g x = %-9.6g y = %-9.6g z = %-9.6g\n" % (e.kind, e.lam, e.x[0], e.x[1], e.x[2]))
bk.savefig(fig, EX.file("figures", "fig8_k5_isolas.png"))   # save the figure
print(open(ft).read())
