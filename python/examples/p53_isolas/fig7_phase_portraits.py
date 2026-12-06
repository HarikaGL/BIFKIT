"""p53 isolas study, Fig 7: phase portraits at six points of the (alpha0, alpha2) plane of Fig 6.
Model: two-variable p53-Mdm2 model of Xu, Zhu, Lou & Wu (2026), J. Dyn. Diff. Equat.,
doi:10.1007/s10884-025-10471-1. The same figure as fig7_phase_portraits.m of the MATLAB version.
Authors: Alka Singh, Guturu L. Harika, Krishnamachari Sriram
"""
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from p53_common import bk, p53_model2, eqclass, physical_events

# 1. folders of the study and the model [BIFKIT]
EX = bk.example("p53_isolas", "p53_study", log="fig7_phase_portraits")
m = p53_model2()
P = [(0.0273, 2), (0.0434, 2), (0.149, 2), (0.0406, 3), (0.02507, 3.5), (0.1098, 8)]      # (alpha0, alpha2)
fig, axs = plt.subplots(2, 3, figsize=(15, 9))
ft = EX.file("data", "fig7_phase_portraits.txt")
with open(ft, "w") as fid:
    for ax, (a0, a2) in zip(axs.ravel(), P):
        # 2. steady states around alpha0 and the limit cycles born at the physical Hopf points [BIFKIT]
        r = bk.bifurcation(m, "a0", (0.5 * a0, 2 * a0), parameters=dict(a2=a2), simulate_seeds=False)
        cys = [bk.limit_cycles(r, e) for e in physical_events(r, ("HB",))]
        # 3. phase portrait on logarithmic axes [BIFKIT]
        bk.phase_portrait(r, "x", "y", a0, cycles=cys, logx=True, logy=True,
                          xlim=(10 ** -1.5, 10 ** 2.5), ylim=(10 ** -2.5, 100), ax=ax)
        ax.set_xlabel("x (p53)"); ax.set_ylabel("y (Mdm2)")
        ax.set_title(r"$\alpha_0$ = %g, $\alpha_2$ = %g" % (a0, a2))
        # 4. type of every steady state at alpha0, from the eigenvalues of the Jacobian matrix [BIFKIT]
        E, lab = [], []
        for b in r.branches:
            if not np.all(b.physical):
                continue
            for j in range(len(b.lam) - 1):
                if (b.lam[j] - a0) * (b.lam[j + 1] - a0) <= 0 and b.lam[j] != b.lam[j + 1]:
                    w = (a0 - b.lam[j]) / (b.lam[j + 1] - b.lam[j]); x = (1 - w) * b.x[j] + w * b.x[j + 1]
                    if E and min(np.sum(np.abs(np.log(np.array(E)) - np.log(x)), axis=1)) < 1e-3:
                        continue
                    E.append(x); lab.append(eqclass(np.linalg.eigvals(r.num.J(x, a0))))
        # 5. is there a stable limit cycle at alpha0 (stable orbits on both sides of alpha0) [BIFKIT]
        cyc = False
        for cy in cys:
            ls = np.asarray(cy.lam)[np.asarray(cy.stable, bool)]
            cyc = cyc or (len(ls) > 0 and ls.min() <= a0 <= ls.max())
        fid.write("alpha0 = %g, alpha2 = %g: steady states %s; stable limit cycle: %s\n" % (
            a0, a2, ", ".join("%s (%.3g, %.3g)" % (c, x[0], x[1]) for c, x in zip(lab, E)), "yes" if cyc else "no"))
# save the figure
fig.tight_layout()
bk.savefig(fig, EX.file("figures", "fig7_phase_portraits.png"))
print(open(ft).read())
