"""Tutorial step 9 (Python) - three ways to the same switch: the exact inverse method, BIFKIT and Barik's
pseudo-potential method, on the four published ppMISA switches (Das & Barik 2023).
Same sets and options as matlab/examples/tutorial/step09_potential_vs_inverse.m. Outputs: figures/tutorial/step09_potential_vs_inverse/
Authors: Alka Singh, Guturu L. Harika, Krishnamachari Sriram
"""
import os, sys, time
HERE = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, os.path.join(HERE, "..", ".."))
import numpy as np
import bifkit as bk
import ppmisa as P

if __name__ == "__main__":
    EX = bk.example("tutorial", "step09_potential_vs_inverse")
    S = P.setup(); m = S.model
    Sr = (0.01, 1000.0)
    print(f"{'set':18s} {'paper':6s} | {'inv.':6s} {'folds (exact)':34s} {'time':>7s} | {'BIFKIT':6s} {'folds':34s} {'time':>7s} | {'pot.':6s} {'folds (grid)':30s} {'time':>7s}")
    results = []
    for kp, (nm, v, paper) in enumerate(P.PUBLISHED):
        inv = P.inverse(v, Srange=Sr)
        # bifurcation diagram [BIFKIT]
        t = time.time(); res = bk.bifurcation(m, "S", Sr, parameters=S.struct(v)); tb = time.time() - t
        b = P.from_bifkit(res, Sr)
        pot = P.potential(v, keep_U=(20, 10) if kp == 1 else None)     # keep the landscape of the isola
        results.append((nm, inv, b, res, pot))
        print(f"{nm:18s} {paper:6s} | {inv.name:6s} {str(np.round(inv.SN, 4)):34s} {inv.seconds:6.2f}s | {b['name']:6s} "
              f"{str(np.round(b['SN'], 4)):34s} {tb:6.1f}s | {pot['name']:6s} {str(np.round(pot['SN'], 2)):30s} {pot['seconds']:6.1f}s")
    nh = sum(sum(1 for e in r[3].events if e.kind == "HB") for r in results)
    print(f"Hopf points found by BIFKIT in the four diagrams: {nh} (so potential minima = stable states)")
    import matplotlib; matplotlib.use("Agg"); import matplotlib.pyplot as plt
    bk.publication_style()
    fig, axs = plt.subplots(2, 2, figsize=(11, 8))
    for k, (ax, (nm, inv, b, res, pot)) in enumerate(zip(axs.flat, results)):
        # diagram of B in the standard style [BIFKIT]
        res.plot("B", ax=ax)
        # minima and maxima of the pseudo-potential (at about 40 values of S), folds of the inverse method
        for j in range(0, len(pot["S"]), max(1, len(pot["S"]) // 40)):
            ax.plot([pot["S"][j]] * len(pot["stable"][j]), pot["stable"][j], ".", color="k", ms=7, zorder=6)
            ax.plot([pot["S"][j]] * len(pot["unstable"][j]), pot["unstable"][j], ".", color=(0.55, 0.55, 0.55), ms=7, zorder=6)
        fo = np.asarray(inv.folds); fo = fo[fo[:, 0] <= Sr[1]] if len(fo) else fo
        if len(fo):
            ax.plot(fo[:, 0], fo[:, 1], "o", ms=14, mfc="none", mec="k", mew=1.8, zorder=7)
            ax.set_xlim(0, max(500, 1.15 * fo[:, 0].max()))
        if k == 0:                                               # legend names of the two other methods
            ax.plot(np.nan, np.nan, ".", color="k", ms=8, label="pseudo-potential: minima")
            ax.plot(np.nan, np.nan, ".", color=(0.55, 0.55, 0.55), ms=8, label="pseudo-potential: maxima")
            ax.plot(np.nan, np.nan, "o", ms=14, mfc="none", mec="k", mew=1.8, label="inverse method: LP (fold)")
        ax.set_xlabel("S"); ax.set_ylabel(f"B   ({nm})")        # the panel is named on its axis (no titles)
    fig.tight_layout()
    bk.savefig(fig, EX, "three_methods")   # save the figure
    # figure: pseudo-potential landscape of the isola with the BIFKIT branches
    pot, res = results[1][4], results[1][3]
    iB = res.model.var_names.index("B")
    fig, ax = plt.subplots(figsize=(6.4, 4.6))
    E = pot["U"] - pot["U"].min()                                # lowest energy scaled to 0
    cs = ax.contour(pot["U_S"], pot["U_B"], np.log(E.T + 1), 30, linewidths=1)
    res.plot("B", ax=ax)
    ax.set_xlim(0, 600); ax.set_ylim(0, 2500); fig.colorbar(cs, ax=ax, label="log(U - U$_{min}$ + 1), U = pseudo-potential")
    ax.set_xlabel("S"); ax.set_ylabel("B"); ax.set_title("isola: log pseudo-potential (contours) and BIFKIT branches")
    bk.savefig(fig, EX, "isola_landscape")   # save the figure
