"""Tutorial step 12 (Python) - continuing bifkit's branches in AUTO-07P.

bifkit finds every branch (here the isola of Barik's ppMISA network, which a continuation started
from a simulated steady state misses); bifkit.to_auto writes the model for AUTO-07P with the
analytic Jacobian, one starting point per branch, and a driver that continues every branch in AUTO,
the first fold in two parameters (S, gab), and the cycles of the first Hopf point (if any).

Needs AUTO-07P (https://github.com/auto-07p/auto-07p, built with gfortran) and its Python
environment:  export AUTO_DIR=...; export PYTHONPATH=$AUTO_DIR/python:$PYTHONPATH
Without AUTO the files are still written; run the driver later inside AUTO's environment.

The script also follows the isola in a second parameter with bifkit alone: diagrams at fixed values of
gab, with the folds of each (the isola shrinks and vanishes near gab = 117). The figure shows bifkit's
diagram and these folds; when AUTO-07P is available its branches and its fold curve in (S, gab) are
drawn over them (read through AUTO's Python interface, so this overlay exists only in the Python step).
Model reference: ppMISA network, Das and Barik, iScience 26:106379 (2023)
Authors: Alka Singh, Guturu L. Harika, Krishnamachari Sriram
"""
import os, sys, subprocess
HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.join(HERE, "..", ".."))
import bifkit as bk
EX = bk.example("tutorial", "step12_auto07p")

ISOLA = """H(x,J,n) = (x/J)^n/(1+(x/J)^n)
A' = ga0 + gas*H(S,Jas,nas) + gab*(1-H(B,Jab,nab)) - gma*A
B' = gb0 + gbs*H(S,Jbs,nbs) + gba*(1-H(A,Jba,nba)) + gbb*H(B,Jbb,nbb) - gmb*B
par S=1, ga0=8.626, gas=87.121, gab=26.57, gb0=6.502, gbs=68.618, gba=69.619, gbb=83.937
par Jas=527.36, Jbs=140.48, Jab=1344.7, Jba=261.91, Jbb=1702.2
par nas=10, nbs=7, nab=6, nba=1, nbb=10, gma=0.052, gmb=0.087
init A=100, B=100"""

if __name__ == "__main__":
    import numpy as np
    import matplotlib; matplotlib.use("Agg"); import matplotlib.pyplot as plt
    # model [BIFKIT]
    model = bk.Model.from_text(ISOLA, name="ppMISA isola")
    res = bk.bifurcation(model, "S", (0.1, 2000))
    print("bifkit folds:", sorted(round(e.lam, 6) for e in res.events if e.kind == "LP"),
          "| closed branches:", sum(b.closed for b in res.branches))
    run_dir = EX.file("data", "auto_isola")
    info = bk.to_auto(model, "ppm", res, second="gab", directory=run_dir)
    print("written:", info["equations"], info["constants"], info["starts"], info["driver"])
    # ---- bifkit diagrams at fixed gab: the folds of the isola in the second parameter
    checks = []
    for g in (5.0, 15.0, 26.57, 50.0, 80.0, 110.0, 115.0):
        # a very small isola close to the value where it vanishes (here gab = 115, near the end of the fold
        # curve at gab = 117.29) can lie between the default starting points: use a finer starting grid there
        seeding = dict(n_grid=60, n_starts=40) if g >= 110 else {}
        rg = bk.bifurcation(model, "S", (0.1, 2000), parameters={"gab": g}, **seeding)
        lps = sorted(e.lam for e in rg.events if e.kind == "LP" and rg.sys.physical(e.x, e.lam))
        checks.append((g, lps))
        print("  bifkit at gab = %6.2f: folds [%s]" % (g, " ".join("%.3f" % v for v in lps)))
    # ---- AUTO-07P: the driver, and the fold curve in (S, gab) with a small step
    d = fc = None
    if not os.environ.get("AUTO_DIR"):
        print("AUTO_DIR is not set: run  python3 ppm_auto.py  in", run_dir, "inside AUTO's environment")
    else:
        r = subprocess.run([sys.executable, "ppm_auto.py"], cwd=run_dir, capture_output=True, text=True)
        print("\n".join(l for l in r.stdout.splitlines() if l.startswith(("LP", "HB", "Saving"))))
        import auto
        os.chdir(run_dir)
        d = auto.loadbd("ppm")
        lp = d("LP")[0]
        fc = auto.run(lp, ICP=["S", "gab"], ISW=2, ILP=0, ISP=0, NMX=20000, DSMAX=0.5, UZSTOP={"gab": [0.0, 1000.0]})
        fc = fc + auto.run(lp, ICP=["S", "gab"], ISW=2, ILP=0, ISP=0, NMX=20000, DSMAX=0.5, UZSTOP={"gab": [0.0, 1000.0]}, DS="-")
        S2 = np.concatenate([np.array(b["S"]) for b in fc]); G2 = np.concatenate([np.array(b["gab"]) for b in fc])
        k = int(np.argmax(G2))
        print(f"fold curve: the isola exists for gab up to {G2[k]:.4f} (isola centre at S = {S2[k]:.2f})")
    # ---- figure: (a) the diagram, (b) the folds in the (S, gab) plane
    fig, ax = plt.subplots(1, 2, figsize=(11, 4.2))
    if d is not None:
        for b in d:
            ax[0].plot(np.array(b["S"]), np.array(b["B"]), color="tab:orange", lw=7, alpha=0.45)
        ax[0].plot([], [], color="tab:orange", lw=7, alpha=0.45, label="AUTO-07P (from the starts of BIFKIT)")
    res.plot("B", ax=ax[0])
    ax[0].set_xlim(0, 700); ax[0].set_xlabel("S"); ax[0].set_ylabel("B")
    if fc is not None:
        for b in fc:
            ax[1].plot(np.array(b["S"]), np.array(b["gab"]), color="tab:orange", lw=3)
        ax[1].plot(S2[k], G2[k], "k+", ms=13, mew=3)
        ax[1].plot([], [], color="tab:orange", lw=3, label="AUTO-07P: curve of LP in the (S, gab) plane")
        ax[1].plot([], [], "k+", ms=13, mew=3, label=f"AUTO-07P: the isola disappears at gab = {G2[k]:.2f}")
    for g, lps in checks:
        ax[1].plot(lps, [g] * len(lps), "ko", ms=8)
    ax[1].plot([], [], "ko", ms=8, label="BIFKIT: LP (fold) at fixed gab")
    ax[1].set_xlabel("S"); ax[1].set_ylabel("gab")
    bk.savefig(fig, EX)   # save the figure
