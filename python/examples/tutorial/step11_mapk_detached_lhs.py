"""Tutorial step 11 (Python) - detached bistability in the MAPK dual futile cycle over a Latin hypercube.
Same model, design (seed 11, 24 samples), constraints and options as matlab/examples/tutorial/step11_mapk_detached_lhs.m.
Every sample is a full diagram in ATOT with homotopy seeding (polynomial model), so detached branches are
found and the homotopy census checks that every steady state lies on a traced branch.
Outputs: figures/tutorial/step11_mapk_detached_lhs/, data/tutorial/step11_mapk_detached_lhs/ (CSV)
Model reference: dual futile cycle, Wang and Sontag, J. Math. Biol. 57:29 (2008)
Authors: Alka Singh, Guturu L. Harika, Krishnamachari Sriram
"""
import os, sys
HERE = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, os.path.join(HERE, "..", ".."))
import numpy as np
import bifkit as bk

TXT = """A = ATOT - (x1 + x2 + x3 + x4 + x5 + x6)
K = KTOT - (x3 + x4)
P = PTOT - (x5 + x6)
v1 = k1*A*K - k11*x3
v2 = k2*x3
v3 = k3*x1*K - k33*x4
v4 = k4*x4
v5 = k5*x2*P - k55*x5
v6 = k6*x5
v7 = k7*x1*P - k77*x6
v8 = k8*x6
x1' = v2 - v3 + v6 - v7
x2' = v4 - v5
x3' = v1 - v2
x4' = v3 - v4
x5' = v5 - v6
x6' = v7 - v8
par ATOT=100, KTOT=100, PTOT=100, k1=0.02, k11=1, k2=0.01, k3=0.0024, k33=1, k4=0.21, k5=0.198, k55=1
par k6=0.01, k7=0.0024, k77=1, k8=0.2
init x1=0, x2=0, x3=0, x4=0, x5=0, x6=0"""

if __name__ == "__main__":
    EX = bk.example("tutorial", "step11_mapk_detached_lhs")
    # model [BIFKIT]
    model = bk.Model.from_text(TXT, name="MAPK dual futile cycle")
    rates = ["k1", "k11", "k2", "k3", "k33", "k4", "k5", "k55", "k6", "k7", "k77", "k8"]
    spec = [("KTOT", (10, 500), "log"), ("PTOT", (10, 500), "log")] + [(r, (1e-3, 10), "log") for r in rates]
    n = 24
    out = bk.lhs_classify(model, "ATOT", (1e-2, 1e4), spec, n_samples=n, seed=11, cycles=False, n_jobs=-1,
                          bif_options=dict(constraints=["A", "K", "P"]), amplitude_var="x2", store_branches=True)
    bk.lhs_to_csv(out, EX.file("data", "step11_mapk_detached_lhs.csv"))
    det = [i for i, s in enumerate(out.samples) if "detached" in s["shape_label"]]
    print(f"\n{len(det)} of {n} parameter sets have a detached branch with a fold in range")
    found = sum(s.get("roots_found", 0) for s in out.samples)
    ok = sum(1 for s in out.samples if s.get("roots_found") == s.get("roots_on_branches") and s.get("exhaustive"))
    print(f"homotopy census: {found} steady states in total, all on traced branches in {ok} of {n} sets")
    for i in det:
        s = out.samples[i]
        lp = [e["lam"] for e in s["events"] if e["type"] == "LP"]
        print(f"  sample {s['index']:2d}: {s['shape_label']:70s} folds at ATOT = {np.round(lp, 4)}")
    if det:
        import matplotlib; matplotlib.use("Agg"); import matplotlib.pyplot as plt
        bk.publication_style()
        sel = det[:6]; ix2 = model.var_names.index("x2")
        fig, axs = plt.subplots(2, 3, figsize=(15, 8))
        for ax, i in zip(axs.flat, sel):
            for b in out.samples[i]["branches"]:
                y = np.asarray(b["x"])[:, ix2]; st = np.asarray(b["stable"]) & np.asarray(b["physical"])
                ph = np.asarray(b["physical"])
                ax.plot(b["lam"], np.where(st, y, np.nan), "-", color=(0, 0.447, 0.741), lw=3, gid="bk:stable"); ax.plot(b["lam"], np.where(~st & ph, y, np.nan), "--", color=(0.85, 0.1, 0.1), lw=2.25, gid="bk:unstable")   # gid: listed in the legend of the figure
            ax.set_xscale("log"); ax.set_yscale("log"); ax.set_xlim(1e-2, 1e4)
            ax.set_xlabel("ATOT"); ax.set_ylabel("x2 (doubly phosphorylated)")
            bk._pub_axes(ax)
        for ax in list(axs.flat)[len(sel):]:
            ax.axis("off")
        fig.tight_layout(); bk.savefig(fig, EX)   # save the figure
