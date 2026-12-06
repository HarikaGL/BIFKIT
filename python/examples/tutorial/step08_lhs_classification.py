"""Tutorial step 8 (Python) - Latin hypercube sampling + codimension-1 classification, in parallel.
Each parameter set gives one diagram in lam, labelled with its codimension-1 bifurcations (LP, HB_super/
HB_sub, BP_pitchfork/BP_transcritical, LPC, PD, NS, SNIPER, HOM) or 'non-singular'. Limit cycles are
continued from every Hopf point and their end classified. Exact answer: a SNIPER lies in the range when
(w/b)^2 < 2. Same model, design (seed 1) and options as matlab/examples/tutorial/step08_lhs_classification.m.
Outputs: figures/tutorial/step08_lhs_classification/ (report, one sample), data/tutorial/step08_lhs_classification/ (CSV)
Model reference: SNIPER family of step 7 (constructed); Latin hypercube sampling: McKay, Beckman and Conover, Technometrics 21:239 (1979)
Authors: Alka Singh, Guturu L. Harika, Krishnamachari Sriram
"""
import os, sys
HERE = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, os.path.join(HERE, "..", "..")); sys.path.insert(0, os.path.join(HERE, "..", "lhs_tutorial"))
import numpy as np
import bifkit as bk

if __name__ == "__main__":
    EX = bk.example("tutorial", "step08_lhs_classification")
    model = bk.Model.from_text("""x' = x*(lam - x^2 - y^2) - y*(w - b*y)
y' = y*(lam - x^2 - y^2) + x*(w - b*y)
par lam=0.5, w=1, b=1
init x=0.1, y=0""", name="SNIPER family")
    spec = [("w", (0.5, 1.5), "lin"), ("b", (0.3, 2.0), "lin")]
    # Latin hypercube study [BIFKIT]
    out = bk.lhs_classify(model, "lam", (-0.5, 2), spec, n_samples=24, seed=1, n_jobs=-1,
                          bif_options=dict(positive=False), cycle_options=dict(max_steps=300), amplitude_var="x")   # 300 steps: every cycle branch reaches its end (80 stopped samples 15 and 18 early)
    bk.lhs_to_csv(out, EX.file("data", "step08_lhs_classification.csv"))
    X = np.asarray(out.X)
    expected = (X[:, 0] / X[:, 1]) ** 2 < 2
    got = np.array([s["label"] == "LP+HB_super+SNIPER" for s in out.samples])
    print(f"labels agree with the exact criterion for {int(np.sum(expected == got))} of {len(got)} samples")
    import matplotlib; matplotlib.use("Agg")
    from lhsreport import report
    report(out, path=EX.file("figures", "step08_lhs_classification_report.png"))
    # one sample in detail: diagram + cycle envelopes (recomputed, as bk_lhs_plot_sample in MATLAB)
    i = next((int(s["index"]) for s, g in zip(out.samples, got) if g), int(out.samples[0]["index"]))   # a SNIPER sample if there is one
    import matplotlib.pyplot as plt
    bk.lhs_plot_sample(model, out, i, "x")
    bk.savefig(plt.gcf(), EX, "sample"); plt.close("all")   # save the figure
