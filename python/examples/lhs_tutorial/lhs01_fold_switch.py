"""
LHS 1 - folds across a design: when does the switch exist at all?

Companion to tutorial step 1, and the exact counterpart of matlab/examples/lhs_tutorial/lhs01_fold_switch.m.
Step 1 computes ONE diagram of
    x' = a0 + s - d1*x + b1*y^4/(1+y^4),   y' = x - y
and checks its two folds against the exact condition. Here the same model is sampled over a Latin
hypercube in (a0, b1) and every sample is classified, so the question becomes structural: for which
part of the parameter space does a bistable switch exist?

Exact criterion. With d1 = 1 the steady states satisfy s = y - a0 - b1*y^4/(1+y^4), so folds are
the roots of ds/dy = 0, i.e. g(y) := 4*y^3/(1+y^4)^2 = 1/b1. Since g has a single maximum
g* = max_y g(y), a fold pair EXISTS iff b1 > 1/g* (a cusp at b1 = 1/g*). Whether bifkit REPORTS a
fold is a second question: the fold's s value must also lie inside the traced range. b1 alone
decides existence; a0 shifts both folds along s and so decides how many of them the window sees.

Two different questions, and they must be asked of the right quantity:
  * bifkit's class label is 'LP' when AT LEAST ONE fold lies in the traced range, so the exact
    counterpart of the label is nin >= 1;
  * a usable bistable switch needs BOTH folds in the window, i.e. nin == 2. That is a property of
    the window as much as of the model, and it is counted separately below.
Comparing the label against nin >= 2 is the easy mistake: it marks every sample whose lower fold
has slid below the left end of the range as a disagreement when bifkit is right.
Model reference: model of tutorial step 1, constructed teaching example (no published source)
Authors: Alka Singh, Guturu L. Harika, Krishnamachari Sriram
"""
import os, sys
HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.join(HERE, "..", ".."))
sys.path.insert(0, HERE)
import numpy as np
import matplotlib
matplotlib.use("Agg")
import bifkit as bk
EX = bk.example("lhs_tutorial", "lhs01_fold_switch")
from lhsreport import report

model = bk.Model.from_text("""
x' = a0 + s - d1*x + b1*y^4/(1 + y^4)
y' = x - y
par a0=0.05, d1=1, b1=1.5, s=0.2
init x=0.1, y=0.1
""", name="positive-feedback switch")

parameter, prange = "s", (-0.5, 2.5)
spec = [("b1", (0.8, 4.0), "log"),      # feedback strength: creates the folds
        ("a0", (0.0, 0.3), "lin")]      # basal input: shifts them along s, cannot create them


def main():
    # Latin hypercube study [BIFKIT]
    out = bk.lhs_classify(model, parameter, prange, spec, n_samples=40, seed=1,
                          cycles=False, n_jobs=-1,
                          save_file=EX.file("data", "lhs01_fold_switch.pkl"),
                          csv_file=EX.file("data", "lhs01_fold_switch.csv"))

    # ---- exact prediction for every sample -----------------------------------------------------
    yy = np.linspace(1e-6, 20, 400001)
    g = 4 * yy ** 3 / (1 + yy ** 4) ** 2
    gstar = g.max()
    print("\ncusp of the exact criterion: b1* = 1/max(g) = %.6f" % (1 / gstar))

    pred, n_in, pair_exists = [], [], []
    for b1, a0 in out.X:
        sy = yy - a0 - b1 * yy ** 4 / (1 + yy ** 4)
        d = np.diff(sy)
        j = np.nonzero(np.sign(d[:-1]) != np.sign(d[1:]))[0]
        sf = sy[j + 1]
        nin = int(np.sum((sf >= prange[0]) & (sf <= prange[1])))
        n_in.append(nin)
        pair_exists.append(b1 > 1 / gstar)
        pred.append("LP" if nin >= 1 else "non-singular")      # the label means >= 1 fold in range

    agree = [p == l for p, l in zip(pred, out.label)]
    print("label agrees with the exact criterion for %d of %d samples" % (sum(agree), len(agree)))
    for i, ok in enumerate(agree):
        if not ok:
            print('  mismatch: b1 = %.4f, a0 = %.4f -> bifkit "%s", exact "%s" (%d folds in range)'
                  % (out.X[i, 0], out.X[i, 1], out.label[i], pred[i], n_in[i]))

    # ---- existence of the fold pair is decided by b1 alone -------------------------------------
    n_in = np.array(n_in)
    pair_exists = np.array(pair_exists)
    print("\nfold pair exists (b1 > b1* = %.6f)        : %d of %d samples"
          % (1 / gstar, pair_exists.sum(), len(out.label)))
    print("both folds inside the traced range (nin = 2): %d  -> a usable bistable window"
          % int((n_in == 2).sum()))
    print("only one fold inside (nin = 1)              : %d  -> the window runs off the range end"
          % int((n_in == 1).sum()))
    print("no fold inside (nin = 0)                    : %d" % int((n_in == 0).sum()))
    print("every sample with a fold in range is labelled LP: %s"
          % bool(np.all([(l == "LP") == (k >= 1) for l, k in zip(out.label, n_in)])))

    # ---- whether a fold EXISTS depends on b1 only ----------------------------------------------
    isLP = np.array([l == "LP" for l in out.label])
    if isLP.any() and (~isLP).any():
        print("labelled LP   : b1 in [%.4f, %.4f], a0 in [%.4f, %.4f]"
              % (out.X[isLP, 0].min(), out.X[isLP, 0].max(), out.X[isLP, 1].min(), out.X[isLP, 1].max()))
        print("non-singular : b1 in [%.4f, %.4f], a0 in [%.4f, %.4f]"
              % (out.X[~isLP, 0].min(), out.X[~isLP, 0].max(), out.X[~isLP, 1].min(), out.X[~isLP, 1].max()))
        lo, hi = out.X[~isLP, 0].max(), out.X[isLP, 0].min()
        print("separating b1 (max non-singular .. min LP): %.4f .. %.4f, contains b1* = %.4f: %s"
              % (lo, hi, 1 / gstar, lo <= 1 / gstar <= hi))

    report(out, (0, 1), EX.file("figures", "lhs01_fold_switch_report.png"))


if __name__ == "__main__":
    main()
