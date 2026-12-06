"""
LHS 4 - a conserved total as the bifurcation parameter, across a design

Companion to tutorial step 4, and the exact counterpart of
matlab/examples/lhs_tutorial/lhs04_conservation_totals.m. Step 4 traces the conserved switch once in k0 and
once in the declared total Tot. Here the three rate constants are sampled and the TOTAL is the
bifurcation parameter in every sample, which is the case that matters in biochemistry: the
conservation law is enforced for each sampled set, and the folds are compared with the exact
condition.

Model:  A' = -k0*A - k1*A*B^2/(1+B^2) + k2*B,  B' = +(same),  with total Tot = A + B.
At steady state A*(k0 + k1*B^2/(1+B^2)) = k2*B, so along the steady-state curve
    Tot(B) = B + k2*B / (k0 + k1*B^2/(1+B^2)),
and the folds are the turning points of this single-valued function of B. That gives, for every
sample, both the exact number of folds inside the traced range and their exact locations.
Model reference: model of tutorial step 4, constructed teaching example (no published source)
Authors: Alka Singh, Guturu L. Harika, Krishnamachari Sriram
"""
import os
import sys

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.join(HERE, "..", ".."))
sys.path.insert(0, HERE)

import numpy as np                      # noqa: E402
import bifkit as bk                     # noqa: E402
EX = bk.example("lhs_tutorial", "lhs04_conservation_totals")
from lhsreport import report, events_of  # noqa: E402

model = bk.Model.from_text("""
A' = -k0*A - k1*A*B^2/(1+B^2) + k2*B
B' =  k0*A + k1*A*B^2/(1+B^2) - k2*B
total Tot = A + B
par k0=0.05, k1=1, k2=1, Tot=3.1
init A=3, B=0.1
""", name="conserved switch")

parameter, prange = "Tot", (0.1, 10.0)
spec = [("k0", (0.01, 0.30), "log"),     # leak: large k0 removes the switch
        ("k1", (0.5, 2.0), "log"),       # autocatalytic rate
        ("k2", (0.5, 2.0), "log")]       # back rate


def exact_folds(k0, k1, k2, prange):
    """Turning points of Tot(B) = B + k2*B/(k0 + k1*B^2/(1+B^2)) inside the traced range."""
    B = np.linspace(1e-5, 40.0, 800001)
    T = B + k2 * B / (k0 + k1 * B ** 2 / (1 + B ** 2))
    d = np.diff(T)
    j = np.nonzero(np.sign(d[:-1]) != np.sign(d[1:]))[0]
    ex = np.sort(T[j + 1])
    return ex[(ex >= prange[0]) & (ex <= prange[1])]


def main():
    # Latin hypercube study [BIFKIT]
    out = bk.lhs_classify(model, parameter, prange, spec, n_samples=36, seed=5,
                          cycles=False, n_jobs=-1,
                          save_file=EX.file("data", "lhs04_conservation_totals.pkl"),
                          csv_file=EX.file("data", "lhs04_conservation_totals.csv"))

    print("\n%8s %8s %8s %6s %6s   %s"
          % ("k0", "k1", "k2", "found", "exact", "fold locations in Tot (found | exact)"))
    agree_n, worst, nchecked = 0, 0.0, 0
    for i, s in enumerate(out.samples):
        k0, k1, k2 = out.X[i]
        ex = exact_folds(k0, k1, k2, prange)
        fd = np.sort([e["lam"] for e in events_of(s, "LP")])
        agree_n += len(fd) == len(ex)
        txt = ""
        if len(fd) == len(ex) and len(ex):
            e = np.max(np.abs(fd - ex) / ex)
            worst = max(worst, e)
            nchecked += 1
            txt = "".join("%.4f " % q for q in fd) + "| " + "".join("%.4f " % q for q in ex)
        print("%8.4f %8.4f %8.4f %6d %6d   %s" % (k0, k1, k2, len(fd), len(ex), txt))

    print("\nnumber of folds agrees with the exact condition for %d of %d samples"
          % (agree_n, len(out.label)))
    if nchecked:
        print("largest relative error of a fold location: %.2e (over %d samples)" % (worst, nchecked))
    print("bistable samples (max_stable >= 2): %d of %d"
          % (sum(s["max_stable"] >= 2 for s in out.samples), len(out.label)))

    report(out, (0, 1), EX.file("figures", "lhs04_conservation_totals_report.png"))


if __name__ == "__main__":
    main()
