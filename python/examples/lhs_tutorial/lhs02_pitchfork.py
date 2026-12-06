"""
LHS 2 - pitchfork criticality across a design: supercritical or subcritical?

Companion to tutorial step 2, and the exact counterpart of matlab/examples/lhs_tutorial/lhs02_pitchfork.m.
Step 2 finds the branch point of x' = mu*x - x^3, y' = -y + x^2 and reports its type once. Here
the cubic coefficient is sampled with BOTH signs, so each sample has a pitchfork of a different
criticality, and the classification is checked against the exact answer on every one of them.

Model: x' = mu*x - c*x^3, y' = -y + x^2. The non-trivial branches are x = +-sqrt(mu/c), so
    c > 0  ->  the pair exists for mu > 0, where x = 0 is unstable  -> supercritical
    c < 0  ->  the pair exists for mu < 0, where x = 0 is stable    -> subcritical
The branch point sits at mu = 0 for every c, which is a second, independent check: the located
BP must not drift with c.
Model reference: pitchfork normal form, Strogatz, Nonlinear Dynamics and Chaos, 2nd ed. (2015), Sec. 3.4
Authors: Alka Singh, Guturu L. Harika, Krishnamachari Sriram
"""
import os
import sys

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.join(HERE, "..", ".."))
sys.path.insert(0, HERE)

import numpy as np                      # noqa: E402
import bifkit as bk                     # noqa: E402
EX = bk.example("lhs_tutorial", "lhs02_pitchfork")
from lhsreport import report, events_of  # noqa: E402

model = bk.Model.from_text("""
x' = mu*x - c*x^3
y' = -y + x^2
par mu=0.5, c=1
init x=0, y=0
""", name="pitchfork")

parameter, prange = "mu", (-1.0, 1.0)
spec = [("c", (-2.0, 2.0), "lin")]       # the sign of c decides the criticality


def main():
    # Latin hypercube study [BIFKIT]
    out = bk.lhs_classify(model, parameter, prange, spec, n_samples=30, seed=3,
                          bif_options=dict(positive=False), cycles=False, n_jobs=-1,
                          save_file=EX.file("data", "lhs02_pitchfork.pkl"),
                          csv_file=EX.file("data", "lhs02_pitchfork.csv"))

    print("\n%8s %18s %12s %16s %16s" % ("c", "label", "mu at BP", "bifkit", "exact"))
    nbp = ok_loc = ok_type = degenerate = 0
    for i, s in enumerate(out.samples):
        c = out.X[i, 0]
        bps = events_of(s, "BP")
        if not bps:
            print("%8.4f %18s %12s %16s %16s" % (c, out.label[i], "-", "-", "-"))
            continue
        nbp += 1
        lam = bps[0]["lam"]
        exact = "supercritical" if c > 0 else "subcritical"
        detail = bps[0].get("detail", "") or ""
        if "supercritical" in detail:
            got = "supercritical"
        elif "subcritical" in detail:
            got = "subcritical"
        else:
            got = "undetermined"
        if abs(c) < 0.1:                             # the cubic term nearly vanishes
            degenerate += 1
        ok_loc += abs(lam) < 1e-4
        ok_type += got == exact
        print("%8.4f %18s %12.2e %16s %16s" % (c, out.label[i], lam, got, exact))

    print("\n%d of %d samples have a branch point" % (nbp, len(out.label)))
    print("branch point within 1e-4 of mu = 0 : %d of %d" % (ok_loc, nbp))
    msg = "criticality agrees with sign(c)    : %d of %d" % (ok_type, nbp)
    if degenerate:
        msg += "   (%d samples have |c| < 0.1, where the cubic term nearly vanishes)" % degenerate
    print(msg)

    report(out, (0, 0), EX.file("figures", "lhs02_pitchfork_report.png"))


if __name__ == "__main__":
    main()
