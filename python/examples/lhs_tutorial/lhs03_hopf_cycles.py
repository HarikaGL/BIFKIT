"""
LHS 3 - Hopf points across a design: location, criticality and amplitude

Companion to tutorial step 3, and the exact counterpart of matlab/examples/lhs_tutorial/lhs03_hopf_cycles.m.
Step 3 locates the Hopf point of the Brusselator once and checks it against b = 1 + a^2. Here a
is sampled, so every sample has its Hopf point in a different place, and the LOCATION and the
PERIOD are checked against the exact formulae on every sample. This is the strongest validation
in the tutorial, because the exact answer is a closed form.

Brusselator: x' = a - (b+1)*x + x^2*y,  y' = b*x - x^2*y. The steady state is (a, b/a) and its
Jacobian has trace b - 1 - a^2 and determinant a^2, so
    Hopf at  b = 1 + a^2,   omega = a,   period = 2*pi/a,
and the Hopf is supercritical throughout this range. A sample's Hopf point is inside the traced
range only when 1 + a^2 lies in prange, which gives the exact expected label as well.
Model reference: Brusselator, Prigogine and Lefever, J. Chem. Phys. 48:1695 (1968)
Authors: Alka Singh, Guturu L. Harika, Krishnamachari Sriram
"""
import os
import sys

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.join(HERE, "..", ".."))
sys.path.insert(0, HERE)

import numpy as np                      # noqa: E402
import bifkit as bk                     # noqa: E402
EX = bk.example("lhs_tutorial", "lhs03_hopf_cycles")
from lhsreport import report, events_of  # noqa: E402

model = bk.Model.from_text("""
x' = a - (b+1)*x + x^2*y
y' = b*x - x^2*y
par a=1, b=1
init x=1, y=1
""", name="Brusselator")

parameter, prange = "b", (0.5, 3.5)
spec = [("a", (0.4, 1.6), "lin")]       # Hopf at b = 1 + a^2: inside prange for a < sqrt(2.5)


def main():
    # Latin hypercube study [BIFKIT]
    out = bk.lhs_classify(model, parameter, prange, spec, n_samples=24, seed=2,
                          cycles=True, amplitude_var="x", n_jobs=-1,
                          cycle_options=dict(max_steps=60),
                          save_file=EX.file("data", "lhs03_hopf_cycles.pkl"),
                          csv_file=EX.file("data", "lhs03_hopf_cycles.csv"))

    print("\n%7s %14s %14s %11s %11s %11s %9s"
          % ("a", "b_HB found", "b_HB exact", "err", "T found", "T exact", "l1 sign"))
    e_lam, e_per, nsuper, nhb, pred_ok = [], [], 0, 0, 0
    for i, s in enumerate(out.samples):
        a = out.X[i, 0]
        bex, Tex = 1 + a ** 2, 2 * np.pi / a
        inrange = prange[0] <= bex <= prange[1]
        hbs = events_of(s, "HB")
        pred_ok += int(inrange == bool(hbs))
        if not hbs:
            print("%7.4f %14s %14.6f %11s %11s %11.4f %9s" % (a, "-", bex, "-", "-", Tex, "-"))
            continue
        h = hbs[0]
        nhb += 1
        e_lam.append(abs(h["lam"] - bex))
        e_per.append(abs(h["period"] - Tex))
        nsuper += h["type"] == "HB_super"
        print("%7.4f %14.6f %14.6f %11.2e %11.4f %11.4f %9s"
              % (a, h["lam"], bex, abs(h["lam"] - bex), h["period"], Tex,
                 {"HB_super": "super", "HB_sub": "subcr"}.get(h["type"], "undet")))

    print("\n%d of %d samples have a Hopf point in range; "
          '"in range" predicted correctly %d of %d' % (nhb, len(out.label), pred_ok, len(out.label)))
    if nhb:
        print("Hopf location error : max %.2e, median %.2e   (exact b = 1 + a^2)"
              % (max(e_lam), np.median(e_lam)))
        print("Hopf period error   : max %.2e, median %.2e   (exact T = 2*pi/a)"
              % (max(e_per), np.median(e_per)))
        print("supercritical       : %d of %d (exact: all)" % (nsuper, nhb))

    namp = sum(len(s["amplitude"]) for s in out.samples)
    print("limit-cycle branches continued: %d" % namp)

    report(out, (0, 0), EX.file("figures", "lhs03_hopf_cycles_report.png"))


if __name__ == "__main__":
    main()
