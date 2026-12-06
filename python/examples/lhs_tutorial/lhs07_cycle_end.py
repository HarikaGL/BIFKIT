"""
LHS 7 - how a branch of limit cycles ends, across a design

Companion to tutorial step 7, and the exact counterpart of matlab/examples/lhs_tutorial/lhs07_cycle_end.m.
Step 7 shows two single cases: a cycle that dies at a saddle-node ON the cycle (SNIPER) and a
cycle that grows into a homoclinic loop. Here the HOMOCLINIC family is sampled, and the sampling
is arranged so that the Hopf point itself has a closed-form location - so each sample checks both
the Hopf detector and the cycle-end classifier.

Model:  x' = y,  y' = mu*y + x - x^2 + c*x*y.
The fixed points are (0,0) (a saddle) and (1,0). At (1,0) the Jacobian is [0 1; -1, mu + c], so
det = 1 and trace = mu + c:
    Hopf at mu = -c,  omega = 1,  period = 2*pi,
for every sampled c. The cycle born there grows as mu increases until it collides with the saddle
at the origin: the branch ends in a homoclinic (saddle-loop) connection, not a SNIPER. bifkit
distinguishes the two from the way the period diverges (-log law versus a -1/2 power law), so the
expected cycle-end label is the same for every sample while the Hopf location moves.
Model reference: homoclinic example of Strogatz, Nonlinear Dynamics and Chaos, 2nd ed. (2015), Sec. 8.4
Authors: Alka Singh, Guturu L. Harika, Krishnamachari Sriram
"""
import os
import sys
from collections import Counter

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.join(HERE, "..", ".."))
sys.path.insert(0, HERE)

import numpy as np                      # noqa: E402
import bifkit as bk                     # noqa: E402
EX = bk.example("lhs_tutorial", "lhs07_cycle_end")
from lhsreport import report, events_of  # noqa: E402

model = bk.Model.from_text("""
x' = y
y' = mu*y + x - x^2 + c*x*y
par mu=-1.5, c=1
init x=1, y=0
""", name="homoclinic family")

parameter, prange = "mu", (-2.5, 0.2)
spec = [("c", (0.6, 2.0), "lin")]       # Hopf at mu = -c, inside prange throughout


def main():
    # Latin hypercube study [BIFKIT]
    out = bk.lhs_classify(model, parameter, prange, spec, n_samples=20, seed=13,
                          bif_options=dict(positive=False), cycles=True, amplitude_var="x",
                          cycle_options=dict(max_steps=400, t_max_factor=30), n_jobs=-1,
                          save_file=EX.file("data", "lhs07_cycle_end.pkl"),
                          csv_file=EX.file("data", "lhs07_cycle_end.csv"))

    print("\n%7s %14s %14s %11s %11s %11s  %s"
          % ("c", "mu_HB found", "mu_HB exact", "err", "T found", "T exact", "cycle end"))
    e_lam, e_per, nhb, ends = [], [], 0, []
    for i, s in enumerate(out.samples):
        c = out.X[i, 0]
        muex, Tex = -c, 2 * np.pi
        endtxt = "-"
        if s["amplitude"]:
            et = s["amplitude"][0].get("end_type") or s["amplitude"][0].get("end") or "-"
            endtxt = et
            ends.append(et)
        hbs = events_of(s, "HB")
        if not hbs:
            print("%7.4f %14s %14.6f %11s %11s %11.4f  %s" % (c, "-", muex, "-", "-", Tex, endtxt))
            continue
        h = hbs[0]
        nhb += 1
        e_lam.append(abs(h["lam"] - muex))
        e_per.append(abs(h["period"] - Tex))
        print("%7.4f %14.6f %14.6f %11.2e %11.4f %11.4f  %s"
              % (c, h["lam"], muex, abs(h["lam"] - muex), h["period"], Tex, endtxt))

    print("\n%d of %d samples have a Hopf point in range" % (nhb, len(out.label)))
    if nhb:
        print("Hopf location error: max %.2e, median %.2e   (exact mu = -c)"
              % (max(e_lam), np.median(e_lam)))
        print("Hopf period error  : max %.2e, median %.2e   (exact T = 2*pi)"
              % (max(e_per), np.median(e_per)))

    if ends:
        print("\ncycle-end labels over %d continued branches:" % len(ends))
        for k, n in sorted(Counter(ends).items()):
            print("   %-28s %4d" % (k, n))
        nhom = sum(1 for e in ends if "hom" in e.lower() or "saddle" in e.lower())
        print("classified as homoclinic / saddle-loop: %d of %d (expected: all)" % (nhom, len(ends)))

    report(out, (0, 0), EX.file("figures", "lhs07_cycle_end_report.png"))


if __name__ == "__main__":
    main()
