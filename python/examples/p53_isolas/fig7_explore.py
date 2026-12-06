"""Census of the equilibria used to choose the points of fig7_phase_portraits.py (prints only).
The same as fig7_explore.m of the MATLAB version.
Authors: Alka Singh, Guturu L. Harika, Krishnamachari Sriram
"""
import numpy as np
from p53_common import bk, p53_model2, eqclass, physical_events

EX = bk.example("p53_isolas", "p53_study", log="fig7_explore")
m = p53_model2()
for a2 in (1.0, 2.0, 3.0, 3.5, 8.0):
    # bifurcation diagram [BIFKIT]
    r = bk.bifurcation(m, "a0", (1e-3, 0.5), parameters=dict(a2=a2), simulate_seeds=False)
    ev = physical_events(r, ("LP", "HB"))
    print("a2=%g events: " % a2 + "".join("%s %.5g; " % (e.kind, e.lam) for e in ev))
    edges = [1e-3] + sorted(e.lam for e in ev) + [0.5]
    for i in range(len(edges) - 1):
        a0 = np.sqrt(edges[i] * edges[i + 1]); s = ""
        for b in r.branches:
            if not np.all(b.physical):
                continue
            for j in range(len(b.lam) - 1):
                if (b.lam[j] - a0) * (b.lam[j + 1] - a0) <= 0:
                    # Jacobian matrix of the model at a state and a parameter value
                    x = b.x[j]; ee = np.linalg.eigvals(r.num.J(x, a0))
                    s += " [%.3g,%.3g]%s" % (x[0], x[1], eqclass(ee))
        print("   a0=%.4g:%s" % (a0, s))
