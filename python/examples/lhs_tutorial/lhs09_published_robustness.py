"""
LHS 9 - how robust are the four published noncanonical switches?

Companion to tutorial step 9, and the exact counterpart of
matlab/examples/lhs_tutorial/lhs09_published_robustness.m. Step 9 reproduces Barik's four published ppMISA
switches (mushroom, isola, inverted isola, inverted mushroom) at their published parameter
values. Step 10 samples the whole 19-parameter space globally. This script asks the question in
between, which is the one a referee asks: each published set is a single point - how much can it
be perturbed before the switch stops being that switch?

For each published set a Latin hypercube is drawn in a +-25 % box around its 14 continuous
parameters (the five Hill coefficients are integers and are held at their published values), and
every sample is analysed twice:
  bifkit          bk.lhs_classify  - codimension-1 label, shape label, fold count
  inverse method  ppmisa.inverse   - exact for this model: the steady-state set is the zero curve
                                     of f(B;S) in a bounded box, so no branch can be missed, and
                                     the folds are solved by Newton
The fold count of the two must agree sample by sample; the inverse method's switch name
(ppmisa.name) then says how often the published switch survives the perturbation.

Seeding note (this is the point of having an exact reference). lhs_classify runs bifurcation()
with lighter defaults than the standalone call - n_grid = 8 instead of 12 - because a sampling
study pays that cost once per sample. On the inverted-isola set that is too coarse: the switch
there lives on a branch DETACHED from the main one, and with n_grid = 8 the seeding grid steps
over it, so bifkit reports 'non-singular' with 0 folds while the inverse method finds 2. Raising
the grid to n_grid = 16 (below) recovers the detached branch on every sample at about twice the
cost per sample, 1.2 s -> 2.3 s. The lesson generalises: when detached branches are the object of
the study, the seeding grid, not the optimiser, is what has to be paid for.
Model reference: ppMISA network, Das and Barik, iScience 26:106379 (2023)
Authors: Alka Singh, Guturu L. Harika, Krishnamachari Sriram
"""
import os
import pickle
import sys
from collections import Counter

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.join(HERE, "..", ".."))
sys.path.insert(0, os.path.join(HERE, "..", "tutorial"))   # ppmisa.py
sys.path.insert(0, HERE)

import numpy as np                      # noqa: E402
import bifkit as bk                     # noqa: E402
EX = bk.example("lhs_tutorial", "lhs09_published_robustness")
import ppmisa as pm                     # noqa: E402
from lhsreport import events_of         # noqa: E402

SR = (0.01, 1000.0)
FACT = 1.25                              # +-25 % box around each published value
NS = 12                                  # samples per published set (raise for a real study)
HILL = {"nas", "nbs", "nab", "nba", "nbb"}


def main():
    P = pm.setup()
    all_out = []

    for k, (pname, v0, plabel) in enumerate(P.published):
        ref = pm.inverse(v0, Srange=SR)
        print("\n================ %s (published name %s, inverse method: %s) ================"
              % (pname, plabel, ref.name))

        spec, fixed = [], {}
        for q, nm in enumerate(P.names):
            if nm in HILL:
                fixed[nm] = v0[q]
            else:
                spec.append((nm, (v0[q] / FACT, v0[q] * FACT), "log"))

        # Latin hypercube study [BIFKIT]
        out = bk.lhs_classify(P.model, "S", SR, spec, n_samples=NS, seed=100 + k + 1,
                              fixed=fixed, cycles=False, n_jobs=-1,
                              bif_options=dict(n_grid=16),   # detached branches: see the header

                              save_file=EX.file("data", "lhs09_published_robustness_set%d.pkl" % (k + 1)),
                              csv_file=EX.file("data", "lhs09_published_robustness_set%d.csv" % (k + 1)))

        inv_names, nfold_inv, nfold_bk = [], np.zeros(NS, int), np.zeros(NS, int)
        for i in range(NS):
            v = list(v0)
            for q, nm in enumerate(out.names):
                v[P.names.index(nm)] = out.X[i, q]
            r = pm.inverse(v, Srange=SR)
            inv_names.append(r.name)
            nfold_inv[i] = len(r.SN)
            nfold_bk[i] = len(events_of(out.samples[i], "LP"))

        agree = nfold_bk == nfold_inv
        survive = np.array([n == ref.name for n in inv_names])

        print("\n%4s %28s %10s %10s %8s %28s"
              % ("#", "bifkit label", "folds bk", "folds inv", "agree", "inverse-method name"))
        for i in range(NS):
            print("%4d %28s %10d %10d %8d %28s"
                  % (i + 1, out.label[i], nfold_bk[i], nfold_inv[i], agree[i], inv_names[i]))

        print("\nfold count agrees with the exact inverse method : %d of %d" % (agree.sum(), NS))
        print('still named "%s" after a +-%.0f%% perturbation   : %d of %d (%.0f%%)'
              % (ref.name, 100 * (FACT - 1), survive.sum(), NS, 100.0 * survive.mean()))
        print("names found in the box:")
        for nm, n in sorted(Counter(inv_names).items(), key=lambda kv: -kv[1]):
            print("   %-30s %4d" % (nm, n))

        all_out.append(dict(name=pname, ref=ref.name, labels=list(out.label),
                            inv_names=inv_names, agree=agree, survive=survive))

    print("\n================ summary: robustness of the published switches ================")
    print("%-20s %12s %16s %16s" % ("published set", "samples", "bk = exact", "name survives"))
    for a in all_out:
        print("%-20s %12d %16s %16s"
              % (a["name"], len(a["agree"]),
                 "%d (%.0f%%)" % (a["agree"].sum(), 100 * a["agree"].mean()),
                 "%d (%.0f%%)" % (a["survive"].sum(), 100 * a["survive"].mean())))

    with open(EX.file("data", "lhs09_published_robustness_all.pkl"), "wb") as fh:
        pickle.dump(dict(all_out=all_out, FACT=FACT, NS=NS), fh)
    print("\nsaved lhs09_all.pkl")


if __name__ == "__main__":
    main()
