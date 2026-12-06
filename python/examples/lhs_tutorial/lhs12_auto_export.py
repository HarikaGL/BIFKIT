"""
LHS 12 - from a Latin hypercube to AUTO-07P: export the interesting samples only

Companion to tutorial step 12, and the exact counterpart of
matlab/examples/lhs_tutorial/lhs12_auto_export.m. Step 12 exports ONE hand-picked diagram (Barik's isola) for
continuation in AUTO-07P. In a parameter study the picking should not be by hand: sample, let
bifkit classify, and export only the samples whose structure is worth continuing elsewhere.

This script samples four ppMISA parameters, classifies every sample, selects the samples that
have a detached branch (an isola in this model) or three or more folds, and writes an AUTO-07P
deck for each selected sample - Fortran right-hand side, constants under the model's own names,
one starting point per branch, and a Python driver. Nothing here needs AUTO to be installed; the
decks are written either way, and the driver is run only if AUTO_DIR is set.
Authors: Alka Singh, Guturu L. Harika, Krishnamachari Sriram
"""
import os
import subprocess
import sys

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.join(HERE, "..", ".."))
sys.path.insert(0, os.path.join(HERE, "..", "tutorial"))   # ppmisa.py
sys.path.insert(0, HERE)

import bifkit as bk                     # noqa: E402
EX = bk.example("lhs_tutorial", "lhs12_auto_export")
import ppmisa as pm                     # noqa: E402
from lhsreport import events_of         # noqa: E402

SR = (0.1, 2000.0)


def main():
    P = pm.setup()
    v0 = P.published[1][1]                       # centre the design on Barik's isola
    base = P.struct(v0)

    spec = [("gab", (v0[2] / 2, v0[2] * 2), "log"),
            ("gbb", (v0[6] / 2, v0[6] * 2), "log"),
            ("Jab", (v0[9] / 2, v0[9] * 2), "log"),
            ("Jbb", (v0[11] / 2, v0[11] * 2), "log")]

    # Latin hypercube study [BIFKIT]
    out = bk.lhs_classify(P.model, "S", SR, spec, n_samples=10, seed=21,
                          fixed=base, cycles=False, n_jobs=-1,
                          save_file=EX.file("data", "lhs12_auto_export.pkl"),
                          csv_file=EX.file("data", "lhs12_auto_export.csv"))

    nLP = [len(events_of(s, "LP")) for s in out.samples]
    nIso = [s["n_isolas"] for s in out.samples]
    pick = [i for i in range(len(out.label)) if nIso[i] > 0 or nLP[i] >= 3]

    print("\n%4s %26s %8s %8s %10s %s"
          % ("#", "label", "folds", "isolas", "export?", "shape"))
    for i in range(len(out.label)):
        print("%4d %26s %8d %8d %10s %s"
              % (i + 1, out.label[i], nLP[i], nIso[i], "yes" if i in pick else "",
                 out.samples[i]["shape_label"]))
    print("\n%d of %d samples selected for AUTO export (detached branch, or 3+ folds)"
          % (len(pick), len(out.label)))

    for i in pick:
        p = dict(base)
        for q, nm in enumerate(out.names):
            p[nm] = out.X[i, q]
        # bifurcation diagram [BIFKIT]
        res = bk.bifurcation(P.model, "S", SR, parameters=p)
        run_dir = EX.file("data", "auto_sample%02d" % (i + 1))
        bk.to_auto(P.model, "ppm%02d" % (i + 1), res, parameter="S", second="gab",
                   directory=run_dir, parameters=p)
        lp = [e for e in res.events if e.kind == "LP"]
        print("sample %2d -> %s   (%d branches, %d folds, %d closed)"
              % (i + 1, os.path.basename(run_dir), len(res.branches), len(lp),
                 sum(1 for b in res.branches if b.closed)))
        if os.environ.get("AUTO_DIR"):
            pr = subprocess.run([sys.executable, "ppm%02d_auto.py" % (i + 1)], cwd=run_dir,
                                capture_output=True, text=True)
            keep = [ln for ln in pr.stdout.splitlines()
                    if ln.startswith(("LP", "HB", "Saving"))]
            if keep:
                print("   AUTO: %s" % " | ".join(keep))

    if not os.environ.get("AUTO_DIR"):
        print("\nAUTO_DIR is not set: the decks are written but not run. To continue them, build")
        print("AUTO-07P, set AUTO_DIR and PYTHONPATH=$AUTO_DIR/python, then run the driver in each")
        print("directory above.")


if __name__ == "__main__":
    main()
