"""Results table for the comparison of Python and MATLAB: the same 19 examples are run in both
languages (MATLAB: matlab/tests/results_table.m) and each prints and saves the same table.
Run:      python tests/results_table.py          (writes python/data/tests/results_table/results_table.csv)
Compare:  python tests/compare_results_tables.py   (that file against matlab/data/tests/results_table/results_table.csv)
Columns: example, number of branches, classification label (bifkit.classify), counted events
(type@parameter value, sorted by value) and shape label (Result.shapes).
Authors: Alka Singh, Guturu L. Harika, Krishnamachari Sriram
"""
import csv
import os
import sys

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.join(HERE, ".."))
sys.path.insert(0, os.path.join(HERE, "..", "examples", "detached"))
import bifkit as bk                                   # noqa: E402
from detached_examples import CASES as DETACHED                # noqa: E402  (D01-D16, same text as MATLAB)

# tutorial examples B1, B2 and C1 (same model text as examples/tutorial/step01, step02 and step03)
CASES = [
    dict(id="B1_switch", text="x' = a0 + s - d1*x + b1*y^4/(1 + y^4)\ny' = x - y\npar a0=0.05, d1=1, b1=1.5, s=0.2\ninit x=0.1, y=0.1",
         par="s", rng=(0, 1), var="x", positive=True, opts={}),
    dict(id="B2_pitchfork", text="x' = mu*x - x^3\ny' = -y + x^2\npar mu=0.5\ninit x=0, y=0",
         par="mu", rng=(-1, 1), var="y", positive=False, opts={}),
    dict(id="C1_brusselator", text="x' = a - (b+1)*x + x^2*y\ny' = b*x - x^2*y\npar a=1, b=1\ninit x=1, y=1",
         par="b", rng=(0.5, 3.5), var="y", positive=True, opts={}),
] + [dict(id=e["id"], text=e["text"], par=e["par"], rng=e["rng"], var=e["var"], positive=e["positive"],
          opts=e.get("opts", {})) for e in DETACHED]

EX = bk.example("tests", "results_table")
rows = []
for c in CASES:
    model = bk.Model.from_text(c["text"], name=c["id"])
    res = bk.bifurcation(model, c["par"], c["rng"], positive=c["positive"], **c["opts"])
    cl = bk.classify(res, shape_var=c["var"])
    ev = sorted((e["lam"], e["type"]) for e in cl["events"])
    rows.append([c["id"], len(res.branches), cl["label"], "; ".join(f"{t}@{v:.6g}" for v, t in ev), cl["shape_label"]])
    print(f"{rows[-1][0]:16s} branches {rows[-1][1]:2d} | {rows[-1][2]:24s} | {rows[-1][3]}")
    print(f"{'':16s} shape: {rows[-1][4]}")

out = EX.file("data", "results_table.csv")
with open(out, "w", newline="", encoding="utf-8") as f:
    w = csv.writer(f)
    w.writerow(["example", "branches", "label", "events", "shape_label"])
    w.writerows(rows)
print(f"\nsaved {out}")
