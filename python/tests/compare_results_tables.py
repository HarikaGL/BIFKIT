"""Compares the results tables of Python and MATLAB (results_table.py, results_table.m).
Run:  python tests/compare_results_tables.py            (the two files written by results_table.py and results_table.m)
      python tests/compare_results_tables.py A.csv B.csv  (two other files)
Labels, shape labels and event types must be equal; event values must agree to rel. tol. 1e-4 (plus 1e-8, for values at 0).
Authors: Alka Singh, Guturu L. Harika, Krishnamachari Sriram
"""
import csv
import os
import sys


def load(path):
    with open(path, newline="", encoding="utf-8") as f:
        return {r["example"]: r for r in csv.DictReader(f)}


def events(s):
    out = []
    for item in filter(None, (x.strip() for x in s.split(";"))):
        t, v = item.split("@")
        out.append((t, float(v)))
    return out


HERE = os.path.dirname(os.path.abspath(__file__))
if len(sys.argv) < 3:                               # default: python/data/... against matlab/data/...
    tail = os.path.join("data", "tests", "results_table", "results_table.csv")
    sys.argv[1:] = [os.path.join(HERE, "..", tail), os.path.join(HERE, "..", "..", "matlab", tail)]
A, B = load(sys.argv[1]), load(sys.argv[2])
n_same = 0
for ex in A:
    if ex not in B:
        print(f"{ex:16s} MISSING in {sys.argv[2]}")
        continue
    a, b = A[ex], B[ex]
    diff = []
    for col in ("branches", "label", "shape_label"):
        if a[col].strip() != b[col].strip():
            diff.append(f"{col}: {a[col]} | {b[col]}")
    ea, eb = events(a["events"]), events(b["events"])
    if [t for t, _ in ea] != [t for t, _ in eb] or any(abs(x - y) > 1e-4 * max(abs(x), abs(y)) + 1e-8
                                                      for (_, x), (_, y) in zip(ea, eb)):
        diff.append(f"events: {a['events']} | {b['events']}")
    print(f"{ex:16s} {'SAME' if not diff else 'DIFFERENT: ' + '  /  '.join(diff)}")
    n_same += not diff
print(f"\n{n_same} of {len(A)} examples the same")
