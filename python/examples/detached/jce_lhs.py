"""Latin-hypercube study of the three examples of Sriram (2026, J. Chem. Educ.), in their published
form and in the modified form that gives a detached branch (Tutorials, Part G1; examples D11-D13).

Each model is written with the rate constants that the article scales to 1 (threshold K, degradation
d, Hill exponent n), so that a Latin hypercube can vary them; with K = d = 1 (and n = 2 or 4) the
published equations are recovered. For every sample bifkit computes the one-parameter diagram in
alpha and classifies it: codimension-1 label (LP, BP_transcritical, BP_pitchfork, ...) and shape
label (detached branch, branch through a branch point, ...). The published forms give transcritical
and pitchfork points (branches connected at a branch point); the modified forms give detached
branches (beta != 1, h < 0). Results: python/data/detached/jce_lhs/jce_lhs_results.csv (and one
jce_lhs_<k>.json per study) and python/figures/detached/jce_lhs/jce_lhs_summary.png.

Usage: python jce_lhs.py [n_samples [study numbers 0-4]]   (default 30 samples as the MATLAB version, all five studies)
Authors: Alka Singh, Guturu L. Harika, Krishnamachari Sriram
"""
import os, sys, collections
HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.environ.get("BIFKIT_PY", os.path.join(HERE, "..", "..")))
import numpy as np
import bifkit as bk
EX = bk.example("detached", "jce_lhs", console=False)

HILL = """p' = alpha*p^n/(K^n + p^n) - d*p
par alpha=1, n=2, K=1, d=1
init p=2"""
TOGGLE = """p1' = alpha/(1 + (p2/K)^n) - d*p1
p2' = beta*alpha/(1 + (p1/K)^n) - d*p2
par alpha=1, beta=1, n=4, K=1, d=1
init p1=0.5, p2=0.5"""
TRANSC = """p' = alpha*p/(K + p) - d*p + h
par alpha=1, K=1, d=1, h=0
init p=0.5"""

# (name, model, alpha range, sampled parameters, fixed values, positive)
STUDIES = [
    ("D11 Hill autocatalysis, published form", HILL, (0.01, 6),
     [("n", (2, 4), "int"), ("K", (0.5, 2), "lin"), ("d", (0.5, 2), "lin")], {}, True),
    ("D12 mutual inhibition, published form (beta = 1)", TOGGLE, (0.01, 4),
     [("n", (2, 6), "lin"), ("K", (0.5, 2), "lin"), ("d", (0.5, 2), "lin")], {"beta": 1.0}, True),
    ("D12 mutual inhibition, modified (beta sampled)", TOGGLE, (0.01, 4),
     [("n", (2, 6), "lin"), ("K", (0.5, 2), "lin"), ("d", (0.5, 2), "lin"), ("beta", (1.02, 1.3), "lin")], {}, True),
    ("D13 transcritical, published form (h = 0)", TRANSC, (0.01, 4),
     [("K", (0.5, 2), "lin"), ("d", (0.5, 2), "lin")], {"h": 0.0}, False),
    ("D13 transcritical, modified (h sampled < 0)", TRANSC, (0.01, 4),
     [("K", (0.5, 2), "lin"), ("d", (0.5, 2), "lin"), ("h", (-0.1, -0.005), "lin")], {}, False),
]


def kind_of(shape):
    """Group a shape label: detached / connected at a branch point / other."""
    if "detached:" in shape or "isola" in shape:          # a detached branch with a fold (not an unstable piece)
        return "detached branch"
    if "through a branch point" in shape or "branch point" in shape or "pitchfork pair" in shape:
        return "connected at a branch point"
    return "no fold, no branch point"


def main(n, which=None):
    import json
    rows, summary = [], []
    for k, (name, txt, rng, spec, fixed, positive) in enumerate(STUDIES):
        if which is not None and k not in which:
            continue
        # model [BIFKIT]
        m = bk.Model.from_text(txt, name=name.split()[0])
        out = bk.lhs_classify(m, "alpha", rng, spec, n_samples=n, seed=1, fixed=fixed, cycles=False,
                              bif_options=dict(positive=positive), verbose=False, n_jobs=-1)
        labels = collections.Counter(s["label"] for s in out.samples)
        kinds = collections.Counter(kind_of(s["shape_label"]) for s in out.samples)
        print(f"\n{name}: {n} samples")
        print("   codimension-1 labels :", dict(labels))
        print("   shape of the diagram :", dict(kinds))
        summary.append((name, labels, kinds))
        for i, s in enumerate(out.samples):
            rows.append([name, i + 1] + [f"{out.X[i][j]:.6g}" for j in range(len(spec))]
                        + [""] * (4 - len(spec)) + [s["label"], s["shape_label"]])
        json.dump(dict(name=name, labels=labels, kinds=kinds, rows=[r for r in rows if r[0] == name]),
                  open(EX.file("data", f"jce_lhs_{k}.json"), "w", encoding="utf-8"))
    summary, rows = [], []
    for k in range(len(STUDIES)):                       # all studies run so far (also in other calls)
        f = EX.file("data", f"jce_lhs_{k}.json")
        if os.path.exists(f):
            d = json.load(open(f, encoding="utf-8")); summary.append((d["name"], d["labels"], d["kinds"])); rows += d["rows"]
    with open(EX.file("data", "jce_lhs_results.csv"), "w", encoding="utf-8") as fh:
        fh.write("study,sample,par1,par2,par3,par4,label,shape_label\n")
        for r in rows:
            fh.write(",".join('"%s"' % str(v).replace('"', "'") for v in r) + "\n")
    import matplotlib; matplotlib.use("Agg"); import matplotlib.pyplot as plt
    bk.publication_style()
    cats = ["detached branch", "connected at a branch point", "no fold, no branch point"]
    cols = ["#2a7ab0", "#c0392b", "#999999"]
    fig, ax = plt.subplots(figsize=(11, 4.8))
    y = np.arange(len(summary))
    left = np.zeros(len(summary))
    for c, col in zip(cats, cols):
        v = np.array([k.get(c, 0) for _, _, k in summary], float)
        ax.barh(y, v, left=left, color=col, label=c, edgecolor="white")
        left += v
    ax.set_yticks(y); ax.set_yticklabels([s[0] for s in summary], fontsize=11)
    ax.invert_yaxis(); ax.set_xlabel(f"number of samples (of {n} per study)")
    ax.legend(loc="lower right", fontsize=10, frameon=False)
    bk._pub_axes(ax)
    fig.tight_layout(); bk.savefig(fig, EX, "summary")   # save the figure
    return summary


if __name__ == "__main__":
    bk.example("detached", "jce_lhs")
    a = sys.argv[1:]
    main(int(a[0]) if a else 30, [int(v) for v in a[1:]] or None)   # optional: study numbers 0-4
