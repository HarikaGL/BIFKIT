"""Steady-state bifurcation diagrams of the autophagy models (Models A-F and H of the report
manual/Autophagy_models_report.pdf) with bifkit, in the publication figure style.

Usage:  python run_autophagy_diagrams.py            (all cases; figures in python/figures/autophagy/run_autophagy_diagrams/,
                                                     one per case: run_autophagy_diagrams_<case>.png)
        python run_autophagy_diagrams.py D H2_mTORT  (some of them)
The diagrams are computed in parallel, as in the MATLAB version: one worker process per core this run may
use (the environment variable BIFKIT_JOBS, or --jobs of run_all.py, sets a smaller number; 1 = one diagram
after the other). Every diagram is computed on its own, so the results do not depend on the number of workers.
The model text and the physical constraints are those of lhs/bkmodels*.py (the same equations
as the MATLAB files in matlab/examples/autophagy). Expected values (bifkit, version 1.0.0):
  A  stress: HB 0.1803, 1.3991; LP 2.2638, 2.9376, 3.9975, 4.4612 (tristable 2.94-4.46)
  B  stress: HB 0.2437, 1.6422, 9.6069; LP 3.5138 (detached death branch)
  C  stress (TG = 0): LP 13.1135;  TG = 0.25: isola, LP -0.0755, 2.2782 (n_grid = 30)
  D  stress: LP -0.0339, 0.5968 (irreversible switch)
  E  cisplatin: LP 2.6058, 5.9206 (living-cell branch, bistable between)
  F  stress: HB 0.0205, 2.6851; LP 0.5744
  H1 starvation: LP 0.427, 1.386; HB 0.4646, 3.0327
  H2 total mTORC1: HB 0.1384; LP 0.825 (detached resting branch)
  H3 total mTORC1: HB 0.1123; LP 0.5619 (detached resting branch)
Authors: Alka Singh, Guturu L. Harika, Krishnamachari Sriram
"""
import os, sys, time
HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.environ.get("BIFKIT_PY", os.path.join(HERE, "..", "..")))
sys.path.insert(0, os.path.join(HERE, "lhs"))
import matplotlib; matplotlib.use("Agg"); import matplotlib.pyplot as plt
import bifkit as bk, bkmodels as M0, bkmodels_EF as M1, bkmodels_H as M2

CON = dict(M0.CONSTRAINTS, **M1.CONSTRAINTS, **M2.CONSTRAINTS)
# name: (model, parameter, range, plotted variable, n_grid, extra parameter values)
CASES = {
    "A": ("A", "stress", (0.01, 10), "DEATH", 12, {}),
    "B": ("B", "stress", (0.01, 20), "AUEX", 12, {}),
    "C": ("C", "stress", (-0.4, 30), "AUTA", 30, {}),
    "C_TG025": ("C", "stress", (-0.4, 30), "AUTA", 30, {"TG": 0.25}),
    "D": ("D", "stress", (-0.5, 3), "Casp", 12, {}),
    "E": ("E", "stress", (0.01, 1000), "BH3", 12, {}),
    "F": ("F", "stress", (0.001, 100), "ULK1", 12, {}),
    "H1": ("H1", "stress", (0.001, 100), "ULK1", 12, {}),
    "H2_mTORT": ("H2", "mTORT", (0.01, 1), "ULK1", 30, {"stress": 0}),
    "H3_mTORT": ("H3", "mTORT", (0.01, 1), "ATG", 30, {"stress": 0}),
}


def compute(name):
    """The diagram of one case (in a worker process): returns the result and its computing time."""
    key, par, rng, var, ng, extra = CASES[name]
    txt = [getattr(m, key) for m in (M0, M1, M2) if hasattr(m, key)][0]
    # model [BIFKIT]
    m = bk.Model.from_text(txt, name="Model " + key)
    lo, hi = rng; logx = lo > 0 and hi / lo > 100
    t0 = time.time()
    res = bk.bifurcation(m, par, rng, parameters=extra, constraints=CON[key], log_parameter=logx, n_grid=ng)
    return res, time.time() - t0


def draw(name, res, sec):
    """Prints the events of one case and saves its figure."""
    key, par, rng, var, ng, extra = CASES[name]
    lo, hi = rng; logx = lo > 0 and hi / lo > 100
    ev = sorted((e.kind, round(e.lam, 4)) for e in res.events if lo <= e.lam <= hi and res.sys.physical(e.x, e.lam))
    print(f"{name:9s} {par:7s} {sec:5.0f} s  {ev}  |  {res.shapes(var)[1]}")
    fig, ax = plt.subplots(figsize=(6.4, 4.6))
    # plot the diagram [BIFKIT]
    res.plot(var, ax=ax, logx=logx)
    fig.tight_layout()                         # no title: the file name carries the case
    bk.savefig(fig, EX, name, close=True)   # save the figure
    return res


if __name__ == "__main__":
    EX = bk.example("autophagy", "run_autophagy_diagrams")
    names = sys.argv[1:] or list(CASES)
    from concurrent.futures import ProcessPoolExecutor
    nw = min(bk.available_cores(), len(names)); t0 = time.time()
    if nw == 1:
        out = [compute(n) for n in names]
    else:
        # the way worker processes are started on this operating system [BIFKIT]
        with ProcessPoolExecutor(max_workers=nw, mp_context=bk._mp_context()) as ex:
            out = list(ex.map(compute, names))
    bk._runlog_add(time.time() - t0, sum(o[1] for o in out), nw if nw > 1 else 0)
    for n, (res, sec) in zip(names, out):
        draw(n, res, sec)
    # gallery: the figures of all cases in one picture, two per row (as the MATLAB version)
    import numpy as np
    G = None
    for k in range(0, len(names), 2):
        pair = [plt.imread(EX.file("figures", "run_autophagy_diagrams_%s.png" % n))[:, :, :3] for n in names[k:k + 2]]
        if len(pair) == 1:
            pair.append(np.ones_like(pair[0]))
        h = max(p.shape[0] for p in pair)
        pair = [np.vstack([p, np.ones((h - p.shape[0],) + p.shape[1:], p.dtype)]) for p in pair]
        row = np.hstack(pair)
        if G is not None and row.shape[1] != G.shape[1]:          # rows of one width: pad with white or cut
            row = np.hstack([row, np.ones((row.shape[0], max(0, G.shape[1] - row.shape[1]), 3), row.dtype)])[:, :G.shape[1]]
        G = row if G is None else np.vstack([G, row])
    plt.imsave(EX.file("figures", "run_autophagy_diagrams_gallery.png"), G)
