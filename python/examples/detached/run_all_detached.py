"""Runs all detached-branch examples (figures in python/figures/detached/<example>/) and writes two gallery
pictures for the Tutorials: the published models (D01-D11) and the modified models (D12-D16), in
python/figures/detached/run_all_detached/. The same run as run_all_detached.m of the MATLAB version:
the examples are computed in parallel, one worker process per core this run may use (the environment
variable BIFKIT_JOBS, or --jobs of run_all.py, sets a smaller number; 1 = one example after the other).
Every example is computed on its own, so the results do not depend on the number of workers.

Usage:  python run_all_detached.py
Authors: Alka Singh, Guturu L. Harika, Krishnamachari Sriram
"""
import os, subprocess, sys, time
HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from detached_examples import bk, CASES


def stack(files, ncol):
    """The pictures in rows of ncol, each padded with white to a common size; a short last row is centred."""
    imgs = [plt.imread(f)[:, :, :3] for f in files]
    h, w = max(a.shape[0] for a in imgs), max(a.shape[1] for a in imgs)
    cells = []
    for a in imgs:
        c = np.ones((h, w, 3), a.dtype); c[:a.shape[0], :a.shape[1]] = a
        cells.append(c)
    rows = []
    for r in range(0, len(cells), ncol):
        row = np.hstack(cells[r:r + ncol])
        pad = ncol * w - row.shape[1]; left = pad // 2
        rows.append(np.hstack([np.ones((h, left, 3), row.dtype), row, np.ones((h, pad - left, 3), row.dtype)]))
    return np.vstack(rows)


def one(ex_id):
    """One example in a Python process of its own (python detached_examples.py ID): diagram (and phase portrait)
    with its own log and its own line in the run report; returns what it printed and its run time."""
    t = time.time()
    p = subprocess.run([sys.executable, os.path.join(HERE, "detached_examples.py"), ex_id], capture_output=True, text=True)
    return p.stdout + (p.stderr if p.returncode else ""), time.time() - t, p.returncode


if __name__ == "__main__":
    from concurrent.futures import ThreadPoolExecutor
    EX = bk.example("detached", "run_all_detached")
    ids = [e["id"] for e in CASES]
    nw = min(bk.available_cores(), len(ids)); t0 = time.time()
    out = [one(ids[0])]                              # the first example alone: it creates the folders and the run report
    if nw == 1:
        out += [one(i) for i in ids[1:]]
    else:
        with ThreadPoolExecutor(max_workers=nw) as ex:   # each thread waits for one Python process
            out += list(ex.map(one, ids[1:]))
    # run report [BIFKIT]
    bk._runlog_add(time.time() - t0, sum(o[1] for o in out), nw if nw > 1 else 0)
    for text, _, code in out:
        print(text, end="")
    if any(o[2] for o in out):
        sys.exit("stopped: %d of %d examples ended with an error" % (sum(1 for o in out if o[2]), len(out)))
    top = os.path.dirname(EX["figures"])             # python/figures/detached
    pub, modf = [], []
    for e in CASES:
        f = os.path.join(top, e["file"], e["file"] + ".png")
        if os.path.exists(f):
            (modf if e.get("orig") else pub).append(f)
    # galleries for the Tutorials: published models (D01-D11) and modified models (D12-D16)
    if pub:
        plt.imsave(EX.file("figures", "run_all_detached_gallery.png"), stack(pub, 3))
    if modf:
        plt.imsave(EX.file("figures", "run_all_detached_modified.png"), stack(modf, 1))
    print("galleries of %d published and %d modified examples written to %s" % (len(pub), len(modf), EX["figures"]))
