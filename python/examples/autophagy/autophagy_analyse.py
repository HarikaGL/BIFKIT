"""Functions shared by the run_bifkit_model*.py scripts of this folder (as bk_autophagy_model.m and
bk_autophagy_analyse.m of the MATLAB version).

    model, constraints, info = autophagy_model(key)      key = A | B | C | D | E | F | H1 | H2 | H3
    res, cycles, c = autophagy_analyse(key, csv=..., tag=..., range=..., parameters=..., plot=True)

The model texts and the physical constraints are those of lhs/bkmodels*.py. info gives the suggested stress
range and whether the stress axis is logarithmic.
Authors: Alka Singh, Guturu L. Harika, Krishnamachari Sriram
"""
import os, sys, time
HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.environ.get("BIFKIT_PY", os.path.join(HERE, "..", "..")))   # the python/ folder (it holds the bifkit folder)
sys.path.insert(0, os.path.join(HERE, "lhs"))                                      # the model texts
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import bifkit as bk
import bkmodels as M0, bkmodels_EF as M1, bkmodels_H as M2

CON = dict(M0.CONSTRAINTS, **M1.CONSTRAINTS, **M2.CONSTRAINTS)
INFO = {"A": ((0.01, 10), True), "B": ((0.01, 20), True), "C": ((-0.4, 30), False), "D": ((-0.5, 3), False),
        "E": ((0.01, 1000), True), "F": ((0.001, 100), True), "H1": ((0.001, 100), True),
        "H2": ((0.001, 100), True), "H3": ((0.001, 100), True)}


def autophagy_model(key):
    """Equations, physical constraints and suggested range of one autophagy model."""
    key = key.upper()
    txt = [getattr(m, key) for m in (M0, M1, M2) if hasattr(m, key)][0]
    # model [BIFKIT]
    model = bk.Model.from_text(txt, name="Model " + key)
    return model, CON[key], dict(range=INFO[key][0], logx=INFO[key][1])


def autophagy_analyse(key, range=None, parameters=None, plot=True, csv="", tag="", cycles=True, cycle_wall=float("inf")):
    """Full BIFKIT analysis of one autophagy model against stress.
    1. bk.bifurcation: every steady-state branch in the stress range, with the physical constraints of the
       model; LP, HB (period, first Lyapunov coefficient l1) and BP.
    2. bk.limit_cycles from every distinct physical Hopf point: min/max, period, Floquet stability,
       LPC / PD / NS, and how the cycle branch ends (SNIPER, homoclinic, Hopf-Hopf connection).
    3. bk.classify: codimension-1 label of the diagram, e.g. 'LP+HB_super+LPC'.
    4. Optional figure (every variable; stable solid, unstable dashed, cycle band) and CSV files.
    Returns (res, list of cycle branches, classification). No time limit by default."""
    model, constraints, info = autophagy_model(key)
    lo, hi = range or info["range"]
    logp = lo > 0 and hi / lo > 100
    print(f"\n===== Model {key} {tag}: stress in [{lo:g}, {hi:g}] =====")
    t = time.time()
    # bifurcation diagram [BIFKIT]
    res = bk.bifurcation(model, "stress", (lo, hi), parameters=parameters or {}, constraints=constraints, log_parameter=logp)
    print(f"steady states: {time.time() - t:.0f} s")
    res.summary()

    # --- limit cycles from each distinct physical Hopf point [BIFKIT]
    cyc = []
    if cycles:
        seen = []
        for e in res.events:
            if e.kind != "HB" or not res.sys.physical(e.x, e.lam):
                continue
            if any(abs(e.lam - s) < 1e-4 * (hi - lo) for s in seen):
                continue
            seen.append(e.lam)
            t = time.time()
            cy = bk.limit_cycles(res, e, wall=cycle_wall)
            cyc.append(cy)
            if len(cy.lam):
                print(f"HB at {e.lam:.5g} (l1 = {e.info['l1']:.3g}, {e.info['criticality']}): {len(cy.lam)} orbits, "
                      f"stress {cy.lam.min():.4g}..{cy.lam.max():.4g}, period {cy.period.min():.3g}..{cy.period.max():.3g}, "
                      f"{int(np.sum(cy.stable))}/{len(cy.stable)} stable ({time.time() - t:.0f} s)")
                print(f"   cycle branch ends: {cy.end} | {cy.end_type}")

    # --- codimension-1 classification [BIFKIT]
    c = bk.classify(res, cyc)
    print(f"\nClass of Model {key} {tag}: {c['label']}")
    print(f"Shape: {c['shape_label']}")
    done = []                         # the same point can be reported once per branch through it: print each once
    for ev in c["events"]:
        k = "%s@%.4f" % (ev["type"], ev["lam"])
        if k in done:
            continue
        done.append(k)
        print(f"   {ev['type']:<16s} stress = {ev['lam']:9.5f}   ({ev['source']})")

    if csv:
        # write all branch points and bifurcation points as CSV files [BIFKIT]
        res.to_csv(csv)
    if plot:
        names = model.var_names
        nv = len(names); ncol = min(4, max(3, int(np.ceil(np.sqrt(nv))))); nrow = int(np.ceil(nv / ncol))   # grid fits every variable
        fig, axs = plt.subplots(nrow, ncol, figsize=(3.4 * ncol, 3.3 * nrow), squeeze=False)
        for ax, v in zip(axs.ravel(), names):
            res.plot(v, ax=ax, logx=info["logx"] and lo > 0, show_nonphysical=False, title=v)
            for cy in cyc:
                if len(cy.lam):
                    cy.plot(res, v, ax=ax)
        for ax in axs.ravel()[nv:]:
            ax.axis("off")
        fig.tight_layout()
    return res, cyc, c
