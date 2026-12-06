"""Tutorial step 14 (Python) - limit cycles beyond the Hopf point: a fold of cycles, a period doubling, and
cycles started from a simulation.
(a) Bautin normal form, r' = r (mu + r^2 - r^4): subcritical Hopf at mu = 0; the unstable cycle born there
    turns back at a fold of cycles (LPC) at mu = -1/4 and becomes stable. Between -1/4 and 0 the stable
    steady state and a stable cycle coexist.
(b) Rossler system: no Hopf point in the range of c, so the cycle is found by simulation at c = 2 and
    continued in both directions; it loses stability at a period doubling (PD) near c = 2.83.
(c) A cycle without any Hopf point: on the circle r = 1 the phase obeys theta' = lam - sin(theta). The cycle
    exists for lam > 1 and ends at lam = 1, where a saddle-node appears on it (SNIPER / SNIC).
(d) FitzHugh-Nagumo: two subcritical Hopf points. The large relaxation cycle between them is found by
    simulation at I = 0.9 and continued in both directions; the small unstable cycles are continued from the
    two Hopf points. Each small cycle grows to the size of the large one within a very narrow range of I
    (canard explosion, near I = 0.324 and I = 1.426), where the continuation stops (end 'continuation stalled').
Same models and options as matlab/examples/tutorial/step14_cycles_beyond_hopf.m.
Outputs: figures/tutorial/step14_cycles_beyond_hopf/, logs/tutorial/step14_cycles_beyond_hopf/
Model reference: Bautin normal form, Kuznetsov, Elements of Applied Bifurcation Theory, 2nd ed. (1998), Sec. 8.3; Rossler, Phys. Lett. A 57:397 (1976); SNIC example of Strogatz, Nonlinear Dynamics and Chaos, 2nd ed. (2015), Sec. 8.4; FitzHugh, Biophys. J. 1:445 (1961) and Nagumo, Arimoto and Yoshizawa, Proc. IRE 50:2061 (1962)
Authors: Alka Singh, Guturu L. Harika, Krishnamachari Sriram
"""
import os, sys
HERE = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, os.path.join(HERE, "..", ".."))   # the python/ folder (it holds the bifkit folder)
import numpy as np
import matplotlib; matplotlib.use("Agg"); import matplotlib.pyplot as plt
import bifkit as bk


def report(tag, cy):
    """Lines for a branch of cycles: range, period, stable part, special points (LPC, PD, NS) and how it ends at both ends."""
    ev = ", ".join(f"{e[0]} at {e[1]:.4f}" for e in cy.events) or "none"
    print(f"{tag}: {len(cy.lam)} cycles, parameter {np.min(cy.lam):.4f} .. {np.max(cy.lam):.4f}, "
          f"period {np.min(cy.period):.3f} .. {np.max(cy.period):.3f}, {int(np.sum(cy.stable))} stable")
    print(f"    special points on the branch: {ev}")
    print(f"    end: {cy.end}" + (f" -> {cy.end_type}" if cy.end_type else ""))
    if getattr(cy, "end2", ""):
        print(f"    other end: {cy.end2}" + (f" -> {cy.end_type2}" if cy.end_type2 else ""))


if __name__ == "__main__":
    EX = bk.example("tutorial", "step14_cycles_beyond_hopf")

    # (a) Bautin normal form: subcritical Hopf and fold of cycles [BIFKIT]
    ma = bk.Model.from_text("""x' = x*(mu + (x^2+y^2) - (x^2+y^2)^2) - y
y' = y*(mu + (x^2+y^2) - (x^2+y^2)^2) + x
par mu=-0.5
init x=0.1, y=0""", name="Bautin normal form")
    ra = bk.bifurcation(ma, "mu", (-0.5, 0.5), positive=False)
    hb = [e for e in ra.events if e.kind == "HB"][0]
    print(f"(a) Hopf point at mu = {hb.lam:.5f} (exact 0), {hb.info['criticality']}, l1 = {hb.info['l1']:.3f}")
    ca = bk.limit_cycles(ra, hb)
    report("(a) cycles from the Hopf point", ca)
    lpc = [e[1] for e in ca.events if e[0] == "LPC"]
    print(f"    fold of cycles found at mu = {', '.join('%.5f' % v for v in lpc) or 'none'} (exact -0.25)")

    # (b) Rossler: cycle found by simulation, period doubling [BIFKIT]
    mb = bk.Model.from_text("""x' = -y - z
y' = x + a*y
z' = b + z*(x - c)
par a=0.2, b=0.2, c=2
init x=1, y=1, z=0""", name="Rossler")
    rb = bk.bifurcation(mb, "c", (1.5, 3.2), positive=False)
    cb = bk.limit_cycles(rb, dict(lam=2.0, x=[1.0, 1.0, 0.0]), max_steps=120)
    report("(b) cycles from the simulated cycle at c = 2", cb)

    # (c) a cycle that is not born at a Hopf point and ends on a saddle-node (SNIPER) [BIFKIT]
    mc = bk.Model.from_text("""x' = x*(1 - x^2 - y^2) - y*(lam - y)
y' = y*(1 - x^2 - y^2) + x*(lam - y)
par lam=1.5
init x=1, y=0""", name="cycle without a Hopf point")
    rc = bk.bifurcation(mc, "lam", (0.5, 2), positive=False)
    print("(c) Hopf points in the range:", len([e for e in rc.events if e.kind == "HB"]),
          "; folds (LP) at", ", ".join("%.4f" % e.lam for e in rc.events if e.kind == "LP"))
    cc = bk.limit_cycles(rc, dict(lam=1.5, x=[1.0, 0.0]), t_max_factor=30)
    report("(c) cycles from the simulated cycle at lam = 1.5", cc)

    # (d) FitzHugh-Nagumo: the relaxation cycle between two Hopf points [BIFKIT]
    md = bk.Model.from_text("""v' = v - v^3/3 - w + I
w' = eps*(v + a - b*w)
par I=0, a=0.7, b=0.8, eps=0.08
init v=-1.2, w=-0.6""", name="FitzHugh-Nagumo")
    rd = bk.bifurcation(md, "I", (0, 2), positive=False)
    print("(d) Hopf points at I =", ", ".join(f"{e.lam:.5f} ({e.info['criticality']})" for e in rd.events if e.kind == "HB"))
    cd = bk.limit_cycles(rd, dict(lam=0.9, x=[2.0, 1.0]), max_steps=300)
    report("(d) cycles from the simulated cycle at I = 0.9", cd)
    ch = [bk.limit_cycles(rd, e, max_steps=200) for e in rd.events if e.kind == "HB"]
    for c in ch:
        report(f"(d) cycles from the Hopf point at I = {c.hopf.lam:.5f}", c)

    # diagrams with the minimum and maximum of the cycles [BIFKIT]
    fig, axs = plt.subplots(2, 2, figsize=(12, 9))
    for ax, r, c, v in ((axs[0, 0], ra, ca, "x"), (axs[0, 1], rb, cb, "x"), (axs[1, 0], rc, cc, "x"), (axs[1, 1], rd, cd, "v")):
        r.plot(v, ax=ax)
        # add the limit cycles to the diagram (minimum and maximum over one period; solid stable, dotted unstable)
        c.plot(r, v, ax=ax)
    for c in ch:
        # add the small unstable cycles born at the two Hopf points to panel (d)
        c.plot(rd, "v", ax=axs[1, 1])
    fig.tight_layout()
    bk.savefig(fig, EX)   # save the figure

    # phase portraits: one parameter value of each model [BIFKIT]
    # phase portrait at one parameter value: trajectories, steady states, nullclines, separatrix and the limit cycle
    fig, axs = plt.subplots(2, 2, figsize=(12, 10))
    bk.phase_portrait(ra, "x", "y", -0.1, cycles=ca, xlim=(-1.5, 1.5), ylim=(-1.5, 1.5), ax=axs[0, 0])
    # (b) c = 2.5: the cycle, projected on (x, y). Every trajectory starts with z = 0 (x0), in the given window,
    # and is followed for t_end = 40 (about seven periods): one steady state of this model is almost neutral,
    # so the automatic time would be very long
    bk.phase_portrait(rb, "x", "y", 2.5, cycles=cb, x0=[0, 0, 0], n_starts=3, xlim=(-7, 9), ylim=(-8, 6), t_end=40, ax=axs[0, 1])
    bk.phase_portrait(rc, "x", "y", 1.5, cycles=cc, ax=axs[1, 0])
    bk.phase_portrait(rd, "v", "w", 0.9, cycles=cd, ax=axs[1, 1])
    print("phase portraits: (a) mu = -0.1, (b) c = 2.5, (c) lam = 1.5, (d) I = 0.9")
    fig.tight_layout()
    bk.savefig(fig, EX, "phase_portrait")   # save the figure
