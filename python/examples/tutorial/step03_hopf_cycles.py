"""
Tutorial step 3 - Hopf bifurcation: locate it, decide super/subcritical (l1), continue the limit
cycles and plot the min/max of the oscillations.

Brusselator:  x' = a - (b+1)x + x^2 y,   y' = b x - x^2 y.
Exact: the equilibrium (a, b/a) loses stability at b = 1 + a^2 with frequency omega = a.
Model reference: Brusselator, Prigogine and Lefever, J. Chem. Phys. 48:1695 (1968)
Authors: Alka Singh, Guturu L. Harika, Krishnamachari Sriram
"""
import os, sys
sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", ".."))   # the python/ folder (it holds the bifkit folder)
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import bifkit as bk
EX = bk.example("tutorial", "step03_hopf_cycles")

HERE = os.path.dirname(os.path.abspath(__file__))
model = bk.Model.from_text("""
x' = a - (b+1)*x + x^2*y
y' = b*x - x^2*y
par a=1, b=1
init x=1, y=1
""", name="Brusselator")

# 1. steady states and the Hopf point [BIFKIT]
res = bk.bifurcation(model, "b", (0.5, 3.5))
res.summary()
hb = [e for e in res.events if e.kind == "HB"][0]
print(f"Hopf at b = {hb.lam:.8f} (exact 2), period {hb.info['period']:.6f} (exact 2*pi = {2*np.pi:.6f})")

# 2. criticality: first Lyapunov coefficient (negative = supercritical, positive = subcritical)
print("l1 =", round(hb.info["l1"], 6), "->", hb.info["criticality"])

# 3. continue the periodic orbits born at the Hopf point [BIFKIT]
cy = bk.limit_cycles(res, hb)
print("cycle branch:", len(cy.lam), "orbits, b from", round(cy.lam.min(), 4), "to", round(cy.lam.max(), 4),
      "| all stable:", bool(cy.stable.all()), "| ends:", cy.end)

# 4. cross-check with brute-force simulation (orbit_diagram integrates and records max/min) [BIFKIT]
od = bk.orbit_diagram(model, "b", np.array([2.5, 3.0]), "x", both_directions=False)
for (b, lo, hi, _) in od:
    cmin = np.interp(b, cy.lam, cy.xmin[:, 0]); cmax = np.interp(b, cy.lam, cy.xmax[:, 0])
    print(f"b = {b}: simulation min/max x = {lo:.3f}/{hi:.3f};  continuation = {cmin:.3f}/{cmax:.3f}")

# 5. figure: steady states + min/max envelope, and period [BIFKIT]
fig, axs = plt.subplots(1, 3, figsize=(16, 4.2))
ax = res.plot("x", ax=axs[0])
# add the min/max of the limit cycles: solid stable, dotted unstable
cy.plot(res, "x", ax=ax)
ax.set_ylim(0, 5.5)
axs[1].plot(cy.lam, cy.period, ".-", color=(0.13, 0.55, 0.13)); axs[1].set_xlabel("b"); axs[1].set_ylabel("period of the limit cycle")
lam_o, t, X = cy.orbits[len(cy.orbits) // 2]            # one stored orbit (t, X over one period)
axs[2].plot(X[:, 0], X[:, 1], "-", color=(0.13, 0.55, 0.13), lw=3); axs[2].set_xlabel("x"); axs[2].set_ylabel(f"y   (one orbit, b = {lam_o:.3f})")
fig.tight_layout(); bk.savefig(fig, EX)   # save the figure

# 6. phase portraits in the (x, y) plane, before and after the Hopf point [BIFKIT]
# phase portrait at one parameter value: trajectories, steady states, nullclines and the limit cycle
fig, axs = plt.subplots(1, 2, figsize=(11, 4.6))
bk.phase_portrait(res, "x", "y", 1.5, ax=axs[0])
bk.phase_portrait(res, "x", "y", 2.5, cycles=cy, ax=axs[1])
print("phase portraits: (a) b = 1.5, (b) b = 2.5")
fig.tight_layout(); bk.savefig(fig, EX, "phase_portrait")   # save the figure
