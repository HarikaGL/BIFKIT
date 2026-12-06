"""
TEMPLATE: bifurcation diagram of YOUR model with bifkit.
Edit the three marked blocks and run:   python TEMPLATE_my_model.py
Output, in folders made automatically (no path to edit): python/figures/my_models/<name>/<name>.png,
python/data/my_models/<name>/<name>.csv and the console output in python/logs/my_models/<name>/<name>.txt.
Authors: Alka Singh, Guturu L. Harika, Krishnamachari Sriram
"""
import os, sys
sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), ".."))   # the python/ folder (it holds the bifkit folder)
import matplotlib.pyplot as plt
import bifkit as bk

EX = bk.example("my_models", "my_model")

# >>> 1. YOUR MODEL [BIFKIT] ------------------------------------------------------------------------
# One statement per line:  x' = ...  (or dx/dt = ...),  name = ... (intermediate quantity),
# par a=1, b=2  (parameters),  init x=0.1  (initial values),  f(x,k) = ...  (user function),
# aux name = ... (extra output to plot). '#' starts a comment. Use ^ or ** for powers.
model = bk.Model.from_text("""
# example: genetic toggle switch with an inducer s acting on u
u' = s + a1/(1 + v^n1) - u
v' = a2/(1 + u^n2) - v
par s=0, a1=4, a2=4, n1=3, n2=3
init u=0.1, v=3
""", name="my model")
# ...or read an XPPAUT file instead:
# model = bk.Model.from_xpp("my_model.ode")

# >>> 2. WHAT TO VARY ----------------------------------------------------------------------
parameter = "s"              # bifurcation parameter
prange = (0.0, 3.0)          # its range
overrides = {}               # other parameter values to change for this run, e.g. {"a1": 5}
plot_vars = ["u", "v"]       # variables (or definitions / aux outputs) to plot
constraints = None           # e.g. ["free_enzyme"] : definitions that must stay >= 0
portrait_at = 0.3            # parameter value of the phase portrait of the first two plot_vars (None: no portrait)

# >>> 3. RUN [BIFKIT] -------------------------------------------------------------------------------
res = bk.bifurcation(model, parameter, prange, parameters=overrides, constraints=constraints)
res.summary()
fig, axs = plt.subplots(1, len(plot_vars), figsize=(5.5 * len(plot_vars), 4.2), squeeze=False)
for ax, v in zip(axs[0], plot_vars):
    res.plot(v, ax=ax)
res.to_csv(EX.file("data", EX.name + ".csv"))
# Hopf points -> limit cycles with min/max amplitude, and how the cycle branch ends
for e in res.events:
    if e.kind == "HB" and res.sys.physical(e.x, e.lam):
        cy = bk.limit_cycles(res, e)
        print(f"Hopf at {e.lam:g} ({e.info.get('criticality', '?')}): cycles {min(cy.lam):g}..{max(cy.lam):g}, end: {cy.end} {cy.end_type}")
        cy.plot(res, plot_vars[0], ax=axs[0][0])
fig.tight_layout()
bk.savefig(fig, EX)
print(bk.classify(res))
if portrait_at is not None and len(plot_vars) >= 2:
    fig2, ax2 = plt.subplots(figsize=(5.6, 4.8))
    bk.phase_portrait(res, plot_vars[0], plot_vars[1], portrait_at, ax=ax2)
    fig2.tight_layout()
    bk.savefig(fig2, EX, "phase_portrait")
plt.show()

# Optional extras:
# osc = bk.orbit_diagram(model, parameter, np.linspace(*prange, 40), "u")   # limit-cycle envelope
# pts = bk.two_parameter_scan(model, parameter, prange, "a1", np.linspace(2, 6, 9), n_jobs=4)
# bk.plot_two_parameter(pts, parameter, "a1")
