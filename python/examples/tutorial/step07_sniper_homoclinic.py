"""Tutorial step 7 (Python) - how a branch of limit cycles ends: SNIPER versus homoclinic (saddle-loop).
(a) Hopf at lam = 0; on r^2 = lam the phase obeys theta' = 1 - sqrt(lam) sin(theta): a saddle-node appears
    ON the cycle at lam = 1 (SNIPER), period T ~ (1 - lam)^(-1/2).
(b) x' = y, y' = mu y + x - x^2 + x y: Hopf at mu = -1; the cycle grows until it hits the saddle at (0, 0)
    (homoclinic loop, mu = -0.8645), period ~ -ln(mu_hc - mu).
Same models and options as matlab/examples/tutorial/step07_sniper_homoclinic.m. Outputs: figures/tutorial/step07_sniper_homoclinic/, logs/tutorial/step07_sniper_homoclinic/
Model reference: constructed SNIPER example; homoclinic example of Strogatz, Nonlinear Dynamics and Chaos, 2nd ed. (2015), Sec. 8.4
Authors: Alka Singh, Guturu L. Harika, Krishnamachari Sriram
"""
import os, sys
HERE = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, os.path.join(HERE, "..", ".."))
import numpy as np
import matplotlib; matplotlib.use("Agg"); import matplotlib.pyplot as plt
import bifkit as bk


if __name__ == "__main__":
    EX = bk.example("tutorial", "step07_sniper_homoclinic")
    ma = bk.Model.from_text("""x' = x*(lam - x^2 - y^2) - y*(1 - y)
y' = y*(lam - x^2 - y^2) + x*(1 - y)
par lam=0.5
init x=0.1, y=0""", name="SNIPER example")
    # bifurcation diagram [BIFKIT]
    ra = bk.bifurcation(ma, "lam", (-0.5, 2), positive=False)
    ca = bk.limit_cycles(ra, [e for e in ra.events if e.kind == "HB"][0], t_max_factor=30)
    print(f"(a) end: {ca.end} -> {ca.end_type}\n    basis: {ca.end_info.get('basis')}; lam_end = {ca.end_info['lam_end']:.4f}, "
          f"period exponent {ca.end_info.get('alpha', np.nan):.3f} (SNIPER: -0.5)")
    mb = bk.Model.from_text("""x' = y
y' = mu*y + x - x^2 + x*y
par mu=-1.5
init x=1, y=0""", name="homoclinic example")
    rb = bk.bifurcation(mb, "mu", (-1.5, 0), positive=False)
    cb = bk.limit_cycles(rb, [e for e in rb.events if e.kind == "HB"][0], t_max_factor=30)
    print(f"(b) end: {cb.end} -> {cb.end_type}\n    basis: {cb.end_info.get('basis')}; mu_end = {cb.end_info['lam_end']:.4f}; "
          f"R2 of -ln law {cb.end_info.get('r2_homoclinic', np.nan):.4f} vs power law {cb.end_info.get('r2_sniper', np.nan):.4f}")
    fig, axs = plt.subplots(2, 3, figsize=(17, 8.5))
    ra.plot("x", ax=axs[0, 0]); ca.plot(ra, "x", ax=axs[0, 0])
    bk.plot_cycle_scaling(ca, axes=(axs[0, 1], axs[0, 2]), name="lam")
    rb.plot("x", ax=axs[1, 0]); cb.plot(rb, "x", ax=axs[1, 0])
    bk.plot_cycle_scaling(cb, axes=(axs[1, 1], axs[1, 2]), name="mu")
    fig.tight_layout()
    bk.savefig(fig, EX)   # save the figure
    # phase portraits in the (x, y) plane: the cycle of (a), the two states left on it after the SNIPER, the cycle of (b)
    # phase portrait at one parameter value: trajectories, steady states, nullclines and the limit cycle
    fig, axs = plt.subplots(1, 3, figsize=(16, 4.6))
    bk.phase_portrait(ra, "x", "y", 0.5, cycles=ca, ax=axs[0])
    bk.phase_portrait(ra, "x", "y", 1.5, ylim=(-1.8, 1.8), ax=axs[1])
    bk.phase_portrait(rb, "x", "y", -0.9, cycles=cb, xlim=(-0.5, 2.0), ylim=(-1.2, 1.0), ax=axs[2])
    print("phase portraits: (a) lam = 0.5, (b) lam = 1.5, (c) mu = -0.9")
    fig.tight_layout()
    bk.savefig(fig, EX, "phase_portrait")   # save the figure
