"""
Tutorial step 6 - a published model straight from its XPPAUT .ode file: HSP90 stress response
(PLoS ONE 2012). Shows: XPP import, parameter overrides, 'constraints' (free species that must stay
>= 0), a mushroom (two bistable windows), a Hopf point, and an isola (a detached closed branch).

The same run from a terminal, without writing Python:
    python -m bifkit examples/models/pone_xppaut_HSP90.ode --par kstress --range 0.001 1.5 \
           --constraints mk3,pp5,hsf1,hse --plot HSP90 --set k2=0.038
Authors: Alka Singh, Guturu L. Harika, Krishnamachari Sriram
"""
import os, sys
sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", ".."))   # the python/ folder (it holds the bifkit folder)
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import bifkit as bk
EX = bk.example("tutorial", "step06_xpp_import")

HERE = os.path.dirname(os.path.abspath(__file__))
# read the model from an XPPAUT .ode file [BIFKIT]
model = bk.Model.from_xpp(os.path.join(HERE, "..", "models", "pone_xppaut_HSP90.ode"))
print("variables:", model.var_names)

# parameter set of the paper's Fig 7 (mushroom); Fig 11 changes only k2
fig7 = dict(HSF1TOT=288.742, HSETOT=1323.216, PP5TOT=92.0, MK3TOT=39.07797, kh2=0.00013, kh22=0.00006,
            kh3=0.00807, kh33=0.00645, kh4=0.0004, kh44=0.00001, kd=0.065, k1=1.6, k11=1.05061, k2=0.08,
            k3=5.28762, k33=1.06534, k4=0.12916, h1=0.36241, h11=0.25773, h2=0.94724, h3=0.06404, h33=0.00099,
            h4=0.02342, h44=0.013, h5=0.06271, h6=0.53447, h66=0.00128, k5=0.02391, k55=0.00084, k6=2.88988,
            h7=0.00829, h77=0.0064, h8=0.01778, h9=0.05795, h99=0.013, k7=0.01644, k77=0.00088, k8=2.39472,
            h10=0.06349, h101=0.01089, h111=0.06264, h12=0.06391, h121=0.00844, kl1=8.73649, kl11=1.2,
            kl2=0.00109, kl21=0.05428, kd1=0.0065, kd2=0.35868)
free = ["mk3", "pp5", "hsf1", "hse"]          # definitions in the .ode file (free species) that must be >= 0

# bifurcation diagram [BIFKIT]
r7 = bk.bifurcation(model, "kstress", (0.001, 1.5), parameters=fig7, constraints=free, log_parameter=False)
r7.summary()
r11 = bk.bifurcation(model, "kstress", (0.001, 1.5), parameters=dict(fig7, k2=0.038), constraints=free,
                     log_parameter=False)
r11.summary()

var = model.var_names[-1]
fig, axs = plt.subplots(1, 2, figsize=(11, 4.2))
# plot the diagram [BIFKIT]
r7.plot(var, ax=axs[0])
r11.plot(var, ax=axs[1])
fig.tight_layout(); bk.savefig(fig, EX)   # save the figure
