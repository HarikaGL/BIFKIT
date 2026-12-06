"""
Tutorial step 5 - a model with a reflection symmetry: symmetry-breaking pitchfork, its type, and the
invariant of the asymmetric states (Ramesh & Krishnan, eLife 2021, Fig 2A).

Ordered double phosphorylation A -> Ap -> App by kinase K, reversed by phosphatase P, mass action.
With k3 = k1, k4 = k2 (and equal binding constants, KTotal = PTotal) the swap
A <-> App, AK <-> AppP, ApK <-> ApP, K <-> P leaves the equations unchanged.
Exact (Appendix 1): asymmetric states have Ap = k1 / (c2 (k2 - k1)), c2 = kb2/(kub2 + k2) -> 0.375.
Authors: Alka Singh, Guturu L. Harika, Krishnamachari Sriram
"""
import os, sys
sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", ".."))   # the python/ folder (it holds the bifkit folder)
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import bifkit as bk
EX = bk.example("tutorial", "step05_symmetry")

HERE = os.path.dirname(os.path.abspath(__file__))
model = bk.Model.from_text("""
A'    = -kb1*A*K + kub1*AK + k4*ApP
Ap'   = -kb2*Ap*K - kb4*Ap*P + k1*AK + kub2*ApK + kub4*ApP + k3*AppP
App'  = -kb3*App*P + k2*ApK + kub3*AppP
AK'   = kb1*A*K - (kub1 + k1)*AK
ApK'  = kb2*Ap*K - (kub2 + k2)*ApK
AppP' = kb3*App*P - (kub3 + k3)*AppP
ApP'  = kb4*Ap*P - (kub4 + k4)*ApP
K'    = -kb1*A*K + (kub1 + k1)*AK - kb2*Ap*K + (kub2 + k2)*ApK
P'    = -kb3*App*P + (kub3 + k3)*AppP - kb4*Ap*P + (kub4 + k4)*ApP
total ATotal = A + Ap + App + AK + ApK + AppP + ApP
total KTotal = K + AK + ApK
total PTotal = P + AppP + ApP
par k1=0.1, k2=0.5, k3=0.1, k4=0.5, kb1=1, kb2=1, kb3=1, kb4=1, kub1=1, kub2=1, kub3=1, kub4=1
par ATotal=1, KTotal=0.1, PTotal=0.1
init A=1, Ap=0.1, App=0.1, AK=0.01, ApK=0.01, AppP=0.01, ApP=0.01, K=0.1, P=0.1
""", name="ordered DSP")

# 1. state the symmetry as variable swaps and check it really is one (error ~ 1e-16) [BIFKIT]
swap = {"A": "App", "AK": "AppP", "ApK": "ApP", "K": "P"}
print("equivariance error:", bk.check_symmetry(model, swap))

# 2. bifurcation diagram in the total substrate [BIFKIT]
res = bk.bifurcation(model, "ATotal", (0.01, 10))
res.summary()

# 3. classify every event by the parity of its critical eigenvector [BIFKIT]
for d in bk.symmetry_analysis(res, swap):
    print(f"  {d['event']} at ATotal = {d['lam']:.5g}: {d['classification']}  (eigenvector {d['eigenvector']})")

# 4. the invariant: Ap is the same on every asymmetric state
S_A, S_App = res.model.var_names.index("A"), res.model.var_names.index("App")
vals = np.concatenate([b.x[np.abs(b.x[:, S_A] - b.x[:, S_App]) > 1e-2, res.model.var_names.index("Ap")]
                       for b in res.branches])
print(f"Ap on asymmetric states: {vals.min():.6f} .. {vals.max():.6f}   (Appendix 1: {0.1/((1/1.5)*(0.5-0.1)):.6f})")

fig, axs = plt.subplots(1, 2, figsize=(11, 4.2))
# plot the diagram [BIFKIT]
res.plot("A", ax=axs[0])
res.plot("App", ax=axs[1])
fig.tight_layout(); bk.savefig(fig, EX)   # save the figure
