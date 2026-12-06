"""
LHS 5 - symmetry breaking across a design: is the pitchfork generic?

Companion to tutorial step 5, and the exact counterpart of matlab/examples/lhs_tutorial/lhs05_symmetry.m.
Step 5 analyses ONE parameter set of the ordered double phosphorylation network (Ramesh &
Krishnan, eLife 2021) and finds a symmetry-breaking pitchfork. Here the rate constants are
sampled, so the question becomes: how often does the reflection symmetry break, and is the broken
state always a pitchfork?

The swap  A<->App, AK<->AppP, ApK<->ApP, K<->P  (Ap fixed) is an exact symmetry of the network
only when the two halves have equal constants:
    kb1 = kb3 (= kbA), kb2 = kb4 (= kbB), kub1 = kub3 (= kubA), kub2 = kub4 (= kubB),
    k1 = k3 (= kcA),   k2 = k4 (= kcB),   KTotal = PTotal.
The model below is therefore written with those shared names, so EVERY sample is equivariant by
construction and the sampling explores the symmetric family rather than leaving it. (A single
sampled name cannot feed two declared totals, so KTotal = PTotal is held fixed and the four
shared rate constants are sampled.)

Two exact checks per sample:
  (1) a reflection symmetry forbids a transcritical branch point at a symmetric state, so every
      branch point found must be classified as a pitchfork;
  (2) on the asymmetric states Ap is an invariant of the network - it must be constant along the
      whole asymmetric branch (step 5 finds the value 0.375 for its own parameter set).
Authors: Alka Singh, Guturu L. Harika, Krishnamachari Sriram
"""
import os
import sys

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.join(HERE, "..", ".."))
sys.path.insert(0, HERE)

import numpy as np                      # noqa: E402
import bifkit as bk                     # noqa: E402
EX = bk.example("lhs_tutorial", "lhs05_symmetry")
from lhsreport import report            # noqa: E402

model = bk.Model.from_text("""
A'    = -kbA*A*K + kubA*AK + kcB*ApP
Ap'   = -kbB*Ap*K - kbB*Ap*P + kcA*AK + kubB*ApK + kubB*ApP + kcA*AppP
App'  = -kbA*App*P + kcB*ApK + kubA*AppP
AK'   = kbA*A*K - (kubA + kcA)*AK
ApK'  = kbB*Ap*K - (kubB + kcB)*ApK
AppP' = kbA*App*P - (kubA + kcA)*AppP
ApP'  = kbB*Ap*P - (kubB + kcB)*ApP
K'    = -kbA*A*K + (kubA + kcA)*AK - kbB*Ap*K + (kubB + kcB)*ApK
P'    = -kbA*App*P + (kubA + kcA)*AppP - kbB*Ap*P + (kubB + kcB)*ApP
total ATotal = A + Ap + App + AK + ApK + AppP + ApP
total KTotal = K + AK + ApK
total PTotal = P + AppP + ApP
par kcA=0.1, kcB=0.5, kbA=1, kbB=1, kubA=1, kubB=1
par ATotal=1, KTotal=0.1, PTotal=0.1
init A=1, Ap=0.1, App=0.1, AK=0.01, ApK=0.01, AppP=0.01, ApP=0.01, K=0.1, P=0.1
""", name="ordered DSP (symmetric form)")

SWAP = {"A": "App", "AK": "AppP", "ApK": "ApP", "K": "P"}

parameter, prange = "ATotal", (0.01, 10.0)
spec = [("kcA", (0.02, 0.5), "log"),     # catalytic step of the first/third reaction
        ("kcB", (0.1, 2.0), "log"),      # catalytic step of the second/fourth reaction
        ("kbB", (0.3, 3.0), "log")]      # binding of the second/fourth reaction


def main():
    print("equivariance error of the symmetric form: %.2g  "
          # test whether swapping the variables leaves the equations unchanged (error near 1e-16: a symmetry) [BIFKIT]
          "(0 = exact symmetry, holds for every sample)" % bk.check_symmetry(model, SWAP))

    # Latin hypercube study [BIFKIT]
    out = bk.lhs_classify(model, parameter, prange, spec, n_samples=24, seed=7,
                          cycles=False, n_jobs=-1, store_branches=True,
                          save_file=EX.file("data", "lhs05_symmetry.pkl"),
                          csv_file=EX.file("data", "lhs05_symmetry.csv"))

    iA = model.var_names.index("A")
    iApp = model.var_names.index("App")
    iAp = model.var_names.index("Ap")

    print("\n%8s %8s %8s %22s %7s %14s %12s"
          % ("kcA", "kcB", "kbB", "label", "n BP", "Ap invariant", "spread"))
    nbreak = nfork = ntrans = 0
    worst_spread = 0.0
    for i, s in enumerate(out.samples):
        nbp = sum(1 for e in s["events"] if e["type"] == "BP_pitchfork")
        ntc = sum(1 for e in s["events"] if e["type"] == "BP_transcritical")
        nfork += nbp
        ntrans += ntc
        v = []
        for b in s["branches"]:
            m = np.abs(b["x"][:, iA] - b["x"][:, iApp]) > 1e-3
            v.extend(b["x"][m, iAp])
        if not v:
            print("%8.4f %8.4f %8.4f %22s %7d %14s %12s"
                  % (out.X[i, 0], out.X[i, 1], out.X[i, 2], out.label[i], nbp + ntc, "-", "-"))
        else:
            nbreak += 1
            spread = float(np.max(v) - np.min(v))
            worst_spread = max(worst_spread, spread)
            print("%8.4f %8.4f %8.4f %22s %7d %14.6f %12.2e"
                  % (out.X[i, 0], out.X[i, 1], out.X[i, 2], out.label[i], nbp + ntc,
                     float(np.mean(v)), spread))

    print("\nsamples whose symmetry breaks (asymmetric states found): %d of %d"
          % (nbreak, len(out.label)))
    print("branch points classified as pitchforks   : %d" % nfork)
    print("branch points classified as transcritical: %d  "
          "(a reflection symmetry forbids these: expected 0)" % ntrans)
    if nbreak:
        print("largest spread of Ap along an asymmetric branch: %.2e "
              "(an invariant: expected ~0)" % worst_spread)

    report(out, (0, 1), EX.file("figures", "lhs05_symmetry_report.png"))


if __name__ == "__main__":
    main()
