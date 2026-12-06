"""Models of Ramesh & Krishnan (eLife 2021, 10:e65358), Appendix 1, mass action, dimensionless.
Unlisted binding/unbinding/catalytic constants are 1 (the paper lists only the values that differ).
Authors: Alka Singh, Guturu L. Harika, Krishnamachari Sriram
"""
import os, sys
sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), '..', '..'))
import bifkit as bk

ORDERED = """
# ordered distributive double-site phosphorylation, common kinase K and phosphatase P (eq. 1-2)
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
par k1=1, k2=1, k3=1, k4=1, kb1=1, kb2=1, kb3=1, kb4=1, kub1=1, kub2=1, kub3=1, kub4=1
aux Aends = A + App
par ATotal=1, KTotal=1, PTotal=1
init A=1, Ap=0.1, App=0.1, AK=0.01, ApK=0.01, AppP=0.01, ApP=0.01, K=0.1, P=0.1
"""

SYSTEM1 = """
# random distributive DSP, common kinase K, common phosphatase P (system 1, eq. 3-4)
A00'  = -kb1*A00*K - ab1*A00*K + kub1*A00K1 + aub1*A00K2 + a4*A10P + k4*A01P
A10'  = -ab2*A10*K - ab4*A10*P + a1*A00K2 + aub2*A10K + aub4*A10P + a3*A11P2
A01'  = -kb2*A01*K - kb4*A01*P + k1*A00K1 + kub2*A01K + kub4*A01P + k3*A11P1
A11'  = -kb3*A11*P - ab3*A11*P + a2*A10K + k2*A01K + kub3*A11P1 + aub3*A11P2
A00K1' = kb1*A00*K - (kub1 + k1)*A00K1
A01K'  = kb2*A01*K - (kub2 + k2)*A01K
A00K2' = ab1*A00*K - (aub1 + a1)*A00K2
A10K'  = ab2*A10*K - (aub2 + a2)*A10K
A11P1' = kb3*A11*P - (kub3 + k3)*A11P1
A01P'  = kb4*A01*P - (kub4 + k4)*A01P
A11P2' = ab3*A11*P - (aub3 + a3)*A11P2
A10P'  = ab4*A10*P - (aub4 + a4)*A10P
K' = -kb1*A00*K + (k1 + kub1)*A00K1 - ab1*A00*K + (aub1 + a1)*A00K2 - ab2*A10*K + (aub2 + a2)*A10K - kb2*A01*K + (k2 + kub2)*A01K
P' = -kb3*A11*P + (kub3 + k3)*A11P1 - ab3*A11*P + (aub3 + a3)*A11P2 - ab4*A10*P + (aub4 + a4)*A10P - kb4*A01*P + (kub4 + k4)*A01P
total ATotal = A00 + A10 + A01 + A11 + A00K1 + A01K + A00K2 + A10K + A11P1 + A10P + A11P2 + A01P
total KTotal = K + A00K1 + A10K + A00K2 + A01K
total PTotal = P + A11P1 + A10P + A11P2 + A01P
par k1=1, k2=1, k3=1, k4=1, a1=1, a2=1, a3=1, a4=1
par kb1=1, kb2=1, kb3=1, kb4=1, ab1=1, ab2=1, ab3=1, ab4=1
par kub1=1, kub2=1, kub3=1, kub4=1, aub1=1, aub2=1, aub3=1, aub4=1
aux Apartial = A01 + A10
aux Aends = A00 + A11
par ATotal=1, KTotal=1, PTotal=1
init A00=1, A10=0.1, A01=0.1, A11=0.1, A00K1=0.01, A01K=0.01, A00K2=0.01, A10K=0.01
init A11P1=0.01, A01P=0.01, A11P2=0.01, A10P=0.01, K=0.5, P=0.5
"""

SYSTEM3 = """
# random distributive DSP, separate kinases K1, K2 and phosphatases P1, P2 (system 3, eq. 7-8)
# A00 -K1-> A01 (k1), A01 -K2-> A11 (k2), A11 -P2-> A01 (k3), A01 -P1-> A00 (k4)
# A00 -K2-> A10 (a1), A10 -K1-> A11 (a2), A11 -P1-> A10 (a3), A10 -P2-> A00 (a4)
A00' = -kb1*A00*K1 - ab1*A00*K2 + kub1*A00K1 + aub1*A00K2 + k4*A01P1 + a4*A10P2
A01' = -kb2*A01*K2 - kb4*A01*P1 + k1*A00K1 + kub2*A01K2 + kub4*A01P1 + k3*A11P2
A10' = -ab2*A10*K1 - ab4*A10*P2 + a1*A00K2 + aub2*A10K1 + aub4*A10P2 + a3*A11P1
A11' = -ab3*A11*P1 - kb3*A11*P2 + k2*A01K2 + a2*A10K1 + aub3*A11P1 + kub3*A11P2
A00K1' = kb1*A00*K1 - (k1 + kub1)*A00K1
A01K2' = kb2*A01*K2 - (k2 + kub2)*A01K2
A11P2' = kb3*A11*P2 - (k3 + kub3)*A11P2
A01P1' = kb4*A01*P1 - (k4 + kub4)*A01P1
A00K2' = ab1*A00*K2 - (a1 + aub1)*A00K2
A10K1' = ab2*A10*K1 - (a2 + aub2)*A10K1
A11P1' = ab3*A11*P1 - (a3 + aub3)*A11P1
A10P2' = ab4*A10*P2 - (a4 + aub4)*A10P2
K1' = -kb1*A00*K1 + (k1 + kub1)*A00K1 - ab2*A10*K1 + (a2 + aub2)*A10K1
K2' = -ab1*A00*K2 + (a1 + aub1)*A00K2 - kb2*A01*K2 + (k2 + kub2)*A01K2
P1' = -ab3*A11*P1 + (a3 + aub3)*A11P1 - kb4*A01*P1 + (k4 + kub4)*A01P1
P2' = -kb3*A11*P2 + (k3 + kub3)*A11P2 - ab4*A10*P2 + (a4 + aub4)*A10P2
total ATotal = A00 + A10 + A01 + A11 + A00K1 + A01K2 + A11P2 + A01P1 + A00K2 + A10K1 + A11P1 + A10P2
total K1Total = K1 + A00K1 + A10K1
total K2Total = K2 + A00K2 + A01K2
total P1Total = P1 + A11P1 + A01P1
total P2Total = P2 + A10P2 + A11P2
par k1=1, k2=1, k3=1, k4=1, a1=1, a2=1, a3=1, a4=1
par kb1=1, kb2=1, kb3=1, kb4=1, ab1=1, ab2=1, ab3=1, ab4=1
par kub1=1, kub2=1, kub3=1, kub4=1, aub1=1, aub2=1, aub3=1, aub4=1
aux Apartial = A01 + A10
aux Aends = A00 + A11
par ATotal=1, K1Total=1, K2Total=1, P1Total=1, P2Total=1
init A00=1, A10=0.1, A01=0.1, A11=0.1, A00K1=0.01, A01K2=0.01, A11P2=0.01, A01P1=0.01
init A00K2=0.01, A10K1=0.01, A11P1=0.01, A10P2=0.01, K1=0.5, K2=0.5, P1=0.5, P2=0.5
"""

MIXED2 = """
# mixed random 2: distributive phosphorylation by separate kinases K1, K2, processive
# dephosphorylation by a common phosphatase P (eq. 11-12)
A00' = -kb1*A00*K1 - ab1*A00*K2 + kub1*A00K1 + aub1*A00K2 + k4*A01P + a4*A10P
A01' = -kb2*A01*K2 + k1*A00K1 + kub2*A01K2
A10' = -ab2*A10*K1 + a1*A00K2 + aub2*A10K1
A11' = -kb3*A11*P - ab3*A11*P + k2*A01K2 + a2*A10K1 + kub3*A11P1 + aub3*A11P2
A00K1' = kb1*A00*K1 - (k1 + kub1)*A00K1
A10K1' = ab2*A10*K1 - (a2 + aub2)*A10K1
A00K2' = ab1*A00*K2 - (aub1 + a1)*A00K2
A01K2' = kb2*A01*K2 - (kub2 + k2)*A01K2
A11P1' = kb3*A11*P - (kub3 + k3)*A11P1
A10P'  = -a4*A10P + a3*A11P2
A11P2' = ab3*A11*P - (aub3 + a3)*A11P2
A01P'  = -k4*A01P + k3*A11P1
K1' = -kb1*A00*K1 + (k1 + kub1)*A00K1 - ab2*A10*K1 + (a2 + aub2)*A10K1
K2' = -ab1*A00*K2 + (aub1 + a1)*A00K2 - kb2*A01*K2 + (kub2 + k2)*A01K2
P'  = -kb3*A11*P + kub3*A11P1 - ab3*A11*P + aub3*A11P2 + k4*A01P + a4*A10P
total ATotal = A00 + A10 + A01 + A11 + A00K1 + A01K2 + A00K2 + A10K1 + A11P1 + A10P + A11P2 + A01P
total K1Total = K1 + A00K1 + A10K1
total K2Total = K2 + A00K2 + A01K2
total PTotal = P + A11P1 + A10P + A11P2 + A01P
par k1=1, k2=1, k3=1, k4=1, a1=1, a2=1, a3=1, a4=1
par kb1=1, kb2=1, kb3=1, ab1=1, ab2=1, ab3=1
par kub1=1, kub2=1, kub3=1, aub1=1, aub2=1, aub3=1
aux Apartial = A01 + A10
aux Aends = A00 + A11
par ATotal=1, K1Total=1, K2Total=1, PTotal=1
init A00=1, A10=0.1, A01=0.1, A11=0.1, A00K1=0.01, A01K2=0.01, A00K2=0.01, A10K1=0.01
init A11P1=0.01, A10P=0.01, A11P2=0.01, A01P=0.01, K1=0.05, K2=0.05, P=0.1
"""


def ordered():
    # model [BIFKIT]
    return bk.Model.from_text(ORDERED, name="ordered DSP (common K, common P)")


def system1():
    # model [BIFKIT]
    return bk.Model.from_text(SYSTEM1, name="random DSP system 1 (common K, common P)")


def system3():
    # model [BIFKIT]
    return bk.Model.from_text(SYSTEM3, name="random DSP system 3 (separate K, separate P)")


def mixed2():
    # model [BIFKIT]
    return bk.Model.from_text(MIXED2, name="mixed random 2 (separate K, processive common P)")


# ---------------- parameter sets of Appendix 2 (unlisted constants = 1) ----------------------
P = {
 "Fig2A": dict(k1=0.1, k2=0.5, k3=0.1, k4=0.5, KTotal=0.1, PTotal=0.1),
 # Fig 2B lists 'KTotal = 1; k1 = 1' (the second k1 is read as PTotal = 1, required for Case 1)
 "Fig2B": dict(k1=0.1, k3=0.1, a1=0.25, a2=0.4, a3=0.25, a4=0.4, KTotal=1, PTotal=1),
 "Fig2C": dict(k1=0.1, k3=0.1, a1=0.5, a2=1.5, a3=0.5, a4=1.5, K1Total=1, P1Total=1, K2Total=1, P2Total=1),
 "Fig2D": dict(k1=2.35, k2=0.46, k3=1.86, k4=1.1, a1=2.35, a2=0.46, a3=1.86, a4=1.1,
               K1Total=1, P1Total=1, K2Total=1, P2Total=1),
 # Fig 2E lists 'K1Total = 0.1; K1Total = 0.1' (read as K1Total = K2Total = 0.1, required for Case 2)
 "Fig2E": dict(k1=2, k2=0.1, k3=0.75, a1=2, a2=0.1, a3=0.75, K1Total=0.1, K2Total=0.1, PTotal=0.2),
 "Fig3A1": dict(k1=100, k2=2, k3=0.01, k4=20, a1=0.01, a2=20, a3=100, a4=2, kb1=100, kb3=100, kb4=0.1,
                ab1=100, ab3=100, ab2=0.1, KTotal=1.25, PTotal=1.25),
 "Fig3A2": dict(k1=100, k2=2, k3=0.01, k4=20, a1=0.01, a2=20, a3=100, a4=2, kb1=100, kb3=100, kb4=0.1,
                ab1=100, ab2=0.1, ab3=100, KTotal=10, PTotal=10),
 "Fig3B1": dict(k1=150, k2=50, k3=1, k4=10, a1=1, a2=10, a3=150, a4=50, kb1=100, kb3=0.01, kb4=500,
                ab1=0.01, ab2=500, ab3=100, K1Total=1, P1Total=1, K2Total=1, P2Total=1),
 "Fig3B2": dict(k1=10, k2=1, k3=2, k4=5, a1=2, a2=5, a3=10, a4=1, K1Total=1, P1Total=1, K2Total=1, P2Total=1),
 "App2A": dict(k1=100, k2=20, k4=2, a2=2, a3=100, a4=20, kb1=100, kb3=100, ab1=100, ab3=100, KTotal=1, PTotal=1),
 "App2C": dict(k1=0.1, k3=2, k4=5, a1=2, a2=5, a3=0.1, KTotal=1, PTotal=1),
 "App7L": dict(k1=30, k2=2, k3=0.3, k4=20, a1=0.3, a2=20, a3=30, a4=2, kb1=100, kb3=100, kb4=0.1, ab1=100,
               ab2=0.1, ab3=100, KTotal=1, PTotal=1),
 "App7R": dict(k1=30, k2=2, k3=0.3, k4=20, a1=0.3, a2=20, a3=30, a4=2, kb1=100, kb3=100, kb4=0.1, ab1=100,
               ab2=0.1, ab3=100, KTotal=20, PTotal=20),
}

# symmetry maps (variable swaps) for the three cases
SYM = {
 "ordered_case1": {"A": "App", "AK": "AppP", "ApK": "ApP", "K": "P"},
 "sys1_case1": {"A00": "A11", "A00K1": "A11P1", "A01K": "A01P", "A00K2": "A11P2", "A10K": "A10P", "K": "P"},
 "sys1_case3": {"A00": "A11", "A01": "A10", "A00K1": "A11P2", "A01K": "A10P", "A00K2": "A11P1", "A10K": "A01P", "K": "P"},
 "sys3_case1": {"A00": "A11", "A00K1": "A11P2", "A01K2": "A01P1", "A00K2": "A11P1", "A10K1": "A10P2",
                "K1": "P2", "K2": "P1"},
 "sys3_case2": {"A01": "A10", "A00K1": "A00K2", "A01K2": "A10K1", "A11P2": "A11P1", "A01P1": "A10P2",
                "K1": "K2", "P1": "P2"},
 "sys3_case3": {"A00": "A11", "A01": "A10", "A00K1": "A11P1", "A01K2": "A10P2", "A00K2": "A11P2", "A10K1": "A01P1",
                "K1": "P1", "K2": "P2"},
 "mixed2_case2": {"A01": "A10", "A00K1": "A00K2", "A01K2": "A10K1", "A11P1": "A11P2", "A01P": "A10P", "K1": "K2"},
}
