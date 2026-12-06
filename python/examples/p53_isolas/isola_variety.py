"""Independent check of the isola variety of system (1) of Xu et al. (2026): points where an isola is born
(F = 0, det J = 0, w^T dF/dalpha0 = 0 with w the left null vector of J), solved by Newton's method
(scipy fsolve) from a grid of starting points for each alpha1. Compared with eq. (5) of the article.
The same check as isola_variety.m of the MATLAB version.
Run:  python isola_variety.py     (console output saved in python/logs/p53_isolas/isola_variety/)
Authors: Alka Singh, Guturu L. Harika, Krishnamachari Sriram
"""
import os, sys
sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", ".."))   # the python/ folder (it holds the bifkit folder)
import numpy as np
import bifkit as bk
EX = bk.example("p53_isolas", "isola_variety")
from scipy.optimize import fsolve
g1, g2, k1, a2, k2 = 0.01, 0.0016, 4.0, 2.5, 2.0          # parameter set (6)


def F(x, y, a0, a1, g3):
    return np.array([a0 - g1*x*y - g2*x, a1*x**4/(k1+x**4) - a2*x*y/(k2+y**2) - g3*y])


def J(x, y, a0, a1, g3):
    gx = 4*a1*k1*x**3/(k1+x**4)**2 - a2*y/(k2+y**2)
    gy = a2*x*(y**2-k2)/(k2+y**2)**2 - g3
    return np.array([[-g1*y-g2, -g1*x], [gx, gy]])


def eqs(u, a1):
    x, y, a0, g3 = u
    A = J(x, y, a0, a1, g3)
    # w = (-A[1,0], A[0,0]) gives w^T A = (0, det A): the left null vector where det A = 0;
    # dF/dalpha0 = (1, 0), so the third condition w^T dF/dalpha0 = 0 is -A[1,0] = 0
    return np.r_[F(x, y, a0, a1, g3), np.linalg.det(A), -A[1, 0]]


A1S = [1.2, 1.5, 1.6, 2.0, 2.4, 2.8]
for a1 in A1S:
    rows = set()
    for x0 in (1.0, 2.0, 3.0):
        for y0 in np.linspace(1.6, 30, 60):
            for g30 in (0.02, 0.05, 0.1, 0.15, 0.25):
                a00 = (g1*y0 + g2)*x0
                sol, info, ier, msg = fsolve(eqs, [x0, y0, a00, g30], args=(a1,), full_output=True, xtol=1e-13)
                if ier == 1 and np.all(sol > 0) and np.max(np.abs(eqs(sol, a1))) < 1e-10:
                    rows.add(tuple(np.round(sol, 5)))
    for r in sorted(rows, key=lambda r: r[3]):
        print("a1=%.2f  x=%.5f y=%.5f a0=%.5f g3=%.5f" % ((a1,) + r))
# eq. (5): gamma3 at given alpha1 on the curve of the article
y = np.linspace(np.sqrt(2) + 1e-9, 40, 200000)
A1 = 13.1447*y**5/((y**2+2)**2.25*(y**2-0.285714)**0.75)
G3 = 5.75082*(y**2-2)*(y**2-0.285714)**0.25/(y**2+2)**2.25
for a1 in A1S:
    s = np.where(np.diff(np.sign(A1 - a1)))[0]
    print("eq.(5) a1=%.2f: g3 = %s, y = %s" % (a1, " ".join("%.5f" % v for v in G3[s]), " ".join("%.4f" % v for v in y[s])))
