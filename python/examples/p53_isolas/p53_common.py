"""Shared parts of the p53 isolas study (Xu, Zhu, Lou & Wu 2026, J. Dyn. Diff. Equat.,
doi:10.1007/s10884-025-10471-1): the two models, the two-parameter scan used by the compute scripts and
small helpers of the plot scripts. The same content as p53_model2.m, p53_model3.m, scan_loci.m, eqclass.m,
ifelse_l1.m, interp_mult.m and stab_word.m of the MATLAB version.
Authors: Alka Singh, Guturu L. Harika, Krishnamachari Sriram
"""
import os, pickle, sys
sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", ".."))   # the python/ folder (it holds the bifkit folder)
import numpy as np
import bifkit as bk


def p53_model2():
    """Two-dimensional p53-Mdm2 model, system (1) of the article, parameter set (6)."""
    # model [BIFKIT]
    return bk.Model.from_text("""
        x' = a0 - g1*x*y - g2*x
        y' = a1*x^4/(k1 + x^4) - a2*x*y/(k2 + y^2) - g3*y
        par a0=0.051, g1=0.01, g2=0.0016, a1=3, k1=4, a2=2.5, k2=2, g3=0.001
        init x=1, y=1
        """, name="p53-Mdm2 (2D)")


def p53_model3():
    """Three-dimensional p53-Mdm2-ATM model with DNA damage, system (11), parameter set (12).
    w = [Atm] = 50 - z (conservation of total ATM); pass constraints=["w"] to bk.bifurcation."""
    # model [BIFKIT]
    return bk.Model.from_text("""
        w = 50 - z
        x' = a0*z - g1*x*y - g2*x
        y' = b1 + a1*x^4/(k1 + x^4) - a2*x*y/(k2 + y^2) - g3*y
        z' = b2 + be1*z*w/(k3 + w) - be2/(k4 + k5)*z/(k6 + z)
        par a0=0.4, g1=0.01, g2=0.0016, a1=2, k1=4, a2=2.5, k2=2, g3=0.05, b1=0.00235, b2=0.0001
        par be1=1, k3=0.05, k4=0.38, k5=0.6, be2=50, k6=50
        init x=1, y=1, z=1
        """, name="p53-Mdm2-ATM (3D)")


def save(path, obj):
    """Save results (diagrams, cycle branches, tables) of a compute script; the plot scripts read them with load."""
    tmp = path + ".tmp"
    with open(tmp, "wb") as fh:
        pickle.dump(obj, fh)
    os.replace(tmp, path)                 # an interrupted run never leaves a half-written file


def load(path):
    with open(path, "rb") as fh:
        return pickle.load(fh)


def physical_events(r, kinds=("LP", "HB", "BP")):
    """The events of a diagram that satisfy the constraints of the model, in the order they were found."""
    return [e for e in r.events if e.kind in kinds and r.sys.physical(e.x, e.lam)]


def l1_of(e):
    """First Lyapunov coefficient of a Hopf point (NaN for other events)."""
    return float(e.info.get("l1", np.nan)) if isinstance(e.info, dict) else np.nan


def scan_loci(model, par, prange, second, values, pars, file, **kw):
    """Two-parameter loci of folds (LP) and Hopf points (HB) by repeated one-parameter diagrams (as
    bk.two_parameter_scan, plus the first Lyapunov coefficient and the state).
    Rows of L: [second value, kind (1 LP, 2 HB), parameter value, l1 (HB, else NaN), x(1..n)].
    Physical points only. Saves after every value to 'file' and resumes from it."""
    L = np.zeros((0, 4 + len(model.var_names))); done = []
    if file and os.path.exists(file):
        S = load(file); L, done = S["L"], list(S["done"])
    for v in np.asarray(values, float).ravel():
        if any(abs(d - v) <= 1e-12 * max(1.0, abs(v)) for d in done):
            continue
        try:
            # bifurcation diagram [BIFKIT]
            r = bk.bifurcation(model, par, prange, parameters=dict(pars, **{second: v}), **kw)
            rows = []
            for e in physical_events(r, ("LP", "HB")):
                if e.lam < prange[0] or e.lam > prange[1]:
                    continue
                rows.append([v, 1 + (e.kind == "HB"), e.lam, l1_of(e) if e.kind == "HB" else np.nan] + list(np.ravel(e.x)))
            if rows:
                L = np.vstack([L, np.array(rows, float)])
        except Exception as err:
            print("  %s = %g failed: %s" % (second, v, err))
        done.append(float(v))
        if file:
            save(file, dict(L=L, done=np.array(done)))
    return L


def shape_code(r, lab):
    """0 no folds, 1 isola, 2 mushroom, 3 other folds (for the grid of Fig 3(b))."""
    if "isola" in lab:
        return 1
    if "mushroom" in lab:
        return 2
    return 3 if any(e.kind == "LP" for e in r.events) else 0


def eqclass(ee):
    """Type of a planar equilibrium from its eigenvalues: sF/uF stable/unstable focus,
    sN/uN stable/unstable node, S saddle."""
    ee = np.asarray(ee)
    if np.any(np.abs(ee.imag) > 1e-12):
        return "sF" if np.all(ee.real < 0) else "uF"
    if np.all(ee.real < 0):
        return "sN"
    return "uN" if np.all(ee.real > 0) else "S"


def interp_mult(cy, lam, want_stable):
    """Nontrivial Floquet multiplier |mu|, period and max y at parameter lam on the part of a cycle
    branch with the requested stability, by linear interpolation between neighbouring orbits."""
    a = np.array([abs(np.ravel(m)[0]) for m in cy.multipliers])
    for i in range(len(cy.lam) - 1):
        if bool(cy.stable[i]) != want_stable or bool(cy.stable[i + 1]) != want_stable:
            continue
        if (cy.lam[i] - lam) * (cy.lam[i + 1] - lam) > 0:
            continue
        w = (lam - cy.lam[i]) / (cy.lam[i + 1] - cy.lam[i])
        mu = float(np.exp((1 - w) * np.log(a[i]) + w * np.log(a[i + 1])))
        T = (1 - w) * cy.period[i] + w * cy.period[i + 1]
        ymax = (1 - w) * cy.xmax[i, 1] + w * cy.xmax[i + 1, 1]
        return mu, T, ymax
    return np.nan, np.nan, np.nan


def stab_word(st):
    return "stable" if st else "unstable"


def vec(v, digits=6):
    """A list of numbers as text, e.g. [0.009624 0.07992]."""
    return "[" + " ".join("%.*g" % (digits, x) for x in np.ravel(v)) + "]"
