"""MAPK benchmark, step 1: the 300 parameter sets and their EXACT labels (no continuation).
Python counterpart of matlab/benchmarks/mapk/gen_exact.m with its helper files (model_constants.m,
ss_state_from_uA.m, ss_structure.m, ss_states_at.m, jac6.m, exact_labels.m, classify_branches.m), written
line by line from them, so that the benchmark runs in Python alone.

Method (exact, after Wang & Sontag 2008). At steady state of the dual futile cycle the complexes are
x3 = A*K/Km1, x4 = x1*K/Km3, x5 = x2*P/Km5, x6 = x1*P/Km7, and flux balance gives x1 = a1*u*A,
x2 = a1*a2*u^2*A with u = K/P. The two enzyme conservation laws then give A as a function of u:
        A(u) = (u - r) / (u*(alpha*u + beta)),   r = KTOT/PTOT.
Every positive steady state, for every ATOT, is one point u > 0 with A(u) > 0, and ATOT = G(u) is explicit.
Folds (LP) are the extrema of G. The admissible u-set has one or two intervals: 'main' (endpoint u = r, the
branch that starts at ATOT = 0) and 'detached' (both ends at A -> inf: a branch that begins at a fold and is
not connected to the main branch). Degenerate case alpha*r + beta = 0 (kinase/phosphatase-symmetric sets):
u = r is a branch ('sym') and A = 1/(alpha*u) a second one ('offsym'); they cross at a branch point (BP).

Run:    python gen_exact.py
Output: python/data/benchmarks/mapk/P.txt (300 x 15 parameter sets) and exact.csv (labels), read by
        run_bifkit.py and compare.py. The Latin hypercube designs are bifkit.lhs (same generator and seeds
        as MATLAB bk_lhs: seeds 1, 2 and 7).
Authors: Alka Singh, Guturu L. Harika, Krishnamachari Sriram
"""
import os, sys
HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.join(HERE, "..", ".."))   # the python/ folder (it holds the bifkit folder)
import numpy as np
from scipy.optimize import fminbound, brentq
import bifkit as bk

NAMES = ['LP_ONLY_S-shaped', 'LP_ONLY_Z-shaped', 'BP_ONLY', 'LP_BP_LPgreaterBP', 'LP_BP_LPlessBP',
         'NO_SING_biphasic', 'LP_DETACHED', 'NO_SING_monotone', 'OTHER']


def model_constants(P):
    """Michaelis constants and reduction coefficients. P = [ATOT KTOT PTOT k1 k11 k2 k3 k33 k4 k5 k55 k6 k7 k77 k8]."""
    C = dict(KTOT=P[1], PTOT=P[2])
    k1, k11, k2, k3, k33, k4, k5, k55, k6, k7, k77, k8 = P[3:15]
    C["Km1"] = (k11 + k2) / k1      # A  + K <-> x3 -> x1 + K
    C["Km3"] = (k33 + k4) / k3      # x1 + K <-> x4 -> x2 + K
    C["Km5"] = (k55 + k6) / k5      # x2 + P <-> x5 -> x1 + P
    C["Km7"] = (k77 + k8) / k7      # x1 + P <-> x6 -> A  + P
    C["a1"] = k2 * C["Km7"] / (k8 * C["Km1"])
    C["a2"] = k4 * C["Km5"] / (k6 * C["Km3"])
    C["r"] = C["KTOT"] / C["PTOT"]
    C["alpha"] = C["r"] * C["a1"] * C["a2"] / C["Km5"] - C["a1"] / C["Km3"]
    C["beta"] = C["r"] * C["a1"] / C["Km7"] - 1 / C["Km1"]
    C["ustar"] = -C["beta"] / C["alpha"] if C["alpha"] != 0 else np.inf
    return C


def ss_state_from_uA(u, A, C):
    """Steady state (6 x n) and its ATOT from (u = K/P, A)."""
    u = np.atleast_1d(np.asarray(u, float)); A = np.atleast_1d(np.asarray(A, float))
    with np.errstate(all="ignore"):
        K = C["KTOT"] / (1 + A / C["Km1"] + C["a1"] * u * A / C["Km3"])
        Pf = K / u
        x1 = C["a1"] * u * A
        x2 = C["a1"] * C["a2"] * u ** 2 * A
        x3 = A * K / C["Km1"]
        x4 = x1 * K / C["Km3"]
        x5 = x2 * Pf / C["Km5"]
        x6 = x1 * Pf / C["Km7"]
        X = np.vstack([x1, x2, x3, x4, x5, x6])
        G = A + X.sum(axis=0)
    return X, G


def jac6(x, P):
    """Jacobian of the six-variable dual futile cycle (counts the stable steady states)."""
    ATOT, KTOT, PTOT, k1, k11, k2, k3, k33, k4, k5, k55, k6, k7, k77, k8 = P
    s = np.sum(x) - ATOT; cK = x[2] + x[3] - KTOT; cP = x[4] + x[5] - PTOT
    return np.array([
        [k3 * cK + k7 * cP, 0, k2 + x[0] * k3, k33 + x[0] * k3, k6 + x[0] * k7, k77 + x[0] * k7],
        [0, k5 * cP, 0, k4, k55 + x[1] * k5, x[1] * k5],
        [k1 * cK, k1 * cK, k1 * s - k11 - k2 + k1 * cK, k1 * s + k1 * cK, k1 * cK, k1 * cK],
        [-k3 * cK, 0, -x[0] * k3, -k4 - k33 - x[0] * k3, 0, 0],
        [0, -k5 * cP, 0, 0, -k6 - k55 - x[1] * k5, -x[1] * k5],
        [-k7 * cP, 0, 0, 0, -x[0] * k7, -k8 - k77 - x[0] * k7]])


def _u_to_A(u, du_r, du_s, C):
    with np.errstate(all="ignore"):
        if C["alpha"] != 0:
            return du_r / (u * C["alpha"] * du_s)
        return du_r / (u * C["beta"])


def _interval_map(z, lo, hi, C):
    """z in R -> u in (lo, hi), keeping the distance to the nearer endpoint exact, so that the singular
    factors (u - r) and (u - u*) are computed without cancellation."""
    z = np.atleast_1d(np.asarray(z, float))
    u = np.zeros_like(z); du_r = np.zeros_like(z); du_s = np.zeros_like(z)
    with np.errstate(all="ignore"):
        if np.isfinite(hi):
            L = hi - lo
            neg = z <= 0
            d = L / (1 + np.exp(-z[neg]))            # distance from lo
            u[neg] = lo + d; du_r[neg] = (lo - C["r"]) + d; du_s[neg] = (lo - C["ustar"]) + d
            d = L / (1 + np.exp(z[~neg]))            # distance from hi
            u[~neg] = hi - d; du_r[~neg] = (hi - C["r"]) - d; du_s[~neg] = (hi - C["ustar"]) - d
        else:
            d = lo * np.exp(z)
            u = lo + d; du_r = (lo - C["r"]) + d; du_s = (lo - C["ustar"]) + d
    return u, _u_to_A(u, du_r, du_s, C)


def _G_of_z(z, bmap, C):
    u, A = bmap(z)
    return float(ss_state_from_uA(u, A, C)[1][0])


def ss_structure(P, ATOT_min=0.0, ATOT_max=1e4, N=6000):
    """Complete steady-state structure of the dual futile cycle as a function of ATOT (see the header)."""
    C = model_constants(P)
    S = dict(opts=dict(ATOT_min=ATOT_min, ATOT_max=ATOT_max, N=N), constants=C)
    S["degenerate"] = abs(C["alpha"] * C["r"] + C["beta"]) <= 1e-9 * (abs(C["alpha"]) * C["r"] + abs(C["beta"]))
    # ---- branches
    br = []
    if not S["degenerate"]:
        cands = [0.0, C["r"]]
        if C["alpha"] != 0:
            us = -C["beta"] / C["alpha"]
            if us > 0 and np.isfinite(us):
                cands.append(us)
        edges = list(np.unique(cands)) + [np.inf]
        for j in range(len(edges) - 1):
            lo, hi = edges[j], edges[j + 1]
            mid = (lo + hi) / 2 if np.isfinite(hi) else 2 * lo + 1
            Amid = float(np.atleast_1d(_u_to_A(mid, mid - C["r"], mid - C["ustar"], C))[0])
            if not (Amid > 0 and np.isfinite(Amid)):
                continue
            t = "main" if (lo == C["r"] or hi == C["r"]) else "detached"
            br.append(dict(type=t, map=(lambda z, lo=lo, hi=hi: _interval_map(z, lo, hi, C)), z=np.linspace(-40, 40, N)))
    else:
        Asc = max(C["KTOT"], C["PTOT"])                # symmetric branch: u = r, A free
        br.append(dict(type="sym", z=np.linspace(-40, 25, N),
                       map=lambda z: (C["r"] + 0 * np.atleast_1d(np.asarray(z, float)), Asc * np.exp(np.atleast_1d(np.asarray(z, float))))))
        if C["alpha"] > 0:
            br.append(dict(type="offsym", z=np.linspace(-40, 40, N),
                           map=lambda z: (C["r"] * np.exp(np.atleast_1d(np.asarray(z, float))),
                                          1.0 / (C["alpha"] * C["r"] * np.exp(np.atleast_1d(np.asarray(z, float)))))))
    for b in br:
        u, A = b["map"](b["z"])
        X, G = ss_state_from_uA(u, A, C)
        with np.errstate(all="ignore"):
            ok = np.isfinite(G) & (G > 0) & np.all(np.isfinite(X), axis=0) & np.all(X >= 0, axis=0)
        b["z"] = b["z"][ok]; b["ATOT"] = G[ok]; b["X"] = X[:, ok]
    S["branch"] = br
    # ---- folds (extrema of ATOT along each branch) and branch points
    Gcap = 10 * ATOT_max
    folds = []
    for i, b in enumerate(br):
        G, z = b["ATOT"], b["z"]
        if len(G) < 3:
            continue
        sg = np.sign(np.diff(G))
        for m in range(1, len(sg)):
            if sg[m] == 0 or sg[m - 1] == 0 or sg[m] == sg[m - 1]:
                continue
            if G[m] > Gcap:
                continue
            kind, s = ("min", 1.0) if sg[m - 1] < 0 else ("max", -1.0)
            zf = fminbound(lambda zz: s * _G_of_z(zz, b["map"], C), z[m - 1], z[m + 1], xtol=1e-12)
            uf, Af = b["map"](zf)
            if b["type"] == "offsym" and abs(uf[0] - C["r"]) < 1e-6 * C["r"]:
                continue                               # the extremum at the symmetric point is the BP, not a fold
            xf, Gf = ss_state_from_uA(uf, Af, C)
            folds.append(dict(ATOT=float(Gf[0]), x=xf[:, 0], branch=i, kind=kind))
    S["folds_all"] = folds
    S["folds"] = [f for f in folds if ATOT_min <= f["ATOT"] <= ATOT_max]
    bp = []
    if S["degenerate"] and C["alpha"] > 0:
        xb, Gb = ss_state_from_uA(C["r"], 1 / (C["alpha"] * C["r"]), C)
        bp.append(dict(ATOT=float(Gb[0]), x=xb[:, 0]))
    S["bp_all"] = bp
    S["bp"] = [b for b in bp if ATOT_min <= b["ATOT"] <= ATOT_max]
    dfa = np.inf
    for i, b in enumerate(br):
        if b["type"] == "detached" and len(b["ATOT"]):
            dfa = min([dfa] + [f["ATOT"] for f in folds if f["branch"] == i] + [b["ATOT"].min()])
    S["detached_fold_ATOT"] = dfa
    S["has_detached"] = bool(ATOT_min <= dfa <= ATOT_max)
    # ---- count steady states and stable ones between critical points
    crit = np.array([ATOT_min, ATOT_max] + [f["ATOT"] for f in folds] + [b["ATOT"] for b in bp])
    crit = np.unique(crit[(crit >= ATOT_min) & (crit <= ATOT_max)])
    iv = []
    for j in range(len(crit) - 1):
        a1, a2 = crit[j], crit[j + 1]
        a = np.sqrt(a1 * a2) if a1 > 0 else a2 / 2
        Xs = ss_states_at(S, a)
        Pa = np.array(P, float); Pa[0] = a
        nst = sum(np.max(np.linalg.eigvals(jac6(x, Pa)).real) < 0 for x in Xs)
        iv.append([a1, a2, len(Xs), nst])
    iv = np.array(iv, float).reshape(-1, 4)
    S["intervals"] = iv
    S["max_ss"] = int(iv[:, 2].max()) if len(iv) else 0
    S["multistationary"] = bool(len(iv) and np.any(iv[:, 2] >= 3))
    S["bistable"] = bool(len(iv) and np.any(iv[:, 3] >= 2))
    return S


def ss_states_at(S, a):
    """All positive steady states at ATOT = a (list of 6-vectors)."""
    C = S["constants"]; Xs = []
    for b in S["branch"]:
        G, z = b["ATOT"], b["z"]
        h = G - a
        for m in np.nonzero(h[:-1] * h[1:] < 0)[0]:
            zr = brentq(lambda zz: _G_of_z(zz, b["map"], C) - a, z[m], z[m + 1], xtol=1e-14)
            u, A = b["map"](zr)
            Xs.append(ss_state_from_uA(u, A, C)[0][:, 0])
    return Xs


def _is_biphasic(S):
    """One interior maximum of x2 along the main branch, ordered by ATOT, inside the window."""
    for b in S["branch"]:
        if b["type"] not in ("main", "sym"):
            continue
        sel = (b["ATOT"] >= S["opts"]["ATOT_min"]) & (b["ATOT"] <= S["opts"]["ATOT_max"])
        a, x2 = b["ATOT"][sel], b["X"][1, sel]
        if len(a) < 5:
            return False
        x2 = x2[np.argsort(a, kind="stable")]
        d = np.diff(x2)
        d = d[np.abs(d) > 1e-9 * np.max(np.abs(x2))]
        return int(np.sum((d[:-1] > 0) & (d[1:] < 0))) == 1
    return False


def exact_labels(S):
    """Class (1-9, as classify_branches.m) from the exact structure. Returns (class, LP list, BP list);
    LP entries: (ATOT, x2, branch type), in the order of S['folds']."""
    LP = [(f["ATOT"], f["x"][1], S["branch"][f["branch"]]["type"]) for f in S["folds"]]
    BP = [(b["ATOT"], b["x"][1], "sym") for b in S["bp"]]
    lpm = [p for p in LP if p[2] in ("main", "sym")]
    lpd = [p for p in LP if p[2] == "detached"]
    if BP and LP:
        c = 4 if np.mean([p[1] for p in LP]) > np.mean([b[1] for b in BP]) else 5
    elif BP:
        c = 3
    elif len(lpm) >= 2:
        s = sorted(lpm, key=lambda p: p[0])
        c = 1 if s[0][1] > s[1][1] else 2
    elif lpd and not lpm:
        c = 7
    elif LP:
        c = 9
    else:
        c = 6 if _is_biphasic(S) else 8
    return c, LP, BP


def design():
    """The 300 parameter sets (as gen_exact.m): 120 S-dominant, 120 Z-dominant, 60 symmetric."""
    Z = [[10, 100], [100, 500], [1e-1, 1e1], [1e-3, 1e-1], [1e-3, 1e-1], [1e-1, 1e1], [1e-3, 1e-1], [1e-1, 1e1],
         [1e-3, 1e-2], [1e-3, 1e1], [1e-3, 1e-1], [1e-3, 1e1], [1e-3, 1e1], [1e-1, 1e1]]
    Sb = [[100, 500], [10, 100], [1e-3, 1e-2], [1e-3, 1e1], [1e-3, 1e-1], [1e-3, 1], [1e-3, 1e1], [1e-1, 1e1],
          [1e-1, 1e1], [1e-3, 1e-1], [1e-3, 1e-1], [1e-1, 1e1], [1e-3, 1e-1], [1e-3, 1e1]]
    W = [[10, 500], [10, 500]] + [[1e-3, 1e1]] * 12
    P, tag = [], []
    for name, n, seed, B in (("S", 120, 1, Sb), ("Z", 120, 2, Z), ("SYM", 60, 7, W)):
        # Latin-hypercube sample of the parameter ranges (same generator and seed in MATLAB) [BIFKIT]
        X = np.array(bk.lhs(n, B, log=[True] * 14, seed=seed)[0], float)
        if name == "SYM":      # symmetric pairs, k5 and k55 sampled freely (keeps alpha*r + beta = 0 -> BP sets)
            X[:, 1] = X[:, 0]; X[:, 8] = X[:, 2]; X[:, 10] = X[:, 4]; X[:, 11] = X[:, 5]; X[:, 12] = X[:, 6]; X[:, 13] = X[:, 7]
        P.append(np.c_[np.full(n, 0.1), X]); tag += [name] * n
    return np.vstack(P), tag


def _g8(v):
    """A number as MATLAB's %.8g."""
    return "%.8g" % v


def main():
    EX = bk.example("benchmarks", "mapk", log="gen_exact")
    P, tag = design()
    with open(EX.file("data", "exact.csv"), "w", encoding="utf-8") as fid:
        fid.write("idx,set,class,label,n_LP,LP_ATOT,LP_type,n_BP,BP_ATOT,has_detached,max_ss,bistable\n")
        for i in range(len(P)):
            S = ss_structure(P[i], ATOT_min=0, ATOT_max=1e4, N=6000)
            c, LP, BP = exact_labels(S)
            fid.write("%d,%s,%d,%s,%d,%s,%s,%d,%s,%d,%d,%d\n" % (
                i + 1, tag[i], c, NAMES[c - 1], len(LP), "".join(_g8(p[0]) + ";" for p in LP) or ";", ";".join(p[2] for p in LP),   # an empty list is written ";" (as MATLAB sprintf)
                len(BP), "".join(_g8(b[0]) + ";" for b in BP) or ";", S["has_detached"], S["max_ss"], S["bistable"]))
    np.savetxt(EX.file("data", "P.txt"), P, fmt="%.12g", delimiter=",")
    print("wrote %s and %s (%d parameter sets)" % (EX.file("data", "P.txt"), EX.file("data", "exact.csv"), len(P)))


if __name__ == "__main__":
    main()
