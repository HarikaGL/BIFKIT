"""The ppMISA network (OR gate) of Das & Barik, and the exact "inverse" analysis of it.

Python version of matlab/examples/tutorial/ppmisa/*.m, used by the LHS examples lhs09 and lhs12 and by
tutorial steps 9 and 10. Same model, same 19-parameter order, same published sets, same naming rules, so
a sample analysed here and in MATLAB gets the same name.

    setup()              -> Setup: model, names, published sets, LHS spec, struct(v)
    force(B, S, v)       -> reduced 1-D force f(B;S) (A eliminated exactly) and df/dB
    inverse(v, ...)      -> exact steady-state set as the zero curve of f, folds by Newton
    signature(...)       -> Barik-style signature of a diagram
    name(sig)            -> switch name ('Msh', 'Is', 'InIs', 'InMsh', ...)
    potential(v, ...)    -> pseudo-potential method (grid in S and B)
    from_bifkit(res)     -> switch name of a bifkit diagram
    run_block, merge_blocks, compare_report, diagnose -> the three methods on a Latin hypercube design (step 10)
Model reference: ppMISA network, Das and Barik, iScience 26:106379 (2023)
Authors: Alka Singh, Guturu L. Harika, Krishnamachari Sriram
"""
import os
import sys
import time

import numpy as np

sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", ".."))   # the python/ folder (it holds the bifkit folder)
import bifkit as bk  # noqa: E402

PPMISA_TEXT = """H(x,J,n) = (x/J)^n/(1+(x/J)^n)
A' = ga0 + gas*H(S,Jas,nas) + gab*(1-H(B,Jab,nab)) - gma*A
B' = gb0 + gbs*H(S,Jbs,nbs) + gba*(1-H(A,Jba,nba)) + gbb*H(B,Jbb,nbb) - gmb*B
par S=1, ga0=5, gas=50, gab=50, gb0=5, gbs=50, gba=50, gbb=50, Jas=100, Jbs=100, Jab=1500, Jba=1000, Jbb=1000
par nas=2, nbs=2, nab=2, nba=2, nbb=2, gma=0.05, gmb=0.05
init A=100, B=100"""

NAMES = ("ga0 gas gab gb0 gbs gba gbb Jas Jbs Jab Jba Jbb "
         "nas nbs nab nba nbb gma gmb").split()

# Barik's four published noncanonical switches: (our name, parameter vector, his label)
PUBLISHED = [
    ("Mushroom", [6.728, 69.71, 19.976, 9.016, 85.426, 84.17, 26.728, 206.145, 49.66, 1474.3,
                  689.8, 1647.3, 7, 9, 4, 7, 3, 0.022, 0.078], "Msh"),
    ("Isola", [8.626, 87.121, 26.57, 6.502, 68.618, 69.619, 83.937, 527.36, 140.48, 1344.7,
               261.91, 1702.2, 10, 7, 6, 1, 10, 0.052, 0.087], "Is"),
    ("Inverted isola", [4.94, 67.83, 17.59, 6.58, 54.04, 83.35, 95.88, 50.72, 177.13, 6214.3,
                        1068.3, 740.86, 6, 8, 7, 9, 4, 0.0422, 0.071], "InIs"),
    ("Inverted mushroom", [9.598, 51.036, 80.269, 2.798, 99.061, 80.335, 32.922, 43.718, 83.546,
                           1233.4, 1152.2, 425.716, 8, 8, 2, 3, 7, 0.053, 0.081], "InMsh"),
]

SPEC = [("ga0", (1, 10), "lin"), ("gas", (1, 100), "lin"), ("gab", (1, 100), "lin"),
        ("gb0", (1, 10), "lin"), ("gbs", (1, 100), "lin"), ("gba", (1, 100), "lin"),
        ("gbb", (1, 100), "lin"), ("Jas", (15, 670), "log"), ("Jbs", (15, 670), "log"),
        ("Jab", (380, 8600), "log"), ("Jba", (200, 6200), "log"), ("Jbb", (200, 6200), "log"),
        ("nas", (1, 10), "int"), ("nbs", (1, 10), "int"), ("nab", (1, 10), "int"),
        ("nba", (1, 10), "int"), ("nbb", (1, 10), "int"), ("gma", (0.01, 0.1), "lin"),
        ("gmb", (0.01, 0.1), "lin")]


class Setup(object):
    """Container mirroring MATLAB's ppm_setup() struct."""

    def __init__(self):
        # model [BIFKIT]
        self.model = bk.Model.from_text(PPMISA_TEXT, name="ppMISA (OR)")
        self.names = list(NAMES)
        self.published = list(PUBLISHED)
        self.spec = list(SPEC)

    def struct(self, v):
        # bifurcation diagram [BIFKIT]
        """Parameter vector in Barik order -> dict for bk.bifurcation(parameters=...)."""
        return {n: float(x) for n, x in zip(self.names, v)}


def setup():
    return Setup()


# ----------------------------------------------------------------------------------------------
# reduced force: A is eliminated with its exact quasi-steady state
# ----------------------------------------------------------------------------------------------
def _h(x, J, n):
    return (x / J) ** n / (1.0 + (x / J) ** n)


def _dh(x, J, n):
    return n * (x / J) ** (n - 1) / J / (1.0 + (x / J) ** n) ** 2


def force(B, S, v, derivative=False):
    """Reduced one-dimensional force f(B;S) of ppMISA, and df/dB when asked.

    A' = 0 is solved exactly for A, so the steady states of the 2-variable model are exactly the
    zeros of f. Because dA'/dA = -gma < 0, a state is stable when df/dB < 0.
    """
    (ga0, gas, gab, gb0, gbs, gba, gbb, Jas, Jbs, Jab, Jba, Jbb,
     nas, nbs, nab, nba, nbb, gma, gmb) = [float(q) for q in v]
    B = np.asarray(B, float)
    S = np.asarray(S, float)
    A = (ga0 + gas * _h(S, Jas, nas) + gab * (1.0 - _h(B, Jab, nab))) / gma
    f = (gb0 + gbs * _h(S, Jbs, nbs) + gba * (1.0 - _h(A, Jba, nba))
         + gbb * _h(B, Jbb, nbb) - gmb * B)
    if not derivative:
        return f
    dA = -gab * _dh(B, Jab, nab) / gma
    fB = -gba * _dh(A, Jba, nba) * dA + gbb * _dh(B, Jbb, nbb) - gmb
    return f, fB


# ----------------------------------------------------------------------------------------------
# exact steady-state set: the zero contour of f in the (log B, log S) plane
# ----------------------------------------------------------------------------------------------
def _fold_newton(z, v):
    """Newton on g(lnB, lnS) = [f, B*df/dB] = 0 with a finite-difference Jacobian."""
    def g(zz):
        f, fB = force(np.exp(zz[0]), np.exp(zz[1]), v, derivative=True)
        return np.array([float(f), float(fB) * np.exp(zz[0])])

    z = np.array(z, float)
    for _ in range(40):
        gz = g(z)
        h = 1e-7
        J = np.column_stack([(g(z + [h, 0]) - gz) / h, (g(z + [0, h]) - gz) / h])
        try:
            dz = -np.linalg.solve(J, gz)
        except np.linalg.LinAlgError:
            return np.array([np.nan, np.nan])
        if not np.all(np.isfinite(dz)):
            return np.array([np.nan, np.nan])
        z = z + dz
        if np.linalg.norm(dz) < 1e-13:
            break
    if np.linalg.norm(g(z)) > 1e-6:
        return np.array([np.nan, np.nan])
    return z


def _stable_states(v, S, Bgrid):
    """Zeros of f(.;S) with df/dB < 0, i.e. where f changes sign from + to -."""
    y = force(Bgrid, float(S), v)
    i = np.nonzero((y[:-1] > 0) & (y[1:] <= 0))[0]
    if not len(i):
        return np.array([])
    return Bgrid[i] + (Bgrid[i + 1] - Bgrid[i]) * y[i] / (y[i] - y[i + 1])


def _split_path(p):
    """Separate contour pieces of one compound Path.

    A contour level comes back as a single Path whose disconnected pieces are joined by MOVETO
    codes. Path.to_polygons() is not a safe way to recover them (it keeps only closed pieces
    intact), so the vertices are split at every MOVETO, which is exactly what MATLAB's contourc
    returns as separate curves.
    """
    V = np.asarray(p.vertices, float)
    if p.codes is None:
        return [V] if len(V) >= 3 else []
    codes = np.asarray(p.codes, int)
    starts = list(np.nonzero(codes == 1)[0])          # Path.MOVETO == 1
    if not starts or starts[0] != 0:
        starts = [0] + starts
    bounds = starts + [len(V)]
    out = []
    for a, b in zip(bounds[:-1], bounds[1:]):
        if b - a >= 3:
            out.append(V[a:b])
    return out


class Inverse(dict):
    __getattr__ = dict.__getitem__


def inverse(v, Srange=(0.01, 1000.0), nB=1500, nS=2000, jump_thr=4.0, Sfactor=3.0):
    """Exact ("S as output") steady-state analysis of ppMISA.

    S is never stepped. Every steady state has B in the bounded box
    b0 = gb0/gmb <= B <= b1 = (gb0+gbs+gba+gbb)/gmb, so the whole steady-state set is the zero
    contour of f in the (log B, log S) plane and no detached branch (isola) can be missed. Folds
    are where df/dB = 0 on that contour, each refined by Newton to machine precision.
    """
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt

    t0 = time.time()
    v = [float(q) for q in v]
    gb0, gbs, gba, gbb = v[3], v[4], v[5], v[6]
    gmb = v[18]
    b0 = gb0 / gmb
    b1 = (gb0 + gbs + gba + gbb) / gmb

    lB = np.linspace(np.log(b0 * (1 - 1e-9)), np.log(b1 * (1 + 1e-9)), nB)
    lS = np.linspace(np.log(Srange[0] / 10.0), np.log(Srange[1] * Sfactor), nS)
    LB, LS = np.meshgrid(lB, lS)
    G = force(np.exp(LB), np.exp(LS), v)

    fig = plt.figure()
    cs = plt.contour(lB, lS, G, levels=[0.0])
    paths = []
    # Matplotlib >= 3.8 exposes get_paths(); older versions use collections[0]
    if hasattr(cs, "get_paths"):
        paths = list(cs.get_paths())
    else:                                                        # pragma: no cover
        for coll in cs.collections:
            paths.extend(coll.get_paths())
    plt.close(fig)

    curves, folds = [], []
    for p in paths:
        for seg in _split_path(p):
            seg = np.asarray(seg, float)
            if len(seg) < 3:
                continue
            Bc, Sc = np.exp(seg[:, 0]), np.exp(seg[:, 1])
            _, d = force(Bc, Sc, v, derivative=True)
            curves.append(dict(S=Sc, B=Bc, stable=d < 0,
                               closed=bool(np.linalg.norm(seg[0] - seg[-1]) < 1e-9)))
            for i in np.nonzero(np.sign(d[:-1]) != np.sign(d[1:]))[0]:
                w = d[i] / (d[i] - d[i + 1])
                z0 = [seg[i, 0] * (1 - w) + seg[i + 1, 0] * w,
                      seg[i, 1] * (1 - w) + seg[i + 1, 1] * w]
                z = _fold_newton(z0, v)
                if np.all(np.isfinite(z)):
                    folds.append([np.exp(z[1]), np.exp(z[0])])     # [S, B]

    F = np.array(folds, float).reshape(-1, 2)
    if len(F):
        F = F[np.argsort(F[:, 0])]
        keep = np.ones(len(F), bool)
        for i in range(1, len(F)):                                # one fold on two contour pieces
            keep[i] = np.any(np.abs(np.log(F[i]) - np.log(F[i - 1])) > 1e-7)
        F = F[keep]

    Bgrid = np.exp(np.linspace(np.log(b0 * (1 - 1e-9)), np.log(b1 * (1 + 1e-9)), 6000))

    def stable_at(S):
        return _stable_states(v, S, Bgrid)

    SN = F[(F[:, 0] > Srange[0]) & (F[:, 0] <= Srange[1]), 0] if len(F) else np.array([])
    sig = signature(SN, stable_at, Srange, jump_thr)
    return Inverse(folds=F, SN=SN, curves=curves, sig=sig, name=name(sig),
                   stable_at=stable_at, seconds=time.time() - t0)


def signature(SN, stable_at, Srange, jump_thr=4.0):
    """Barik-style signature of a one-parameter diagram from exact fold locations."""
    SN = np.asarray(SN, float)
    SN = np.sort(SN[(SN > Srange[0]) & (SN <= Srange[1])])
    n_start = len(stable_at(Srange[0]))
    n_end = len(stable_at(Srange[1]))
    pts = np.concatenate([[Srange[0]], SN, [Srange[1]]])
    mid = (pts[:-1] + pts[1:]) / 2.0
    max_stable = max([n_start, n_end] + [len(stable_at(s)) for s in mid])

    jump = np.zeros(len(SN), bool)
    for q, s in enumerate(SN):
        others = np.concatenate([[Srange[0]], np.delete(SN, q), [Srange[1]]])
        far = others[np.abs(others - s) > 1e-12 * max(1.0, s)]
        gap = np.min(np.abs(far - s)) if len(far) else s
        dl = min(1e-4 * max(s, 1e-3), gap / 3.0)
        lo, hi = stable_at(s - dl), stable_at(s + dl)
        for _ in range(5):                               # step out until the fold has passed
            if len(lo) != len(hi):
                break
            dl = min(4 * dl, gap / 2.5)
            lo, hi = stable_at(s - dl), stable_at(s + dl)
        if not len(lo) or not len(hi):
            continue
        jump[q] = abs(lo.min() - hi.min()) > jump_thr
    return dict(n_start=n_start, n_end=n_end, max_stable=int(max_stable), SN=SN, jump=jump)


def _code(J):
    c = 0
    for q in J:
        c = 10 * c + int(q)
    return c


def name(sig):
    """Switch name of a signature, following Das & Barik's BS_switchType_189BS naming."""
    SN = np.asarray(sig["SN"], float)
    nSN = len(SN)
    J = list(np.nonzero(np.asarray(sig["jump"], bool))[0] + 1)      # 1-based, as in MATLAB
    nJ = len(J)
    if sig["max_stable"] >= 3:
        return "tristable"
    if nSN == 0:
        return "monostable" if sig["max_stable"] <= 1 else "L-Bs-R"
    L, R = sig["n_start"] > 1, sig["n_end"] > 1
    nm = ""
    if not L and not R:
        if nSN == 2:
            if nJ == 0:
                nm = "Is"
            elif nJ == 2:
                nm = "InIs"
            elif J[0] == 1:
                nm = "BsB"
            else:
                nm = "BsF"
        elif nSN == 4:
            if nJ == 0:
                nm = "DIs"
            elif nJ == 1:
                nm = ["BsB-Is", "BsF-Is", "Is-BsB", "Is-BsF"][J[0] - 1]
            elif nJ == 2:
                nm = {12: "InIs-Is", 13: "DBsB", 14: "InMsh", 23: "Msh", 24: "DBsF",
                      34: "Is-InIs"}.get(_code(J), "")
            elif nJ == 3:
                nm = {123: "InIs-BsB", 124: "InIs-BsF", 134: "BsB-InIs",
                      234: "BsF-InIs"}.get(_code(J), "")
            else:
                nm = "DInIs"
    elif L and not R and nSN == 1:
        nm = "L-BsB" if nJ == 0 else "L-BsF"
    elif R and not L and nSN == 1:
        nm = "BsF-R" if nJ == 0 else "BsB-R"
    elif L and not R and nSN == 3:
        nm = {0: "L-DIs", 1: "L-BsF-Is", 2: "L-Is-BsB", 3: "L-Is-BsF", 12: "L-Msh",
              13: "L-DBsF", 23: "L-Is-InIs", 123: "L-BsF-InIs"}.get(_code(J), "")
    elif R and not L and nSN == 3:
        nm = {0: "DIs-R", 1: "BsB-Is-R", 2: "BsF-Is-R", 3: "Is-BsB-R", 12: "InIs-Is-R",
              13: "DBsB-R", 23: "Msh-R", 123: "InIs-BsB-R"}.get(_code(J), "")
    elif L and R and nSN == 2:
        nm = {0: "L-DIs-R", 1: "L-BsF-Is-R", 2: "L-Is-BsB-R", 12: "L-Msh-R"}.get(_code(J), "")
    if not nm:
        pre = "L-" if L else ""
        suf = "-R" if R else ""
        nm = "%s[SN %d; jumps at %s]%s" % (pre, nSN, " ".join(str(q) for q in J), suf)
    return nm


# ---------------------------------------------------------------------------------------------
# Pseudo-potential method of Barik and Das (STAR Protocols 2023), as matlab/tutorial/ppmisa/ppm_potential.m
# ---------------------------------------------------------------------------------------------
def _potential_scan(v, S, dB, Bmax, keep_U=None):
    B = np.arange(0.0, Bmax + 0.5 * dB, dB)
    n = len(S); out = dict(S=np.asarray(S, float), nstab=np.zeros(n, int), nuns=np.zeros(n, int),
                           lowB=np.full(n, np.nan), stable=[None] * n, unstable=[None] * n, B=B)
    if keep_U:                                       # keep U on every kS-th S and kB-th B grid value, for plots
        kS, kB = int(round(keep_U[0])), int(round(keep_U[1]))
        out["U_S"] = out["S"][::kS]; out["U_B"] = B[::kB]; out["U"] = np.zeros((len(out["U_S"]), len(out["U_B"])))
    for j, s in enumerate(S):
        f = force(B, s, v)
        U = dB * np.concatenate([[0.0], np.cumsum(-(f[1:] + f[:-1]) / 2.0)])     # cumtrapz(-f)
        im = np.where((U[1:-1] < U[:-2]) & (U[1:-1] <= U[2:]))[0] + 1           # interior minima
        iM = np.where((U[1:-1] > U[:-2]) & (U[1:-1] >= U[2:]))[0] + 1           # interior maxima
        out["nstab"][j] = len(im); out["nuns"][j] = len(iM)
        out["stable"][j] = B[im]; out["unstable"][j] = B[iM]
        if len(im):
            out["lowB"][j] = B[im[0]]
        if keep_U and j % kS == 0:
            out["U"][j // kS] = U[::kB]
    return out


def _potential_finish(r, jump_thr, t0):
    import time
    d = np.diff(r["nuns"]); SN, jump = [], []
    dl = np.abs(np.diff(r["lowB"]))
    for q in np.nonzero(d)[0]:
        m = abs(int(d[q]))
        nb = np.delete(dl[max(0, q - 2):min(len(dl), q + 3)], np.where(dl[max(0, q - 2):min(len(dl), q + 3)] == dl[q])[0][:1])
        nb = nb if len(nb) else np.array([0.0])
        jmp = bool(dl[q] > jump_thr and dl[q] > 2 * np.nanmax(nb) + jump_thr)
        SN += [(r["S"][q] + r["S"][q + 1]) / 2.0] * m; jump += [jmp] * m
    r["SN"] = np.array(SN); r["jump"] = np.array(jump, bool)
    r["sig"] = dict(n_start=int(r["nstab"][0]), n_end=int(r["nstab"][-1]), max_stable=int(r["nstab"].max()),
                    SN=r["SN"], jump=r["jump"])
    r["name"] = name(r["sig"]); r["seconds"] = time.time() - t0
    return r


def potential(v, mode="1p", Smax=1000.0, dS=0.1, Bmax=10000.0, dB=1.0, jump_thr=4.0, keep_U=None):
    """Barik's pseudo-potential bifurcation analysis of ppMISA (grid in S and B; steady states are the
    extrema of U(B) = -integral f dB). mode='1p': full grid; mode='search': coarse grid, refined around
    the multistable window (as in the protocol's parameter search). Returns S, the number of stable and
    unstable states at each S, the SN estimates, jumps, signature and switch name.
    keep_U=(kS, kB), mode '1p' only: also U, U_S, U_B, the landscape on every kS-th S and kB-th B grid
    value, for plots (as 'keep_U' of ppm_potential.m)."""
    import time
    t0 = time.time()
    if mode == "search":
        lo = _potential_scan(v, np.arange(0.5, Smax + 0.25, 0.5), 8.0, Bmax)
        if lo["nstab"].max() <= 1:
            return _potential_finish(lo, jump_thr, t0)
        xmax = max([np.max(c) if len(c) else 0.0 for c in lo["stable"]])
        Bm = min(Bmax, round(xmax / 1000) * 1000 + 500)
        k0 = int(np.argmax(lo["nstab"] >= 2)); k1 = len(lo["nstab"]) - 1 - int(np.argmax(lo["nstab"][::-1] >= 2))
        w = k1 - k0
        cut = [15, 25, 50, 100][next(i for i, t in enumerate([50, 100, 200, np.inf]) if w <= t)]
        dSn = [0.025, 0.05, 0.1, 0.2, 0.5][next(i for i, t in enumerate([5, 50, 200, 400, np.inf]) if w <= t)]
        Sa = max(0.5, lo["S"][max(0, k0 - cut)]); Sb = min(Smax, lo["S"][min(len(lo["S"]) - 1, k1 + cut)])
        hi = _potential_scan(v, np.arange(Sa, Sb + dSn / 2, dSn), 1.0, Bm)
        keep = (lo["S"] < Sa) | (lo["S"] > Sb)
        r = dict(S=np.concatenate([lo["S"][keep], hi["S"]]), nstab=np.concatenate([lo["nstab"][keep], hi["nstab"]]),
                 nuns=np.concatenate([lo["nuns"][keep], hi["nuns"]]), lowB=np.concatenate([lo["lowB"][keep], hi["lowB"]]),
                 stable=[c for c, k in zip(lo["stable"], keep) if k] + hi["stable"],
                 unstable=[c for c, k in zip(lo["unstable"], keep) if k] + hi["unstable"], B=hi["B"])
        o = np.argsort(r["S"], kind="stable")
        for k in ("S", "nstab", "nuns", "lowB"):
            r[k] = r[k][o]
        r["stable"] = [r["stable"][i] for i in o]; r["unstable"] = [r["unstable"][i] for i in o]
        return _potential_finish(r, jump_thr, t0)
    return _potential_finish(_potential_scan(v, np.arange(0.0, Smax + dS / 2, dS), dB, Bmax, keep_U), jump_thr, t0)


def from_branches(branches, points, Srange=(0.01, 1000.0), iB=1, jump_thr=4.0):
    """Switch name from stored branches and points (the samples of bk.lhs_classify with store_branches=True;
    as ppm_from_bifkit.m): physical folds inside Srange and the stable states read off the branches."""
    SN = [p["lam"] for p in points if p["kind"] == "LP" and np.all(np.asarray(p["x"]) >= -1e-9)]

    def stable_at(S):
        Bs = []
        for b in branches:
            lam = np.asarray(b["lam"]); y = np.asarray(b["x"])[:, iB]
            st = np.asarray(b["stable"], bool) & np.asarray(b["physical"], bool)
            k = np.where(((lam[:-1] - S) * (lam[1:] - S) <= 0) & (lam[:-1] != lam[1:]) & st[:-1] & st[1:])[0]
            for q in k:
                w = (S - lam[q]) / (lam[q + 1] - lam[q]); Bs.append((1 - w) * y[q] + w * y[q + 1])
        Bs = np.sort(Bs)
        if len(Bs) > 1:                                  # the same state seen on two touching branches
            Bs = Bs[np.concatenate([[True], np.diff(Bs) > 1e-6 * np.maximum(1, np.abs(Bs[1:]))])]
        return Bs
    SN = np.sort([s for s in SN if Srange[0] < s <= Srange[1]])
    sig = signature(SN, stable_at, Srange, jump_thr)
    return dict(SN=SN, sig=sig, name=name(sig), stable_at=stable_at)


def from_bifkit(res, Srange=(0.01, 1000.0), var="B", jump_thr=4.0):
    """Switch name of a BIFKIT diagram of ppMISA (as ppm_from_bifkit.m): physical folds of the traced
    branches and the stable states read off the branches."""
    branches = [dict(lam=b.lam, x=b.x, stable=b.stable, physical=b.physical) for b in res.branches]
    points = [dict(kind=e.kind, lam=e.lam, x=e.x) for e in res.events]
    return from_branches(branches, points, Srange, res.model.var_names.index(var), jump_thr)


# ---------------------------------------------------------------------------------------------
# The three methods on a Latin hypercube design (tutorial step 10), as ppm_run_block.m,
# ppm_merge_blocks.m, ppm_diagnose.m and ppm_compare_report.m
# ---------------------------------------------------------------------------------------------
BIF_OPTIONS = dict(n_grid=16, n_starts=10, n_roots=4, simulate_seeds=False, n_sim_starts=0, max_steps=3000)


def _one(job):
    """Inverse method, name of the bifkit diagram and pseudo-potential search for one sample."""
    v, s, Sr, iB = job
    c = dict(index=s["index"], name_inv="", name_bk="", name_pot="", SN_inv=np.array([]), SN_bk=np.array([]),
             SN_pot=np.array([]), jump_inv=[], jump_bk=[], jump_pot=[], max_stable_inv=np.nan, t_inv=np.nan,
             t_bk=s["seconds"], t_pot=np.nan, bk_label=s["shape_label"], n_isolas=s["n_isolas"], err=s["error"])
    try:
        a = inverse(v, Srange=Sr)
        c.update(name_inv=a["name"], SN_inv=a["sig"]["SN"], jump_inv=a["sig"]["jump"],
                 max_stable_inv=a["sig"]["max_stable"], t_inv=a["seconds"])
    except Exception as e:
        c["err"] += " inverse: %s" % e
    try:
        b = from_branches(s["branches"], s["points"], Sr, iB)
        c.update(name_bk=b["name"], SN_bk=b["sig"]["SN"], jump_bk=b["sig"]["jump"])
    except Exception as e:
        c["err"] += " bifkit: %s" % e
    try:
        q = potential(v, mode="search", Smax=Sr[1])
        c.update(name_pot=q["name"], SN_pot=q["sig"]["SN"], jump_pot=q["sig"]["jump"], t_pot=q["seconds"])
    except Exception as e:
        c["err"] += " potential: %s" % e
    return c


def run_block(n, seed, idx, file=None, Srange=(0.01, 1000.0), n_jobs=-1, bif_options=None):
    """Run bifkit, the inverse method and the pseudo-potential search on samples idx (numbered from 1) of
    an n-point Latin hypercube design of the ppMISA parameters (SPEC).
        R = run_block(1000, 1, range(1, 1001))                 everything in this session
        R = run_block(1000, 1, range(1, 501), "block1.pkl")    one block (another session runs 501..1000)
    n_jobs: worker processes (-1: all cores, 1: serial); bif_options: added to BIF_OPTIONS.
    The design depends only on (n, seed), so blocks computed in different sessions, on different machines
    or in MATLAB and Python fit together (merge_blocks).
    R["out"]  result of bk.lhs_classify (with the branches of every sample)
    R["cmp"]  one dict per sample: index, name_inv/name_bk/name_pot, SN_inv, SN_bk, SN_pot, t_inv, t_bk, t_pot, err"""
    import pickle
    P = setup()
    iB = P.model.var_names.index("B")
    bifo = dict(BIF_OPTIONS, **(bif_options or {}))
    t0 = time.time()
    # Latin hypercube study [BIFKIT]
    out = bk.lhs_classify(P.model, "S", Srange, P.spec, n_samples=n, seed=seed, indices=list(idx), bif_options=bifo,
                          store_branches=True, amplitude_var="B", n_jobs=n_jobs, verbose=True)
    m = len(out.samples)
    jobs = [(list(out.X[k]), out.samples[k], tuple(Srange), iB) for k in range(m)]
    nw = bk.available_cores() if (n_jobs is not None and n_jobs < 0) else max(1, int(n_jobs or 1))
    print("inverse method and pseudo-potential search on %d samples ..." % m, flush=True)
    t1 = time.time()
    if nw == 1:
        cmp = [_one(j) for j in jobs]
    else:
        from concurrent.futures import ProcessPoolExecutor
        with ProcessPoolExecutor(max_workers=nw, mp_context=bk._mp_context()) as ex:
            cmp = list(ex.map(_one, jobs, chunksize=1))
    tt = [c[k] for c in cmp for k in ("t_inv", "t_pot") if np.isfinite(c[k])]
    bk._runlog_add(time.time() - t1, float(np.sum(tt)), nw if nw > 1 else 0)
    R = dict(out=out, cmp=cmp, elapsed=time.time() - t0, seed=seed, n=n, Srange=tuple(Srange), bif_options=bifo)
    if file:
        with open(file, "wb") as fh:
            pickle.dump(R, fh)
    print("block of %d samples done in %.1f s" % (m, R["elapsed"]))
    return R


def merge_blocks(files):
    """Join blocks written by run_block (any order) into one result. The LHS parts are joined with
    bk.lhs_merge (which checks that they come from the same design); the comparison entries are sorted
    by sample index."""
    import pickle
    parts = []
    for f in files:
        with open(f, "rb") as fh:
            parts.append(pickle.load(fh))
    R = dict(parts[0])
    # join results of the study that were computed in blocks [BIFKIT]
    R["out"] = bk.lhs_merge([p["out"] for p in parts], verbose=False)
    R["cmp"] = sorted([c for p in parts for c in p["cmp"]], key=lambda c: c["index"])
    R["block_elapsed"] = [p["elapsed"] for p in parts]
    # wall clock of the whole study from the file times: first block start to last block end
    t_end = [os.path.getmtime(f) for f in files]
    R["elapsed"] = max(t_end) - min(t - e for t, e in zip(t_end, R["block_elapsed"]))
    R["n_blocks"] = len(files)
    return R


def diagnose(v, Srange=(0.01, 1000.0)):
    """Why the pseudo-potential search can differ from the inverse method for one set:
    Bgrid_end = upper end of the B grid the search used in its high-resolution stage (10000 for sets that
    were monostable at low resolution); maxB_stable = largest stable steady state for S in Srange (inverse
    method). A stable state above the grid end is invisible to the potential method (truncation)."""
    q = potential(v, mode="search", Smax=Srange[1])
    a = inverse(v, Srange=Srange)
    m = 0.0
    for c in a["curves"]:
        sel = c["stable"] & (c["S"] >= Srange[0]) & (c["S"] <= Srange[1])
        if np.any(sel):
            m = max(m, float(np.max(c["B"][sel])))
    return dict(Bgrid_end=float(q["B"][-1]), maxB_stable=m)


CANONICAL = ("monostable", "BsF", "BsB", "L-BsF", "L-BsB", "BsF-R", "BsB-R", "L-Bs-R", "tristable", "")


def _why(SNi, SNm, tol, ms, nm):
    if nm == "":
        return "error", np.nan
    if ms >= 3 or nm == "tristable":
        return "narrow tristable window", np.nan
    SNi = np.ravel(SNi); SNm = np.ravel(SNm)
    miss = [s for s in SNi if not len(SNm) or np.min(np.abs(SNm - s)) > tol(s)]
    extra = [s for s in SNm if not len(SNi) or np.min(np.abs(SNi - s)) > tol(s)]
    if miss:
        ws = [np.min(np.r_[np.abs(SNi[np.abs(SNi - s) > 0] - s), np.inf]) for s in miss]
        return "%d fold(s) missed (window width %.3g in S)" % (len(miss), min(ws)), min(ws)
    if extra:
        return "%d extra fold(s) at S = [%s]" % (len(extra), " ".join("%.4g" % s for s in extra)), np.nan
    return "same folds, different jump pattern", np.nan


def decade_ticks(rng):
    """Powers of ten inside the range rng = (low, high), every second one (tick positions of a small panel
    with a logarithmic axis)."""
    lo, hi = int(np.ceil(np.log10(rng[0]) - 1e-9)), int(np.floor(np.log10(rng[1]) + 1e-9))
    return [10.0 ** k for k in range(lo, hi + 1, 2)]


def compare_report(R, EX=None):
    """Compare bifkit and the pseudo-potential search with the inverse method on a set of ppMISA samples
    (run_block / merge_blocks): print the agreement, the class counts and the misses with their causes,
    and draw two figures (saved as <name>_classes.png and <name>_gallery.png in the figures folder of the
    example EX from bk.example). The inverse method is the reference: its folds are exact (Newton on
    f = df/dB = 0) and its steady-state curve is traced over the whole bounded state box, so it cannot
    miss a branch. Returns a dict of the numbers printed (as ppm_compare_report.m)."""
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    c = R["cmp"]; n = len(c)
    ni = [q["name_inv"] for q in c]; nb = [q["name_bk"] for q in c]; npot = [q["name_pot"] for q in c]
    nonc = np.array([s not in CANONICAL for s in ni])
    st = dict(n=n)
    agree_bk = np.array([a == b for a, b in zip(nb, ni)]); agree_pot = np.array([a == b for a, b in zip(npot, ni)])
    bist = np.array([s != "monostable" for s in ni])
    st.update(agree_bk=agree_bk, agree_pot=agree_pot, n_multistable=int(bist.sum()), n_noncanonical=int(nonc.sum()))
    # fold locations where the names agree [BIFKIT]
    err_bk = np.full(n, np.nan); err_pot = np.full(n, np.nan)
    for k, q in enumerate(c):
        si = np.ravel(q["SN_inv"])
        if agree_bk[k] and len(q["SN_bk"]) == len(si) and len(si):
            err_bk[k] = np.max(np.abs(np.ravel(q["SN_bk"]) - si) / si)
        if agree_pot[k] and len(q["SN_pot"]) == len(si) and len(si):
            err_pot[k] = np.max(np.abs(np.ravel(q["SN_pot"]) - si))
    st.update(err_bk=err_bk, err_pot=err_pot)
    print("\n%d parameter sets; reference (inverse method): %d with more than one stable state somewhere in S, %d noncanonical"
          % (n, st["n_multistable"], st["n_noncanonical"]))
    print("same switch name as the inverse method:  bifkit %d / %d (%.1f %%),  pseudo-potential %d / %d (%.1f %%)"
          % (agree_bk.sum(), n, 100 * agree_bk.mean(), agree_pot.sum(), n, 100 * agree_pot.mean()))
    print("  among the multistable sets:            bifkit %d / %d,  pseudo-potential %d / %d"
          % ((agree_bk & bist).sum(), bist.sum(), (agree_pot & bist).sum(), bist.sum()))
    print("  among the noncanonical sets:           bifkit %d / %d,  pseudo-potential %d / %d"
          % ((agree_bk & nonc).sum(), nonc.sum(), (agree_pot & nonc).sum(), nonc.sum()))
    print("fold locations (sets with the same name): bifkit max relative error %.1e;  pseudo-potential max absolute error %.3g (grid)"
          % (np.nanmax(np.r_[err_bk, 0]), np.nanmax(np.r_[err_pot, 0])))
    # class counts
    classes = sorted(set(ni + nb + npot) - {"monostable", ""})
    cnt = np.array([[ni.count(q), nb.count(q), npot.count(q)] for q in classes]).reshape(-1, 3)
    o = np.argsort(-(cnt[:, 0] + 0.01 * cnt[:, 1]), kind="stable")
    classes = [classes[i] for i in o]; cnt = cnt[o]
    st.update(classes=classes, counts=cnt)
    print("\n%-26s %8s %8s %10s" % ("switch", "inverse", "bifkit", "potential"))
    for q, row in zip(classes, cnt):
        print("%-26s %8d %8d %10d" % (q, row[0], row[1], row[2]))
    # misses and their causes
    print("\ndisagreements with the inverse method:")
    print("%6s  %-10s %-22s %-22s %s" % ("sample", "method", "inverse", "method", "cause"))
    st["misses"] = []
    for k, q in enumerate(c):
        for meth in ("bifkit", "potential"):
            if meth == "bifkit":
                nm, SN, tol = nb[k], q["SN_bk"], (lambda s: 1e-4 * s)
            else:
                nm, SN, tol = npot[k], q["SN_pot"], (lambda s: 1 + 0.01 * s)
            if nm == ni[k]:
                continue
            cause, w = _why(q["SN_inv"], SN, tol, q["max_stable_inv"], nm)
            if meth == "potential":                      # stable states beyond the B grid of the search?
                dg = diagnose(R["out"].X[k], R["Srange"])
                if dg["maxB_stable"] > dg["Bgrid_end"]:
                    cause = "stable state at B = %.0f, beyond the B grid (ends at %.0f); %s" % (dg["maxB_stable"], dg["Bgrid_end"], cause)
            st["misses"].append(dict(index=q["index"], method=meth, inverse=ni[k], name=nm, cause=cause, window=w))
            print("%6d  %-10s %-22s %-22s %s" % (q["index"], meth, ni[k], nm, cause))
    # timing
    ti = np.array([q["t_inv"] for q in c]); tb = np.array([q["t_bk"] for q in c]); tp = np.array([q["t_pot"] for q in c])
    st["median_seconds"] = [float(np.nanmedian(ti)), float(np.nanmedian(tb)), float(np.nanmedian(tp))]
    print("\nmedian time per parameter set: inverse %.2f s, bifkit %.2f s, pseudo-potential %.2f s" % tuple(st["median_seconds"]))
    st["summed_seconds"] = float(np.nansum(ti) + np.nansum(tb) + np.nansum(tp)); st["wall_seconds"] = R["elapsed"]
    print("summed time of all samples and methods: %.0f s; wall clock: %.0f s; ratio %.2f"
          % (st["summed_seconds"], R["elapsed"], st["summed_seconds"] / R["elapsed"])
          + (" (%d blocks)" % R["n_blocks"] if "n_blocks" in R else ""))
    # figures
    if len(classes):
        fig, ax = plt.subplots(figsize=(7.6, 4.2))
        show = min(len(classes), 16); yy = np.arange(show)[::-1]
        for j, (lab, col) in enumerate((("inverse (exact)", (0, 0.4470, 0.7410)), ("BIFKIT", (0.8500, 0.3250, 0.0980)),
                                        ("pseudo-potential", (0.9290, 0.6940, 0.1250)))):
            ax.barh(yy + (j - 1) * 0.27, cnt[:show, j], height=0.27, color=col, label=lab)
        ax.set_yticks(yy); ax.set_yticklabels(classes[:show], fontsize=12)
        ax.legend(loc="lower right")
        ax.set_xlabel("number of parameter sets"); ax.set_title("switch types in %d LHS parameter sets (monostable omitted)" % n)
        if EX is not None:
            bk.savefig(fig, EX, "classes")
    sel = list(np.where(nonc)[0][:12])
    if sel:
        # as many panels as parameter sets shown: up to 4 in a row, no empty rows or columns
        nc = min(4, len(sel)); nr = -(-len(sel) // nc); zoom = 1.0 if nc == 4 else 1.5
        fig, axs = plt.subplots(nr, nc, figsize=(2.75 * nc * zoom, 2.4 * nr * zoom), squeeze=False); axs = axs.ravel()
        for q, k in enumerate(sel):
            ax = axs[q]; s = R["out"].samples[k]
            for b in s["branches"]:
                y = np.asarray(b["x"])[:, -1]                 # B is the last state of the model
                stb = np.asarray(b["stable"], bool) & np.asarray(b["physical"], bool)
                # the dashed piece starts at the last stable point, so the two line styles join without a gap
                uns = ~stb
                uns[:-1] |= ~stb[1:]; uns[1:] |= ~stb[:-1]
                # the labels name the two line styles in the legend below the figure (colours of bk plot)
                ax.plot(b["lam"], np.where(uns, y, np.nan), "--", color=(0.85, 0.1, 0.1), lw=1.5,
                        label="unstable or non-physical steady state")
                ax.plot(b["lam"], np.where(stb, y, np.nan), "-", color=(0, 0.447, 0.741), lw=2.25, label="stable steady state")
            ax.set_xscale("log"); ax.set_xlim(*R["Srange"]); ax.tick_params(labelsize=11)
            ax.set_xticks(decade_ticks(R["Srange"]))          # a label at every second decade: readable in a small panel
            ax.set_title("#%d %s%s" % (c[k]["index"], ni[k], "" if nb[k] == ni[k] else " (bifkit differs)"), fontsize=11)
            if q + nc >= len(sel):                            # the lowest panel of every column
                ax.set_xlabel("S")
            if q % nc == 0:
                ax.set_ylabel("B")
        for ax in axs[len(sel):]:
            ax.set_visible(False)
        fig.tight_layout(h_pad=2.0)                        # room for the tick labels and the panel letters
        if EX is not None:
            bk.savefig(fig, EX, "gallery")
    return st
