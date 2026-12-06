"""Checks bifkit against known answers. Run:  python tests/test_bifkit.py
Authors: Alka Singh, Guturu L. Harika, Krishnamachari Sriram
"""
import sys, os, time, warnings
sys.path.insert(0, os.path.join(os.path.dirname(__file__), ".."))
warnings.simplefilter("ignore")
import numpy as np
import bifkit as bk
EX = bk.example("tests", "test_bifkit")
from scipy.optimize import brentq

HERE = os.path.dirname(os.path.abspath(__file__))
results = []


def check(name, got, want, tol):
    got, want = np.sort(np.atleast_1d(got)), np.sort(np.atleast_1d(want))
    ok = got.shape == want.shape and np.allclose(got, want, rtol=0, atol=tol)
    results.append((name, ok))
    print(f"[{'PASS' if ok else 'FAIL'}] {name}: got {np.round(got, 5)}, expected {np.round(want, 5)}", flush=True)



# Windows and macOS start worker processes by importing this file again (spawn); the checks run
# only in the main process, so the parallel check (section 12) works on every platform.
if __name__ == "__main__":
    def lps(r, lo=-np.inf, hi=np.inf, physical=True):
        return [e.lam for e in r.events if e.kind == "LP" and lo <= e.lam <= hi and (r.sys.physical(e.x, e.lam) or not physical)]


    def hbs(r, lo=-np.inf, hi=np.inf):
        return [e.lam for e in r.events if e.kind == "HB" and lo <= e.lam <= hi and r.sys.physical(e.x, e.lam)]


    t0 = time.time()
    print("59 checks; about 20 minutes on a 4-core computer (2 workers). One line per finished check:", flush=True)
    # 1. positive-feedback switch (S-shape), analytic folds [BIFKIT]
    m = bk.Model.from_text("""
x' = a0 + s - d1*x + b1*y^4/(1 + y^4)
y' = x - y
par a0=0.05, d1=1, b1=1.5, s=0.2
init x=0.1, y=0.1""", name="switch")
    r = bk.bifurcation(m, "s", (0, 1))
    g = lambda y: 1 - 1.5 * 4 * y ** 3 / (1 + y ** 4) ** 2
    ex = [y - 0.05 - 1.5 * y ** 4 / (1 + y ** 4) for y in (brentq(g, 0.3, 0.9), brentq(g, 0.9, 2))]
    check("switch: limit points", lps(r, 0, 1), ex, 1e-6)

    # 2. pitchfork with signed variables: branch point at mu = 0 [BIFKIT]
    m = bk.Model({"x": "mu*x - x**3", "y": "-y + x**2"}, parameters={"mu": 0.5}, initial={"x": 0, "y": 0}, name="pitchfork")
    r = bk.bifurcation(m, "mu", (-1, 1), positive=False)
    check("pitchfork: branch point", [e.lam for e in r.events if e.kind == "BP"][:1], [0.0], 1e-6)
    check("pitchfork: shape label", float("pitchfork pair" in r.shapes("x")[1]), 1, 0)

    # 3. Brusselator: Hopf at b = 1 + a^2 [BIFKIT]
    m = bk.Model.from_text("""
x' = a - (b+1)*x + x^2*y
y' = b*x - x^2*y
par a=1, b=1
init x=1, y=1""", name="Brusselator")
    r = bk.bifurcation(m, "b", (0.5, 3.5))
    check("Brusselator: Hopf point", hbs(r), [2.0], 1e-6)
    #    phase portrait (bk.phase_portrait): the steady state drawn at b = 1.5 (stable) and at b = 2.5 (unstable,
    #    inside the stable limit cycle); the amplitude of the drawn cycle in x
    import matplotlib; matplotlib.use("Agg"); import matplotlib.pyplot as plt
    def drawn(ax, label):
        return [ln for ln in ax.lines if ln.get_label() == label]
    ax = bk.phase_portrait(r, "x", "y", 1.5)
    q = drawn(ax, "stable steady state")
    check("phase portrait: stable steady state at b = 1.5", np.r_[q[0].get_xdata(), q[0].get_ydata()] if q else [], [1, 1.5], 1e-6)
    cyb = bk.limit_cycles(r, [e for e in r.events if e.kind == "HB"][0], max_steps=60)
    ax = bk.phase_portrait(r, "x", "y", 2.5, cycles=cyb)
    q = drawn(ax, "unstable steady state")
    check("phase portrait: unstable steady state at b = 2.5", np.r_[q[0].get_xdata(), q[0].get_ydata()] if q else [], [1, 2.5], 1e-6)
    q = drawn(ax, "stable limit cycle")
    check("phase portrait: limit cycle drawn at b = 2.5 (min and max of x)",
          [np.min(q[0].get_xdata()), np.max(q[0].get_xdata())] if q else [], [0.4877, 2.5060], 0.05)
    plt.close("all")
    #    a result can be saved and loaded (pickle): the numerical functions are built again on loading
    import pickle
    r2 = pickle.loads(pickle.dumps(r))
    rc = pickle.loads(pickle.dumps(bk.bifurcation(m, "b", (0.5, 3.5), constraints=["2 - x"])))
    check("saved and loaded result: same Hopf point, Jacobian works, constraint kept",
          [hbs(r2)[0], r2.num.J(np.array([1.0, 2.0]), 2.0)[0, 0], float(rc.sys.physical(np.array([1.0, 2.0]), 2.0)),
           float(rc.sys.physical(np.array([3.0, 2.0]), 2.0))], [2.0, 1.0, 1.0, 0.0], 1e-6)

    # 4. FitzHugh-Nagumo (negative states): two Hopf points [BIFKIT]
    m = bk.Model.from_text("""
v' = v - v^3/3 - w + I
w' = eps*(v + a - b*w)
par I=0, a=0.7, b=0.8, eps=0.08
init v=-1.2, w=-0.6""", name="FitzHugh-Nagumo")
    r = bk.bifurcation(m, "I", (0, 2), positive=False)
    # analytic: v* with 1 - v^2 = eps*b, I = v + (v + a)/b ... w = (v+a)/b, I = w - v + v^3/3
    vh = np.sqrt(1 - 0.08 * 0.8)
    ex = [((v + 0.7) / 0.8) - v + v ** 3 / 3 for v in (-vh, vh)]
    check("FitzHugh-Nagumo: Hopf points", hbs(r), ex, 1e-6)

    # 5. conservation law detected automatically (A + B = 3.1) [BIFKIT]
    m = bk.Model.from_text("""
A' = -k0*A - k1*A*B^2/(1+B^2) + k2*B
B' =  k0*A + k1*A*B^2/(1+B^2) - k2*B
par k0=0.05, k1=1, k2=1
init A=3, B=0.1""", name="conserved switch")
    r = bk.bifurcation(m, "k0", (0.001, 0.5), log_parameter=False)
    T = 3.1; B = np.linspace(1e-4, T - 1e-4, 400001); k0 = (B - (T - B) * B ** 2 / (1 + B ** 2)) / (T - B)
    d = np.diff(k0); i = np.where(np.sign(d[:-1]) != np.sign(d[1:]))[0]
    check("conserved switch: conservation laws found", [r.conservation.shape[0]], [1], 0)
    check("conserved switch: limit point", lps(r, 0.001, 0.5), [k for k in k0[i + 1] if 0.001 < k < 0.5], 1e-5)

    # 6. Barik's ppMISA (iScience 2023): mushroom, isola, inverted isola, inverted mushroom [BIFKIT]
    txt = """
H(x,J,n) = (x/J)^n/(1+(x/J)^n)
A' = ga0 + gas*H(S,Jas,nas) + gab*(1-H(B,Jab,nab)) - gma*A
B' = gb0 + gbs*H(S,Jbs,nbs) + gba*(1-H(A,Jba,nba)) + gbb*H(B,Jbb,nbb) - gmb*B
par S=1
init A=100, B=100"""
    names = "ga0 gas gab gb0 gbs gba gbb Jas Jbs Jab Jba Jbb nas nbs nab nba nbb gma gmb".split()
    sets = {"Mushroom": ([6.728, 69.71, 19.976, 9.016, 85.426, 84.17, 26.728, 206.145, 49.66, 1474.3, 689.8, 1647.3, 7, 9, 4, 7, 3, 0.022, 0.078], [52.294, 58.727, 133.993, 136.332], 0),
            "Isola": ([8.626, 87.121, 26.57, 6.502, 68.618, 69.619, 83.937, 527.36, 140.48, 1344.7, 261.91, 1702.2, 10, 7, 6, 1, 10, 0.052, 0.087], [179.362, 427.965], 1),
            "Inverted isola": ([4.94, 67.83, 17.59, 6.58, 54.04, 83.35, 95.88, 50.72, 177.13, 6214.3, 1068.3, 740.86, 6, 8, 7, 9, 4, 0.0422, 0.071], [49.365, 155.614], 1),
            "Inverted mushroom": ([9.598, 51.036, 80.269, 2.798, 99.061, 80.335, 32.922, 43.718, 83.546, 1233.4, 1152.2, 425.716, 8, 8, 2, 3, 7, 0.053, 0.081], [33.214, 46.231, 56.471, 65.391], 0)}
    m = bk.Model.from_text(txt, name="ppMISA")
    for k, (v, want, niso) in sets.items():
        r = bk.bifurcation(m, "S", (0.1, 2000), parameters=dict(zip(names, v)))
        check(f"ppMISA {k}: limit points", lps(r, 0.1, 2000), want, 2e-3)
        check(f"ppMISA {k}: isolas", [sum(b.closed for b in r.branches)], [niso], 0)
        lab = r.shapes("B")[1]
        want_lab = {"Mushroom": "S+Z (mushroom)", "Inverted mushroom": "Z+S (inverted mushroom)"}.get(k, "isola (2 folds)")
        check(f"ppMISA {k}: shape label ({lab})", float(want_lab in lab), 1, 0)

    # 7. HSP90 model straight from the XPPAUT file (PLoS ONE 2012) [BIFKIT]
    m = bk.Model.from_xpp(os.path.join(HERE, "..", "examples", "models", "pone_xppaut_HSP90.ode"))
    mush = dict(HSF1TOT=288.742, HSETOT=1323.216, PP5TOT=92.0, MK3TOT=39.07797, kh2=0.00013, kh22=0.00006, kh3=0.00807, kh33=0.00645,
                kh4=0.0004, kh44=0.00001, kd=0.065, k1=1.6, k11=1.05061, k2=0.08, k3=5.28762, k33=1.06534, k4=0.12916, h1=0.36241,
                h11=0.25773, h2=0.94724, h3=0.06404, h33=0.00099, h4=0.02342, h44=0.013, h5=0.06271, h6=0.53447, h66=0.00128,
                k5=0.02391, k55=0.00084, k6=2.88988, h7=0.00829, h77=0.0064, h8=0.01778, h9=0.05795, h99=0.013, k7=0.01644,
                k77=0.00088, k8=2.39472, h10=0.06349, h101=0.01089, h111=0.06264, h12=0.06391, h121=0.00844, kl1=8.73649,
                kl11=1.2, kl2=0.00109, kl21=0.05428, kd1=0.0065, kd2=0.35868)
    cons = ["mk3", "pp5", "hsf1", "hse"]
    r = bk.bifurcation(m, "kstress", (0.001, 1.5), parameters=mush, constraints=cons, log_parameter=False)
    check("HSP90 Fig 7 (mushroom): limit points", lps(r, 0, 1.5), [0.10932, 0.28191, 0.97472, 1.03746], 2e-4)
    check("HSP90 Fig 7: Hopf point", hbs(r, 0, 1.5), [0.185614], 2e-5)   # Re of the complex pair = 0 at this value
    r = bk.bifurcation(m, "kstress", (0.001, 1.5), parameters=dict(mush, k2=0.038), constraints=cons, log_parameter=False)
    check("HSP90 Fig 11 (k2 = 0.038): isola found", [sum(b.closed for b in r.branches)], [1], 0)
    check("HSP90 Fig 11: isola limit points", lps(r, 0, 1.5), [0.13664, 0.66216], 2e-4)
    r = bk.bifurcation(m, "kstress", (0.001, 1.5), constraints=cons, log_parameter=False)
    check("HSP90 Fig 8B (irreversible): limit point", lps(r, 0, 1.5), [0.08039], 2e-4)

    # 8. Hopf normal form: l1 = sigma exactly; cycle radius sqrt(-mu/sigma); Floquet stability [BIFKIT]
    for sigma in (-1.0, 0.5):
        m = bk.Model.from_text(f"""
    x' = mu*x - y + ({sigma})*x*(x^2 + y^2)
    y' = x + mu*y + ({sigma})*y*(x^2 + y^2)
    par mu=-0.5
    init x=0.1, y=0""", name="Hopf normal form")
        r = bk.bifurcation(m, "mu", (-0.5, 0.5), positive=False)
        hb = [e for e in r.events if e.kind == "HB"]
        check(f"Hopf normal form sigma={sigma}: first Lyapunov coefficient (= sigma)", hb[0].info["l1"], sigma, 1e-4)
        if sigma < 0:
            cy = bk.limit_cycles(r, hb[0], max_steps=60)
            i = np.argmin(abs(cy.lam - 0.25))
            check("Hopf normal form: cycle radius at mu=0.25 (sqrt(mu)) and stability",
                  [cy.xmax[i, 0] / np.sqrt(cy.lam[i]), float(cy.stable[i])], [1.0, 1.0], 2e-3)

    # 9. symmetry: Ramesh & Krishnan Fig 2A, ordered DSP: supercritical symmetry-breaking pitchfork and invariant [BIFKIT]
    m = bk.Model.from_text("""
A'    = -A*K + AK + 0.5*ApP
Ap'   = -Ap*K - Ap*P + 0.1*AK + ApK + ApP + 0.1*AppP
App'  = -App*P + 0.5*ApK + AppP
AK'   = A*K - 1.1*AK
ApK'  = Ap*K - 1.5*ApK
AppP' = App*P - 1.1*AppP
ApP'  = Ap*P - 1.5*ApP
K'    = -A*K + 1.1*AK - Ap*K + 1.5*ApK
P'    = -App*P + 1.1*AppP - Ap*P + 1.5*ApP
total ATotal = A + Ap + App + AK + ApK + AppP + ApP
total KTotal = K + AK + ApK
total PTotal = P + AppP + ApP
par ATotal=1, KTotal=0.1, PTotal=0.1
init A=1, Ap=0.1, App=0.1, AK=0.01, ApK=0.01, AppP=0.01, ApP=0.01, K=0.1, P=0.1""", name="ordered DSP")
    swap = {"A": "App", "AK": "AppP", "ApK": "ApP", "K": "P"}
    check("dual phosphorylation (Fig 2A): model is equivariant under the swap", bk.check_symmetry(m, swap), 0.0, 1e-12)
    r = bk.bifurcation(m, "ATotal", (0.01, 10))
    sa = [d for d in bk.symmetry_analysis(r, swap) if d["event"] == "BP"]
    check("dual phosphorylation (Fig 2A): one supercritical symmetry-breaking pitchfork",
          [len(sa), float("supercritical" in sa[0]["classification"])], [1, 1], 0)
    asym = []
    for b in r.branches:
        d = np.abs(r.num.output("A", b.x, b.lam) - r.num.output("App", b.x, b.lam))
        asym.append(r.num.output("Ap", b.x, b.lam)[d > 1e-2])
    check("dual phosphorylation (Fig 2A): invariant Ap = k1/(c2 (k2 - k1)) on asymmetric states",
          [np.min(np.concatenate(asym)), np.max(np.concatenate(asym))], [0.375, 0.375], 1e-6)

    # 10. exhaustive search (homotopy): distributive dual futile cycle (MAPK) with a DETACHED branch [BIFKIT]
    #     that starts at a fold at ATOT = 114.952 and is not connected to the low-ATOT branch.
    # Exact answer from the Wang-Sontag parametrisation ATOT = G(u) (u = K/P).
    m = bk.Model.from_text("""
A = ATOT - (x1 + x2 + x3 + x4 + x5 + x6)
K = KTOT - (x3 + x4)
P = PTOT - (x5 + x6)
x1' = k2*x3 - (k3*x1*K - k33*x4) + k6*x5 - (k7*x1*P - k77*x6)
x2' = k4*x4 - (k5*x2*P - k55*x5)
x3' = k1*A*K - k11*x3 - k2*x3
x4' = k3*x1*K - k33*x4 - k4*x4
x5' = k5*x2*P - k55*x5 - k6*x5
x6' = k7*x1*P - k77*x6 - k8*x6
par ATOT=1, KTOT=117.582333679, PTOT=72.0171550729, k1=0.00441397772725, k11=0.0245124940239, k2=0.0561300620748, k3=0.321817080688, k33=2.178617032, k4=0.113130274299, k5=0.927705694587, k55=0.00351571781233, k6=0.0221617289417, k7=4.41554807922, k77=0.0013030413213, k8=0.628744877813
init x1=0, x2=0, x3=0, x4=0, x5=0, x6=0""", name="MAPK")
    r = bk.bifurcation(m, "ATOT", (1e-2, 1e4), constraints=["A", "K", "P"])
    check("MAPK: fold of the detached branch found by homotopy seeding", lps(r, 1e-2, 1e4), [114.95243], 1e-4)
    check("MAPK: every homotopy steady state lies on a traced branch",
          [sum(a for _, a, _ in r.root_check) - sum(b for _, _, b in r.root_check), float(r.exhaustive)], [0, 1], 0)
    check("MAPK: shape label", float("detached: 1 fold" in r.shapes("x2")[1]), 1, 0)

    # 10. how a cycle branch ends: SNIPER (fold on the cycle) and homoclinic (saddle-loop), with bk.classify [BIFKIT]
    m = bk.Model.from_text("""
x' = x*(lam - x^2 - y^2) - y*(1 - y)
y' = y*(lam - x^2 - y^2) + x*(1 - y)
par lam=0.5
init x=0.1, y=0""", name="SNIPER")
    r = bk.bifurcation(m, "lam", (-0.5, 2), positive=False)
    cy = bk.limit_cycles(r, [e for e in r.events if e.kind == "HB"][0], t_max_factor=30)
    check("SNIPER: cycle end type, end value, period exponent and class",
          [float(cy.end_type == "SNIPER"), cy.end_info["lam_end"], cy.end_info["alpha"],
           float(bk.classify(r, [cy])["label"] == "LP+HB_super+SNIPER")], [1, 1, -0.5, 1], 5e-3)
    m = bk.Model.from_text("""
x' = y
y' = mu*y + x - x^2 + x*y
par mu=-1.5
init x=1, y=0""", name="homoclinic")
    r = bk.bifurcation(m, "mu", (-1.5, 0), positive=False)
    cy = bk.limit_cycles(r, [e for e in r.events if e.kind == "HB"][0], t_max_factor=30)
    check("homoclinic: cycle end type, end value and class",
          [float("homoclinic" in cy.end_type), cy.end_info["lam_end"], float(bk.classify(r, [cy])["label"] == "HB_super+HOM")],
          [1, -0.8645, 1], 2e-3)

    # 11. Latin hypercube: same design as MATLAB (stored values), integer columns [BIFKIT]
    X = bk.lhs(5, [[1, 2], [0.01, 100], [1, 10]], log=[False, True, False], integer=[False, False, True], seed=7)[0]
    check("LHS: portable design (same values as MATLAB bk_lhs)", [X[0, 0], X[0, 1], X[0, 2], X[4, 0], X[4, 1], X[4, 2]],
          [1.76141627498437, 4.51259249111973, 8, 1.00696116436739, 0.601552558739848, 5], 1e-12)
    X = bk.lhs(30, [[1, 10]], integer=[True])[0]
    check("LHS: integer column, each of 1..10 drawn 3 times", np.bincount(X[:, 0].astype(int))[1:], [3] * 10, 0)

    # 12. parallel LHS classification: Brusselator (HB_super iff 1 + a^2 < 3.5); 2 workers = serial = blocks [BIFKIT]
    m = bk.Model.from_text("x' = a - (b+1)*x + x^2*y\ny' = b*x - x^2*y\npar a=1, b=1\ninit x=1, y=1", name="Brusselator")
    o1 = bk.lhs_classify(m, "b", (0.5, 3.5), [("a", (0.5, 2), "lin")], n_samples=8, cycles=False, n_jobs=2, verbose=False)
    o0 = bk.lhs_classify(m, "b", (0.5, 3.5), [("a", (0.5, 2), "lin")], n_samples=8, cycles=False, n_jobs=1, verbose=False)
    pa = bk.lhs_classify(m, "b", (0.5, 3.5), [("a", (0.5, 2), "lin")], n_samples=8, cycles=False, indices=[5, 6, 7, 8], verbose=False)
    pb = bk.lhs_classify(m, "b", (0.5, 3.5), [("a", (0.5, 2), "lin")], n_samples=8, cycles=False, indices=[1, 2, 3, 4], verbose=False)
    mg = bk.lhs_merge([pa, pb], verbose=False)
    want = [("HB_super" if 1 + a * a < 3.5 else "non-singular") for a in o1.X[:, 0]]
    check("parallel LHS: labels exact; 2 workers = serial = two blocks merged",
          [float(o1.label == want), float(o1.label == o0.label), float(mg.label == o1.label), float(np.array_equal(mg.X, o1.X))],
          [1, 1, 1, 1], 0)
    import tempfile
    dl = tempfile.mkdtemp()     # a private temporary folder (shared servers: no fixed name in /tmp)
    f = bk.lhs_to_csv(o1, os.path.join(dl, "bk_py_lhs.csv"))
    nrow = lambda p: sum(1 for _ in open(p, encoding="utf-8")) - 1
    check("LHS CSV export: sample rows, event rows, parameter rows", [nrow(f[0]), nrow(f[1]) - int(o1.counts.sum()), nrow(f[2])],
          [8, 0, 2], 0)
    import shutil; shutil.rmtree(dl, ignore_errors=True)

    # 13. AUTO-07P export: the Fortran right-hand side and Jacobian equal bifkit's (compiled with gfortran [BIFKIT]
    #     when it is installed); one starting point per branch
    import shutil, subprocess, json
    d = tempfile.mkdtemp()
    m = bk.Model.from_text("""H(x,J,n) = (x/J)^n/(1+(x/J)^n)
A' = ga0 + gas*H(S,Jas,nas) + gab*(1-H(B,Jab,nab)) - gma*A
B' = gb0 + gbs*H(S,Jbs,nbs) + gba*(1-H(A,Jba,nba)) + gbb*H(B,Jbb,nbb) - gmb*B
par S=1, ga0=8.626, gas=87.121, gab=26.57, gb0=6.502, gbs=68.618, gba=69.619, gbb=83.937
par Jas=527.36, Jbs=140.48, Jab=1344.7, Jba=261.91, Jbb=1702.2
par nas=10, nbs=7, nab=6, nba=1, nbb=10, gma=0.052, gmb=0.087
init A=100, B=100""", name="ppMISA isola")
    r = bk.bifurcation(m, "S", (0.1, 2000))
    info = bk.to_auto(m, "ppm", r, second="gab", directory=d)
    st = json.load(open(info["starts"], encoding="utf-8"))["starts"]
    okfile = all(os.path.exists(info[k]) for k in ("equations", "constants", "starts", "driver"))
    diff = 0.0
    if shutil.which("gfortran"):
        s0 = st[1]
        U = [s0["U"][str(i + 1)] for i in range(2)]; PAR = {int(k): v for k, v in s0["PAR"].items()}
        main = ["program t", "  implicit none", "  double precision :: U(2), PAR(36), F(2), DFDU(2,2), DFDP(2,36)",
                "  integer :: ICP(1)", "  PAR = 0d0", "  ICP(1) = 1"]
        main += [f"  PAR({k}) = {bk._fnum(v)}" for k, v in PAR.items()] + [f"  U({i + 1}) = {bk._fnum(v)}" for i, v in enumerate(U)]
        main += ["  call FUNC(2, U, ICP, PAR, 2, F, DFDU, DFDP)", "  print '(6ES25.16)', F, DFDU", "end program t"]
        open(os.path.join(d, "t.f90"), "w", encoding="utf-8").write("\n".join(main))
        subprocess.run(["gfortran", "-o", os.path.join(d, "t"), os.path.join(d, "t.f90"), info["equations"]], check=True,
                       capture_output=True)
        out = np.array(subprocess.run([os.path.join(d, "t")], capture_output=True, text=True).stdout.split(), float)
        num = m.numeric("S", {"gab": PAR[2]})
        fv, Jv = num.f(np.array(U), s0["lam"]), num.J(np.array(U), s0["lam"])
        diff = max(np.max(np.abs(out[:2] - fv)), np.max(np.abs(out[2:].reshape(2, 2, order="F") - Jv)))
    check("AUTO export: files written; Fortran f and Jacobian equal bifkit's; one start per branch (isola flagged)",
          [float(okfile), diff, len(st), float(st[1]["closed"]), st[1]["n_lp"]], [1, 0, 2, 1, 2], 1e-9)

    # 14. Hopf and torus checks (as matlab/tests/check_hopf_ns_fix.m) [BIFKIT]
    # Case 1: two real eigenvalues cross 0 in one step while the complex pair stays at -0.2 +/- i: no Hopf point
    m = bk.Model.from_text("""x1' = (lam-1)*x1 - x1^3
x2' = (lam-1.001)*x2 - x2^3
x3' = -0.2*x3 - x4
x4' = x3 - 0.2*x4
par lam=0.5
init x1=0, x2=0, x3=0, x4=0""", name="falseHopf")
    r = bk.bifurcation(m, "lam", (0, 2), positive=False)
    check("no false Hopf point when two real eigenvalues cross together", hbs(r, 0, 2), [], 0)
    #     Case 2: planar Tyson 1991 model (BIOMD0000000006): Hopf points as MATLAB, and no torus (NS) event,
    # which a planar system cannot have
    r = bk.bifurcation(bk.Model.from_sbml(os.path.join(HERE, "sbml", "BIOMD0000000006.xml")), "k6", (0.1, 10))
    n_ns = sum(1 for e in r.events if e.kind == "HB" for c in bk.limit_cycles(r, e).events if c[0] == "NS")
    check("Tyson 1991 (planar): Hopf points 0.364066 and 1.462589; NS events on the cycles = 0",
          np.append(hbs(r, 0.1, 10), n_ns), [0.0, 0.364066, 1.462589], 1e-6)

    # 15. a model name equal to the name that earlier versions used inside for the bifurcation parameter [BIFKIT]
    # (__lam__): f, the branch and the AUTO export must not mix them up (x' = -k x, k = 3, x = 2)
    ml = bk.Model.from_text("__lam__' = -k*__lam__\npar k=3\ninit __lam__=2\n")
    rl = bk.bifurcation(ml, "k", (1, 5))
    d3 = tempfile.mkdtemp()
    bk.to_auto(ml, "lamtest", rl, parameter="k", directory=d3)
    f90 = open(os.path.join(d3, "lamtest.f90"), encoding="utf-8").read()
    check("variable named __lam__: f with k as bifurcation parameter; AUTO export uses U(1) and PAR(1)",
          [float(ml.numeric("k").f(np.array([2.0]), 3.0)[0]), float("F(1) = -PAR(1)*U(1)" in f90)], [-6.0, 1.0], 1e-12)
    shutil.rmtree(d, ignore_errors=True); shutil.rmtree(d3, ignore_errors=True)

    # 16. cycles started from a simulation (as matlab/tests/test_bifkit_matlab_cycles.m 15, 16, 22) [BIFKIT]
    m = bk.Model.from_text("x' = -y - z\ny' = x + a*y\nz' = b + z*(x - c)\npar a=0.2, b=0.2, c=2\ninit x=1, y=1, z=0", name="Rossler")
    r = bk.bifurcation(m, "c", (1.5, 3.2), positive=False)
    cy = bk.limit_cycles(r, dict(lam=2.0, x=[1.0, 1.0, 0.0]), max_steps=120)
    check("Rossler: period doubling at c = 2.832", [e[1] for e in cy.events if e[0] == "PD"][:1], 2.832, 5e-3)
    m = bk.Model.from_text("x' = x*(1 - x^2 - y^2) - y*(lam - y)\ny' = y*(1 - x^2 - y^2) + x*(lam - y)\npar lam=1.5\ninit x=1, y=0",
                           name="SNIC (no Hopf)")
    r = bk.bifurcation(m, "lam", (0.5, 2), positive=False)
    cy = bk.limit_cycles(r, dict(lam=1.5, x=[1.0, 0.0]), t_max_factor=30)
    check("SNIC without Hopf: SNIPER at lam = 1 from a simulated cycle",
          [float(cy.end_type2 == "SNIPER"), (cy.end_info2 or {}).get("lam_end", np.nan)], [1, 1], 5e-3)
    #     isola of limit cycles without a Hopf point (p53-Mdm2 model of Xu, Zhu, Lou & Wu 2026, Fig 4): started from
    #     a simulated oscillation, traced once round, folds of cycles at both ends; Floquet multipliers at the
    # paper's points A and B (1.36144 unstable, 0.0413680 stable)
    m = bk.Model.from_text("x' = a0 - g1*x*y - g2*x\ny' = a1*x^4/(k1 + x^4) - a2*x*y/(k2 + y^2) - g3*y\n"
                           "par a0=0.052, g1=0.01, g2=0.0016, a1=3, k1=4, a2=2.5, k2=2, g3=0.02\ninit x=1, y=1", name="p53-Mdm2")
    r = bk.bifurcation(m, "g3", (0.002, 0.1))
    ok_, lpc_, mu_ = 0, [np.nan, np.nan], [np.nan, np.nan]
    for cy in bk._more_cycles(r, [], dict(max_steps=400), 3):
        if cy.end.startswith("closed isola"):
            ok_, lpc_ = 1, sorted(e[1] for e in cy.events if e[0] == "LPC")
            a_ = np.array([abs(q[0]) for q in cy.multipliers])
            for j, (pt, st_) in enumerate(zip([0.0141589, 0.0242801], [False, True])):
                for i in range(len(cy.lam) - 1):
                    if cy.stable[i] == st_ and cy.stable[i + 1] == st_ and (cy.lam[i] - pt) * (cy.lam[i + 1] - pt) <= 0:
                        w_ = (pt - cy.lam[i]) / (cy.lam[i + 1] - cy.lam[i])
                        mu_[j] = float(np.exp((1 - w_) * np.log(a_[i]) + w_ * np.log(a_[i + 1]))); break
    check("isola of limit cycles found from a simulation and closed", ok_, 1, 0)
    check("isola of limit cycles: folds of cycles (LPC)", lpc_, [0.009624, 0.07992], 2e-4)
    check("isola of limit cycles: Floquet multiplier at point A (unstable cycle)", mu_[0], 1.36144, 0.03)
    check("isola of limit cycles: Floquet multiplier at point B (stable cycle)", mu_[1], 0.041368, 0.003)

    # 15. step functions floor, ceil, mod in the model text; output values; printing the equations [BIFKIT]
    import math, io, contextlib
    m = bk.Model.from_text("""
x' = a - x + 0.2*floor(x) + 0.1*ceil(x/2) + 0.05*mod(x,3) + 0.01*flr(-x)
par a=1
init x=1""", name="steps")
    num = m.numeric("a")
    xt = [0.3, 1.7, 2.5, 4.2, -1.3]
    want = [1 - x + 0.2 * math.floor(x) + 0.1 * math.ceil(x / 2) + 0.05 * (x - 3 * math.floor(x / 3)) + 0.01 * math.floor(-x) for x in xt]
    check("step functions: values of floor, ceil, mod", [float(num.f(np.array([x]), 1.0)[0]) for x in xt], want, 1e-12)
    check("step functions: derivative away from the jumps", [float(num.J(np.array([x]), 1.0)[0, 0]) for x in xt], [-0.95] * 5, 1e-12)
    m = bk.Model.from_text("""
x' = a0 + s - d1*x + b1*y^4/(1 + y^4) + 0*floor(x) + mod(0*y, 2)
y' = x - y
par a0=0.05, d1=1, b1=1.5, s=0.2
init x=0.1, y=0.1""", name="switch with step terms")
    r = bk.bifurcation(m, "s", (0, 1))
    g = lambda y: 1 - 1.5 * 4 * y ** 3 / (1 + y ** 4) ** 2
    yy = np.array([brentq(g, 0.3, 0.9), brentq(g, 0.9, 2)])
    check("step functions: folds of the switch unchanged by zero step terms", lps(r, 0, 1), yy - 0.05 - 1.5 * yy ** 4 / (1 + yy ** 4), 1e-6)
    m = bk.Model.from_text("""
x' = s + v - x
v = 2*x^2/(1 + x^2)
aux w = v + s
par s=0.1
init x=0.1""", name="outputs")
    r = bk.bifurcation(m, "s", (0, 0.5))
    b = r.branches[0]; vx = 2 * b.x[:, 0] ** 2 / (1 + b.x[:, 0] ** 2)
    d = max(np.max(np.abs(bk.output(r.num, "v", b.x, b.lam) - vx)), np.max(np.abs(bk.output(r.num, "w", b.x, b.lam) - vx - b.lam)))
    check("output: values of a definition and of an aux output (largest difference)", d, 0, 1e-12)
    h = bk.expr_handle(m, "v + 3*s")
    check("expr_handle: value of an expression, model and changed parameter", [bk.expr_handle(m, "v")([2.0]), h([2.0]), h([2.0], {"s": 1})], [1.6, 1.9, 4.6], 1e-12)
    buf = io.StringIO()
    with contextlib.redirect_stdout(buf):
        m.show()
    lines = [l for l in buf.getvalue().splitlines() if l.strip()]
    check("show: one line per variable, definition substituted", [len(lines), int(lines[0].startswith("dx/dt =")), int("v" in lines[0].split("=", 1)[1])], [1, 1, 0], 0)

    npass = sum(ok for _, ok in results)
    print(f"\n{npass}/{len(results)} checks passed in {time.time() - t0:.0f} s")
    sys.exit(0 if npass == len(results) else 1)      # exit status 1 if any check fails (for CI)
