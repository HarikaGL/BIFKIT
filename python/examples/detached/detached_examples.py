"""Sixteen small models whose one-parameter diagram has a detached branch (an isola, or a branch that
starts at a fold and is not connected to the main branch). Each one is run with the default options
of bifkit.bifurcation (D08 also needs a smaller step, see its note), and the result is checked
against the values known from the formulas or the source paper.

Usage:   python detached_examples.py            (all sixteen)
         python detached_examples.py D04 D09    (some of them)
Each example writes into the folders of its own name (d01_isola_normal_form, ...):
python/figures/detached/<name>/<name>.png and python/logs/detached/<name>/<name>.txt (console output).
The examples with two variables (D04-D10, D12) also save a phase portrait, <name>_phase_portrait.png.
The same models, written the same way, are in matlab/examples/detached/.
References (full list in README.md): Golubitsky & Schaeffer 1985 (D01-D03); Gray & Scott 1983
(D04, D05); Gray, Scott & Gray 1984 (D06); Uppal, Ray & Poore 1976 (D07); Kepley, Mischaikow &
Queirolo 2023 (D08); Das & Barik 2023 (D09, D10); Sriram 2026, J. Chem. Educ. (D11-D13; D12, D13 modified); Harika & Sriram 2026, ACS Omega (D14-D16, modified).
Authors: Alka Singh, Guturu L. Harika, Krishnamachari Sriram
"""
import os, sys, time
HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.join(HERE, "..", ".."))   # the python/ folder (it holds the bifkit folder)
import numpy as np
import bifkit as bk

CASES = [
 dict(id="D01", name="Isola normal form", file="d01_isola_normal_form",
      text="x' = mu - x^2 - lam^2\npar lam=0, mu=1\ninit x=1", par="lam", rng=(-2, 2), var="x", positive=False,
      expect="one isola, folds at lam = -1 and 1 (x = 0)", folds_ref=[-1.0, 1.0], ref="golubitsky1985"),
 dict(id="D02", name="Winged cusp: main branch and isola", file="d02_winged_cusp",
      text="x' = -(x^3 + b*x + a + lam^2)\npar lam=0, a=-1, b=-3\ninit x=-2", par="lam", rng=(-3, 3), var="x", positive=False,
      expect="main branch x < -1.532 without folds; isola for -0.347 < x < 1.879, folds at lam = -sqrt(3) and sqrt(3)", folds_ref=[-3**0.5, 3**0.5], ref="golubitsky1985"),
 dict(id="D03", name="Imperfect pitchfork: detached bistability", file="d03_imperfect_pitchfork",
      text="x' = lam*x - x^3 + e\npar lam=0, e=0.1\ninit x=0.5", par="lam", rng=(-1, 2), var="x", positive=False,
      expect="main branch x > 0; detached branch x < 0 that starts at a fold at lam = 3 (e/2)^(2/3) = 0.4072", folds_ref=[3*(0.05)**(2/3)], ref="golubitsky1985"),
 dict(id="D04", name="Cubic autocatalysis with catalyst decay (Gray-Scott)", file="d04_gray_scott_isola",
      text="a' = (1 - a)/tau - a*b^2\nb' = -b/tau + a*b^2 - k2*b\npar tau=10, k2=0.05\ninit a=1, b=0", par="tau", rng=(1, 100), var="b", positive=True,
      expect="b = 0 for every tau (main branch); isola with folds at tau = 7.639 and 52.361 (exact: 4 k2^2 tau^2 + (8 k2 - 1) tau + 4 = 0)", folds_ref=[7.63932, 52.36068], ref="gray1983"),
 dict(id="D05", name="Gray-Scott with catalyst in the feed", file="d05_gray_scott_feed",
      text="a' = (1 - a)/tau - a*b^2\nb' = (b0 - b)/tau + a*b^2 - k2*b\npar tau=10, k2=0.05, b0=0.01\ninit a=1, b=0.01", par="tau", rng=(1, 100), var="b", positive=True,
      expect="main branch at low b; isola, folds at tau = 7.0086 and 57.073", folds_ref=[7.00856, 57.07309], ref="gray1983"),
 dict(id="D06", name="Gray-Scott with the uncatalysed step A -> B", file="d06_gray_scott_uncatalysed",
      text="a' = (1 - a)/tau - a*b^2 - ku*a\nb' = -b/tau + a*b^2 + ku*a - k2*b\npar tau=10, k2=0.05, ku=0.001\ninit a=1, b=0", par="tau", rng=(1, 100), var="b", positive=True,
      expect="main branch at low b; isola, folds at tau = 7.5116 and 60.297", folds_ref=[7.51158, 60.29679], ref="graygrayscott1984"),
 dict(id="D07", name="Non-adiabatic CSTR", file="d07_cstr_isola",
      text="x1' = -x1 + Da*(1 - x1)*exp(x2/(1 + x2/g))\nx2' = -x2 + B*Da*(1 - x1)*exp(x2/(1 + x2/g)) - kap*Da*(x2 - xc)\npar Da=0.01, g=20, B=14, kap=10, xc=-1\ninit x1=0.01, x2=0", par="Da", rng=(0.001, 1), var="x1", positive=False,
      expect="main branch at low conversion; isola (ignited states), folds at Da = 0.0036207 and 0.17764", folds_ref=[0.00362, 0.17764], ref="uppal1976"),
 dict(id="D08", name="Toggle switch with the Hill exponent as parameter", file="d08_toggle_hill_isola",
      text="x1' = -x1 + l1 + d1/(1 + x2^d)\nx2' = -g2*x2 + l2 + d2/(1 + x1^d)\npar d=10, l1=0.6470, d1=0.3279, g2=0.9445, l2=0.5301, d2=0.3908\ninit x1=0.8, x2=0.8", par="d", rng=(1, 100), var="x1", positive=True,
      expect="main branch for every d; isola, folds at d = 37.772 and 63.954 (found only with ds_max = 0.01: the isola states are within 7 % of the main branch)", folds_ref=[37.7715, 63.9538], ref="kepley2023", opts=dict(ds_max=0.01)),
 dict(id="D09", name="Mutual inhibition under dual signalling: isola", file="d09_ppmi_isola",
      text="A' = gA0 + gAS*(S/JAS)^nAS/(1 + (S/JAS)^nAS) + gAB/(1 + (B/JAB)^nAB) - gA*A\nB' = gB0 + gBS*(S/JBS)^nBS/(1 + (S/JBS)^nBS) + gBA/(1 + (A/JBA)^nBA) - gB*B\npar S=10, gA0=3.78, gB0=2.53, gAS=83.5, gBS=14.8, gAB=61.6, gBA=76.9, gA=0.812, gB=0.543, JAS=283, JBS=31.2, JAB=107, JBA=26.2, nAS=5, nBS=1, nAB=5, nBA=5\ninit A=5, B=5", par="S", rng=(1, 1000), var="B", positive=True,
      expect="main branch; isola above it (Is switch), folds at S = 46.606 and 124.23", folds_ref=[46.60554, 124.22999], ref="das2023"),
 dict(id="D10", name="Mutual inhibition under dual signalling: inverted isola", file="d10_ppmi_inverted_isola",
      text="A' = gA0 + gAS*(S/JAS)^nAS/(1 + (S/JAS)^nAS) + gAB/(1 + (B/JAB)^nAB) - gA*A\nB' = gB0 + gBS*(S/JBS)^nBS/(1 + (S/JBS)^nBS) + gBA/(1 + (A/JBA)^nBA) - gB*B\npar S=10, gA0=8.62, gB0=1.57, gAS=16.3, gBS=21.3, gAB=47.1, gBA=93.1, gA=0.208, gB=0.985, JAS=1.94, JBS=16.4, JAB=7.44, JBA=53.1, nAS=2, nBS=3, nAB=5, nBA=2\ninit A=5, B=5", par="S", rng=(0.1, 100), var="B", positive=True,
      expect="main branch; isola below it (InIs switch), folds at S = 1.4897 and 6.4016", folds_ref=[1.48966, 6.40163], ref="das2023"),
 dict(id="D11", name="Hill autocatalysis: saddle-node with detached bistability", file="d11_jce_hill_autocatalysis",
      text="p' = alpha*p^2/(1 + p^2) - p\npar alpha=1\ninit p=2", par="alpha", rng=(0.01, 3), var="p", positive=True,
      expect="p = 0 for every alpha (main branch); detached branch from a fold at alpha = 2, p = 1 (exact: alpha = p + 1/p)", folds_ref=[2.0], ref="sriram2026jce"),
 dict(id="D12", name="Mutual inhibition with a new parameter beta: broken pitchfork (modified)", file="d12_jce_mutual_inhibition",
      text="p1' = alpha/(1 + p2^4) - p1\np2' = beta*alpha/(1 + p1^4) - p2\npar alpha=1, beta=1.1\ninit p1=0.5, p2=0.5",
      orig="p1' = alpha/(1 + p2^4) - p1\np2' = alpha/(1 + p1^4) - p2\npar alpha=1\ninit p1=0.5, p2=0.5",
      change="new parameter beta multiplies the production of p2 (beta = 1.1; beta = 1 is the published equation)", par="alpha", rng=(0.01, 3), var="p1", positive=True,
      expect="main branch (p1 low); detached branch from a fold at alpha = 1.16707 (equation modified: beta multiplies the production of p2; beta = 1 is the paper's symmetric pitchfork)", folds_ref=[1.1670661], ref="sriram2026jce"),
 dict(id="D13", name="Transcritical example with a constant flux h (modified)", file="d13_jce_transcritical_flux",
      text="p' = alpha*p/(1 + p) - p + h\npar alpha=1, h=-0.05\ninit p=0.5",
      orig="p' = alpha*p/(1 + p) - p\npar alpha=1\ninit p=0.5",
      change="new term +h (h = -0.05; h = 0 is the published equation)", par="alpha", rng=(0.01, 3), var="p", positive=False,
      expect="h = 0 is the transcritical example of the source; h = -0.05 separates it into two branches, the one with p > 0 starts at a fold at alpha = 1 - h + 2 sqrt(-h) = 1.49721 (p = 0.2236); equation modified: the term +h is new", folds_ref=[0.6027864, 1.4972136], ref="sriram2026jce"),
 dict(id="D14", name="SNTC (LP > BP) with a constant flux h (modified)", file="d14_embed_sntc_lp_gt_bp",
      text="x' = s*x + x^2 - x^3 + h\npar s=0, h=-0.01\ninit x=0.1", par="s", rng=(-0.5, 0.5), var="x", positive=False,
      orig="x' = s*x + x^2 - x^3\npar s=0\ninit x=0.1",
      change="new term +h (h = -0.01; h = 0 is the published equation S32/S51)",
      expect="published: transcritical at s = 0 and a fold at s = -1/4 on the branch through it; with h = -0.01 the branches separate and the upper branch is detached, starting at a fold at s = -0.230371", folds_ref=[-0.230371], ref="harika2026embed"),
 dict(id="D15", name="SNTC (LP < BP) with a constant flux h (modified)", file="d15_embed_sntc_lp_lt_bp",
      text="x' = s*x - x^2 - x^3 + h\npar s=0, h=0.01\ninit x=-0.1", par="s", rng=(-0.5, 0.5), var="x", positive=False,
      orig="x' = s*x - x^2 - x^3\npar s=0\ninit x=-0.1",
      change="new term +h (h = 0.01; h = 0 is the published equation S52)",
      expect="published: transcritical at s = 0 and a fold at s = -1/4; with h = 0.01 the branches separate and the lower branch is detached, starting at a fold at s = -0.230371", folds_ref=[-0.230371], ref="harika2026embed"),
 dict(id="D16", name="SNPF with a constant flux h (modified)", file="d16_embed_snpf",
      text="x' = s*x - x^3 + x^5 + h\npar s=0, h=0.01\ninit x=0.1", par="s", rng=(-0.5, 0.5), var="x", positive=False,
      orig="x' = s*x - x^3 + x^5\npar s=0\ninit x=0.1",
      change="new term +h (h = 0.01; h = 0 is the published equation S54/S55)",
      expect="published: pitchfork at s = 0 and two folds at s = 1/4; with h = 0.01 the pitchfork breaks into two disconnected branches, with folds at s = 0.08683, 0.235907 and 0.264193", folds_ref=[0.08683, 0.235907, 0.264193], ref="harika2026embed"),
]

# Parameter value of the phase portrait of every example with two variables: a value at which the
# detached branch exists, so that the portrait shows the steady states of both branches.
PORTRAIT = {"D04": 20.0, "D05": 20.0, "D06": 20.0, "D07": 0.03, "D08": 50.0, "D09": 80.0, "D10": 3.0, "D12": 2.0}


def style(ax, xlabel, ylabel):
    """Axis labels (no title: the file name identifies the figure); frame, ticks, grid and line widths come
    from the shared bifkit figure style (bifkit.publication_style), the same for every figure of the package."""
    ax.set_xlabel(xlabel)
    ax.set_ylabel(ylabel)
    # figure style [BIFKIT]
    bk._pub_axes(ax)


def run(ex_id, show=False):
    """Diagram of one example: prints what bifkit finds next to what is expected, saves the figure."""
    import matplotlib
    if not show:
        matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    e = next(x for x in CASES if x["id"] == ex_id)
    EX = bk.example("detached", e["file"])
    t0 = time.time()
    # model [BIFKIT]
    m = bk.Model.from_text(e["text"], name=e["id"])
    res = bk.bifurcation(m, e["par"], e["rng"], positive=e["positive"], **e.get("opts", {}))
    lo, hi = e["rng"]
    lp = sorted(v.lam for v in res.events if v.kind == "LP" and lo <= v.lam <= hi)
    hb = sorted(v.lam for v in res.events if v.kind == "HB" and lo <= v.lam <= hi and res.sys.physical(v.x, v.lam))
    print(f"{e['id']}  {e['name']}")
    print(f"    folds found : {', '.join(f'{v:.5g}' for v in lp) or 'none'}")
    if hb:
        print(f"    Hopf points : {', '.join(f'{v:.5g}' for v in hb)}")
    print(f"    expected    : {e['expect']}")
    ref = e.get("folds_ref")
    if ref is not None:
        ok = len(lp) == len(ref) and np.allclose(sorted(lp), sorted(ref), rtol=1e-3, atol=1e-6)
        print(f"    check       : {'PASS' if ok else 'FAIL'} (folds against the independent values, rel. tol. 1e-3)")
    print(f"    shape label : {res.shapes(e['var'])[1]}")
    print(f"    time        : {time.time() - t0:.1f} s")
    logx = e["par"] in ("tau", "Da", "S") and hi / max(lo, 1e-300) >= 100
    if e.get("orig"):                                  # modified example: published equation | modified equation
        m0 = bk.Model.from_text(e["orig"], name=e["id"] + " published")
        res0 = bk.bifurcation(m0, e["par"], e["rng"], positive=e["positive"], **e.get("opts", {}))
        print(f"    published   : {sorted(set((v.kind, round(v.lam, 5)) for v in res0.events if lo <= v.lam <= hi))}  |  {res0.shapes(e['var'])[1]}")
        print(f"    change      : {e['change']}")
        fig, (ax0, ax) = plt.subplots(1, 2, figsize=(12.0, 4.6))
        res0.plot(e["var"], ax=ax0, logx=logx)
        style(ax0, e["par"] + "   (published equation)", e["var"])       # left panel
        res.plot(e["var"], ax=ax, logx=logx)
        style(ax, e["par"] + "   (modified equation)", e["var"])         # right panel
    else:
        fig, ax = plt.subplots(figsize=(6.4, 4.6))
        res.plot(e["var"], ax=ax, logx=logx)
        style(ax, e["par"], e["var"])
    fig.tight_layout()
    bk.savefig(fig, EX)
    if not show:
        plt.close(fig)
    if e["id"] in PORTRAIT:                          # models with two variables: the phase plane
        lam_pp = PORTRAIT[e["id"]]
        v1, v2 = m.var_names
        fig2, ax2 = plt.subplots(figsize=(5.6, 4.8))
        bk.phase_portrait(res, v1, v2, lam_pp, ax=ax2)
        print(f"    phase portrait : plane ({v1}, {v2}) at {e['par']} = {lam_pp:g}")
        fig2.tight_layout()
        bk.savefig(fig2, EX, "phase_portrait")
        if not show:
            plt.close(fig2)
    return res, lp


if __name__ == "__main__":
    ids = sys.argv[1:] or [x["id"] for x in CASES]
    for i in ids:
        run(i)
