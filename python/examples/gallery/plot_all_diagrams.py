"""Every bifurcation diagram of the BIFKIT examples and tests, one figure each
(python/figures/gallery/plot_all_diagrams/NN_name.png), plus an overview page (00_overview.png, each panel
marked with its file name). Python counterpart of matlab/examples/gallery/plot_all_diagrams.m,
with the same 22 cases, ranges and options. The diagrams are computed in parallel (worker processes).
Limit cycles are continued from every physical Hopf point; the three cases whose cycle has to be started
from a simulation (FitzHugh-Nagumo relaxation cycle, Rossler, SNIC without a Hopf point) start from the
same state as in MATLAB: dict(lam=value, x=state), continued both ways (Tutorials, step 7).

Usage: python plot_all_diagrams.py            all 22 cases
       python plot_all_diagrams.py 3 15 16    some cases (numbers as in the MATLAB file)
Authors: Alka Singh, Guturu L. Harika, Krishnamachari Sriram
"""
import os, sys, time
HERE = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, os.path.join(HERE, "..", ".."))
import numpy as np
import bifkit as bk

PPMISA = """H(x,J,n) = (x/J)^n/(1+(x/J)^n)
A' = ga0 + gas*H(S,Jas,nas) + gab*(1-H(B,Jab,nab)) - gma*A
B' = gb0 + gbs*H(S,Jbs,nbs) + gba*(1-H(A,Jba,nba)) + gbb*H(B,Jbb,nbb) - gmb*B
par S=1
init A=100, B=100"""
PPN = "ga0 gas gab gb0 gbs gba gbb Jas Jbs Jab Jba Jbb nas nbs nab nba nbb gma gmb".split()
PPSETS = [("ppMISA: mushroom", "ppmisa_mushroom", [6.728, 69.71, 19.976, 9.016, 85.426, 84.17, 26.728, 206.145, 49.66, 1474.3, 689.8, 1647.3, 7, 9, 4, 7, 3, 0.022, 0.078]),
          ("ppMISA: isola", "ppmisa_isola", [8.626, 87.121, 26.57, 6.502, 68.618, 69.619, 83.937, 527.36, 140.48, 1344.7, 261.91, 1702.2, 10, 7, 6, 1, 10, 0.052, 0.087]),
          ("ppMISA: inverted isola", "ppmisa_inverted_isola", [4.94, 67.83, 17.59, 6.58, 54.04, 83.35, 95.88, 50.72, 177.13, 6214.3, 1068.3, 740.86, 6, 8, 7, 9, 4, 0.0422, 0.071]),
          ("ppMISA: inverted mushroom", "ppmisa_inverted_mushroom", [9.598, 51.036, 80.269, 2.798, 99.061, 80.335, 32.922, 43.718, 83.546, 1233.4, 1152.2, 425.716, 8, 8, 2, 3, 7, 0.053, 0.081])]
F7 = dict(hsf1tot=288.742, hsetot=1323.216, pp5tot=92.0, mk3tot=39.07797, kh2=0.00013, kh22=0.00006, kh3=0.00807, kh33=0.00645,
          kh4=0.0004, kh44=0.00001, kd=0.065, k1=1.6, k11=1.05061, k2=0.08, k3=5.28762, k33=1.06534, k4=0.12916, h1=0.36241,
          h11=0.25773, h2=0.94724, h3=0.06404, h33=0.00099, h4=0.02342, h44=0.013, h5=0.06271, h6=0.53447, h66=0.00128,
          k5=0.02391, k55=0.00084, k6=2.88988, h7=0.00829, h77=0.0064, h8=0.01778, h9=0.05795, h99=0.013, k7=0.01644,
          k77=0.00088, k8=2.39472, h10=0.06349, h101=0.01089, h111=0.06264, h12=0.06391, h121=0.00844, kl1=8.73649,
          kl11=1.2, kl2=0.00109, kl21=0.05428, kd1=0.0065, kd2=0.35868)
MAPK = """A = ATOT - (x1 + x2 + x3 + x4 + x5 + x6)
K = KTOT - (x3 + x4)
P = PTOT - (x5 + x6)
x1' = k2*x3 - (k3*x1*K - k33*x4) + k6*x5 - (k7*x1*P - k77*x6)
x2' = k4*x4 - (k5*x2*P - k55*x5)
x3' = k1*A*K - k11*x3 - k2*x3
x4' = k3*x1*K - k33*x4 - k4*x4
x5' = k5*x2*P - k55*x5 - k6*x5
x6' = k7*x1*P - k77*x6 - k8*x6
par ATOT=1, KTOT=117.582333679, PTOT=72.0171550729, k1=0.00441397772725, k11=0.0245124940239, k2=0.0561300620748
par k3=0.321817080688, k33=2.178617032, k4=0.113130274299, k5=0.927705694587, k55=0.00351571781233, k6=0.0221617289417
par k7=4.41554807922, k77=0.0013030413213, k8=0.628744877813
init x1=0, x2=0, x3=0, x4=0, x5=0, x6=0"""


def cases():
    """(model source, parameter, range, variable, title, file, bifurcation options, cycles: 'hopf', a start dict(lam, x), a list of these, or '', cycle options, log x)"""
    C = []
    add = lambda *a: C.append(a)
    add(("text", "x' = a0 + s - d1*x + b1*y^4/(1 + y^4)\ny' = x - y\npar a0=0.05, d1=1, b1=1.5, s=0.2\ninit x=0.1, y=0.1"), "s", (0, 1), "y", "positive-feedback switch (S-shaped)", "switch", {}, "", {}, False)
    add(("text", "x' = mu*x - x^3\ny' = -y + x^2\npar mu=0.5\ninit x=0, y=0"), "mu", (-1, 1), "x", "supercritical pitchfork", "pitchfork", dict(positive=False), "", {}, False)
    add(("text", "x' = a - (b+1)*x + x^2*y\ny' = b*x - x^2*y\npar a=1, b=1\ninit x=1, y=1"), "b", (0.5, 3.5), "x", "Brusselator: supercritical Hopf", "brusselator", {}, "hopf", {}, False)
    add(("text", "v' = v - v^3/3 - w + I\nw' = eps*(v + a - b*w)\npar I=0, a=0.7, b=0.8, eps=0.08\ninit v=-1.2, w=-0.6"), "I", (0, 2), "v", "FitzHugh-Nagumo: two Hopf points", "fhn", dict(positive=False), ["hopf", dict(lam=0.9, x=[2.0, 1.0])], dict(max_steps=300), False)   # + the relaxation cycle
    cs = "A' = -k0*A - k1*A*B^2/(1+B^2) + k2*B\nB' =  k0*A + k1*A*B^2/(1+B^2) - k2*B\ntotal Tot = A + B\npar k0=0.05, k1=1, k2=1, Tot=3.1\ninit A=3, B=0.1"
    add(("text", cs), "k0", (0.001, 0.5), "B", "conserved switch, parameter k0", "conserved_k0", dict(log_parameter=False), "", {}, False)
    add(("text", cs), "Tot", (0.1, 10), "B", "conserved switch, parameter Tot", "conserved_tot", dict(log_parameter=False), "", {}, False)
    dsp = ("A' = -A*K + AK + 0.5*ApP\nAp' = -Ap*K - Ap*P + 0.1*AK + ApK + ApP + 0.1*AppP\nApp' = -App*P + 0.5*ApK + AppP\nAK' = A*K - 1.1*AK\n"
           "ApK' = Ap*K - 1.5*ApK\nAppP' = App*P - 1.1*AppP\nApP' = Ap*P - 1.5*ApP\nK' = -A*K + 1.1*AK - Ap*K + 1.5*ApK\nP' = -App*P + 1.1*AppP - Ap*P + 1.5*ApP\n"
           "total ATotal = A + Ap + App + AK + ApK + AppP + ApP\ntotal KTotal = K + AK + ApK\ntotal PTotal = P + AppP + ApP\n"
           "par ATotal=1, KTotal=0.1, PTotal=0.1\ninit A=1, Ap=0.1, App=0.1, AK=0.01, ApK=0.01, AppP=0.01, ApP=0.01, K=0.1, P=0.1")
    add(("text", dsp), "ATotal", (0.01, 10), "A", "dual phosphorylation: symmetry-breaking pitchfork", "krishnan_fig2a", {}, "", {}, False)
    for title, file, v in PPSETS:
        add(("text", PPMISA), "S", (0.1, 2000), "B", title, file, dict(parameters=dict(zip(PPN, v))), "", {}, True)
    hsp = ("xpp", os.path.join(HERE, "..", "models", "pone_xppaut_HSP90.ode"))
    free = ["mk3", "pp5", "hsf1", "hse"]
    f11 = dict(F7, k2=0.038)
    add(hsp, "kstress", (0.001, 1.5), None, "HSP90 Fig 7: mushroom + Hopf", "hsp90_fig7", dict(parameters=F7, constraints=free, log_parameter=False), "", {}, False)
    add(hsp, "kstress", (0.001, 1.5), None, "HSP90 Fig 11 (k2 = 0.038): isola", "hsp90_fig11", dict(parameters=f11, constraints=free, log_parameter=False), "", {}, False)
    add(hsp, "kstress", (0.001, 1.5), None, "HSP90 Fig 8B: irreversible switch", "hsp90_fig8b", dict(constraints=free, log_parameter=False), "", {}, False)
    add(("text", "x' = x*(lam - x^2 - y^2) - y*(1 - y)\ny' = y*(lam - x^2 - y^2) + x*(1 - y)\npar lam=0.5\ninit x=0.1, y=0"), "lam", (-0.5, 2), "x", "SNIPER: cycle ends on a fold", "sniper", dict(positive=False), "hopf", dict(t_max_factor=30), False)
    add(("text", "x' = y\ny' = mu*y + x - x^2 + x*y\npar mu=-1.5\ninit x=1, y=0"), "mu", (-1.5, 0), "x", "homoclinic (saddle-loop, SLC)", "homoclinic", dict(positive=False), "hopf", dict(t_max_factor=30), False)
    add(("text", "x' = mu*x - y - x*(x^2 + y^2)\ny' = x + mu*y - y*(x^2 + y^2)\npar mu=-0.5\ninit x=0.1, y=0"), "mu", (-0.5, 0.5), "x", "Hopf normal form (supercritical)", "hopf_normal_form", dict(positive=False), "hopf", dict(max_steps=60), False)
    add(("text", "x' = x*(mu + (x^2+y^2) - (x^2+y^2)^2) - y\ny' = y*(mu + (x^2+y^2) - (x^2+y^2)^2) + x\npar mu=-0.5\ninit x=0.1, y=0"), "mu", (-0.5, 0.5), "x", "Bautin: subcritical Hopf + LPC", "bautin", dict(positive=False), "hopf", {}, False)
    add(("text", "x' = -y - z\ny' = x + a*y\nz' = b + z*(x - c)\npar a=0.2, b=0.2, c=2\ninit x=1, y=1, z=0"), "c", (1.5, 3.2), "x", "Rossler: period doubling (PD)", "rossler", dict(positive=False), dict(lam=2.0, x=[1.0, 1.0, 0.0]), dict(max_steps=120), False)
    add(("text", "x' = x*(1 - x^2 - y^2) - y*(lam - y)\ny' = y*(1 - x^2 - y^2) + x*(lam - y)\npar lam=1.5\ninit x=1, y=0"), "lam", (0.5, 2), "x", "SNIC without a Hopf point", "snic_no_hopf", dict(positive=False), dict(lam=1.5, x=[1.0, 0.0]), dict(t_max_factor=30), False)
    add(("text", MAPK), "ATOT", (1e-2, 1e4), "x2", "MAPK: detached bistability", "mapk_detached", dict(constraints=["A", "K", "P"]), "", {}, True)
    add(("text", "u' = s + a1/(1 + v^n1) - u\nv' = a2/(1 + u^n2) - v\npar s=0, a1=4, a2=4, n1=3, n2=3\ninit u=0.1, v=3"), "s", (0, 3), "u", "toggle switch (TEMPLATE): irreversible", "toggle", {}, "", {}, False)
    return C


def _model(src):
    import warnings
    with warnings.catch_warnings():                 # the ppMISA text leaves its parameters open: their
        warnings.filterwarnings("ignore", message="symbols without a value")   # values come with parameters=
        # model [BIFKIT]
        return bk.Model.from_text(src[1]) if src[0] == "text" else bk.Model.from_xpp(src[1])


def compute(k):
    """Diagram and cycles of case k (1-based); runs in a worker process."""
    src, par, rng, var, title, file, opts, cyc, cyopts, logx = cases()[k - 1]
    t0 = time.time()
    m = _model(src); var = var or m.var_names[-1]
    # bifurcation diagram [BIFKIT]
    res = bk.bifurcation(m, par, rng, **opts)
    cycles = []
    for s0 in (cyc if isinstance(cyc, list) else [cyc]):      # 'hopf' and/or dict(lam=.., x=..)
        if s0 == "hopf":
            for e in res.events:
                if e.kind == "HB" and rng[0] <= e.lam <= rng[1] and res.sys.physical(e.x, e.lam):
                    try:
                        cycles.append(bk.limit_cycles(res, e, **cyopts))
                    except Exception:
                        pass
        elif isinstance(s0, dict):                            # a cycle found by simulation, continued both ways
            try:
                cycles.append(bk.limit_cycles(res, s0, **cyopts))
            except Exception:
                pass
    return k, res, cycles, var, time.time() - t0


def compute_and_plot(k):
    """Case k in a worker process: diagram, cycles, class and figure. Only text and the file name go
    back to the main process (a diagram holds compiled model functions, which cannot be sent between
    processes)."""
    import matplotlib; matplotlib.use("Agg"); import matplotlib.pyplot as plt
    # figure style [BIFKIT]
    bk.publication_style()
    C = cases()
    k, res, cycles, var, sec = compute(k)
    title, file, logx = C[k - 1][4], C[k - 1][5], C[k - 1][9]
    cl = bk.classify(res, cycles, var); lab = res.shapes(var)[1]
    fig, ax = plt.subplots(figsize=(7.6, 5.2))
    res.plot(var, ax=ax, logx=logx)
    for cy in cycles:
        # add the min/max of the limit cycles: solid stable, dotted unstable
        cy.plot(res, var, ax=ax)
    # no title: the file name identifies the case; the class and shape labels are printed in the log only
    EX = bk.example("gallery", "plot_all_diagrams")
    fig.tight_layout()
    p = bk.savefig(fig, EX.file("figures", f"{k:02d}_{file}.png"), close=True)   # save the figure
    # period-scaling evidence (SNIPER vs homoclinic) for every cycle branch with an infinite-period end
    ns = 0
    for cy in cycles:
        for w in (1, 2):
            et = cy.end_type if w == 1 else cy.end_type2
            if not et or "Hopf-Hopf" in et:
                continue
            ns += 1
            axs = bk.plot_cycle_scaling(cy, end=w, name=res.lam_name)
            bk.savefig(axs[0].figure, EX.file("figures", f"{k:02d}_{file}_scaling{ns}.png"), close=True)   # save the figure
    return k, title, cl["label"], lab, sec, p


def main(which):
    from concurrent.futures import ProcessPoolExecutor
    C = cases(); which = which or list(range(1, len(C) + 1))
    t0 = time.time()
    # the way worker processes are started on this operating system [BIFKIT]
    nw = bk.available_cores()
    with ProcessPoolExecutor(max_workers=nw, mp_context=bk._mp_context()) as ex:
        results = list(ex.map(compute_and_plot, which))
    tasks = sum(r[4] for r in results)
    bk._runlog_add(time.time() - t0, tasks, nw)
    figs = []
    for k, title, label, lab, sec, p in results:
        figs.append(p)
        print(f"{k:2d} {title:42s} {sec:6.1f} s  class {label:28s} {lab}")
    if len(which) == len(C):
        from PIL import Image, ImageDraw
        Image.MAX_IMAGE_PIXELS = None
        ims = [Image.open(p).convert("RGB") for p in figs]; W = 760; S = 26      # S: strip for the file name
        ims = [im.resize((W, int(im.size[1] * W / im.size[0]))) for im in ims]; H = max(im.size[1] for im in ims) + S
        G = Image.new("RGB", (W * 4, H * ((len(ims) + 3) // 4)), "white"); D = ImageDraw.Draw(G)
        for i, im in enumerate(ims):
            G.paste(im, ((i % 4) * W, (i // 4) * H + S))
            D.text(((i % 4) * W + 12, (i // 4) * H + 6), os.path.basename(figs[i])[:-4], fill="black")
        G.save(EX.file("figures", "00_overview.png"))


if __name__ == "__main__":
    EX = bk.example("gallery", "plot_all_diagrams")
    main([int(a) for a in sys.argv[1:]])
