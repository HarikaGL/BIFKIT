"""
bifkit applied to Ramesh & Krishnan, "Symmetry breaking meets multisite modification",
eLife 2021;10:e65358. All parameter values from Appendix 2 (unlisted constants = 1).

What this script does
  1. Figure 2 (Case 1 / Case 2 symmetry breaking): steady-state diagrams in ATotal, the
     pitchfork, its type, and the invariants (absolute concentration robustness) of the
     asymmetric branches compared with the closed forms of Appendix 1.
  2. Figure 3 and Appendix 2 figures (Case 3): Hopf points, pitchforks, folds.
  3. Hopf analysis: first Lyapunov coefficient (super/subcritical), symmetric vs
     symmetry-breaking Hopf from the parity of the critical eigenvector, periodic-orbit
     continuation with min/max envelopes, Floquet stability, period growth, and the
     spatiotemporal symmetry x(t + T/2) = sigma x(t) of the orbits.

Run:   python dual_phosphorylation.py            (steady states; cycles only if a run with --cycles saved them)
       python dual_phosphorylation.py --cycles   (also (re)compute periodic orbits; slow, ~10-40 min)
       python dual_phosphorylation.py --verify   (also computes every diagram a second way, see below; hours)

Two ways to compute the steady states
  Each diagram is computed by following the steady-state curves from many starting points (way 1;
  5 to 10 s per diagram). For mass-action models BIFKIT can in addition search for ALL steady states at
  12 values of ATotal by homotopy continuation and confirm that each of them lies on a traced curve
  (way 2, the option exhaustive of bk.bifurcation, on by default for small models). For the models of
  this article with 14 and 16 variables this search follows 2048 paths per value and takes 1 to 3
  minutes per value, 15 to 30 minutes per diagram. This script therefore uses way 1 (exhaustive=False).
  With --verify every diagram is also computed with way 2 and the two results are compared: number of
  physical branches, every physical bifurcation point, and the number of steady states found by the
  homotopy search that lie on the traced curves. The comparison is printed and saved in
  dual_phosphorylation_verify.txt (data folder).
Output (group dual_phosphorylation, example dual_phosphorylation):
       python/figures/dual_phosphorylation/dual_phosphorylation/dual_phosphorylation_<figure>.png
       python/data/dual_phosphorylation/dual_phosphorylation/     results.txt and the cycles (<case>_cyc.pkl)
       python/logs/dual_phosphorylation/dual_phosphorylation/     console output
The panels carry letters (a), (b), ...; the log names the figure of the article that each panel reproduces.
Authors: Alka Singh, Guturu L. Harika, Krishnamachari Sriram
"""
import os, sys, time, pickle, warnings
sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", ".."))
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
warnings.simplefilter("ignore")
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import bifkit as bk
import models as M

HERE = os.path.dirname(os.path.abspath(__file__))
EX = bk.example("dual_phosphorylation", "dual_phosphorylation")
LOG = open(EX.file("data", "dual_phosphorylation_results.txt"), "w", encoding="utf-8")
COMPUTE_CYCLES = "--cycles" in sys.argv
VERIFY = "--verify" in sys.argv            # also compute every diagram with the search for all steady states (hours)


def say(*a):
    s = " ".join(str(x) for x in a)
    print(s); LOG.write(s + "\n"); LOG.flush()


# ------------------------------------------------------------------ analytic invariants (Appendix 1)
def c(kb, kub, k):
    return kb / (kub + k)

INVARIANTS = {
    # ordered, Case 1: Ap = k1 / (c2 (k2 - k1))
    "Fig2A": {"Ap": 0.1 / (c(1, 1, 0.5) * (0.5 - 0.1))},
    # random system 1, Case 1: root of eq. (16)
    "Fig2B": {"A01": (lambda c1, c2, d1, k1, k2, a1, a2: c1 * k1 * a2 / (-((k1 - k2) * c1 - d1 * k2) * c2 * a2 - c2 * d1 * k2 * a1))(
        c(1, 1, 0.1), c(1, 1, 1), c(1, 1, 0.25), 0.1, 1, 0.25, 0.4)},
    "Fig2C": {"A01": 0.2222, "A10": 1.25},           # system 3, Case 1 (Appendix 1)
    "Fig2D": {"A00": 2.948, "A11": 0.9396},          # system 3, Case 2
    "Fig2E": {"A00": 0.1579, "A11": 0.06604},        # mixed random 2, Case 2
    # random system 1, Case 3: A01 + A10 = -(c1c2k1k2 + c3c4k3k4) / (c2c4((c1k1 - (c1+c3)k4)k2 + c3k3k4))
    "Fig3A1": {"Apartial": (lambda c1, c2, c3, c4, k1, k2, k3, k4: -(c1*c2*k1*k2 + c3*c4*k3*k4) /
                            (c2*c4*((c1*k1 - (c1 + c3)*k4)*k2 + c3*k3*k4)))(
        c(100, 1, 100), c(1, 1, 2), c(100, 1, 0.01), c(0.1, 1, 20), 100, 2, 0.01, 20)},
}
INVARIANTS["Fig3A2"] = dict(INVARIANTS["Fig3A1"])

# ------------------------------------------------------------------ the cases
CASES = [
    # key, constructor, symmetry, range, (pair of mirror variables), invariant variables, title
    ("Fig2A", M.ordered, "ordered_case1", 20, ("A", "App"), ["Ap"], "Fig 2A  ordered DSP, Case 1"),
    ("Fig2B", M.system1, "sys1_case1", 20, ("A00", "A11"), ["A01", "A10"], "Fig 2B  random sys 1, Case 1"),
    ("Fig2C", M.system3, "sys3_case1", 20, ("A00", "A11"), ["A01", "A10"], "Fig 2C  random sys 3, Case 1"),
    ("Fig2D", M.system3, "sys3_case2", 20, ("A01", "A10"), ["A00", "A11"], "Fig 2D  random sys 3, Case 2"),
    ("Fig2E", M.mixed2, "mixed2_case2", 20, ("A01", "A10"), ["A00", "A11"], "Fig 2E  mixed random 2, Case 2"),
    ("Fig3A1", M.system1, "sys1_case3", 30, ("A00", "A11"), ["Apartial"], "Fig 3A-1  sys 1, Case 3 (Hopf + pitchfork)"),
    ("Fig3A2", M.system1, "sys1_case3", 40, ("A00", "A11"), ["Apartial"], "Fig 3A-2  sys 1, Case 3 (pitchfork)"),
    ("Fig3B1", M.system3, "sys3_case3", 30, ("A00", "A11"), ["Aends"], "Fig 3B-1  sys 3, Case 3 (Hopf)"),
    ("Fig3B2", M.system3, "sys3_case3", 60, ("A00", "A11"), ["Aends"], "Fig 3B-2  sys 3, Case 3 (pitchfork)"),
    ("App2A", M.system1, "sys1_case3", 40, ("A00", "A11"), ["Apartial"], "App 2-fig 2A  sys 1 (Hopf)"),
    ("App2C", M.system1, "sys1_case3", 30, ("A00", "A11"), ["Apartial"], "App 2-fig 2  sys 1 (supercritical pitchfork)"),
    ("App7L", M.system1, "sys1_case3", 30, ("A00", "A11"), ["Apartial"], "App fig  sys 1 (Hopf + pitchfork)"),
]
HOPF_CASES = ["Fig3A1", "Fig3B1", "App2A", "App7L"]

def physical_part(r, hi):
    """Number of branches with physical states in the range, and the physical bifurcation points in it."""
    nb = sum(1 for b in r.branches if (b.physical & (b.lam <= hi)).any())
    ev = sorted((e.kind, e.lam) for e in r.events if r.sys.physical(e.x, e.lam) and e.lam <= hi)
    return nb, ev


def compare_ways(key, r1, r2, hi, seconds):
    """Compare the diagram of way 1 (r1) with the diagram of way 2 (r2, with the search for all steady states)."""
    n1, e1 = physical_part(r1, hi)
    n2, e2 = physical_part(r2, hi)
    same = n1 == n2 and len(e1) == len(e2) and all(a[0] == b[0] and abs(a[1] - b[1]) <= 1e-4 * max(1.0, abs(a[1])) for a, b in zip(e1, e2))
    rc = getattr(r2, "root_check", [])            # per value of ATotal: (value, steady states found, of these on the traced curves)
    found, on = sum(v[1] for v in rc), sum(v[2] for v in rc)
    return dict(key=key, same=same, n1=n1, n2=n2, e1=e1, e2=e2, values=len(rc), found=found, on=on, seconds=seconds)


results = {}
verify_rows = []
t0 = time.time()
for key, ctor, sym, hi, pair, invs, title in CASES:
    m = ctor()
    # test whether swapping the variables leaves the equations unchanged (error near 1e-16: a symmetry) [BIFKIT]
    err = bk.check_symmetry(m, M.SYM[sym], M.P[key])
    # (way 1: the curves are followed from many starting points; exhaustive=False leaves out the search
    # for all steady states by homotopy, which takes 15 to 30 minutes per diagram for these models)
    r = bk.bifurcation(m, "ATotal", (0.01, hi), parameters=M.P[key], exhaustive=False)
    results[key] = (m, r)
    if VERIFY:
        tv = time.time()
        rv = bk.bifurcation(m, "ATotal", (0.01, hi), parameters=M.P[key], exhaustive=True)
        verify_rows.append(compare_ways(key, r, rv, hi, time.time() - tv))
    say(f"\n================ {title}   (symmetry {sym}: equivariance error {err:.1e})")
    say(r.describe())
    for e in sorted(r.events, key=lambda e: e.lam):
        if not r.sys.physical(e.x, e.lam):
            continue
        extra = f"  l1 = {e.info['l1']:.4g} ({e.info['criticality']}), period {2*np.pi/e.info['omega']:.4g}" if e.kind == "HB" and "l1" in e.info else ""
        say(f"   {e.kind}  ATotal = {e.lam:.6g}{extra}")
    for d in bk.symmetry_analysis(r, M.SYM[sym]):
        if not d["physical"]:
            continue
        if d["event"] == "LP" and not d["symmetric_state"] and "vertex" not in d["classification"]:
            say(f"   -> {d['event']} {d['lam']:.5g}: {d['classification']}")
        else:
            say(f"   -> {d['event']} {d['lam']:.5g}: {d['classification']}  [critical eigenvector {d['eigenvector']}]")
    S = bk._perm_matrix(m, M.SYM[sym])
    for v in invs:
        vals = []
        for b in r.branches:
            asym = np.linalg.norm(b.x @ S.T - b.x, axis=1) / np.linalg.norm(b.x, axis=1) > 1e-3
            sel = asym & b.physical & (b.lam <= hi)
            if sel.sum() > 3:
                vals.append(r.num.output(v, b.x[sel], b.lam[sel]))
        if vals:
            vv = np.concatenate(vals)
            ref = INVARIANTS.get(key, {}).get(v)
            spread = (vv.max() - vv.min()) / max(abs(vv.mean()), 1e-300)
            # called invariant only when it is constant to 1e-3 (Aends in Fig 3B-2 varies by 9 %)
            word = "invariant on asymmetric states" if spread <= 1e-3 else "NOT constant on asymmetric states"
            say(f"   {word}: {v} = {vv.mean():.6g} (relative spread {spread:.1e})"
                + (f";  Appendix 1 closed form: {ref:.6g}" if ref is not None else ""))
say(f"\nsteady-state part: {time.time() - t0:.0f} s")
if VERIFY:
    fmt = lambda ev: ", ".join(f"{k} {v:.6g}" for k, v in ev) or "none"
    lines = ["Dual phosphorylation: every diagram computed in two ways",
             "way 1: steady-state curves followed from many starting points (exhaustive=False)",
             "way 2: in addition all steady states by homotopy at 12 values of ATotal (exhaustive=True)", ""]
    for v in verify_rows:
        lines += [f"{v['key']}: {'SAME' if v['same'] else 'DIFFERENT'}   (way 2: {v['seconds']:.0f} s)",
                  f"   physical branches: way 1 {v['n1']}, way 2 {v['n2']}",
                  f"   physical bifurcation points, way 1: {fmt(v['e1'])}",
                  f"   physical bifurcation points, way 2: {fmt(v['e2'])}",
                  f"   homotopy search: {v['found']} physical steady states at {v['values']} values of ATotal, {v['on']} of them on the traced curves"]
    n_same = sum(v["same"] for v in verify_rows)
    lines += ["", f"{n_same} of {len(verify_rows)} diagrams are the same in both ways"]
    say("\n================ the two ways compared\n" + "\n".join(lines))
    with open(EX.file("data", "dual_phosphorylation_verify.txt"), "w", encoding="utf-8") as fh:
        fh.write("\n".join(lines) + "\n")


# ------------------------------------------------------------------ figure: Figure 2 panels
# colour of every species, the same in all panels and figures
SPECIES_COLOUR = {"A00": "tab:blue", "A01": "tab:green", "A10": "tab:red", "A11": "tab:orange", "A": "tab:brown",
                  "Ap": "tab:pink", "App": "tab:gray", "Apartial": "tab:purple", "Aends": "tab:cyan"}


def panel(ax, key, pair, invs, title, cyc=None, logy=False):
    """One representative of the mirror pair (its partner traces the same set of curves, since the
    asymmetric states come in mirror-image pairs) plus the invariant species. Every species has its own
    colour in all panels (SPECIES_COLOUR), so that one legend below the figure serves all panels."""
    m, r = results[key]
    shown = [pair[0]] + list(invs)
    ys = []
    for v in shown:
        col = SPECIES_COLOUR[v]
        # plot the diagram [BIFKIT]
        r.plot(v, ax=ax, color=col, label=v, show_nonphysical=False)
        if cyc is not None and v in m.var_names:
            cyc_plot(ax, cyc, m, v, col)
            ys.append(cyc["xmax"][:, m.var_names.index(v)]); ys.append(cyc["xmin"][:, m.var_names.index(v)])
        ref = INVARIANTS.get(key, {}).get(v)
        if ref is not None:
            ax.axhline(ref, color=col, lw=1.5, ls=(0, (1, 2)))
        for b in r.branches:
            sel = b.physical & (b.lam <= r.lam_range[1])
            ys.append(r.num.output(v, b.x[sel], b.lam[sel]))
    ys = np.concatenate([y for y in ys if len(y)])
    ax.set_ylabel("concentration")
    if logy:
        ax.set_yscale("log")
        pos = ys[ys > 0]
        ax.set_ylim(0.5 * pos.min(), 2 * pos.max())
    else:
        ax.set_ylim(0, 1.08 * np.nanmax(ys))
    ax.set_title(title)                              # not drawn: bk.savefig prints it in the log next to the panel letter


def cyc_plot(ax, cy, m, v, color):
    k = m.var_names.index(v)
    lam, st = cy["lam"], cy["stable"]
    ax.fill_between(lam, cy["xmin"][:, k], cy["xmax"][:, k], where=st, color=color, alpha=0.15, lw=0)
    for arr in (cy["xmin"][:, k], cy["xmax"][:, k]):
        ax.plot(lam, np.where(st, arr, np.nan), "-", color=color, lw=1.5)
        ax.plot(lam, np.where(~st, arr, np.nan), ":", color=color, lw=1.5)


fig, axs = plt.subplots(2, 3, figsize=(15, 8.5))
for ax, (key, _, _, _, pair, invs, title) in zip(axs.ravel(), CASES[:5]):
    panel(ax, key, pair, invs, title)
axs.ravel()[-1].axis("off")
# (no text box on the figure: the caption describes line styles and markers) [BIFKIT]
fig.tight_layout(); bk.savefig(fig, EX, "figure2_case1_case2", close=True)


# ------------------------------------------------------------------ periodic orbits [BIFKIT]
def get_cycles(key):
    path = EX.file("data", f"dual_phosphorylation_{key}_cyc.pkl")
    if os.path.exists(path) and not COMPUTE_CYCLES:
        return pickle.load(open(path, "rb"))
    if not COMPUTE_CYCLES:
        return None
    m, r = results[key]
    hb = [e for e in r.events if e.kind == "HB"][0]
    t = time.time()
    cy = bk.limit_cycles(r, hb, max_steps=300, rtol=1e-8, atol=1e-11, ds_max=0.2, t_max_factor=15, verbose=True)
    sym = [c for c in CASES if c[0] == key][0][2]
    sts = [bk.spatiotemporal_symmetry(m, M.SYM[sym], tt, X) for (l, tt, X) in cy.orbits]
    d = dict(lam=cy.lam, period=cy.period, xmin=cy.xmin, xmax=cy.xmax, stable=cy.stable, events=cy.events,
             orbits=cy.orbits, end=cy.end, mults=cy.multipliers, hopf_lam=hb.lam, l1=hb.info.get("l1"), sts=sts,
             var_names=m.var_names)
    pickle.dump(d, open(path, "wb"))
    say(f"   cycles {key}: {len(cy.lam)} orbits in {time.time() - t:.0f} s, end: {cy.end}")
    return d


CYC = {k: get_cycles(k) for k in HOPF_CASES}
say("\n================ periodic orbits born at the Hopf points")
for k, cy in CYC.items():
    if cy is None:
        say(f"   {k}: not computed (run with --cycles)"); continue
    shifts = np.array([s[0] for s in cy["sts"]]); errs = np.array([s[1] for s in cy["sts"]])
    i = int(np.argmax(cy["period"]))
    l1 = [e for e in results[k][1].events if e.kind == "HB"][0].info["l1"]
    say(f"   {k}: Hopf at {cy['hopf_lam']:.5g}, l1 = {l1:.3g};  {len(cy['lam'])} orbits, ATotal "
        f"{cy['lam'].min():.5g}..{cy['lam'].max():.5g}, period {cy['period'][0]:.4g} -> {cy['period'][i]:.4g}; "
        f"stable: {cy['stable'].all()}; folds of cycles: {[e for e in cy['events'] if e[0] == 'LPC'] or 'none'}; "
        f"end: {cy['end']}")
    say(f"      spatiotemporal symmetry: best shift tau/T = {np.median(shifts):.3f} (mismatch <= {errs.max():.1e})"
        "  -> x(t + T/2) = sigma x(t)" if abs(np.median(shifts) - 0.5) < 0.02 else
        f"      spatiotemporal symmetry: shift {np.median(shifts):.3f}")

# ------------------------------------------------------------------ figure: Figure 3 + appendix panels [BIFKIT]
fig, axs = plt.subplots(2, 4, figsize=(20, 8.8))
for ax, key in zip(axs.ravel(), ["Fig3A1", "Fig3A2", "Fig3B1", "Fig3B2", "App2A", "App2C", "App7L"]):
    c_ = [c for c in CASES if c[0] == key][0]
    panel(ax, key, c_[4], c_[5], c_[6], cyc=CYC.get(key), logy=True)
axs.ravel()[-1].axis("off")
fig.tight_layout(); bk.savefig(fig, EX, "figure3_case3_hopf_pitchfork", close=True)

# ------------------------------------------------------------------ figure: Hopf details for Fig 3A-1 [BIFKIT]
cy = CYC.get("Fig3A1")
if cy is not None:
    m, r = results["Fig3A1"]
    fig, axs = plt.subplots(2, 2, figsize=(13, 9))
    ax = axs[0, 0]
    for v in ("A00", "A01"):                      # A11 and A10 trace the same curves by symmetry
        col = SPECIES_COLOUR[v]
        r.plot(v, ax=ax, color=col, label=v, show_nonphysical=False)
        cyc_plot(ax, cy, m, v, col)
    ax.set_xlim(8, 16); ax.set_yscale("log"); ax.set_ylim(1e-4, 30)
    bk.panel_label(ax, "(a)")
    ax.set_ylabel("concentration")
    ax = axs[0, 1]
    lp = [e.lam for e in r.events if e.kind == "LP" and r.sys.physical(e.x, e.lam)]
    lam_sn = min(lp)
    ax.loglog(lam_sn - cy["lam"], cy["period"], "o-", ms=8)
    d = lam_sn - cy["lam"]; sel = d <= np.sort(d)[min(12, len(d) - 1)]
    if sel.sum() > 3:
        p = np.polyfit(np.log(d[sel]), np.log(cy["period"][sel]), 1)
        ax.loglog(d[sel], np.exp(np.polyval(p, np.log(d[sel]))), "k--", label=f"slope {p[0]:.2f}")
        say(f"   Fig3A1 period ~ (ATotal_SN - ATotal)^{p[0]:.2f} over the 13 orbits closest to the folds; -1/2 is the saddle-node-on-invariant-circle law")
    ax.set_xlabel(f"{lam_sn:.4f} - ATotal  (distance to the asymmetric folds)"); ax.set_ylabel("period")
    bk.panel_label(ax, "(b)")
    # time series of one orbit: A00(t) vs A11(t + T/2)
    ax = axs[1, 0]
    lam_o, tt, X = cy["orbits"][len(cy["orbits"]) // 2]
    T = tt[-1]
    i00, i11, i01, i10 = (m.var_names.index(v) for v in ("A00", "A11", "A01", "A10"))
    for i, lab in ((i00, "A00"), (i11, "A11"), (i01, "A01"), (i10, "A10")):
        ax.plot(np.r_[tt, tt + T] / T, np.r_[X[:, i], X[:, i]], color=SPECIES_COLOUR[lab], label=lab)
    sh = len(tt) // 2
    ax.plot(np.r_[tt, tt + T] / T, np.r_[np.roll(X[:, i11], -sh), np.roll(X[:, i11], -sh)], "k:", lw=3,
            label="A11(t + T/2)")
    ax.set_xlabel("t / T"); ax.set_ylabel("concentration")
    bk.panel_label(ax, "(c)"); say(f"   panel (c) of the Hopf details: orbit at ATotal = {lam_o:.4g} (T = {T:.4g}): A00(t) = A11(t + T/2)")
    ax = axs[1, 1]
    mm = np.array([np.sort(np.abs(mu))[::-1][:3] for mu in cy["mults"]])
    ax.semilogy(cy["lam"], mm, ".-")
    ax.axhline(1, color="k", lw=1.5)
    ax.set_xlabel("ATotal"); ax.set_ylabel("|Floquet multiplier| (3 largest nontrivial)")
    bk.panel_label(ax, "(d)")
    fig.tight_layout(); bk.savefig(fig, EX, "hopf_details_fig3A1", close=True)   # save the figure

say(f"\ntotal {time.time() - t0:.0f} s")
