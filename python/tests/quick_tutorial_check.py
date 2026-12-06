"""Runs every Python line of the Quick tutorial and checks the numbers it states.
Run from the python folder of bifkit:   cd python ;  python tests/quick_tutorial_check.py
Writes python/figures/tests/quick_tutorial_check/quick_tutorial_check_toggle_u.png (Figure 1 of the Quick
tutorial), the CSV files in python/data/tests/quick_tutorial_check/ and the console output in python/logs/tests/quick_tutorial_check/.
Authors: Alka Singh, Guturu L. Harika, Krishnamachari Sriram
"""
import os, sys, subprocess, warnings, io, contextlib
import matplotlib; matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
from scipy.optimize import fsolve
HERE = os.path.dirname(os.path.abspath(__file__))
os.chdir(os.path.dirname(HERE))
sys.path.insert(0, os.path.dirname(HERE))      # the bifkit of this package (python/bifkit/), also when another copy is installed
results = []
def check(name, ok, detail=""):
    results.append(ok); print(f"[{'PASS' if ok else 'FAIL'}] {name}  {detail}")
def lp(res):
    return [e for e in res.events if e.kind == "LP"]
def fold_ok(res, label):
    f = lp(res); ok = len(f) == 1 and abs(f[0].lam - 0.603896) < 5e-7
    m = res.model if hasattr(res, "model") else None
    check(f"{label}: one fold at s = 0.603896", ok, f"(found {[round(e.lam, 6) for e in f]})")
    w = res.windows(); check(f"{label}: bistable 0 .. 0.603896", len(w) == 1 and w[0][0] == 0 and abs(w[0][1] - 0.603896) < 5e-7 and w[0][2] == 2, f"{w}")

# --- Section 2.1: install check
r = subprocess.run([sys.executable, "-c", "import bifkit; print('bifkit', bifkit.__version__, 'is installed')"], capture_output=True, text=True)
check("Sec 2.1 install", r.stdout.strip() == "bifkit 1.0.0 is installed", r.stdout.strip())

# --- Section 2.3, Steps 1-4 [BIFKIT]
import bifkit as bk
EX = bk.example("tests", "quick_tutorial_check")
model = bk.Model.from_text("""
u' = s + a1/(1 + v^n1) - u
v' = a2/(1 + u^n2) - v
par s=0, a1=4, a2=4, n1=3, n2=3
init u=0.1, v=3
""", name="toggle switch")
res = bk.bifurcation(model, "s", (0, 3))
buf = io.StringIO()
with contextlib.redirect_stdout(buf):
    res.summary()
out = buf.getvalue(); print(out)
for line in ["toggle switch: bifurcation parameter s in [0, 3]", "branches: 2  (closed curves / isolas: 0)",
             "[0] simulation     113 points, s -0.213502 .. 0.603896, ends: parameter min, parameter min",
             "[1] simulation      31 points, s -0.152859 .. 3.17004, ends: parameter max, parameter min",
             "LP  s = 0.603896  branch 0", "0 .. 0.603896   (2 stable states)",
             "18 physical steady states at 12 parameter values; all lie on the traced branches"]:
    check("Sec 2.3 Step 2 output line", line in out, repr(line))
fold_ok(res, "Sec 2.3 typed text")
e = lp(res)[0]; iu, iv = model.var_names.index("u"), model.var_names.index("v")
check("Sec 2.3 fold u, v", abs(e.x[iu] - 0.865500) < 5e-7 and abs(e.x[iv] - 2.426687) < 5e-7, f"u={e.x[iu]:.6f} v={e.x[iv]:.6f}")
c = bk.classify(res); print(c["counts"])
check("Sec 2.3 Step 3 counts: LP 1, others 0", c["counts"]["LP"] == 1 and sum(c["counts"].values()) == 1)
res.plot("u"); bk.savefig(plt.gcf(), EX, "toggle_u"); plt.close("all")
res.to_csv(EX.file("data", "toggle.csv")); check("Sec 2.3 to_csv", os.path.exists(EX.file("data", "toggle.csv")))
# fold without bifkit (note box)
def F(z):
    u, v, s = z
    J = np.array([[-1, -12*v**2/(1 + v**3)**2], [-12*u**2/(1 + u**3)**2, -1]])
    return [s + 4/(1 + v**3) - u, 4/(1 + u**3) - v, np.linalg.det(J)]
import warnings
with warnings.catch_warnings():                     # xtol = 1e-14 is below what fsolve can certify; the result is checked below
    warnings.simplefilter("ignore", RuntimeWarning)
    u, v, s = fsolve(F, [0.9, 2.4, 0.6], xtol=1e-14)
check("Sec 2.3 note: fold without bifkit", abs(s - 0.603896) < 5e-7 and abs(u - 0.8655) < 5e-7 and abs(v - 2.426687) < 5e-7, f"s={s:.6f} u={u:.6f} v={v:.6f}")

# --- Section 2.4, ways B, C, D [BIFKIT]
mB = bk.Model.from_xpp("examples/models/toggle_switch.ode"); fold_ok(bk.bifurcation(mB, "s", (0, 3)), "Sec 2.4 B XPPAUT")
# the command line of this copy of the package: python -m bifkit, started in the python folder (the installed
# command "bifkit" does the same, but it can belong to another copy of the package)
r = subprocess.run([sys.executable, "-m", "bifkit", "examples/models/toggle_switch.ode", "--par", "s", "--range", "0", "3", "--plot", "u",
                    "--out", EX.file("data", "cli_toggle")], capture_output=True, text=True)
check("Sec 2.4 B command line", r.returncode == 0 and "LP  s = 0.603896" in r.stdout, r.stdout.strip().splitlines()[-1][:90] if r.stdout else r.stderr[-200:])
mC = bk.Model(equations={"u": "s + a1/(1 + v^n1) - u",
                         "v": "a2/(1 + u^n2) - v"},
              parameters={"s": 0, "a1": 4, "a2": 4, "n1": 3, "n2": 3},
              initial={"u": 0.1, "v": 3},
              name="toggle switch")
check("Sec 2.4 C variable order", mC.var_names == ["u", "v"]); fold_ok(bk.bifurcation(mC, "s", (0, 3)), "Sec 2.4 C dict")
mD = bk.Model.from_sbml("examples/models/toggle_switch.xml"); resD = bk.bifurcation(mD, "s", (0, 3)); fold_ok(resD, "Sec 2.4 D SBML")
txt = bk.sbml_to_text("examples/models/toggle_switch.xml"); print(txt)
expected = """# BIFKIT model translated from SBML Level 3 file toggle_switch.xml (model id 'toggle_switch')
v_make_u = (s + (a1/((1.0) + (v^n1))))
v_decay_u = u
v_make_v = (a2/((1.0) + (u^n2)))
v_decay_v = v
u' = (+v_make_u -v_decay_u)/cell
v' = (+v_make_v -v_decay_v)/cell
par cell=1.0, s=0.0, a1=4.0, a2=4.0, n1=3.0
par n2=3.0
init u=0.1, v=3.0"""
check("Sec 2.4 D translation printed as in the tutorial", txt.strip() == expected.strip())
resD.plot("v_make_u"); plt.close("all"); check("Sec 2.4 D plot a reaction rate", True)
mDe = bk.Model.from_sbml("examples/models/toggle_switch.xml", events="ignore"); check("Sec 2.4 D events='ignore' accepted", mDe.var_names == ["u", "v"])
# a refused file: the message names the reason
try:
    bk.Model.from_sbml("tests/sbml/refuse_events.xml"); check("Sec 2.4 D refusal", False)
except Exception as ex:
    shown = "SBML: the model has 1 event(s); use events='ignore' to drop them (the model then differs from the original)"
    check("Sec 2.4 D refusal message is the one shown in the tutorial", str(ex) == shown, str(ex)[:100])

# --- Section 2.5 (messages) and the du/dt form of Section 2.3 [BIFKIT]
for line, good in [("u' = s - u", True), ("du/dt = s - u", True), ("u'' = s - u", False)]:
    try:
        with warnings.catch_warnings():
            warnings.simplefilter("ignore"); m = bk.Model.from_text(line + "\npar s=1")
        check(f"Sec 2.5 {line!r} accepted", good and m.var_names == ["u"])
    except ValueError as ex:
        check(f"Sec 2.5 {line!r} -> {ex}", (not good) and "no differential equations found" in str(ex))
m5 = bk.Model.from_text("""
du/dt = s + a1/(1 + v^n1) - u
dv/dt = a2/(1 + u^n2) - v
par s=0, a1=4, a2=4, n1=3, n2=3
init u=0.1, v=3
""", name="toggle switch"); fold_ok(bk.bifurcation(m5, "s", (0, 3)), "Sec 2.3 du/dt form")

# --- Section 2.5 checks and messages [BIFKIT]
check("Sec 2.5 var_names", model.var_names == ["u", "v"])
with warnings.catch_warnings(record=True) as w:
    warnings.simplefilter("always"); m6 = bk.Model.from_text("u' = s - k*u\npar s=1")
msg = str(w[0].message) if w else ""
check("Sec 2.5 warning text", msg == "symbols without a value (treated as parameters, value 0 until set): ['k']" and m6.parameters["k"] == 0, msg)
r = subprocess.run([sys.executable, "-I", "-c", "import nonexistent_bifkit_name"], capture_output=True, text=True)
check("Sec 2.5 'No module named' wording", "No module named 'nonexistent_bifkit_name'" in r.stderr)
check("Sec 2.6 Python template exists", os.path.exists(os.path.join("templates", "TEMPLATE_my_model.py")))

print(f"\n{sum(results)}/{len(results)} checks passed")
