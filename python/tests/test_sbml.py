"""Checks the SBML import of bifkit. Run:  python tests/test_sbml.py
The script ends with exit status 1 if any check fails.

The SBML files are in tests/sbml/ (README_TEST_FILES.md there says where each comes from). The
expected numbers (sbml_reference.csv, sbml_jacobian.csv, hopf_reference.csv) were computed with
libRoadRunner, an SBML simulator that shares no code with bifkit, by tests/sbml/make_sbml_reference.py
(versions in tests/sbml/REFERENCE_VERSIONS.txt). The MATLAB test (matlab/tests/test_bifkit_sbml.m)
uses the same files. No extra package is needed to run this test.
  1. every model translates, with the expected variables and initial values;
  2. dx/dt agrees with libRoadRunner at the initial state, at a second state, and at the second
     state with one parameter changed; every value is a finite number;
  3. every entry of the Jacobian agrees with libRoadRunner (central differences), row by row;
     for models with switches (piecewise, comparisons, abs, min, max), dx/dt also agrees at
     states on both sides of each switch;
  4. the translated text is the same as in tests/sbml/expected_text (MATLAB checks the same);
  5. the warnings that the translation must give;
  6. models with features that bifkit does not support are refused with the right reason;
  7. a file name given as text or as a pathlib.Path;
  8. a bifurcation diagram from an SBML file: Kholodenko (2000) MAPK cascade, Hopf point,
     compared with the Hopf point found by libRoadRunner alone;
  9. every SBML file in tests/sbml is used, and the number of checks is the expected one.
Authors: Alka Singh, Guturu L. Harika, Krishnamachari Sriram
"""
import sys, os, csv, time, pathlib, warnings
sys.path.insert(0, os.path.join(os.path.dirname(__file__), ".."))
import numpy as np
import bifkit as bk
EX = bk.example("tests", "test_sbml")

HERE = os.path.join(os.path.dirname(os.path.abspath(__file__)), "sbml")
results = []


def check(name, ok, detail=""):
    results.append((name, bool(ok)))
    print(f"[{'PASS' if ok else 'FAIL'}] {name}{': ' + detail if detail else ''}")


def read_csv(name):
    with open(os.path.join(HERE, name), newline="", encoding="utf-8") as fh:
        return list(csv.DictReader(fh))


def translate(path, options="-"):
    """(text, model, warnings given) for one file."""
    kw = {"events": "ignore"} if options == "events=ignore" else {}
    with warnings.catch_warnings(record=True) as wl:
        warnings.simplefilter("always")
        text = bk.sbml_to_text(path, **kw)
        m = bk.Model.from_sbml(path, **kw)
    return text, m, [str(w.message) for w in wl]


t0 = time.time()
ref, jac = {}, {}
for row in read_csv("sbml_reference.csv"):
    ref.setdefault((row["file"], row["options"]), []).append(row)
for row in read_csv("sbml_jacobian.csv"):
    jac.setdefault((row["file"], row["options"]), []).append(row)

given = {}
for (fname, options), rows in ref.items():
    lab = fname + (f" ({options})" if options != "-" else "")
    try:
        text, m, given[fname] = translate(os.path.join(HERE, fname), options)
    except Exception as e:
        check(f"{lab}: translation", False, f"{type(e).__name__}: {e}")
        continue
    names = [r["name"] for r in rows]
    check(f"{lab}: variables", m.var_names == names, f"{m.n} variables")
    if m.var_names != names:
        continue
    g = lambda key: np.array([float(r[key]) for r in rows])
    x0, x1 = g("x0"), g("x1")
    e = np.max(np.abs(m.initial - x0) / np.maximum(np.abs(x0), 1e-300)) if m.n else 0.0
    check(f"{lab}: initial values", e <= 1e-12, f"largest relative difference {e:.1e}")
    par, parval = rows[0]["par"], float(rows[0]["parval"])
    states = [("initial state", x0, g("f0"), g("scale0"), {}),
              ("second state", x1, g("f1"), g("scale1"), {})]
    if par != "-":
        states.append((f"second state with {par} = {parval:.6g}", x1, g("f2"), g("scale2"), {par: parval}))
    for slab, x, f, s, pars in states:
        fb = np.asarray(m.numeric(None, pars).f(x, None), float)
        if not np.all(np.isfinite(fb)):
            check(f"{lab}: dx/dt at the {slab}", False, "not a finite number")
            continue
        floor = 1e-12 * np.max(s) if s.size and np.max(s) > 0 else 1e-300     # for components that are 0
        e = float(np.max(np.abs(fb - f) / np.maximum(s, floor))) if fb.size else 0.0
        check(f"{lab}: dx/dt at the {slab}", e <= 1e-8, f"largest difference / term size {e:.1e}")
    # every entry of the Jacobian, compared row by row with the largest entry of that row
    Jr = np.full((m.n, m.n), np.nan); rs = np.zeros(m.n)
    for r in jac.get((fname, options), []):
        i, j = int(r["i"]) - 1, int(r["j"]) - 1
        Jr[i, j] = float(r["J"]); rs[i] = float(r["scale"])
    Jb = np.asarray(m.numeric(None).J(x1, None), float)
    if np.isnan(Jr).any() or not np.all(np.isfinite(Jb)):
        check(f"{lab}: Jacobian", False, "reference incomplete or bifkit value not finite")
    else:
        floor = 1e-8 * max(rs.max(), 1e-300) if m.n else 1.0   # a row that is 0 or nearly 0
        e = float(np.max(np.abs(Jb - Jr) / np.maximum(rs, floor)[:, None])) if m.n else 0.0
        check(f"{lab}: Jacobian ({m.n * m.n} entries)", e <= 1e-5,
              f"largest difference / largest entry of its row {e:.1e}")
    # the translated text has not changed (MATLAB must give the same text)
    with open(os.path.join(HERE, "expected_text", fname[:-4] + ".txt"), encoding="utf-8") as fh:
        expected = fh.read()
    check(f"{lab}: translated text as in expected_text", text == expected)

# 3b. states on both sides of each switch (piecewise, comparisons, abs, min, max) [BIFKIT]
sw = {}
for row in read_csv("sbml_switch_states.csv"):
    sw.setdefault((row["file"], row["options"]), {}).setdefault(row["state"], []).append(row)
for (fname, options), states in sw.items():
    lab = fname + (f" ({options})" if options != "-" else "")
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        m = bk.Model.from_sbml(os.path.join(HERE, fname), **({"events": "ignore"} if options == "events=ignore" else {}))
    e = 0.0
    for rows in states.values():
        g = lambda key: np.array([float(r[key]) for r in rows])
        x, f, s = g("x"), g("f"), g("scale")
        fb = np.asarray(m.numeric(None).f(x, None), float)
        floor = 1e-12 * np.max(s) if np.max(s) > 0 else 1e-300
        e = max(e, float(np.max(np.abs(fb - f) / np.maximum(s, floor))) if np.all(np.isfinite(fb)) else np.inf)
    check(f"{lab}: dx/dt on both sides of its switches ({len(states)} states)", e <= 1e-8,
          f"largest difference / term size {e:.1e}")

# 5. warnings that must be given
must_warn = {"refuse_events.xml": "1 event(s) dropped",
             "optional_package.xml": "the optional SBML package 'layout' is ignored",
             "unused_species_no_value.xml": "no value and not used in any equation, so left out: W",
             "feature_l3.xml": "computed once from initial assignments",
             "feature_l2.xml": "computed once from initial assignments",
             "rate_rule_parameter_sign.xml": "set by a rate rule, can become negative: q"}
for fname, w in must_warn.items():
    got = given.get(fname, [])
    check(f"{fname}: warns '{w}'", any(w in g for g in got), "; ".join(dict.fromkeys(got)))

# 6. refusals (in the message, " is written as ' so that the CSV file needs no quotes) [BIFKIT]
for row in read_csv("sbml_refusals.csv"):
    try:
        with warnings.catch_warnings():
            warnings.simplefilter("ignore")
            bk.Model.from_sbml(os.path.join(HERE, row["file"]))
        check(f"{row['file']}: refused", False, "was accepted")
    except bk.SBMLNotSupported as e:
        msg = str(e).replace('"', "'")
        check(f"{row['file']}: refused", msg.startswith(row["reason"]), str(e))
    except Exception as e:
        check(f"{row['file']}: refused", False, f"wrong error {type(e).__name__}: {e}")

# 7. file name as text or as pathlib.Path: the same model [BIFKIT]
p = os.path.join(HERE, "feature_l3.xml")
with warnings.catch_warnings():
    warnings.simplefilter("ignore")
    try:
        same = bk.sbml_to_text(pathlib.Path(p)) == bk.sbml_to_text(p) and \
            bk.Model.from_sbml(pathlib.Path(p)).var_names == bk.Model.from_sbml(p).var_names
        check("file name as pathlib.Path", same)
    except Exception as e:
        check("file name as pathlib.Path", False, f"{type(e).__name__}: {e}")

# 8. Kholodenko (2000): Hopf point in the input V1 (local parameter V1 of reaction J0) [BIFKIT]
hopf = read_csv("hopf_reference.csv")[0]
with warnings.catch_warnings():
    warnings.simplefilter("ignore")
    m = bk.Model.from_sbml(os.path.join(HERE, hopf["file"]))
    r = bk.bifurcation(m, hopf["parameter"], (0.1, 5.0))
hb = [e.lam for e in r.events if e.kind == "HB" and r.sys.physical(e.x, e.lam)]
want = float(hopf["value"])
check("Kholodenko 2000 from SBML: Hopf point", len(hb) == 1 and abs(hb[0] - want) <= 1e-5 * want,
      f"got {np.round(hb, 9)}, libRoadRunner alone gives {want:.9f}")

# 9. every SBML file in tests/sbml is used: either compared with libRoadRunner or refused
used = {f for f, _ in ref} | {r["file"] for r in read_csv("sbml_refusals.csv")}
both = {f for f, o in ref if o == "-"} & {r["file"] for r in read_csv("sbml_refusals.csv")}
files = {f for f in os.listdir(HERE) if f.endswith(".xml")}
check("every SBML file in tests/sbml is in exactly one list", files == used and not both,
      f"not used: {sorted(files - used)}, in both lists: {sorted(both)}, missing: {sorted(used - files)}")

EXPECTED = 251          # the number of checks; a file or a check that silently drops out is found
npass = sum(ok for _, ok in results)
if len(results) != EXPECTED:
    print(f"[FAIL] number of checks: {len(results)}, expected {EXPECTED}")
print(f"\n{npass}/{len(results)} checks passed in {time.time() - t0:.0f} s")
sys.exit(0 if npass == len(results) == EXPECTED else 1)
