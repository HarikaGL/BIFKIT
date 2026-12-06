"""Makes the expected values for the SBML tests of bifkit (python/tests/test_sbml.py and
matlab/tests/test_bifkit_sbml.m).

The numbers come from libRoadRunner, an SBML simulator that shares no code with bifkit.
bifkit is used only for the order and the names of the variables (and to print a first
comparison). Which SBML quantities are variables is found here from the SBML file itself (with
libSBML), and the script stops if bifkit's list differs. The versions used for the shipped files
are in REFERENCE_VERSIONS.txt.

Usage (from this folder):
    pip install libroadrunner==2.11.0 python-libsbml==5.21.2
    python make_sbml_reference.py
Then copy this whole folder to matlab/tests/sbml (the two folders are identical).

Writes:
  sbml_reference.csv  file, options, i, name, x0, f0, scale0, x1, f1, scale1, par, parval, f2, scale2
      x0 = initial state, f0 = dx/dt there;
      x1 = a second state (each variable times a fixed random factor, seed 7), f1 = dx/dt there;
      par = a global parameter changed to parval (its value times 1.3), f2 = dx/dt at x1 with it;
            the first parameter (in file order) whose change changes dx/dt at x1 ("-" if the
            model has no such global parameter that can be changed alone);
      scale = size of the largest term that makes up dx/dt (sum over reactions of
            |stoichiometry * rate|, divided by the volume for a concentration), for the tolerance;
      options = "events=ignore" for refuse_events.xml (reference made with its events removed).
  sbml_jacobian.csv   file, options, i, j, J, scale: every entry of the Jacobian at x1, by central
      differences of libRoadRunner's rates (relative step 1e-5); scale = largest |J| of each row.
  sbml_switch_states.csv  file, options, state, i, name, x, f, scale: extra states for models
      with switches (piecewise, comparisons, abs, min, max), chosen from 2000 random states
      (seed 11, spread 1.0) so that each switch that depends on the state is seen on both sides
      (at most 8 states per file); f = dx/dt from libRoadRunner there.
  hopf_reference.csv  file, parameter, value, low, high: the Hopf point of BIOMD0000000010
      (Kholodenko 2000) in V1 of reaction J0, found only with libRoadRunner: steady state,
      eigenvalues of its reduced Jacobian, bisection on the sign of the largest real part. The
      script checks that the steady state is one (small rates) and that the eigenvalues that
      cross are a complex pair (a Hopf point, not a real eigenvalue crossing zero).
  expected_text/<file>.txt: the text model that bifkit (Python) makes from each file. This is
      bifkit's own output, not a reference value: the MATLAB test checks that MATLAB makes the
      same text (numbers compared as numbers), and the Python test checks that it has not changed.
Authors: Alka Singh, Guturu L. Harika, Krishnamachari Sriram
"""
import sys, csv, os, re, warnings
import numpy as np
import sympy as sp

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.join(HERE, "..", ".."))
import bifkit
import libsbml
import roadrunner

# accepted test files, in the order of the CSV files
FILES = ["BIOMD0000000005.xml", "BIOMD0000000006.xml", "BIOMD0000000010.xml",
         "BIOMD0000000012.xml", "BIOMD0000000021.xml", "BIOMD0000000079.xml",
         "BIOMD0000000220.xml", "BIOMD0000000266.xml", "BIOMD0000000279.xml",
         "BIOMD0000000320.xml", "BIOMD0000000336.xml", "BIOMD0000000353.xml",
         "feature_l2.xml", "feature_l3.xml",
         "l2_zero_dimension.xml", "ia_uses_reaction_rate.xml", "l3v2_boolean_as_number.xml",
         "id_internal_name.xml", "name_with_line_break.xml", "prefixed_annotation.xml",
         "unused_species_no_value.xml", "optional_package.xml", "function_returns_condition.xml",
         "ascii_file_latin1_declared.xml", "l3_zero_dimension.xml", "comment_with_doctype.xml",
         "rate_rule_parameter_sign.xml",
         ("refuse_events.xml", "events=ignore")]
SEED, SPREAD, PFACTOR, JSTEP = 7, 0.3, 1.3, 1e-5
SWITCH_SPREAD, SWITCH_SAMPLES, MAX_SWITCH_STATES = 1.0, 2000, 8


def num_str(v):
    """Number as text that both Python and MATLAB (textscan) read back exactly."""
    v = float(v)
    assert np.isfinite(v), "a reference value is not finite"
    return repr(v)


def translate(path, options):
    kw = {"events": "ignore"} if options == "events=ignore" else {}
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        text = bifkit.sbml_to_text(path, **kw)
    return text, bifkit.Model.from_text(text)


def renamed(text):
    """bifkit name -> SBML id, from the header line of the translation."""
    ren = {}
    for line in text.split("\n"):
        if line.startswith("# renamed identifiers:"):
            for pair in line.split(":", 1)[1].split(","):
                a, b = [s.strip() for s in pair.split("->")]
                ren[b] = a
    return ren


def sbml_document(path, options):
    doc = libsbml.readSBMLFromFile(path)
    if options == "events=ignore":
        lm = doc.getModel()
        while lm.getNumEvents():
            lm.removeEvent(0)
    return doc


def reference(path, options):
    fname = os.path.basename(path)
    text, model = translate(path, options)
    ren = renamed(text)
    ids = [ren.get(v, v) for v in model.var_names]
    doc = sbml_document(path, options)
    lm = doc.getModel()
    # the variables, from the SBML file alone: species changed by reactions (not boundary, not
    # constant, no rule) or by a rate rule, and parameters with a rate rule
    in_rx = set()
    for r in lm.getListOfReactions():
        in_rx.update(sr.getSpecies() for sr in list(r.getListOfReactants()) + list(r.getListOfProducts()))
    expected = []
    for s in lm.getListOfSpecies():
        rule = lm.getRule(s.getId())
        if rule is not None:
            if rule.isRate():
                expected.append(s.getId())
        elif s.getId() in in_rx and not s.getBoundaryCondition() and not s.getConstant():
            expected.append(s.getId())
    expected += [p.getId() for p in lm.getListOfParameters()
                 if lm.getRule(p.getId()) is not None and lm.getRule(p.getId()).isRate()]
    assert sorted(expected) == sorted(ids), f"{fname}: bifkit's variables {ids} differ from the SBML file's {expected}"
    rr = roadrunner.RoadRunner(libsbml.writeSBMLToString(doc))
    rrids = list(rr.getRateRuleIds())
    try:
        N = rr.getFullStoichiometryMatrix()
        Nrows, Nmat = list(N.rownames), np.asarray(N, float)
    except RuntimeError:          # model without reactions (rate rules only)
        Nrows, Nmat = [], np.zeros((0, 0))

    def amount_valued(sid):
        s = lm.getSpecies(sid)
        if s is None:
            return True           # a parameter or compartment with a rate rule
        c = lm.getCompartment(s.getCompartment())
        # Level 2 only: a compartment with 0 dimensions has no size (amounts); Level 3: as any other
        return s.getHasOnlySubstanceUnits() or (doc.getLevel() == 2 and c.getSpatialDimensions() == 0)

    def key(sid):
        return sid if amount_valued(sid) else f"[{sid}]"

    def set_state(x):
        for sid, v in zip(ids, x):
            rr[key(sid)] = float(v)

    def rates():
        # a rate rule gives the rate of its variable (for a species: of its concentration, or of
        # its amount when amount-valued); otherwise the rate from the reactions
        a = rr.getRatesOfChangeNamedArray()
        rule = dict(zip([c.rstrip("'") for c in a.colnames], np.asarray(a).ravel()))
        return np.array([rule[sid] if sid in rrids else rr[key(sid) + "'"] for sid in ids], float)

    def scale(f):
        sc = np.abs(f).copy()
        v = np.abs(np.asarray(rr.getReactionRates(), float))
        for i, sid in enumerate(ids):
            if sid in Nrows and sid not in rrids and Nmat.size:
                t = np.abs(Nmat[Nrows.index(sid)]) @ v
                if not amount_valued(sid):
                    t /= rr[lm.getSpecies(sid).getCompartment()]
                sc[i] = max(sc[i], t)
        return sc

    n = len(ids)
    x0 = np.array([rr[key(s)] for s in ids], float)
    f0 = rates(); s0 = scale(f0)
    rng = np.random.default_rng(SEED)
    nz = np.abs(x0[np.abs(x0) > 0])
    base = np.where(x0 == 0, 0.1 * (np.median(nz) if nz.size else 1.0), x0)
    x1 = base * np.exp(rng.normal(0, SPREAD, n))
    set_state(x1)
    f1 = rates(); s1 = scale(f1)
    J = np.zeros((n, n))
    for j in range(n):
        h = JSTEP * abs(x1[j])
        xp, xm = x1.copy(), x1.copy(); xp[j] += h; xm[j] -= h
        set_state(xp); fp = rates()
        set_state(xm); fm = rates()
        J[:, j] = (fp - fm) / (2 * h)
    # third state: x1 with one global parameter changed. Only a parameter that is a plain
    # number (no rule, no initial assignment, not used in an initial assignment) and that
    # bifkit keeps under the same name, so that both programs change exactly the same thing.
    used_in_ia = set()
    for ia in lm.getListOfInitialAssignments():
        used_in_ia.add(ia.getSymbol())
        used_in_ia.update(re.findall(r"[A-Za-z_][A-Za-z0-9_]*", libsbml.formulaToL3String(ia.getMath())))
    par, pval, f2, s2 = "-", 0.0, np.zeros(n), np.ones(n)
    bk_params = {ren.get(p, p): p for p in model.parameters}
    for p in lm.getListOfParameters():
        pid = p.getId()
        if (pid in bk_params and p.isSetValue() and p.getValue() != 0 and lm.getRule(pid) is None
                and pid not in used_in_ia):
            rr[pid] = p.getValue() * PFACTOR
            set_state(x1)
            fq = rates()
            if np.max(np.abs(fq - f1) / np.maximum(s1, 1e-300)) > 1e-6:   # the change is seen
                par, pval = bk_params[pid], p.getValue() * PFACTOR
                f2, s2 = fq, scale(fq)
                break
            rr[pid] = p.getValue()                                        # no effect: try the next one
    # states on both sides of each switch: every sign(...) in bifkit's equations (piecewise,
    # comparisons, abs, min, max are written with sign) should be positive in one chosen state and
    # negative in another. The states are picked with bifkit's formulas; their values come from
    # libRoadRunner. A switch that depends only on parameters cannot be moved by the state.
    srows, cover = [], ""
    switches = sorted({a.args[0] for e in model.rhs for a in e.atoms(sp.sign)}, key=str)
    xs = [sp.Symbol(v) for v in model.var_names]
    psub = {sp.Symbol(k): v for k, v in model.parameters.items()}
    sw = [(str(a), sp.lambdify(xs, a.xreplace(psub), "numpy")) for a in switches
          if a.free_symbols & set(xs)]
    if sw and par != "-":
        rr[ren.get(par, par)] = float(lm.getParameter(ren.get(par, par)).getValue())   # back to the file's value
    if switches:
        cover = f"; switches: {len(switches)}, {len(sw)} depend on the state"
    if sw:
        srng = np.random.default_rng(SEED + 4)
        cand = [base * np.exp(srng.normal(0, SWITCH_SPREAD, (SWITCH_SAMPLES, n)))]
        # and, for each switch and each variable in it, x1 with that variable just below and
        # just above the value where the switch changes (others fixed at x1)
        for a in switches:
            for j, v in enumerate(xs):
                if v not in a.free_symbols:
                    continue
                g = a.xreplace(psub).xreplace({xs[i]: float(x1[i]) for i in range(n) if i != j})
                try:
                    roots = [complex(r) for r in sp.solve(g, v)]
                except Exception:
                    roots = []
                for r in roots:
                    if abs(r.imag) > 1e-12 * max(1.0, abs(r.real)):
                        continue
                    d = 0.1 * max(abs(r.real), abs(x1[j]), 1e-3)
                    for side in (-1, 1):
                        xc = x1.copy(); xc[j] = r.real + side * d
                        cand.append(xc[None, :])
        cand = np.vstack(cand)
        bnum = model.numeric(None)
        with np.errstate(all="ignore"):
            cand = cand[[bool(np.all(np.isfinite(bnum.f(x, None)))) for x in cand]]   # only states where dx/dt is defined
        sig = np.array([[np.sign(float(fn(*x))) for _, fn in sw] for x in cand])
        need = {(k, sg) for k in range(len(sw)) for sg in (1, -1)}
        possible = {(k, int(sg)) for k in range(len(sw)) for sg in (1, -1) if (sig[:, k] == sg).any()}
        chosen = []
        while need & possible and len(chosen) < MAX_SWITCH_STATES:
            gain = [len({(k, int(sig[c, k])) for k in range(len(sw))} & need & possible) for c in range(len(cand))]
            c = int(np.argmax(gain))
            if gain[c] == 0:
                break
            chosen.append(c); need -= {(k, int(sig[c, k])) for k in range(len(sw))}
        both = sum(1 for k in range(len(sw)) if (k, 1) not in need and (k, -1) not in need)
        cover += f", {both} of them seen on both sides in {len(chosen)} states"
        for q, c in enumerate(chosen):
            set_state(cand[c])
            fq = rates(); sq = scale(fq)
            assert np.all(np.isfinite(fq)) and np.all(np.isfinite(sq)), f"{fname}: libRoadRunner not finite"
            srows += [[fname, options, q + 1, i + 1, model.var_names[i], num_str(cand[c][i]),
                       num_str(fq[i]), num_str(sq[i])] for i in range(n)]
    for arr in (x0, f0, s0, x1, f1, s1, J, f2, s2):
        assert np.all(np.isfinite(arr)), f"{fname}: libRoadRunner gave a value that is not finite"
    # bifkit (Python) on the same numbers, so that a failure is noticed already here
    num = model.numeric(None)
    e = lambda a, b, s: float(np.max(np.abs(a - b) / np.maximum(s, 1e-300))) if n else 0.0
    msg = (f"{fname}{' (' + options + ')' if options != '-' else ''}: {n} variables; bifkit vs "
           f"libRoadRunner: f(x0) {e(num.f(x0, None), f0, s0):.1e}, f(x1) {e(num.f(x1, None), f1, s1):.1e}, "
           f"J(x1) {(np.abs(num.J(x1, None) - J).max() / max(np.abs(J).max(), 1e-300)) if n else 0:.1e}")
    if par != "-":
        msg += f", f(x1) with {par}={pval:.6g} {e(model.numeric(None, {par: pval}).f(x1, None), f2, s2):.1e}"
    print(msg + cover)
    rows = [[fname, options, i + 1, model.var_names[i]] +
            [num_str(v) for v in (x0[i], f0[i], s0[i], x1[i], f1[i], s1[i])] +
            [par, num_str(pval), num_str(f2[i]), num_str(s2[i])] for i in range(n)]
    jrows = []
    for i in range(n):
        rs = max(float(np.abs(J[i]).max()), 1e-300)
        for j in range(n):
            jrows.append([fname, options, i + 1, j + 1, num_str(J[i, j]), num_str(rs)])
    return text, rows, jrows, srows


def hopf_kholodenko():
    """Hopf point of BIOMD0000000010 in V1 (local parameter of reaction J0), libRoadRunner only."""
    path = os.path.join(HERE, "BIOMD0000000010.xml")

    def growth(v1):
        doc = libsbml.readSBMLFromFile(path)
        doc.getModel().getReaction("J0").getKineticLaw().getParameter("V1").setValue(v1)
        rr = roadrunner.RoadRunner(libsbml.writeSBMLToString(doc))
        rr.conservedMoietyAnalysis = True    # reduced Jacobian: the 3 conserved totals removed
        rr.simulate(0, 2000, 2001)           # start the steady-state solver near the steady state
        rr.steadyState()
        ev = np.linalg.eigvals(np.asarray(rr.getReducedJacobian(), float))
        lead = ev[np.argmax(ev.real)]
        residual = float(np.max(np.abs(np.asarray(rr.getRatesOfChange(), float))))
        size = float(np.max(np.abs(np.asarray(rr.model.getFloatingSpeciesConcentrations(), float))))
        return float(lead.real), float(abs(lead.imag)), residual / size

    lo, hi = 0.30, 0.45                      # steady state stable at 0.30, unstable at 0.45
    assert growth(lo)[0] < 0 < growth(hi)[0]
    while hi - lo > 1e-9:
        mid = 0.5 * (lo + hi)
        lo, hi = (mid, hi) if growth(mid)[0] < 0 else (lo, mid)
    for v1 in (lo, hi):                      # a steady state, and a complex pair crossing
        re_, im_, res = growth(v1)
        assert res < 1e-10, f"Hopf check: rates at the steady state are not small ({res:.1e})"
        assert im_ > 1e-6, f"Hopf check: the crossing eigenvalue is real (imaginary part {im_:.1e})"
        print(f"  at J0_V1 = {v1:.9f}: leading eigenvalue {re_:+.2e} +/- {im_:.6f}i, "
              f"steady-state rates / largest concentration {res:.1e}")
    return lo, hi


if __name__ == "__main__":
    ref_rows, jac_rows, sw_rows = [], [], []
    os.makedirs(os.path.join(HERE, "expected_text"), exist_ok=True)
    for item in FILES:
        fname, options = (item, "-") if isinstance(item, str) else item
        text, rows, jrows, srows = reference(os.path.join(HERE, fname), options)
        ref_rows += rows; jac_rows += jrows; sw_rows += srows
        with open(os.path.join(HERE, "expected_text", fname[:-4] + ".txt"), "w",
                  encoding="utf-8", newline="\n") as fh:
            fh.write(text)
    with open(os.path.join(HERE, "sbml_reference.csv"), "w", newline="", encoding="utf-8") as fh:
        w = csv.writer(fh, lineterminator="\n")
        w.writerow(["file", "options", "i", "name", "x0", "f0", "scale0", "x1", "f1", "scale1",
                    "par", "parval", "f2", "scale2"])
        w.writerows(ref_rows)
    with open(os.path.join(HERE, "sbml_jacobian.csv"), "w", newline="", encoding="utf-8") as fh:
        w = csv.writer(fh, lineterminator="\n")
        w.writerow(["file", "options", "i", "j", "J", "scale"])
        w.writerows(jac_rows)
    with open(os.path.join(HERE, "sbml_switch_states.csv"), "w", newline="", encoding="utf-8") as fh:
        w = csv.writer(fh, lineterminator="\n")
        w.writerow(["file", "options", "state", "i", "name", "x", "f", "scale"])
        w.writerows(sw_rows)
    lo, hi = hopf_kholodenko()
    with open(os.path.join(HERE, "hopf_reference.csv"), "w", newline="", encoding="utf-8") as fh:
        w = csv.writer(fh, lineterminator="\n")
        w.writerow(["file", "parameter", "value", "low", "high"])
        w.writerow(["BIOMD0000000010.xml", "J0_V1", num_str(0.5 * (lo + hi)), num_str(lo), num_str(hi)])
    print(f"Hopf point of BIOMD0000000010 (libRoadRunner only): J0_V1 between {lo:.9f} and {hi:.9f}")
    print("written:", len(ref_rows), "state rows,", len(jac_rows), "Jacobian entries,",
          len(sw_rows), "rows of states on both sides of switches")
