"""
bifkit - steady-state bifurcation diagrams for ANY ODE model
=============================================================

You give:  the ODEs (typed equations, a dict, an XPPAUT .ode file or an SBML file), parameter values,
           the bifurcation parameter and its range.
It returns: every steady-state branch it can reach in that range (connected branches, detached
           branches and isolas), stability, limit points (LP), Hopf points (HB), branch points
           (BP, with branch switching), multistability windows, and the plot.

Nothing model-specific has to be derived. The method:
  1. Equations are parsed symbolically (sympy); the Jacobian is exact.
  2. Linear conservation laws (c . f = 0 identically) are found automatically and replaced by
     c . x = total, so steady states are isolated and continuation works.
  3. Seeds: (a) stable states from simulations started at several initial states on a grid of
     the parameter; (b) deflated Newton from many random starts at each grid value, which finds
     several distinct roots per parameter value, unstable ones and roots on isolas included;
     (c) the second branch at every branch point.
  4. Every seed that is not already on a known branch is followed in both directions with
     pseudo-arclength continuation, in coordinates z = asinh(x/s) that behave like log x for
     concentrations spanning many decades and like x near zero (signed variables work too).
  5. Events are detected along each branch and refined by bisection on the curve.

Main functions
  Model(...), Model.from_text(text), Model.from_xpp(path), Model.from_sbml(path)
  bifurcation(model, 'p', (pmin, pmax), ...)          -> Result
  Result.summary(), .events_table(), .windows(), .plot(var), .to_csv(path)
  orbit_diagram(model, 'p', values, var)              -> max/min of sustained oscillations
  two_parameter_scan(model, 'p', (a, b), 'q', qvals)  -> LP/HB loci in the (p, q) plane
  simulate(model, x0=None, t_end=..., parameters={...})
  phase_portrait(res, 'x', 'y', value)                -> trajectories, steady states, nullclines, limit cycle

Requirements: numpy, scipy, sympy, matplotlib.
Authors: Alka Singh, Guturu L. Harika, Krishnamachari Sriram
"""
from __future__ import annotations

__version__ = "1.0.0"

import os
import re
import math
import warnings
import itertools
import functools
import time as _time
from dataclasses import dataclass, field

import numpy as np
import sympy as sp
from scipy.integrate import solve_ivp as _scipy_solve_ivp
from scipy.integrate import LSODA as _scipy_LSODA
import contextlib


@contextlib.contextmanager
def _quiet_solver():
    """Keeps out of the terminal and the notebook the text that the Fortran ODE solver (LSODA) and
    its call-back layer print directly ('lsoda-- warning ...', 'capi_return is NULL', 'Call-back
    ... failed'). These lines are expected: bifkit stops long integrations on purpose and handles
    every failure itself. Results, Python exceptions and Python prints are not affected. Set the
    environment variable BIFKIT_SOLVER_MESSAGES=1 to see the lines again."""
    if os.environ.get("BIFKIT_SOLVER_MESSAGES"):
        yield
        return
    import sys
    for stream in (sys.stdout, sys.stderr):
        try:
            stream.flush()
        except Exception:
            pass
    saved = []
    try:
        null = os.open(os.devnull, os.O_WRONLY)
        try:
            for fd in (1, 2):
                saved.append((fd, os.dup(fd)))
                os.dup2(null, fd)
        finally:
            os.close(null)
    except OSError:                         # no file descriptors (rare): leave the output as it is
        for fd, keep in saved:
            os.dup2(keep, fd)
            os.close(keep)
        saved = []
    try:
        yield
    finally:
        if saved:
            _fortran_flush()                # text still held in the Fortran buffer goes to the null device too
        for fd, keep in saved:
            os.dup2(keep, fd)
            os.close(keep)


_FORTRAN_FLUSH = []


def _fortran_flush():
    """Flushes the output buffers of the Fortran run-time library that SciPy ships (gfortran), so that
    solver text written while _quiet_solver is active does not appear later, at the end of the run."""
    if not _FORTRAN_FLUSH:
        fns = []
        try:
            import ctypes, glob, scipy
            base = os.path.dirname(scipy.__file__)
            for p in glob.glob(os.path.join(os.path.dirname(base), "scipy.libs", "libgfortran*")) + \
                     glob.glob(os.path.join(base, ".dylibs", "libgfortran*")):
                try:
                    fns.append(ctypes.CDLL(p)._gfortran_flush_i4)
                except Exception:
                    pass
        except Exception:
            pass
        _FORTRAN_FLUSH.append(fns)
    for fn in _FORTRAN_FLUSH[0]:
        try:
            fn(None)                        # no unit number: flush every unit
        except Exception:
            pass


def solve_ivp(*args, **kwargs):
    """scipy.integrate.solve_ivp with the solver's own terminal messages kept quiet (_quiet_solver)."""
    with _quiet_solver():
        return _scipy_solve_ivp(*args, **kwargs)

__all__ = ["steady_states_at", "Model", "bifurcation", "Result", "orbit_diagram", "two_parameter_scan", "simulate",
           "lyapunov_coefficient", "limit_cycles", "symmetry_analysis", "spatiotemporal_symmetry",
           "pitchfork_type", "check_symmetry", "Cycles", "classify", "cycle_end_type", "lhs", "lhs_classify",
           "lhs_merge", "lhs_to_csv", "LHSResult", "plot_cycle_scaling", "lhs_report", "lhs_plot_sample", "to_auto", "sbml_to_text", "SBMLNotSupported",
           "hardware", "run_start", "run_report", "runtime_summary", "publication_style", "output", "expr_handle"]

# ----------------------------------------------------------------------------------------------
# 1. Model definition and parsing
# ----------------------------------------------------------------------------------------------
_FUNCS = {
    "exp": sp.exp, "log": sp.log, "ln": sp.log, "log10": lambda x: sp.log(x, 10), "sqrt": sp.sqrt,
    "sin": sp.sin, "cos": sp.cos, "tan": sp.tan, "asin": sp.asin, "acos": sp.acos, "atan": sp.atan,
    "atan2": sp.atan2, "sinh": sp.sinh, "cosh": sp.cosh, "tanh": sp.tanh, "abs": sp.Abs, "fabs": sp.Abs,
    "heav": sp.Heaviside, "heaviside": sp.Heaviside, "sign": sp.sign, "min": sp.Min, "max": sp.Max,
    "pow": lambda a, b: a ** b, "hill": lambda x, k, n: x ** n / (k ** n + x ** n),
    # step functions: floor and ceil of sympy; mod(a, b) = a - b*floor(a/b) (result has the sign of b)
    "floor": sp.floor, "flr": sp.floor, "ceil": sp.ceiling, "mod": lambda a, b: a - b * sp.floor(a / b),
}
_CONSTS = {"pi": sp.pi}
_IDENT = re.compile(r"[A-Za-z_][A-Za-z0-9_]*")


_POWER_OPERAND = re.compile(r"(?:\d+\.?\d*(?:[eE][+-]?\d+)?|\.\d+(?:[eE][+-]?\d+)?|[A-Za-z_]\w*)")


def _check_power_chain(expr: str):
    """Stop at a chain of powers without brackets, a^b^c: it can be read as (a^b)^c or as a^(b^c),
    and the two readings give different equations."""
    s = expr.replace("**", "^")
    n = len(s)
    i = s.find("^")
    while i >= 0:
        j = i + 1
        while j < n and s[j] == " ":
            j += 1
        if j < n and s[j] in "+-":
            j += 1
        while j < n and s[j] == " ":
            j += 1
        m = _POWER_OPERAND.match(s, j)                 # a number, a name or the name of a function
        if m:
            j = m.end()
        while j < n and s[j] == " ":
            j += 1
        if j < n and s[j] == "(":                      # a bracket or the arguments of a function
            depth = 0
            while j < n:
                depth += (s[j] == "(") - (s[j] == ")")
                j += 1
                if depth == 0:
                    break
        while j < n and s[j] == " ":
            j += 1
        if j < n and s[j] == "^":
            raise ValueError(f"chain of powers without brackets in {expr!r}: write (a^b)^c or a^(b^c)")
        i = s.find("^", i + 1)


def _sympify(expr: str, symbols: dict, functions: dict):
    """Parse an expression string with every identifier forced to be a plain Symbol (so names
    such as S, E, I, N, beta, gamma, Q are model variables, not sympy objects)."""
    _check_power_chain(expr)
    expr = expr.replace("^", "**")
    local = dict(_CONSTS)
    local.update(_FUNCS)
    local.update(functions)
    for name in set(_IDENT.findall(expr)):
        if name in symbols:
            local[name] = symbols[name]
        elif name not in local:
            symbols[name] = sp.Symbol(name)
            local[name] = symbols[name]
    try:
        return sp.sympify(expr, locals=local)
    except Exception as err:
        raise ValueError(f"cannot parse expression: {expr!r} ({err})") from None


class Model:
    """An ODE model dx/dt = f(x, p).

    equations   : dict {variable: rhs-string} (order defines the state vector), or a list of
                  strings "x' = ..." / "dx/dt = ...".
    parameters  : dict {name: value}.
    definitions : dict {name: expression} of intermediate quantities (e.g. free species from a
                  conservation relation, reaction rates). They may refer to each other.
    initial     : dict {variable: value} (used for simulations, scaling and conservation totals).
    auxiliary   : dict {name: expression} of extra outputs that can be plotted.
    functions   : dict {name: (args, expression)} of user functions, e.g. {"f": (["x","k"], "x/(k+x)")}.
    """

    def __init__(self, equations, parameters=None, definitions=None, initial=None, auxiliary=None,
                 functions=None, totals=None, name="model", case_sensitive=True):
        self.name = name
        self._case = case_sensitive
        norm = (lambda s: s) if case_sensitive else (lambda s: s.lower())
        if isinstance(equations, (list, tuple)):
            eqd = {}
            for line in equations:
                v, rhs = _split_ode_line(line)
                eqd[v] = rhs
            equations = eqd
        equations = {norm(k): (norm(v) if isinstance(v, str) else str(v)) for k, v in equations.items()}
        parameters = {norm(k): float(v) for k, v in (parameters or {}).items()}
        definitions = {norm(k): norm(str(v)) for k, v in (definitions or {}).items()}
        auxiliary = {norm(k): norm(str(v)) for k, v in (auxiliary or {}).items()}
        initial = {norm(k): float(v) for k, v in (initial or {}).items()}
        self.var_names = list(equations)
        self.symbols = {v: sp.Symbol(v) for v in self.var_names}
        for p in parameters:
            self.symbols.setdefault(p, sp.Symbol(p))
        for d in list(definitions) + list(auxiliary):
            self.symbols.setdefault(d, sp.Symbol(d))
        # user functions
        self.functions = {}
        for fname, (args, body) in (functions or {}).items():
            asyms = [sp.Symbol(norm(a)) for a in args]
            loc = {norm(a): s for a, s in zip(args, asyms)}
            bexpr = _sympify(norm(body), dict(loc), self.functions)
            self.functions[norm(fname)] = sp.Lambda(tuple(asyms), bexpr)
        parse = lambda s: _sympify(s, self.symbols, self.functions)
        self.def_exprs = {k: parse(v) for k, v in definitions.items()}
        self.aux_exprs = {k: parse(v) for k, v in auxiliary.items()}
        raw = [parse(equations[v]) for v in self.var_names]
        # substitute definitions (they may be nested); detect cycles
        dsyms = {self.symbols[k]: e for k, e in self.def_exprs.items()}
        self.def_full = {}
        for k in self.def_exprs:
            self.def_full[k] = _expand_defs(self.def_exprs[k], dsyms)
        dfull_syms = {self.symbols[k]: e for k, e in self.def_full.items()}
        self.rhs = [sp.sympify(e).xreplace(dfull_syms) for e in raw]
        self.rhs = [_expand_defs(e, dfull_syms) for e in self.rhs]
        self.aux_full = {k: _expand_defs(e, dfull_syms) for k, e in self.aux_exprs.items()}
        # parameters: every free symbol that is not a state variable
        xs = set(self.symbols[v] for v in self.var_names)
        free = set()
        for e in self.rhs + list(self.aux_full.values()) + list(self.def_full.values()):
            free |= e.free_symbols
        free -= xs
        # a declared total without a value gets its value from the initial state (below), not 0
        tot_declared = set(norm(t) for t in (totals or {}))
        missing = sorted(str(s) for s in free if str(s) not in parameters and str(s) not in tot_declared)
        if missing:
            warnings.warn(f"symbols without a value (treated as parameters, value 0 until set): {missing}")
        self.parameters = dict(parameters)
        for m in missing:
            self.parameters[m] = 0.0
        self.initial = np.array([initial.get(v, np.nan) for v in self.var_names], float)
        self.n = len(self.var_names)
        # conserved totals that can be used as parameters: {name: linear expression in the variables}
        self.totals = {}
        xs_list = [self.symbols[v] for v in self.var_names]
        for tname, texpr in (totals or {}).items():
            tname = norm(tname)
            e = _sympify(norm(str(texpr)), dict(self.symbols), self.functions)
            e = _expand_defs(e, dfull_syms)
            row = np.array([float(sp.diff(e, x)) for x in xs_list])
            if sp.simplify(e - sum(c * x for c, x in zip(row, xs_list))) != 0:
                raise ValueError(f"total {tname} must be a linear combination of the variables")
            self.totals[tname] = row
            self.symbols.setdefault(tname, sp.Symbol(tname))
            if tname not in self.parameters:
                v0 = float(row @ np.nan_to_num(self.initial))
                self.parameters[tname] = v0

    # ------------------------------------------------------------------ constructors
    @classmethod
    def from_text(cls, text: str, name="model", case_sensitive=True):
        """Equations in plain text, one statement per line:
             x' = ...   or  dx/dt = ...     (ODE)
             name = ...                      (definition / intermediate quantity)
             par a=1, b=2                    (parameters)   init x=0.1, y=2   (initial values)
             aux name = ...                  (extra output)  f(x,k) = ...  (user function)
             total T = x + y + ...           (conserved total; T can then be the bifurcation parameter)
           '#' starts a comment."""
        return cls(**_parse_statements(text.splitlines(), case_sensitive), name=name, case_sensitive=case_sensitive)

    @classmethod
    def from_xpp(cls, path: str, name=None):
        """Read an XPPAUT .ode file (case-insensitive, like XPP). Supported: x'=, dx/dt=, x(0)=,
        par/param/p, number, init/i, aux, fixed definitions name=expr, user functions f(x)=...,
        comments, '@' options (ignored), 'done'."""
        with open(path, "r", errors="replace", encoding="utf-8") as fh:
            text = fh.read()
        kw = _parse_statements(text.splitlines(), case_sensitive=False, xpp=True)
        return cls(**kw, name=name or path.split("/")[-1], case_sensitive=False)

    @classmethod
    def from_sbml(cls, path: str, name=None, events="error"):
        """Read an SBML file (Level 2 or 3). The file is first translated into the text format
        (see sbml_to_text, which also lists what is supported); events='ignore' drops events."""
        path = os.fspath(path)
        text = sbml_to_text(path, events=events)
        kw = _parse_statements(text.split("\n"), case_sensitive=True)
        return cls(**kw, name=name or path.replace("\\", "/").split("/")[-1], case_sensitive=True)

    # ------------------------------------------------------------------ helpers
    def key(self, name):
        return name if self._case else name.lower()

    def numeric(self, lam, parameters=None):
        """Numeric functions with all parameters fixed except `lam` (lam may be None)."""
        return _Numeric(self, lam, parameters or {})

    def __repr__(self):
        return f"Model({self.name!r}: {self.n} variables, {len(self.parameters)} parameters)"

    def show(self):
        """Print the equations after substitution of the definitions."""
        for v, e in zip(self.var_names, self.rhs):
            print(f"d{v}/dt = {e}")


def _expand_defs(expr, dsyms, depth=0):
    if depth > 50:
        raise ValueError("definitions refer to each other in a cycle")
    new = expr.xreplace(dsyms)
    if new == expr:
        return expr
    return _expand_defs(new, dsyms, depth + 1)


def _split_ode_line(line):
    line = line.strip()
    m = re.match(r"^d\s*([A-Za-z_][A-Za-z0-9_]*)\s*/\s*dt\s*=(.*)$", line)
    if m:
        return m.group(1), m.group(2).strip()
    m = re.match(r"^([A-Za-z_][A-Za-z0-9_]*)\s*'\s*=(.*)$", line)
    if m:
        return m.group(1), m.group(2).strip()
    raise ValueError(f"not an ODE statement: {line!r}")


def _assignments(s):
    s = re.sub(r"\b(par|param|params|p|number|init|i)\s+(?=[A-Za-z_]\w*\s*=)", " ", s)   # 'par a=1,par b=2'
    out = {}
    for m in re.finditer(r"([A-Za-z_][A-Za-z0-9_]*)\s*(?:\(0\))?\s*=\s*([^,\s]+)", s):
        out[m.group(1)] = m.group(2)
    return out


def _new_definition(defs, name, expr):
    """Store a definition; the same name defined twice is an error (which one is meant is not known)."""
    if name in defs:
        raise ValueError(f"'{name}' is defined twice: '{name} = {defs[name]}' and '{name} = {expr}'")
    defs[name] = expr


def _parse_statements(lines, case_sensitive=True, xpp=False):
    eq, par, defs, init, aux, funcs, tots = {}, {}, {}, {}, {}, {}, {}
    buf = ""
    skip_words = ("@", "done", "d", "set", "only", "table", "wiener", "global", "bdry", "markov",
                  "export", "volt", "special", "option", "options", "#", "!")
    for raw in lines:
        line = raw.split("#")[0].rstrip()
        if line.endswith("\\"):
            buf += line[:-1] + " "
            continue
        line = (buf + line).strip()
        buf = ""
        if not line:
            continue
        if not case_sensitive:
            line = line.lower()
        first = line.split()[0]
        # 'P = PTOT - x5' or 'i = ...' is a definition, not the XPP keyword 'p'/'i'/'d'
        if re.match(r"^[A-Za-z_]\w*\s*=", line) and not re.match(r"^(par|param|params|p|number|init|i)\s+[A-Za-z_]\w*\s*=", line, re.I):
            m = re.match(r"^([A-Za-z_][A-Za-z0-9_]*)\s*=\s*(.+)$", line)
            _new_definition(defs, m.group(1), m.group(2).strip())
            continue
        if first.startswith("@") or first in skip_words:
            if first not in ("@", "done", "d") and xpp:
                warnings.warn(f"XPP statement ignored: {line[:60]}")
            continue
        low = first.lower()
        if low in ("par", "param", "params", "p", "number"):
            for k, v in _assignments(line[len(first):]).items():
                par[k] = _num(v, par)
            continue
        if low in ("init", "i"):
            for k, v in _assignments(line[len(first):]).items():
                init[k] = _num(v, par)
            continue
        if low == "aux":
            k, v = line[len(first):].split("=", 1)
            aux[k.strip()] = v.strip()
            continue
        if low in ("total", "conserve", "cons"):
            k, v = line[len(first):].split("=", 1)
            tots[k.strip()] = v.strip()
            continue
        m = re.match(r"^([A-Za-z_][A-Za-z0-9_]*)\s*\(\s*0\s*\)\s*=\s*(.+)$", line)
        if m:
            init[m.group(1)] = _num(m.group(2), par)
            continue
        if re.match(r"^d\s*[A-Za-z_][A-Za-z0-9_]*\s*/\s*dt\s*=", line) or re.match(r"^[A-Za-z_][A-Za-z0-9_]*\s*'\s*=", line):
            v, rhs = _split_ode_line(line)
            eq[v] = rhs
            continue
        m = re.match(r"^([A-Za-z_][A-Za-z0-9_]*)\s*\(([A-Za-z0-9_,\s]+)\)\s*=\s*(.+)$", line)
        if m:
            funcs[m.group(1)] = ([a.strip() for a in m.group(2).split(",")], m.group(3).strip())
            continue
        m = re.match(r"^([A-Za-z_][A-Za-z0-9_]*)\s*=\s*(.+)$", line)
        if m:
            _new_definition(defs, m.group(1), m.group(2).strip())
            continue
        warnings.warn(f"line not understood and ignored: {line[:60]}")
    if not eq:
        raise ValueError("no differential equations found")
    return dict(equations=eq, parameters=par, definitions=defs, initial=init, auxiliary=aux, functions=funcs, totals=tots)


def _num(v, par):
    try:
        return float(v)
    except ValueError:
        return float(sp.sympify(v.replace("^", "**"), locals={k: sp.Float(x) for k, x in par.items()}))


# ----------------------------------------------------------------------------------------------
# 1b. SBML import (Level 2 and 3). The SBML file is translated into the text model format above;
#     the same rules are implemented in MATLAB (bk_sbml_to_text.m). No extra package is needed.
# ----------------------------------------------------------------------------------------------
class SBMLNotSupported(ValueError):
    """The SBML file uses a feature outside the supported subset (events, delays, algebraic rules,
    time, ...), or it is incomplete or not valid SBML (missing values, bad identifiers, ...)."""


_SBML_RESERVED = {
    # Python keywords (sympy cannot parse them as names)
    "False", "None", "True", "and", "as", "assert", "async", "await", "break", "class", "continue",
    "def", "del", "elif", "else", "except", "finally", "for", "from", "global", "if", "import", "in",
    "is", "lambda", "nonlocal", "not", "or", "pass", "raise", "return", "try", "while", "with", "yield",
    # functions and constants of the text format
    "exp", "log", "ln", "log10", "sqrt", "sin", "cos", "tan", "asin", "acos", "atan", "atan2", "sinh",
    "cosh", "tanh", "abs", "fabs", "heav", "heaviside", "sign", "min", "max", "pow", "hill", "floor",
    "flr", "ceil", "mod", "pi",
    # first words that the statement parser reads as keywords
    "par", "param", "params", "p", "number", "init", "i", "aux", "total", "conserve", "cons", "done",
    "d", "set", "only", "table", "wiener", "bdry", "markov", "export", "volt", "special", "option",
    "options",
    # internal symbol of the numeric layer (the continuation parameter)
    "__lam__",
}
_XML_ENT = {"lt": "<", "gt": ">", "amp": "&", "quot": '"', "apos": "'"}
_SID = re.compile(r"[A-Za-z_][A-Za-z0-9_]*\Z")                          # SBML type SId
_XSD_DOUBLE = re.compile(r"\s*[+-]?(?:[0-9]+(?:\.[0-9]*)?|\.[0-9]+)(?:[eE][+-]?[0-9]+)?\s*\Z")
_XSD_SPECIAL = re.compile(r"\s*(?:[+-]?INF|NaN)\s*\Z")
_XSD_INT = re.compile(r"\s*[+-]?[0-9]+\s*\Z")
_SBML_CORE_NS = {(2, 1): "http://www.sbml.org/sbml/level2",
                 (2, 2): "http://www.sbml.org/sbml/level2/version2",
                 (2, 3): "http://www.sbml.org/sbml/level2/version3",
                 (2, 4): "http://www.sbml.org/sbml/level2/version4",
                 (2, 5): "http://www.sbml.org/sbml/level2/version5",
                 (3, 1): "http://www.sbml.org/sbml/level3/version1/core",
                 (3, 2): "http://www.sbml.org/sbml/level3/version2/core"}
_MATHML_NS = "http://www.w3.org/1998/Math/MathML"
_TEXT_CHARS = re.compile(r"[A-Za-z0-9_.+\-*/^(),=' ]*\Z")               # what a model statement may hold
_CTRL = re.compile("[\x00-\x1f\x7f\x85\u2028\u2029]")


def _refuse(msg):
    raise SBMLNotSupported("SBML: " + msg)


def _clean(s):
    """Text from the file that goes into a comment: no character that could start a new line."""
    return _CTRL.sub(" ", s)


def _xml_unescape(s):
    def rep(m):
        e = m.group(1)
        if e.startswith("#x") or e.startswith("#X"):
            return chr(int(e[2:], 16))
        if e.startswith("#"):
            return chr(int(e[1:]))
        if e not in _XML_ENT:
            _refuse(f"unknown XML entity &{e};")
        return _XML_ENT[e]
    return re.sub(r"&(#[0-9]+|#[xX][0-9a-fA-F]+|[A-Za-z]+);", rep, s)


def _read_xml_text(path):
    """The file as text. SBML files must be UTF-8 (SBML specification); a file in another encoding
    (unless all its bytes are ASCII), or with bytes that are not valid UTF-8, is refused with a
    message saying so."""
    with open(path, "rb") as fh:
        data = fh.read()
    if data.startswith((b"\xff\xfe", b"\xfe\xff", b"<\x00?\x00", b"\x00<\x00?")):
        _refuse("the file is UTF-16; SBML files must be UTF-8 (save it as UTF-8)")
    if data.startswith(b"\xef\xbb\xbf"):
        data = data[3:]
    m = re.match(rb"<\?xml[^>]*?encoding\s*=\s*[\"']([A-Za-z0-9._-]+)[\"']", data)
    # another declared encoding is accepted only when every byte is ASCII (then it is the same text)
    if m and m.group(1).decode("ascii").lower() not in ("utf-8", "utf8", "us-ascii", "ascii") \
            and any(c >= 128 for c in data):
        _refuse(f"the file declares the encoding '{m.group(1).decode('ascii')}'; SBML files must be UTF-8")
    try:
        return data.decode("utf-8")
    except UnicodeDecodeError:
        _refuse("the file is not valid UTF-8 text; SBML files must be UTF-8")


def _xml_tree(text):
    """Minimal namespace-aware XML reader (the same steps as bk_sbml_to_text.m). Notes and
    annotations (with or without a prefix), which hold free text, are removed first. Each node is
    a dict: tag (local name), ns (namespace URI), attrs, kids, text; a child element leaves the
    separator \\x01 in its parent's text (needed for <cn> ... <sep/> ...)."""
    # comments, CDATA sections, processing instructions and a DOCTYPE, read in document order, so
    # that "<!DOCTYPE" inside a comment is only text and "<!--" inside CDATA is not a comment
    def markup(m):
        s = m.group(0)
        if s.startswith("<!--") or s.startswith("<?"):
            return ""
        if s.startswith("<![CDATA["):
            return s
        _refuse("the file has a DOCTYPE (DTD); SBML files do not use one")
    text = re.sub(r"<!--.*?-->|<!\[CDATA\[.*?\]\]>|<\?.*?\?>|<!DOCTYPE|<!ENTITY", markup, text, flags=re.S)
    for name in ("annotation-xml", "annotation", "notes"):
        text = re.sub(r"<((?:[A-Za-z_][\w.-]*:)?)" + name + r"(?=[\s/>])[^>]*/>", "", text)
        text = re.sub(r"<((?:[A-Za-z_][\w.-]*:)?)" + name + r"(?=[\s/>])[^>]*>.*?</\1" + name + r"\s*>",
                      "", text, flags=re.S)
    if "<![CDATA[" in text:
        _refuse("CDATA sections outside notes/annotations are not supported")
    root = {"tag": "#root", "ns": None, "attrs": {}, "kids": [], "text": "", "nsmap": {"": None}}
    stack = [root]
    tok = re.compile(r"<(/?)([\w:.-]+)((?:\s+[\w:.-]+\s*=\s*(?:\"[^\"]*\"|'[^']*'))*)\s*(/?)>|([^<]+)|(<)")
    for m in tok.finditer(text):
        if m.group(6):
            _refuse("the file is not well-formed XML near: " + _clean(text[m.start():m.start() + 60]))
        if m.group(5) is not None:
            stack[-1]["text"] += _xml_unescape(m.group(5))
            continue
        qname = m.group(2)
        if m.group(1):
            if len(stack) < 2 or stack[-1]["qname"] != qname:
                _refuse(f"the file is not well-formed XML (unexpected </{_clean(qname)}>)")
            stack.pop()
            continue
        attrs = {}
        for a in re.finditer(r"([\w:.-]+)\s*=\s*(?:\"([^\"]*)\"|'([^']*)')", m.group(3)):
            if a.group(1) in attrs:
                _refuse(f"the file is not well-formed XML (attribute '{_clean(a.group(1))}' given twice "
                        f"in <{_clean(qname)}>)")
            attrs[a.group(1)] = _xml_unescape(a.group(2) if a.group(2) is not None else a.group(3))
        nsmap = stack[-1]["nsmap"]
        new = {(k[6:] if k.startswith("xmlns:") else ""): v for k, v in attrs.items()
               if k == "xmlns" or k.startswith("xmlns:")}
        if new:
            nsmap = dict(nsmap)
            nsmap.update(new)
        prefix, _, local = qname.rpartition(":")
        if prefix not in nsmap:
            _refuse(f"undeclared XML namespace prefix '{_clean(prefix)}'")
        node = {"tag": local, "qname": qname, "ns": nsmap[prefix], "attrs": attrs, "kids": [], "text": "",
                "nsmap": nsmap}
        stack[-1]["kids"].append(node)
        stack[-1]["text"] += "\x01"
        if not m.group(4):
            stack.append(node)
    if len(stack) != 1:
        _refuse("the file is not well-formed XML (unclosed <%s>)" % _clean(stack[-1]["qname"]))
    return root


def _xkid(node, tag, ns):
    for k in node["kids"] if node else []:
        if k["tag"] == tag and k["ns"] == ns:
            return k
    return None


def _xkids(node, tag, ns):
    return [k for k in (node["kids"] if node else []) if k["tag"] == tag and k["ns"] == ns]


def _xlist(node, list_tag, tags, ns):
    lst = _xkid(node, list_tag, ns)
    return [k for k in (lst["kids"] if lst else []) if k["tag"] in tags and k["ns"] == ns]


def _sbml_bool(node, attr, default):
    v = node["attrs"].get(attr)
    if v is None:
        return default
    v = v.strip()
    if v in ("true", "1"):
        return True
    if v in ("false", "0"):
        return False
    _refuse(f'cannot read the boolean {attr}="{_clean(v)}"')


def _sbml_float(node, attr):
    v = node["attrs"].get(attr)
    if v is None:
        return None
    if _XSD_SPECIAL.match(v):
        _refuse(f'{attr}="{_clean(v.strip())}" is not a finite number (not supported)')
    if not _XSD_DOUBLE.match(v):
        _refuse(f'cannot read the number {attr}="{_clean(v)}"')
    if not math.isfinite(float(v)):
        _refuse(f'{attr}="{_clean(v.strip())}" is too large (not a finite double-precision number)')
    return float(v)


def _check_id(v, what):
    if v is None:
        _refuse(f"{what} has no id")
    if not _SID.match(v):
        _refuse(f"{what} id '{_clean(v)}' is not a valid SBML identifier")
    return v


def _fmt(x):
    return "(" + repr(float(x)) + ")"


class _SBMLMath:
    """MathML (SBML subset) -> expression string of the text format."""

    def __init__(self, names, fdefs, lv, nosize):
        self.names = names          # SBML id -> name in the text model
        self.fdefs = fdefs          # function id -> (argument ids, body node)
        self.l3v2 = lv >= (3, 2)    # Level 3 Version 2: booleans and numbers mix (true = 1, false = 0)
        self.nosize = nosize        # compartment id -> why it has no size
        self.sref_ids = set()
        self.branches = []          # the value of every branch of every piecewise (text)

    def top(self, math_node, local=None):
        if math_node is None:
            _refuse("missing <math>")
        if math_node["ns"] != _MATHML_NS:
            _refuse("<math> is not in the MathML namespace")
        kids = math_node["kids"]
        if len(kids) != 1:
            _refuse("<math> must hold exactly one expression")
        return self.expr(kids[0], local or {}, {})

    @staticmethod
    def _strip(node):
        while node["tag"] == "semantics" and node["ns"] == _MATHML_NS and node["kids"]:
            node = node["kids"][0]
        if node["ns"] != _MATHML_NS:
            _refuse(f"element <{_clean(node['qname'])}> inside <math> is not MathML")
        return node

    def expr(self, node, local, env):
        node = self._strip(node)
        t = node["tag"]
        if t == "cn":
            return _fmt(self.cn(node))
        if t == "ci":
            return self.ci(node["text"].replace("\x01", "").strip(), local, env)
        if t == "csymbol":
            return self.csymbol(node)
        if t == "exponentiale":
            return "exp(1)"
        if t == "pi":
            return "pi"
        if t in ("true", "false"):
            if self.l3v2:
                return "(1)" if t == "true" else "(0)"
            _refuse(f"<{t}/> used as a number (allowed only in SBML Level 3 Version 2)")
        if t in ("infinity", "notanumber"):
            _refuse(f"<{t}/> in the equations is not supported")
        if t == "piecewise":
            return self.piecewise(node, local, env)
        if t == "apply":
            return self.apply(node, local, env)
        _refuse(f"MathML element <{t}> is not supported")

    def cn(self, node):
        typ = node["attrs"].get("type", "real").strip()
        parts = [p.strip() for p in node["text"].split("\x01")]
        if node["kids"] and (len(node["kids"]) != 1 or node["kids"][0]["tag"] != "sep"):
            _refuse("<cn> holds an element other than one <sep/>")
        bad = lambda: _refuse(f"cannot read the number <cn type='{_clean(typ)}'>{_clean(node['text'].replace(chr(1), ' '))!r}")
        if typ in ("e-notation", "rational"):
            if len(parts) != 2:
                bad()
        elif len(parts) != 1:
            bad()
        if typ == "e-notation":
            if not (_XSD_DOUBLE.match(parts[0]) and _XSD_INT.match(parts[1])):
                bad()
            v = float(parts[0].strip() + "e" + parts[1].strip())     # inf if too large (refused below)
        elif typ == "rational":
            if not (_XSD_INT.match(parts[0]) and _XSD_INT.match(parts[1])) or int(parts[1]) == 0:
                bad()
            try:
                v = int(parts[0]) / int(parts[1])
            except OverflowError:
                v = math.inf
        elif typ == "integer":
            base = node["attrs"].get("base", "10").strip()
            if base != "10":
                _refuse(f"<cn base='{_clean(base)}'> is not supported (only base 10)")
            if not _XSD_INT.match(parts[0]):
                bad()
            try:
                v = float(int(parts[0]))
            except OverflowError:
                v = math.inf
        elif typ == "real":
            if _XSD_SPECIAL.match(parts[0]):
                _refuse("infinite or NaN number in the equations")
            if not _XSD_DOUBLE.match(parts[0]):
                bad()
            v = float(parts[0])
        else:
            _refuse(f"<cn type='{_clean(typ)}'> is not supported")
        if not math.isfinite(v):
            _refuse("infinite or NaN number in the equations (or a number too large for double precision)")
        return v

    def ci(self, name, local, env):
        if name in env:
            return env[name]
        if name in local:
            return local[name]
        if name in self.nosize:
            _refuse(f"the equations use compartment '{name}', which {self.nosize[name]}")
        if name not in self.names:
            if name in self.sref_ids:
                _refuse(f"the equations use the stoichiometry '{name}' (not supported)")
            _refuse(f"unknown name '{_clean(name)}' in the equations")
        return self.names[name]

    def csymbol(self, node):
        url = node["attrs"].get("definitionURL", "")
        known = {"http://www.sbml.org/sbml/symbols/time": "time", "http://www.sbml.org/sbml/symbols/delay": "delay",
                 "http://www.sbml.org/sbml/symbols/avogadro": "avogadro",
                 "http://www.sbml.org/sbml/symbols/rateOf": "rateOf"}
        tail = known.get(url.strip().rstrip("/"))
        if tail == "time":
            _refuse("the equations use time t (the model is not autonomous)")
        if tail == "delay":
            _refuse("the equations use delay()")
        if tail == "avogadro":
            return "(6.02214179e+23)"     # value fixed by SBML Level 3 Versions 1 and 2
        if tail == "rateOf":
            _refuse("the equations use rateOf()")
        _refuse(f"unknown csymbol {_clean(url)}")

    def piecewise(self, node, local, env):
        pieces = _xkids(node, "piece", _MATHML_NS)
        other = _xkid(node, "otherwise", _MATHML_NS)
        if other is None:
            _refuse("piecewise() without <otherwise> (it has no value when no condition holds)")
        if len(other["kids"]) != 1:
            _refuse("<otherwise> must hold exactly one expression")
        for pc in pieces:
            if len(pc["kids"]) != 2:
                _refuse("<piece> must hold a value and a condition")
        out = self.expr(other["kids"][0], local, env)
        self.branches.append(out)
        for pc in reversed(pieces):
            val = self.expr(pc["kids"][0], local, env)
            self.branches.append(val)
            c = self.cond(pc["kids"][1], local, env)
            out = f"({c}*{val} + (1 - {c})*{out})"
        return out

    # conditions are written as expressions that are exactly 1 (true) or 0 (false), with sign():
    #   y > 0 : (sign(y) + sign(y)^2)/2      y >= 0 : (2 + sign(y) - sign(y)^2)/2
    #   y = 0 : 1 - sign(y)^2                y != 0 : sign(y)^2
    def cond(self, node, local, env):
        node = self._strip(node)
        t = node["tag"]
        if t == "true":
            return "(1)"
        if t == "false":
            return "(0)"
        op = self._strip(node["kids"][0])["tag"] if t == "apply" and node["kids"] else None
        if op == "ci":                         # a function definition that returns a condition
            fname = self._strip(node["kids"][0])["text"].replace("\x01", "").strip()
            if fname in self.fdefs and self._is_cond(self.fdefs[fname][1]):
                return self.call(fname, [k for k in node["kids"][1:] if k["tag"] != "bvar"], local, env,
                                 as_condition=True)
        if op not in ("gt", "lt", "geq", "leq", "eq", "neq", "and", "or", "not", "xor", "implies"):
            if self.l3v2:                      # a number used as a condition: true when it is not 0
                return f"(sign({self.expr(node, local, env)})^2)"
            _refuse(f"condition <{op or t}> is not supported")
        args = [k for k in node["kids"][1:]]
        if op in ("gt", "lt", "geq", "leq", "eq", "neq"):
            if len(args) < 2 or (op == "neq" and len(args) != 2):
                _refuse(f"<{op}/> needs two arguments" + (" (exactly two)" if op == "neq" else ""))
            vals = [self.expr(a, local, env) for a in args]
            cs = []
            for a, b in zip(vals[:-1], vals[1:]):
                y = f"({a} - {b})" if op in ("gt", "geq", "eq", "neq") else f"({b} - {a})"
                s = f"sign({y})"
                if op in ("gt", "lt"):
                    cs.append(f"(({s} + {s}^2)/2)")
                elif op in ("geq", "leq"):
                    cs.append(f"((2 + {s} - {s}^2)/2)")
                elif op == "eq":
                    cs.append(f"(1 - {s}^2)")
                else:
                    cs.append(f"({s}^2)")
            return cs[0] if len(cs) == 1 else "(" + "*".join(cs) + ")"
        if op == "and":
            return "(" + "*".join(self.cond(a, local, env) for a in args) + ")" if args else "(1)"
        if op == "or":
            return "(1 - " + "*".join(f"(1 - {self.cond(a, local, env)})" for a in args) + ")" if args else "(0)"
        if op == "not":
            if len(args) != 1:
                _refuse("<not/> needs one argument")
            return f"(1 - {self.cond(args[0], local, env)})"
        if op == "implies":
            if len(args) != 2:
                _refuse("<implies/> needs two arguments")
            return f"(1 - {self.cond(args[0], local, env)}*(1 - {self.cond(args[1], local, env)}))"
        out = "(0)"                                                     # xor
        for a in args:
            c = self.cond(a, local, env)
            out = f"({out} + {c} - 2*{out}*{c})"
        return out

    def apply(self, node, local, env):
        if not node["kids"]:
            _refuse("empty <apply>")
        head = self._strip(node["kids"][0])
        op = head["tag"]
        qual = {k["tag"]: k for k in node["kids"][1:] if k["tag"] in ("degree", "logbase")}
        for q in qual.values():
            if len(q["kids"]) != 1:
                _refuse(f"<{q['tag']}> must hold exactly one expression")
        args = [k for k in node["kids"][1:] if k["tag"] not in ("degree", "logbase", "bvar")]
        if op == "ci":
            return self.call(head["text"].replace("\x01", "").strip(), args, local, env)
        if op == "csymbol":
            return self.csymbol(head)
        if op in ("gt", "lt", "geq", "leq", "eq", "neq", "and", "or", "not", "xor", "implies"):
            if self.l3v2:
                return self.cond(node, local, env)
            _refuse(f"a condition (<{op}/>) is used as a number outside piecewise "
                    "(allowed only in SBML Level 3 Version 2)")
        a = [self.expr(x, local, env) for x in args]
        n = len(a)
        if op == "plus":
            return "(" + " + ".join(a) + ")" if n else "(0.0)"
        if op == "times":
            return "(" + "*".join(a) + ")" if n else "(1.0)"
        if op == "minus":
            if n == 1:
                return f"(-{a[0]})"
            if n == 2:
                return f"({a[0]} - {a[1]})"
        if op == "divide" and n == 2:
            return f"({a[0]}/{a[1]})"
        if op == "power" and n == 2:
            return f"({a[0]}^{a[1]})"
        if op == "root" and n == 1:
            if "degree" not in qual or self._is_number(qual["degree"]["kids"][0], 2.0):
                return f"sqrt({a[0]})"
            deg = self.expr(qual["degree"]["kids"][0], local, env)
            return f"({a[0]}^(1/{deg}))"
        if op == "log" and n == 1:
            if "logbase" not in qual or self._is_number(qual["logbase"]["kids"][0], 10.0):
                return f"log10({a[0]})"
            base = self.expr(qual["logbase"]["kids"][0], local, env)
            return f"(log({a[0]})/log({base}))"
        simple = {"abs": "abs", "exp": "exp", "ln": "log", "sin": "sin", "cos": "cos", "tan": "tan",
                  "sinh": "sinh", "cosh": "cosh", "tanh": "tanh", "arcsin": "asin", "arccos": "acos",
                  "arctan": "atan"}
        if op in simple and n == 1:
            return f"{simple[op]}({a[0]})"
        recip = {"sec": "cos", "csc": "sin", "cot": "tan", "sech": "cosh", "csch": "sinh", "coth": "tanh"}
        if op in recip and n == 1:
            return f"(1/{recip[op]}({a[0]}))"
        if op == "arcsinh" and n == 1:
            return f"log({a[0]} + sqrt({a[0]}^2 + 1))"
        if op == "arccosh" and n == 1:
            return f"log({a[0]} + sqrt({a[0]}^2 - 1))"
        if op == "arctanh" and n == 1:
            return f"(0.5*log((1 + {a[0]})/(1 - {a[0]})))"
        if op in ("min", "max") and n >= 1:
            out = a[0]
            for x in a[1:]:
                out = f"{op}({out}, {x})"
            return out
        _refuse(f"MathML operator <{op}/> with {n} argument(s) is not supported")

    def _is_number(self, node, value):
        node = self._strip(node)
        return node["tag"] == "cn" and self.cn(node) == value

    def _is_cond(self, node, depth=0):
        """True if the MathML node is a condition (comparison, logic, true/false, or a call of a
        function definition whose body is a condition)."""
        node = self._strip(node)
        if node["tag"] in ("true", "false"):
            return True
        if node["tag"] != "apply" or not node["kids"] or depth > 50:
            return False
        head = self._strip(node["kids"][0])
        if head["tag"] in ("gt", "lt", "geq", "leq", "eq", "neq", "and", "or", "not", "xor", "implies"):
            return True
        if head["tag"] == "ci":
            fname = head["text"].replace("\x01", "").strip()
            return fname in self.fdefs and self._is_cond(self.fdefs[fname][1], depth + 1)
        return False

    def call(self, fname, args, local, env, as_condition=False):
        if fname not in self.fdefs:
            _refuse(f"unknown function '{_clean(fname)}'")
        bvars, body = self.fdefs[fname]
        if len(bvars) != len(args):
            _refuse(f"function '{fname}' called with {len(args)} arguments, needs {len(bvars)}")
        new_env = {b: "(" + self.expr(x, local, env) + ")" for b, x in zip(bvars, args)}
        # the body of a function definition sees only its own arguments (and other functions)
        if as_condition:
            return "(" + self.cond(body, {}, new_env) + ")"
        return "(" + self.expr(body, {}, new_env) + ")"


_EVAL_FUNCS = {"exp", "log", "log10", "sqrt", "sin", "cos", "tan", "asin", "acos", "atan", "sinh", "cosh",
               "tanh", "abs", "sign", "min", "max", "pi"}


def _sbml_eval(expr, values):
    """Value of an expression of the text format, or None if a name has no value yet. Raises
    SBMLNotSupported if the value is not a finite real number."""
    if not _TEXT_CHARS.match(expr):
        _refuse(f"internal check: unexpected character in an expression ({_clean(expr[:60])})")
    for name in re.findall(r"(?<![\w.])[A-Za-z_]\w*", expr):
        if name not in values and name not in _EVAL_FUNCS:
            return None
    # the numbers are put into the text before it is parsed, as in MATLAB, so that sympy cannot
    # simplify first (z/z would become 1 even when z = 0)
    num = re.sub(r"(?<![\w.])[A-Za-z_]\w*",
                 lambda m: m.group(0) if m.group(0) in _EVAL_FUNCS else f"({float(values[m.group(0)])!r})", expr)
    try:
        v = complex(_sympify(num, {}, {}).evalf())
    except (TypeError, ValueError):            # sympy's zoo or nan cannot be made a complex number
        v = complex(float("nan"))
    except OverflowError:                      # larger than the largest double-precision number
        v = complex(float("inf"))
    # the value must be real (imaginary part exactly 0, as isreal in MATLAB) and finite
    if v.imag != 0 or not math.isfinite(v.real):
        shown = "NaN" if v.real != v.real else ("Inf" if v.real == float("inf") else
                ("-Inf" if v.real == float("-inf") else f"{v.real:.17g}{v.imag:+.17g}i"))
        _refuse(f"an initial value evaluates to {shown} ({expr[:60]})")
    return v.real


def sbml_to_text(path, events="error"):
    """Translate an SBML file (Level 2 Versions 1-5, Level 3 Versions 1-2) into the text model
    format of Model.from_text.

    events : 'error' (default) refuses models with events; 'ignore' drops them with a warning.
    The returned text starts with comments: warnings, renamed identifiers and the SBML names.
    Supported: species (concentration or amount), reactions with rate laws, local and global
    parameters, constant compartments, assignment rules, rate rules, initial assignments,
    function definitions, piecewise, conversion factors. Refused (SBMLNotSupported): events
    (unless events='ignore'), algebraic rules, delay, time t, rateOf, fast reactions, compartments
    set by rules, stoichiometryMath or stoichiometries set by rules, unit conversions inside the
    model (Level 2 kinetic-law units, spatialSizeUnits), SBML Level 1, required SBML packages,
    missing values, invalid identifiers."""
    if events not in ("error", "ignore"):
        raise ValueError("events must be 'error' or 'ignore'")
    path = os.fspath(path)
    root = _xml_tree(_read_xml_text(path))
    sbml = [k for k in root["kids"] if k["tag"] == "sbml"]
    if len(sbml) != 1 or len(root["kids"]) != 1:
        _refuse("no single <sbml> root element; is this an SBML file?")
    sbml = sbml[0]
    lv_txt = (sbml["attrs"].get("level", ""), sbml["attrs"].get("version", ""))
    if not all(re.fullmatch(r"[0-9]+", x.strip()) for x in lv_txt):
        _refuse("the <sbml> element has no valid level and version")
    lv = (int(lv_txt[0]), int(lv_txt[1]))
    level = lv[0]
    if level == 1:
        _refuse("Level 1 is not supported (convert the file to Level 2 or 3 first)")
    if lv not in _SBML_CORE_NS:
        _refuse(f"Level {lv[0]} Version {lv[1]} is not supported (supported: Level 2 Versions 1-5, Level 3 Versions 1-2)")
    SB = _SBML_CORE_NS[lv]
    if sbml["ns"] != SB:
        _refuse(f"the namespace of <sbml> is '{_clean(str(sbml['ns']))}', not the one of Level {lv[0]} Version {lv[1]}")
    warn_list = []

    def warn(msg):
        if msg not in warn_list:
            warn_list.append(msg)

    for k, v in sbml["attrs"].items():
        if k.endswith(":required"):
            pfx = k[:-len(":required")]
            uri = sbml["nsmap"].get(pfx, pfx)
            if _sbml_bool(sbml, k, False):
                _refuse(f"the model needs the SBML package '{_clean(pfx)}' ({_clean(str(uri))})")
            warn(f"the optional SBML package '{_clean(pfx)}' is ignored")
    model = _xkid(sbml, "model", SB)
    if model is None:
        _refuse("no <model> element")

    fdef_nodes = _xlist(model, "listOfFunctionDefinitions", ("functionDefinition",), SB)
    comps = _xlist(model, "listOfCompartments", ("compartment",), SB)
    species = _xlist(model, "listOfSpecies", ("species",), SB)
    params = _xlist(model, "listOfParameters", ("parameter",), SB)
    iassign = _xlist(model, "listOfInitialAssignments", ("initialAssignment",), SB)
    rules = _xlist(model, "listOfRules", ("assignmentRule", "rateRule", "algebraicRule"), SB)
    reactions = _xlist(model, "listOfReactions", ("reaction",), SB)
    events_ = _xlist(model, "listOfEvents", ("event",), SB)
    if _xlist(model, "listOfConstraints", ("constraint",), SB):
        warn("SBML constraints are ignored")
    if events_:
        if events == "error":
            _refuse(f"the model has {len(events_)} event(s); use events='ignore' to drop them "
                    "(the model then differs from the original)")
        warn(f"{len(events_)} event(s) dropped: the results describe the model without events")
    for r in rules:
        if r["tag"] == "algebraicRule":
            _refuse("the model has an algebraic rule")

    # ---- identifiers: every id and every reference must be an SBML identifier (SId)
    for c in comps:
        _check_id(c["attrs"].get("id"), "a compartment")
    for s in species:
        _check_id(s["attrs"].get("id"), "a species")
    for p in params:
        _check_id(p["attrs"].get("id"), "a parameter")
    for rx in reactions:
        _check_id(rx["attrs"].get("id"), "a reaction")
    for fd in fdef_nodes:
        _check_id(fd["attrs"].get("id"), "a function definition")
    for r in rules:
        _check_id(r["attrs"].get("variable"), "the variable of a rule")
    for a in iassign:
        _check_id(a["attrs"].get("symbol"), "the symbol of an initial assignment")

    # ---- names: SBML id -> name in the text model (renamed if reserved or already taken)
    used, names, renamed = set(), {}, []
    all_ids = [n["attrs"]["id"] for n in comps + species + params + reactions]
    rx_ids = set(n["attrs"]["id"] for n in reactions)

    def unique(base):
        nm = base + "_" if base in _SBML_RESERVED else base
        while nm in used or (nm != base and nm in all_ids):
            nm += "_"
        used.add(nm)
        return nm

    for nid in all_ids:
        if nid in names:
            _refuse(f"identifier '{nid}' is used twice")
        names[nid] = unique(nid)
        if names[nid] != nid and nid not in rx_ids:
            renamed.append(f"{nid} -> {names[nid]}")
    rate_name = {}
    for rx in reactions:
        rid = rx["attrs"]["id"]
        rate_name[rid] = unique("v_" + rid)
        names[rid] = rate_name[rid]           # a reaction id in the maths means its rate (Level 3)
    sref_ids = set()
    for rx in reactions:
        for lt in ("listOfReactants", "listOfProducts"):
            for sr in _xlist(rx, lt, ("speciesReference",), SB):
                if "id" in sr["attrs"]:
                    sref_ids.add(_check_id(sr["attrs"]["id"], "a species reference"))

    fdefs = {}
    for fd in fdef_nodes:
        lam = None
        mnode = _xkid(fd, "math", _MATHML_NS)
        if mnode is not None and mnode["kids"]:
            lam = _SBMLMath._strip(mnode["kids"][0])
        if lam is None or lam["tag"] != "lambda":
            _refuse(f"function definition '{fd['attrs']['id']}' has no <lambda>")
        bvars = []
        for b in _xkids(lam, "bvar", _MATHML_NS):
            if len(b["kids"]) != 1 or b["kids"][0]["tag"] != "ci":
                _refuse(f"function definition '{fd['attrs']['id']}' has a bad <bvar>")
            bvars.append(_check_id(b["kids"][0]["text"].replace("\x01", "").strip(), "an argument of a function"))
        body = [k for k in lam["kids"] if k["tag"] != "bvar"]
        if len(body) != 1:
            _refuse(f"function definition '{fd['attrs']['id']}' has no body")
        fdefs[fd["attrs"]["id"]] = (bvars, body[0])

    rule_of = {r["attrs"]["variable"]: r for r in rules}
    ia_of = {a["attrs"]["symbol"]: a for a in iassign}
    for v in list(rule_of) + list(ia_of):
        if v in sref_ids:
            _refuse(f"a rule or initial assignment sets the stoichiometry '{v}' (not supported)")
        if v not in names or v in rx_ids:
            _refuse(f"a rule or initial assignment sets '{v}', which is not a compartment, species or parameter")

    # ---- compartments: size, dimensions, units
    comp_size, comp_dims, comp_units, nosize = {}, {}, {}, {}
    for c in comps:
        cid = c["attrs"]["id"]
        if cid in rule_of:
            _refuse(f"compartment '{cid}' is set by a rule (not supported)")
        if not _sbml_bool(c, "constant", True):
            warn(f"compartment '{cid}' is marked non-constant; it is treated as constant (no rule changes it)")
        size = _sbml_float(c, "size")
        dims_txt = c["attrs"].get("spatialDimensions")
        if dims_txt is None:
            dims = 3.0 if level == 2 else None
        else:
            dims = _sbml_float(c, "spatialDimensions")
        comp_size[cid], comp_dims[cid] = size, dims
        comp_units[cid] = c["attrs"].get("units", {3.0: "volume", 2.0: "area", 1.0: "length"}.get(dims))
        if dims == 0 and level == 2:     # Level 2: a 0-dimensional compartment has no size
            if size is not None:
                _refuse(f"compartment '{cid}' has 0 dimensions and a size")
            nosize[cid] = "has 0 dimensions (no size)"
        elif size is None and cid not in ia_of:
            nosize[cid] = "has no size"

    mm = _SBMLMath(names, fdefs, lv, nosize)
    mm.sref_ids = sref_ids

    # ---- reaction rates and local parameters
    defs, odes, par_names = {}, {}, []
    par_vals = {}            # text name -> value
    for rx in reactions:
        rid = rx["attrs"]["id"]
        if _sbml_bool(rx, "fast", False):
            _refuse(f"reaction '{rid}' is marked fast")
        kl = _xkid(rx, "kineticLaw", SB)
        if kl is None or _xkid(kl, "math", _MATHML_NS) is None:
            _refuse(f"reaction '{rid}' has no rate law")
        for ua, default in (("timeUnits", "time"), ("substanceUnits", "substance")):
            u = kl["attrs"].get(ua)
            if u is not None and u.strip() != default:
                _refuse(f"the rate law of reaction '{rid}' has {ua}='{_clean(u)}' "
                        "(unit conversion is not supported; convert the file to SBML Level 2 Version 4 or Level 3)")
        local = {}
        for lp in (_xlist(kl, "listOfParameters", ("parameter",), SB)
                   + _xlist(kl, "listOfLocalParameters", ("localParameter",), SB)):
            lid = _check_id(lp["attrs"].get("id"), f"a local parameter of reaction '{rid}'")
            if lid in local:
                _refuse(f"local parameter '{lid}' of reaction '{rid}' is defined twice")
            g = unique(f"{rid}_{lid}")
            local[lid] = g
            v = _sbml_float(lp, "value")
            if v is None:
                _refuse(f"local parameter '{lid}' of reaction '{rid}' has no value")
            par_names.append(g)
            par_vals[g] = v
        defs[rate_name[rid]] = mm.top(_xkid(kl, "math", _MATHML_NS), local)

    # ---- stoichiometry: flux terms per species
    flux = {s["attrs"]["id"]: [] for s in species}
    for rx in reactions:
        rid = rx["attrs"]["id"]
        for sgn, lt in ((-1, "listOfReactants"), (1, "listOfProducts")):
            for sr in _xlist(rx, lt, ("speciesReference",), SB):
                if _xkid(sr, "stoichiometryMath", SB) is not None:
                    _refuse(f"stoichiometryMath in reaction '{rid}' is not supported")
                st = _sbml_float(sr, "stoichiometry")
                if st is None:
                    if level >= 3:
                        _refuse(f"a species reference of reaction '{rid}' has no stoichiometry "
                                "(Level 3 has no default value)")
                    st = 1.0
                den = sr["attrs"].get("denominator", "1")
                if not _XSD_INT.match(den) or int(den) <= 0:
                    _refuse(f"cannot read the denominator '{_clean(den)}' in reaction '{rid}'")
                st /= int(den)
                sid = sr["attrs"].get("species")
                if sid not in flux:
                    _refuse(f"reaction '{rid}' uses unknown species '{_clean(str(sid))}'")
                flux[sid].append((sgn * st, rate_name[rid]))
        for sr in _xlist(rx, "listOfModifiers", ("modifierSpeciesReference",), SB):
            if sr["attrs"].get("species") not in flux:
                _refuse(f"reaction '{rid}' has unknown modifier species '{_clean(str(sr['attrs'].get('species')))}'")

    def conv_factor(cf):
        if cf is None:
            return None
        if cf not in names or not any(p["attrs"]["id"] == cf for p in params):
            _refuse(f"conversion factor '{_clean(cf)}' is not a parameter")
        return names[cf]
    model_cf = conv_factor(model["attrs"].get("conversionFactor"))

    # ---- species, parameters, compartments
    kind = {}          # SBML id -> 'ode' | 'def' | 'par'
    for c in comps:
        kind[c["attrs"]["id"]] = "par"
    for p in params:
        pid = p["attrs"]["id"]
        r = rule_of.get(pid)
        kind[pid] = "par" if r is None else ("def" if r["tag"] == "assignmentRule" else "ode")
    sp_info, sp_amount = {}, {}
    for s in species:
        sid = s["attrs"]["id"]
        cid = s["attrs"].get("compartment")
        if cid not in comp_size:
            _refuse(f"species '{sid}' is in unknown compartment '{_clean(str(cid))}'")
        # amount-valued: hasOnlySubstanceUnits, or (Level 2 only) a compartment with 0 dimensions;
        # in Level 3 a compartment with 0 dimensions may have a size and is used like any other
        hosu = _sbml_bool(s, "hasOnlySubstanceUnits", False) or (comp_dims[cid] == 0 and level == 2)
        sp_info[sid], sp_amount[sid] = s, hosu
        ssu = s["attrs"].get("spatialSizeUnits")
        if ssu is not None and ssu.strip() != comp_units[cid]:
            _refuse(f"species '{sid}' has spatialSizeUnits='{_clean(ssu)}', not the units of its compartment "
                    "(unit conversion is not supported)")
        if not hosu and cid in nosize:
            _refuse(f"species '{sid}' is a concentration, but its compartment '{cid}' {nosize[cid]}")
        r = rule_of.get(sid)
        changed = bool(flux[sid]) and not _sbml_bool(s, "boundaryCondition", False)
        if r is not None:
            if changed:
                what = "a rate rule" if r["tag"] == "rateRule" else "an assignment rule"
                _refuse(f"species '{sid}' is set by {what} and is also changed by reactions")
            kind[sid] = "def" if r["tag"] == "assignmentRule" else "ode"
            continue
        if not changed or _sbml_bool(s, "constant", False):
            kind[sid] = "par"
            continue
        kind[sid] = "ode"
        terms = []
        for st, rn in flux[sid]:
            terms.append(("+" if st >= 0 else "-") + (rn if abs(st) == 1 else f"{abs(st)!r}*{rn}"))
        rhs = " ".join(terms)
        cf = conv_factor(s["attrs"].get("conversionFactor")) or model_cf
        if cf is not None:
            rhs = f"{cf}*({rhs})"
        if not hosu:
            rhs = f"({rhs})/{names[cid]}"
        odes[names[sid]] = rhs
    for var, r in rule_of.items():
        e = mm.top(_xkid(r, "math", _MATHML_NS))
        if kind[var] == "def":
            defs[names[var]] = e
        else:
            odes[names[var]] = e

    # ---- values at t = 0: attributes, then initial assignments, assignment rules and reaction
    #      rates (any order). Values that cannot be found are refused, never replaced by 0.
    values = {}
    for c in comps:
        cid = c["attrs"]["id"]
        if cid not in ia_of and comp_size[cid] is not None:
            values[names[cid]] = comp_size[cid]
    for p in params:
        pid = p["attrs"]["id"]
        v = _sbml_float(p, "value")
        r = rule_of.get(pid)
        if pid not in ia_of and (r is None or r["tag"] == "rateRule") and v is not None:
            values[names[pid]] = v
    values.update(par_vals)
    pending_sp = {}
    for sid, s in sp_info.items():
        if sid in ia_of or (sid in rule_of and rule_of[sid]["tag"] == "assignmentRule"):
            continue
        ic, ia = _sbml_float(s, "initialConcentration"), _sbml_float(s, "initialAmount")
        if ic is not None and ia is not None:
            _refuse(f"species '{sid}' has both an initial amount and an initial concentration")
        pending_sp[sid] = (ic, ia, sp_amount[sid])
    todo = [(names[v], mm.top(_xkid(a, "math", _MATHML_NS)), True) for v, a in ia_of.items()]
    todo += [(names[v], defs[names[v]], False) for v, r in rule_of.items()
             if r["tag"] == "assignmentRule" and v not in ia_of]
    todo += [(rn, defs[rn], False) for rn in rate_name.values()]
    undefined = {}         # name -> why its value at t = 0 is not defined (only an error if needed)

    # piecewise is written as c*a + (1 - c)*b, so every branch is computed, also where SBML does
    # not use it. A branch that itself divides, takes a power, root, log, tan, asin or acos could be
    # undefined there, and exp, sinh or cosh can overflow to infinity (0*inf is NaN): the result
    # would be NaN (for example 1/S at S = 0). Such a piecewise is refused, also when the branch
    # uses a definition (assignment rule or reaction rate) that can be undefined at some states.
    def can_fail(txt):
        if re.search(r"(?<![\w.])(log|log10|sqrt|tan|asin|acos|exp|sinh|cosh)\(", txt):
            return True
        for m in re.finditer(r"[/^]", txt):
            rest = txt[m.end():]
            num = re.match(r"\((-?\d[\d.]*(?:e[+-]?\d+)?)\)|(\d+)(?![\d.])", rest)
            if m.group(0) == "/" and num and float(num.group(1) or num.group(2)) != 0:
                continue        # division by a number that is not 0
            if m.group(0) == "^" and re.match(r"(?:\(\d+(?:\.0)?(?:e\+?\d+)?\)|\d+(?![\d.]))", rest):
                continue        # power with a whole number >= 0 as exponent
            return True
        return False
    memo = {}

    def def_info(nm):           # (can be undefined, depends on the state) for a definition
        if nm not in memo:
            memo[nm] = (False, False)               # (a definition cannot use itself)
            fail, state = can_fail(defs[nm]), False
            for u in set(re.findall(r"(?<![\w.])[A-Za-z_]\w*", defs[nm])):
                if u in odes:
                    state = True
                elif u in defs:
                    f2, s2 = def_info(u)
                    fail, state = fail or f2, state or s2
            memo[nm] = (fail, state)
        return memo[nm]
    risky_defs = set()
    for br in mm.branches:
        if can_fail(br):
            _refuse("piecewise with a branch that divides, takes a power, root, log, exp, sinh, cosh, "
                    "tan, asin or acos is not supported: bifkit computes every branch, so the result "
                    "would be NaN where the unused branch is undefined (for example 1/S at S = 0)")
        risky_defs.update(u for u in set(re.findall(r"(?<![\w.])[A-Za-z_]\w*", br))
                          if u in defs and all(def_info(u)))
    if risky_defs:
        _refuse("a piecewise branch uses " + ", ".join(f"'{d}'" for d in sorted(risky_defs)) + ", which "
                "can be undefined at some states (division, power, root, log or exp); bifkit computes "
                "every branch, so the result would be NaN where SBML uses the other branch; not supported")
    for _ in range(len(todo) + len(pending_sp) + 2):
        progress = False
        for sid, (ic, ia, amount) in list(pending_sp.items()):
            cname = names[sp_info[sid]["attrs"]["compartment"]]
            V = values.get(cname)
            if ic is None and ia is None:
                continue
            if (amount and ic is not None) or (not amount and ia is not None):
                if V is None:
                    continue
                if V <= 0:
                    _refuse(f"species '{sid}': its compartment size {V:.17g} is not positive "
                            "(needed to convert between amount and concentration)")
                values[names[sid]] = ic * V if amount else ia / V
                if not math.isfinite(values[names[sid]]):
                    _refuse(f"species '{sid}': the initial value converted with the compartment size is "
                            "too large (not a finite double-precision number)")
            else:
                values[names[sid]] = ic if ic is not None else ia
            del pending_sp[sid]
            progress = True
        for item in list(todo):
            name, ex, must = item
            try:
                v = _sbml_eval(ex, values)
            except SBMLNotSupported as err:
                if must:
                    raise
                undefined[name] = str(err)
                todo.remove(item)
                continue
            if v is not None:
                values[name] = v
                todo.remove(item)
                progress = True
        if not progress:
            break
    derived = sorted(names[v] for v in ia_of if kind.get(v) == "par")
    if derived:
        warn("computed once from initial assignments (they do not follow later parameter changes): "
             + ", ".join(derived))

    out_par, out_init = [], []
    for c in comps:
        if c["attrs"]["id"] not in nosize:
            out_par.append(names[c["attrs"]["id"]])
    for p in params:
        if kind[p["attrs"]["id"]] == "par":
            out_par.append(names[p["attrs"]["id"]])
    out_par += par_names
    for sid in sp_info:
        if kind[sid] == "par":
            out_par.append(names[sid])
    out_init = list(odes)
    used_names = set(re.findall(r"(?<![\w.])[A-Za-z_]\w*", " ".join(list(defs.values()) + list(odes.values()))))
    unused = [nm for nm in out_par if nm not in values and nm not in used_names]
    if unused:
        warn("no value and not used in any equation, so left out: " + ", ".join(unused))
        out_par = [nm for nm in out_par if nm not in unused]
    missing = [nm for nm in out_par + out_init if nm not in values]
    if missing:
        why = [f"{u} ({undefined[u].replace('SBML: ', '')})" for u in undefined]
        _refuse("no value at t = 0 for: " + ", ".join(missing)
                + ("; undefined at t = 0: " + "; ".join(why) if why else ""))
    signed = [names[p["attrs"]["id"]] for p in params if kind[p["attrs"]["id"]] == "ode"]
    if signed and all(values[nm] >= 0 for nm in out_init):
        warn("set by a rate rule, can become negative: " + ", ".join(signed) + "; bifkit looks only for "
             "states with all values >= 0 when all initial values are >= 0, so use positive=False "
             "(Python) or 'positive', false (MATLAB) in the bifurcation call if these can be negative")
    for c in comps:
        cid = c["attrs"]["id"]
        if cid not in nosize and not values[names[cid]] > 0:
            if any(not sp_amount[sid] and sp_info[sid]["attrs"]["compartment"] == cid for sid in sp_info):
                _refuse(f"compartment '{cid}' has size {values[names[cid]]:.17g}; concentrations need a positive size")
    if not odes:
        _refuse("the model has no differential equations")

    fname = path.replace("\\", "/").split("/")[-1]
    lines = [_clean(f"# BIFKIT model translated from SBML Level {lv[0]} file {fname}"
                    f" (model id '{model['attrs'].get('id', '')}')")]
    for w in warn_list:
        lines.append(_clean("# WARNING: " + w))
        warnings.warn("SBML: " + w)
    if renamed:
        lines.append("# renamed identifiers: " + ", ".join(renamed))
    for s in species:
        if s["attrs"].get("name"):
            lines.append(_clean(f"# species {names[s['attrs']['id']]}: {s['attrs']['name']}"))
    body = [f"{k} = {e}" for k, e in defs.items()] + [f"{k}' = {e}" for k, e in odes.items()]
    for j in range(0, len(out_par), 5):
        body.append("par " + ", ".join(f"{k}={values[k]!r}" for k in out_par[j:j + 5]))
    for j in range(0, len(out_init), 5):
        body.append("init " + ", ".join(f"{k}={values[k]!r}" for k in out_init[j:j + 5]))
    for b in body:                     # defence in depth: statements hold only these characters
        if not _TEXT_CHARS.match(b):
            _refuse(f"internal check: unexpected character in the translated text ({_clean(b[:60])})")
    return "\n".join(lines + body) + "\n"

# ----------------------------------------------------------------------------------------------
# 2. Numeric layer: compiled f, Jacobian, conservation laws, scaled coordinates
# ----------------------------------------------------------------------------------------------
class _rabs(sp.Function):
    """|x| for a real argument. sympy's Abs assumes complex symbols, so its derivative contains
    Derivative(re(x), x), which cannot be compiled; for real x the derivative is sign(x)."""
    def fdiff(self, argindex=1):
        return _rsign(self.args[0])


class _rsign(sp.Function):
    """sign(x) for a real argument; derivative 0 (away from x = 0)."""
    def fdiff(self, argindex=1):
        return sp.Integer(0)


class _rfloor(sp.Function):
    """floor(x) for a real argument; derivative 0 (away from the jumps)."""
    def fdiff(self, argindex=1):
        return sp.Integer(0)


class _rceil(sp.Function):
    """ceil(x) for a real argument; derivative 0 (away from the jumps)."""
    def fdiff(self, argindex=1):
        return sp.Integer(0)


def _real_nonsmooth(e):
    return e.replace(sp.Abs, _rabs).replace(sp.sign, _rsign).replace(sp.floor, _rfloor).replace(sp.ceiling, _rceil)


_NUMPY_MODS = [{"Heaviside": lambda x, *a: np.heaviside(x, 0.5), "Min": np.minimum, "Max": np.maximum,
                "DiracDelta": lambda x, *a: np.zeros_like(np.asarray(x, float)),   # d/dx of heav
                "_rabs": np.abs, "_rsign": np.sign, "_rfloor": np.floor, "_rceil": np.ceil}, "numpy"]


class _Numeric:
    def __init__(self, model: Model, lam, parameters):
        self.model = model
        pars = dict(model.parameters)
        for k, v in parameters.items():
            k2 = model.key(k)
            if k2 not in pars:
                raise KeyError(f"unknown parameter {k!r}")
            pars[k2] = float(v)
        self.lam = model.key(lam) if lam is not None else None
        if self.lam is not None and self.lam not in pars:
            raise KeyError(f"unknown bifurcation parameter {lam!r}; parameters are {sorted(pars)}")
        self.pars = pars
        xs = [model.symbols[v] for v in model.var_names]
        L = sp.Dummy("lam")                     # unique symbol: cannot clash with a model name
        subs = {model.symbols[k]: (L if k == self.lam else sp.Float(v)) for k, v in pars.items()}
        f = sp.Matrix([e.xreplace(subs) for e in model.rhs])
        fr = f.applyfunc(_real_nonsmooth)       # abs/sign with derivatives for real arguments
        J = fr.jacobian(xs)
        fl = fr.diff(L)
        args = (xs, L)
        self._f = sp.lambdify(args, fr, modules=_NUMPY_MODS, cse=True)
        self._J = sp.lambdify(args, J, modules=_NUMPY_MODS, cse=True)
        self._fl = sp.lambdify(args, fl, modules=_NUMPY_MODS, cse=True)
        self._outputs = {}
        for k, e in list(model.def_full.items()) + list(model.aux_full.items()):
            self._outputs[k] = (e.xreplace(subs), args)
        self.n = model.n
        self.xs, self.L = xs, L
        self._fsym, self._Jsym = f, J            # kept for the polynomial (homotopy) root count
        self._cplx = None

    def __getstate__(self):
        # the compiled functions cannot be pickled: a saved result keeps the model, the bifurcation
        # parameter and the parameter values, and the functions are compiled again when it is loaded
        return {"model": self.model, "lam": self.lam, "pars": dict(self.pars)}

    def __setstate__(self, state):
        self.__init__(state["model"], state["lam"], state["pars"])

    def _call(self, fn, x, lam, shape):
        lam = None if lam is None else np.float64(lam)
        if _QUIET[0]:                                # inside bifurcation(), limit_cycles(), steady_states_at():
            try:                                     # floating-point warnings are already switched off there
                v = np.asarray(fn(np.asarray(x, float), lam), float)
            except (OverflowError, ZeroDivisionError, ValueError):
                return np.full(shape, np.nan)
            if v.shape == shape:
                return v
            return v.reshape(shape) if v.size == int(np.prod(shape)) else np.broadcast_to(v, shape).copy()
        with np.errstate(all="ignore"):
            try:
                v = np.asarray(fn(np.asarray(x, float), lam), float)
            except (OverflowError, ZeroDivisionError, ValueError):
                return np.full(shape, np.nan)
        return v.reshape(shape) if v.size == int(np.prod(shape)) else np.broadcast_to(v, shape).copy()

    def f(self, x, lam):
        return self._call(self._f, x, lam, (self.n,))

    def J(self, x, lam):
        return self._call(self._J, x, lam, (self.n, self.n))

    def fl(self, x, lam):
        return self._call(self._fl, x, lam, (self.n,))

    def output(self, name, X, lam):
        """Value of a variable, definition or auxiliary output at states X (m x n) and lam (m)."""
        model = self.model
        name = model.key(name)
        X = np.atleast_2d(X)
        lam = np.broadcast_to(np.asarray(lam, float), (X.shape[0],))
        if name in model.var_names:
            return X[:, model.var_names.index(name)]
        if name == self.lam:
            return lam.copy()
        if name not in self._outputs:
            raise KeyError(f"{name!r} is not a variable, definition or aux output")
        e, args = self._outputs[name]
        fn = sp.lambdify(args, e, modules=_NUMPY_MODS)
        return np.array([float(fn(list(x), l)) for x, l in zip(X, lam)])

    # ---- linear conservation laws: c such that c . f(x, lam) = 0 for all x, lam ------------------
    def conservation(self, typ, rng, tries=8, lam_range=None):
        n = self.n
        cols = []
        for _ in range(tries):
            x = np.abs(typ) * np.exp(rng.uniform(-1.5, 1.5, n))
            lam = rng.uniform(*lam_range) if lam_range else rng.uniform(0.1, 2.0)
            with np.errstate(all="ignore"):
                Jv, fv = self.J(x, lam), self.f(x, lam)
            if np.all(np.isfinite(Jv)) and np.all(np.isfinite(fv)):
                cols.append(Jv)
                cols.append(fv[:, None])
        if not cols:
            return np.zeros((0, n))
        M = np.hstack(cols)
        sc = np.maximum(np.abs(M).max(axis=1, keepdims=True), 1e-300)
        U, s, _ = np.linalg.svd(M / sc, full_matrices=True)
        tol = 1e-9 * (s[0] if s.size else 1.0)
        rank = int(np.sum(s > tol))
        C = (U[:, rank:] / sc).T          # rows c with c . f = 0 (in original scaling)
        if C.shape[0] == 0:
            return C
        # make the rows sparse and readable (reduced row echelon form when exact)
        C = _rref(C)
        return C


def _project(x, C, T, positive=True, iters=200):
    """Move x onto {C x = T}. For non-negative laws and positive states: iterative proportional
    fitting (keeps the state positive); otherwise the minimum-norm correction."""
    x = np.array(x, float)
    if positive and np.all(C >= 0) and np.all(np.asarray(T) > 0):
        x = np.maximum(x, 1e-12 * (np.abs(x).max() + 1e-12))
        for _ in range(iters):
            for k in range(C.shape[0]):
                sk = C[k] @ x
                if sk > 0:
                    supp = C[k] > 0
                    x[supp] *= T[k] / sk
            if np.max(np.abs(C @ x - T) / (np.abs(T) + 1e-300)) < 1e-12:
                break
        return x
    return x + C.T @ np.linalg.solve(C @ C.T, np.asarray(T) - C @ x)


def _rref(A, tol=1e-9):
    A = A.copy()
    rows, cols = A.shape
    r = 0
    for c in range(cols):
        if r >= rows:
            break
        p = np.argmax(np.abs(A[r:, c])) + r
        if abs(A[p, c]) < tol:
            continue
        A[[r, p]] = A[[p, r]]
        A[r] /= A[r, c]
        for i in range(rows):
            if i != r:
                A[i] -= A[i, c] * A[r]
        r += 1
    A[np.abs(A) < tol] = 0.0
    return A[:r]


class _Constraint:
    """One constraint of a model, g(x, lam) >= 0, as a function of the state and the bifurcation
    parameter. The expression is kept, so that a result with constraints can be saved with pickle: the
    compiled function is left out of the saved file and compiled again at the first call after loading."""

    def __init__(self, expr, xs, L):
        self.expr, self.xs, self.L = expr, xs, L
        self._fn = None

    def __call__(self, x, lam):
        if self._fn is None:
            self._fn = sp.lambdify((self.xs, self.L), self.expr, modules=_NUMPY_MODS)
        return float(self._fn(list(x), lam))

    def __getstate__(self):
        return {"expr": self.expr, "xs": self.xs, "L": self.L}

    def __setstate__(self, state):
        self.expr, self.xs, self.L = state["expr"], state["xs"], state["L"]
        self._fn = None


class _System:
    """Scaled, conservation-reduced steady-state system G(u) = 0 with u = (z, l):
       x_i = s_i sinh(z_i), lam = lam(l) (linear: lam = l * lscale; log: lam = exp(l))."""

    def __init__(self, num: _Numeric, typ, C, totals, loglam, lscale, positive, constraints, trow=None):
        from scipy.linalg import qr as _qr
        self.num, self.n = num, num.n
        self.s = np.maximum(1e-3 * np.abs(typ), 1e-12)
        self.typ = np.maximum(np.abs(typ), 1e-12)
        self.C, self.T0 = C, np.asarray(totals, float)
        self.trow = trow                      # conservation row whose total is the bifurcation parameter
        self.m = C.shape[0]
        self.loglam, self.lscale = loglam, lscale
        self.positive = positive
        self.constraints = constraints
        if self.m:
            # replace the equations of m pivot variables by the conservation laws (C[:, piv] invertible)
            _, _, perm = _qr(C * self.typ[None, :], pivoting=True)
            piv = list(perm[:self.m])
            self.keep = np.array([i for i in range(self.n) if i not in piv])
            self.cnorm = np.abs(C) @ self.typ
            Q, _ = np.linalg.qr(C.T, mode="complete")
            self.N = Q[:, self.m:]          # orthonormal basis of ker C (dynamics live there)
        else:
            self.keep = np.arange(self.n)
            self.N = None

    # coordinates
    def x_of(self, z):
        with np.errstate(all="ignore"):
            return self.s * np.sinh(z)

    def z_of(self, x):
        return np.arcsinh(np.asarray(x, float) / self.s)

    def lam_of(self, l):
        with np.errstate(all="ignore"):
            return float(np.exp(l)) if self.loglam else float(l * self.lscale)

    def l_of(self, lam):
        return math.log(lam) if self.loglam else lam / self.lscale

    def dlam_dl(self, l):
        with np.errstate(all="ignore"):
            return float(np.exp(l)) if self.loglam else self.lscale

    # residual and Jacobian in u = (z, l)
    def G(self, u):
        z, l = u[:-1], u[-1]
        x, lam = self.x_of(z), self.lam_of(l)
        c = np.sqrt(self.s ** 2 + x ** 2)
        with np.errstate(all="ignore"):              # a non-finite value is rejected by the callers
            F = self.num.f(x, lam) / c
        g = F[self.keep]
        if self.m:
            g = np.concatenate([g, (self.C @ x - self.T_of(lam)) / self.cnorm])
        return g

    def T_of(self, lam):
        T = self.T0.copy()
        if self.trow is not None:
            T[self.trow] = lam
        return T

    def x_particular(self, lam):
        """A point of the conservation manifold {C x = T(lam)} (minimum norm)."""
        if not self.m:
            return np.zeros(self.n)
        return self.C.T @ np.linalg.solve(self.C @ self.C.T, self.T_of(lam))

    def GJ(self, u):
        z, l = u[:-1], u[-1]
        x, lam = self.x_of(z), self.lam_of(l)
        c = np.sqrt(self.s ** 2 + x ** 2)
        with np.errstate(all="ignore"):              # a non-finite value is rejected by the callers
            fv = self.num.f(x, lam)
            J = self.num.J(x, lam)
            Jz = J * (c[None, :] / c[:, None]) - np.diag(fv * x / c ** 2)
            Jl = (self.num.fl(x, lam) * self.dlam_dl(l)) / c
        A = np.hstack([Jz, Jl[:, None]])[self.keep]
        if self.m:
            dT = np.zeros((self.m, 1))
            if self.trow is not None:
                dT[self.trow, 0] = -self.dlam_dl(l) / self.cnorm[self.trow]
            A = np.vstack([A, np.hstack([self.C * c[None, :] / self.cnorm[:, None], dT])])
        return A

    def rel_res(self, u, A=None):
        g = self.G(u)
        if A is None:
            A = self.GJ(u)
        with np.errstate(all="ignore"):
            return float(np.max(np.abs(g) / (np.sum(np.abs(A[:, :-1]), axis=1) + 1e-300))), float(np.max(np.abs(g)))

    def converged(self, u, A=None, tol=1e-9):
        if not np.all(np.isfinite(u)):
            return False
        try:
            r, a = self.rel_res(u, A)
        except Exception:
            return False
        # a < 1: the residual itself must be small, not only relative to the Jacobian (next to a pole,
        # such as p = -1 in p/(1 + p), f and J both blow up and r alone would accept the point)
        return np.isfinite(r) and (r < tol or a < 1e-13) and a < 1

    def stability(self, x, lam):
        J = self.num.J(x, lam)
        if self.m:
            J = self.N.T @ J @ self.N
        ev = np.linalg.eigvals(J)
        return ev

    def physical(self, x, lam, tol=0.0):
        """True when the state satisfies the constraints of the model. tol = 0 for steady states (solved
        to machine accuracy). States obtained by numerical integration (simulations, limit cycles) are
        tested with tol = SIM_TOL: a value may be negative by tol times the typical size of the states,
        which is well above the integration error and well below a truly negative concentration."""
        if self.positive and np.any(x < -max(1e-9, tol) * self.typ):
            return False
        slack = tol * float(np.max(self.typ))
        for fn in self.constraints:
            if fn(x, lam) < -slack:
                return False
        return True


# ----------------------------------------------------------------------------------------------
# 3. Newton, deflation, continuation
# ----------------------------------------------------------------------------------------------
def _newton_fixed(sys: _System, z0, l, roots=(), maxit=60, tol=1e-9, deflate_p=2.0, sigma=1.0):
    """Damped (optionally deflated) Newton in z at fixed l. Returns z or None."""
    z = np.array(z0, float)
    for _ in range(maxit):
        u = np.append(z, l)
        with np.errstate(all="ignore"):
            g = sys.G(u)
            A = sys.GJ(u)[:, :-1]
        if not (np.all(np.isfinite(g)) and np.all(np.isfinite(A))):
            return None
        if sys.converged(u, np.hstack([A, np.zeros((A.shape[0], 1))]), tol):
            if roots and min(np.linalg.norm(z - r) for r in roots) < 1e-6:
                return None
            return z
        try:
            d = np.linalg.solve(A, -g)
        except np.linalg.LinAlgError:
            d = np.linalg.lstsq(A, -g, rcond=None)[0]
        if roots:                                   # deflation (Farrell et al. 2015)
            with np.errstate(all="ignore"):         # a non-finite step ends the iteration below
                gradlog = np.zeros_like(z)
                for r in roots:
                    e = z - r
                    nr = np.linalg.norm(e) + 1e-300
                    mk = nr ** (-deflate_p) + sigma
                    gradlog += (-deflate_p * nr ** (-deflate_p - 2) * e) / mk
                den = 1.0 - gradlog @ d
                if abs(den) > 1e-12:
                    d = d / den
        nd = np.linalg.norm(d, np.inf)
        if nd > 3.0:
            d *= 3.0 / nd
        z = z + d
    return None


def _corrector(sys: _System, up, t, maxit=12, tol=1e-9):
    """Newton on [G(u); t.(u - up)] = 0. Returns (u, ok, iterations)."""
    u = up.copy()
    for it in range(1, maxit + 1):
        with np.errstate(all="ignore"):
            g = sys.G(u)
            A = sys.GJ(u)
        if not (np.all(np.isfinite(g)) and np.all(np.isfinite(A))):
            return u, False, it
        r = np.append(g, t @ (u - up))
        if it > 1 and sys.converged(u, A, tol) and abs(r[-1]) < 1e-10:
            return u, True, it
        try:
            du = np.linalg.solve(np.vstack([A, t]), -r)
        except np.linalg.LinAlgError:
            return u, False, it
        if not np.all(np.isfinite(du)):
            return u, False, it
        u = u + du
        if np.linalg.norm(du) < 1e-13:
            return u, sys.converged(u, None, tol * 10), it
    return u, sys.converged(u, None, tol), maxit


def _tangent(sys: _System, u, tprev=None):
    A = sys.GJ(u)
    if tprev is None:
        _, _, Vt = np.linalg.svd(A)
        t = Vt[-1]
    else:
        try:
            t = np.linalg.solve(np.vstack([A, tprev]), np.eye(len(u))[-1])
        except np.linalg.LinAlgError:
            _, _, Vt = np.linalg.svd(A)
            t = Vt[-1]
    t = t / np.linalg.norm(t)
    if tprev is not None and t @ tprev < 0:
        t = -t
    return t, A


@dataclass
class _Opts:
    ds: float = 0.01
    ds_min: float = 1e-7
    ds_max: float = 0.1
    max_steps: int = 6000
    zmax: float = 35.0
    lmin: float = -np.inf
    lmax: float = np.inf


def _trace(sys: _System, u0, opts: _Opts, t0=None):
    """Pseudo-arclength continuation from u0 in both directions (or one, if t0 given)."""
    runs, ends, closed = [], [], False
    tinit, _ = _tangent(sys, u0) if t0 is None else (t0 / np.linalg.norm(t0), None)
    dirs = [1, -1] if t0 is None else [1]
    for sgn in dirs:
        u, t, ds = u0.copy(), sgn * tinit, opts.ds
        pts, tans, end = [u0.copy()], [t.copy()], "max steps"
        maxd = 0.0
        for _ in range(opts.max_steps):
            up = u + ds * t
            un, ok, it = _corrector(sys, up, t)
            if ok:
                step = un - u
                if step @ t <= 0 or np.linalg.norm(un - up) > 0.5 * ds + 1e-12:
                    ok = False
            if ok:
                try:
                    tn, _ = _tangent(sys, un, t)
                except Exception:
                    ok = False
            if ok and tn @ t < 0.95 and ds > opts.ds_min * 10:      # turned too sharply: smaller step
                ok = False
            if not ok:
                ds *= 0.5
                if ds < opts.ds_min:
                    end = "stalled"
                    break
                continue
            u, t = un, tn
            pts.append(u.copy()); tans.append(t.copy())
            ds = min(opts.ds_max, ds * (1.5 if it <= 3 else 1.0 if it <= 6 else 0.6))
            maxd = max(maxd, np.linalg.norm(u - u0))
            if u[-1] < opts.lmin:
                end = "parameter min"; break
            if u[-1] > opts.lmax:
                end = "parameter max"; break
            if np.max(np.abs(sys.s * np.sinh(u[:-1]))) > np.sinh(opts.zmax) * np.max(sys.s):   # size of x, not z
                end = "unbounded"; break
            nstep = len(pts)
            if sgn == 1 and nstep > 10 and maxd > 4 * ds and np.linalg.norm(u - u0) < 1.5 * ds and t @ tinit > 0:
                closed, end = True, "closed loop"
                break
            if nstep > 40 and nstep % 10 == 0:                  # running over its own track again
                P = np.array(pts[:-25])
                dmin = np.min(np.linalg.norm(P - u, axis=1))
                if dmin < 0.5 * ds:
                    j = int(np.argmin(np.linalg.norm(P - u, axis=1)))
                    if sgn == 1 and np.linalg.norm(P[0] - u0) == 0 and tans[j] @ t > 0 and j < 3:
                        closed, end = True, "closed loop"
                    else:
                        end = "retraced"
                    pts = pts[:len(pts) - 1]; tans = tans[:len(tans) - 1]
                    break
        runs.append((np.array(pts), np.array(tans)))
        ends.append(end)
        if closed:
            break
    if closed:
        U, T = runs[0]
        U, T = np.vstack([U, U[:1]]), np.vstack([T, T[:1]])       # close the loop explicitly
    elif len(runs) == 1:
        U, T = runs[0]
    else:
        (U1, T1), (U2, T2) = runs
        U = np.vstack([U2[::-1][:-1], U1])
        T = np.vstack([-T2[::-1][:-1], T1])
    return U, T, closed, ends



# ----------------------------------------------------------------------------------------------
# 3b. All steady states at one parameter value (polynomial models): total-degree homotopy
# ----------------------------------------------------------------------------------------------
def _complex_funcs(num):
    """Vectorised complex evaluation of f and J: F(X, lam) -> (P, n), JF(X, lam) -> (P, n, n)."""
    if num._cplx is None:
        args = (num.xs, num.L)
        # rational right-hand sides (Michaelis-Menten, integer Hill functions): use numerators, so
        # that the steady-state equations are polynomial; spurious roots are filtered afterwards
        fs = []
        for e in num._fsym:
            if any(p.exp.is_negative for p in e.atoms(sp.Pow) if p.base.free_symbols & set(num.xs)):
                e = sp.fraction(sp.together(e))[0]
            fs.append(e)
        Js = sp.Matrix(fs).jacobian(num.xs)
        fl = [sp.lambdify(args, e, modules="numpy") for e in fs]
        Jl = [[sp.lambdify(args, Js[i, j], modules="numpy") for j in range(num.n)] for i in range(num.n)]
        n = num.n

        def F(X, lam):
            cols = list(X.T)
            out = np.empty((X.shape[0], n), complex)
            for i, fn in enumerate(fl):
                out[:, i] = fn(cols, lam)
            return out

        def JF(X, lam):
            cols = list(X.T)
            out = np.empty((X.shape[0], n, n), complex)
            for i in range(n):
                for j in range(n):
                    out[:, i, j] = Jl[i][j](cols, lam)
            return out
        num._cplx = (F, JF)
    return num._cplx


def _system_eqs(sys, lam, sc):
    """Steady-state equations in scaled unknowns y = x / sc: the kept rows of f and the
    conservation laws. Returns (E(Y), DE(Y)) for batches of complex Y."""
    F, JF = _complex_funcs(sys.num)
    keep, C, T = sys.keep, sys.C, sys.T_of(lam) if sys.m else None

    def E(Y):
        X = Y * sc
        out = F(X, lam)[:, keep]
        if sys.m:
            out = np.hstack([out, X @ C.T - T])
        return out

    def DE(Y):
        X = Y * sc
        Jx = JF(X, lam)[:, keep, :] * sc[None, None, :]
        if sys.m:
            Jx = np.concatenate([Jx, np.broadcast_to(C * sc[None, :], (X.shape[0],) + C.shape)], axis=1)
        return Jx
    return E, DE


def _degrees(E, n, rng):
    """Total degree of each equation by numerical probing; None if an equation is not a
    polynomial in the unknowns. Taylor coefficients are read on circles of several radii (1.3 up
    to 1e5 in scaled coordinates): a rational term such as a Hill function with a threshold much
    larger than the typical state looks polynomial on a small circle, but its poles lie inside the
    larger circles, where the coefficients no longer terminate. Confirmed by exact interpolation
    along a second random complex line."""
    a = rng.normal(size=n) + 1j * rng.normal(size=n)
    b = rng.normal(size=n) + 1j * rng.normal(size=n)
    b = b / np.linalg.norm(b)
    N = 32
    deg = None
    for R in (1.3, 40.0, 2000.0, 1e5):
        s = R * np.exp(2j * np.pi * np.arange(N) / N)
        with np.errstate(all="ignore"):
            vals = E(a[None, :] + s[:, None] * b[None, :])           # (N, m)
            coef = np.fft.fft(vals, axis=0) / N                      # c_k R^k on the circle
        dR = []
        for i in range(vals.shape[1]):
            c = np.abs(coef[:, i])
            if not np.all(np.isfinite(c)):
                return None
            big = np.where(c > 1e-9 * c.max())[0]
            d = int(big.max()) if big.size else 0
            if d > 12:                                                 # wraps around: not a low-degree polynomial
                return None
            dR.append(d)
        deg = dR if deg is None else [max(u, v) for u, v in zip(deg, dR)]
    deg = [max(d, 1) for d in deg]
    # confirm on a second line with points off the circle
    a2 = rng.normal(size=n) + 1j * rng.normal(size=n)
    b2 = rng.normal(size=n) + 1j * rng.normal(size=n)
    for i, d in enumerate(deg):
        ss = np.linspace(-1.5, 1.5, d + 4) + 0.3j
        v = E(a2[None, :] + ss[:, None] * b2[None, :])[:, i]
        A = np.vander(ss[:d + 1], d + 1)
        p = np.linalg.solve(A, v[:d + 1])
        pred = np.polyval(p, ss[d + 1:])
        if np.max(np.abs(pred - v[d + 1:])) > 1e-6 * (np.max(np.abs(v)) + 1e-300):
            return None
    return deg


def _bsolve(A, b):
    """Batched solve A x = b (A: P x n x n, b: P x n); rows with singular A become NaN."""
    try:
        return np.linalg.solve(A, b[..., None])[..., 0]
    except np.linalg.LinAlgError:
        out = np.full(b.shape, np.nan, complex)
        for k in range(A.shape[0]):
            try:
                out[k] = np.linalg.solve(A[k], b[k])
            except np.linalg.LinAlgError:
                pass
        return out


def _track_all(E, DE, deg, rng, max_iter=6000, tol=1e-9):
    """Total-degree homotopy H = (1-t) gamma (y^d - 1) + t E(y), all paths at once.
    Returns the end points that converged at t = 1 (finite)."""
    n = len(deg)
    d = np.array(deg)
    Y = np.array(list(itertools.product(*[np.exp(2j * np.pi * np.arange(k) / k) for k in deg])), complex)
    P = Y.shape[0]
    gamma = np.exp(2j * np.pi * rng.random())
    t = np.zeros(P); h = np.full(P, 0.02); active = np.ones(P, bool)

    def Hy(Y, t):
        G = np.zeros((Y.shape[0], n, n), complex)
        idx = np.arange(n)
        G[:, idx, idx] = d * Y ** (d - 1)
        return (1 - t)[:, None, None] * gamma * G + t[:, None, None] * DE(Y)

    def Hval(Y, t):
        return (1 - t)[:, None] * gamma * (Y ** d - 1) + t[:, None] * E(Y)

    def ydot(Y, t):
        Ht = E(Y) - gamma * (Y ** d - 1)
        return -_bsolve(Hy(Y, t), Ht)

    with np.errstate(all="ignore"):
        for it in range(max_iter):
            a = np.where(active)[0]
            if a.size == 0:
                break
            ya, ta, ha = Y[a], t[a], np.minimum(h[a], 1 - t[a])
            k1 = ydot(ya, ta); k2 = ydot(ya + 0.5 * ha[:, None] * k1, ta + 0.5 * ha)
            k3 = ydot(ya + 0.5 * ha[:, None] * k2, ta + 0.5 * ha); k4 = ydot(ya + ha[:, None] * k3, ta + ha)
            yp = ya + ha[:, None] / 6 * (k1 + 2 * k2 + 2 * k3 + k4)
            tn = ta + ha
            stepl = np.linalg.norm(yp - ya, axis=1) + 1e-14 * (1 + np.linalg.norm(ya, axis=1))
            first = None
            for _ in range(3):
                dy = _bsolve(Hy(yp, tn), Hval(yp, tn))
                if first is None:
                    first = np.linalg.norm(dy, axis=1)
                yp = yp - dy
            ny = np.linalg.norm(yp, axis=1)
            nrm = np.linalg.norm(dy, axis=1) / (1 + ny)
            # guard against path jumping: the corrector must stay small next to the predictor step
            ok = np.all(np.isfinite(yp), axis=1) & np.isfinite(nrm) & (nrm < 1e-9) & \
                 (first < 0.1 * stepl + 1e-10 * (1 + ny))
            Y[a[ok]] = yp[ok]; t[a[ok]] = tn[ok]
            h[a[ok]] = np.minimum(h[a[ok]] * 1.4, 0.05)
            h[a[~ok]] *= 0.5
            big = np.linalg.norm(Y, axis=1) > 1e13
            done = (t >= 1 - 1e-14) | big | (h < 1e-14)
            active &= ~done
        fin = (t >= 1 - 1e-14) & (np.linalg.norm(Y, axis=1) < 1e13)
        Yf = Y[fin]
        for _ in range(6):                                          # polish on the target system
            if Yf.shape[0] == 0:
                break
            Yn = Yf - _bsolve(DE(Yf), E(Yf))
            Yf = np.where(np.isfinite(Yn), Yn, Yf)
    return Yf


_QUIET = [0]   # > 0 while a function wrapped by _one_blas_thread runs (floating-point warnings are off)


def _one_blas_thread(fn):
    """Run fn with the linear-algebra library (BLAS) on one thread, when the package threadpoolctl is
    installed. The systems solved here are small (the number of variables), so several threads give no
    speed and only keep many cores busy: measured on a 14-variable model, the search for all steady
    states takes the same time on 1 thread as on the default number, which occupied about 40 cores."""
    @functools.wraps(fn)
    def wrapped(*args, **kw):
        # floating-point warnings are switched off once for the whole call (not at every evaluation of
        # the model functions, which costs time); _QUIET tells the model functions that this is done
        with np.errstate(all="ignore"):
            _QUIET[0] += 1
            try:
                try:
                    from threadpoolctl import threadpool_limits
                except ImportError:
                    return fn(*args, **kw)
                with threadpool_limits(limits=1):
                    return fn(*args, **kw)
            finally:
                _QUIET[0] -= 1
    return wrapped


@_one_blas_thread
def steady_states_at(res_or_sys, lam, max_paths=4096, seed=0):
    """All isolated steady states at one parameter value for a polynomial model (mass action),
    by total-degree homotopy continuation: every complex solution of the steady-state equations
    is followed from a start system with known roots, so no real positive state can be missed
    (with probability one). Returns (states, info): states is (k, n) real physical states;
    info has the Bezout number, the number of finite complex solutions and the reason when the
    method does not apply (not polynomial, too many paths)."""
    sys = res_or_sys.sys if hasattr(res_or_sys, "sys") else res_or_sys
    rng = np.random.default_rng(seed)
    sc = np.maximum(np.abs(sys.x_particular(lam)), sys.typ)
    E, DE = _system_eqs(sys, lam, sc)
    # row scaling: each equation divided by its typical magnitude on the unit torus
    Y = np.exp(2j * np.pi * rng.random((32, sys.n)))
    w = 1.0 / (np.median(np.abs(E(Y)), axis=0) + 1e-300)
    Es = lambda Y: E(Y) * w
    DEs = lambda Y: DE(Y) * w[None, :, None]
    deg = _degrees(Es, sys.n, rng)
    info = {"applies": deg is not None, "degrees": deg}
    if deg is None:
        info["reason"] = "not a polynomial system in the state variables"
        return np.zeros((0, sys.n)), info
    bez = int(np.prod(deg))
    info["bezout"] = bez
    if bez > max_paths:
        info["applies"] = False
        info["reason"] = f"Bezout number {bez} > max_paths {max_paths}"
        return np.zeros((0, sys.n)), info
    Yf = _track_all(Es, DEs, deg, rng)
    info["finite_solutions"] = int(Yf.shape[0])
    X = Yf * sc
    real = np.all(np.abs(X.imag) <= 1e-7 * (np.abs(X.real) + sc), axis=1)
    out = []
    for x in X[real].real:
        # a root of the original equations? The test is made on the original equations with a residual
        # relative to the size of their terms (a fixed limit on the residual of the scaled polynomial
        # would drop real states with very large values). An end point that is not accurate enough is
        # refined by Newton on the original equations: it then joins its accurate copy below, or is kept
        # when it is the only copy of that steady state.
        if not np.all(np.isfinite(x)):
            continue
        try:
            u = np.append(sys.z_of(x), sys.l_of(lam))
            ok = sys.converged(u, None, 1e-7)
            if not ok:
                z = _newton_fixed(sys, u[:-1], u[-1])
                if z is not None:
                    x = sys.x_of(z)
                    ok = True
        except Exception:
            ok = False
        if not ok or not sys.physical(x, lam):
            continue
        if all(np.linalg.norm((x - o) / sc) > 1e-6 for o in out):
            out.append(x)
    return (np.array(out) if out else np.zeros((0, sys.n))), info


# ----------------------------------------------------------------------------------------------
# 4. Simulation
# ----------------------------------------------------------------------------------------------
class _Budget(Exception):
    pass


def _settle(num: _Numeric, x0, lam, t_max=1e7, t0=10.0, positive=False, max_evals=60000, wall=float("inf"),
            info=False):
    """Integrate in chunks of growing length until nearly steady; returns the final state (to be
    polished by Newton) or None on blow-up / failure / budget exhausted. Stops early when the
    residual no longer decreases (oscillation): the state is then returned anyway. Limit: max_evals
    right-hand-side evaluations (no time limit by default, so the result is the same on
    every machine; wall in seconds is kept as an option).
    info=True: returns (x, osc, amp) as bkx_settle.m does: osc is True when the simulation stopped
    because it kept oscillating; amp is the largest peak-to-peak range of a variable over the last
    30% of the final chunk, relative to the size of that variable (its mean absolute value, but not
    less than 1e-6 of the largest variable, so that a variable close to zero does not inflate it).
    amp is large on a limit cycle and small on a slowly damped focus."""
    import time as _time
    if info:
        box = {}
        x = _settle(num, x0, lam, t_max=t_max, t0=t0, positive=positive, max_evals=max_evals, wall=wall, info=box)
        return x, bool(box.get("osc", False)), float(box.get("amp", 0.0))
    counter = [0]
    tstart = _time.time()

    def f(t, x):
        counter[0] += 1
        if counter[0] > max_evals or (counter[0] % 500 == 0 and _time.time() - tstart > wall):
            raise _Budget()
        return num.f(x, lam)

    jac = lambda t, x: num.J(x, lam)
    x = np.array(x0, float)
    T, total, hist = t0, 0.0, []
    while total < t_max:
        with warnings.catch_warnings():
            warnings.simplefilter("ignore")
            try:
                sol = solve_ivp(f, (0, T), x, method="LSODA", jac=jac, rtol=1e-6,
                                atol=1e-12 + 1e-8 * np.maximum(np.abs(x), 1e-6 * np.max(np.abs(x))))
            except _Budget:
                return None
            except Exception:
                return None
        if not sol.success or not np.all(np.isfinite(sol.y[:, -1])):
            return None
        x = sol.y[:, -1]
        total += T
        if np.max(np.abs(x)) > 1e12:
            return None
        fx = num.f(x, lam)
        scale = np.abs(x) + 1e-6 * np.max(np.abs(x)) + 1e-300
        res = float(np.max(np.abs(fx) / scale))
        if res * T < 1e-3:
            return x
        hist.append(res)
        # the residual no longer decreases (after two or after three chunks): stop here
        if (len(hist) >= 3 and hist[-1] > 0.3 * hist[-2]) or (len(hist) == 2 and hist[1] > 0.5 * hist[0]):
            if isinstance(info, dict):
                info["osc"] = res * T > 1
                Y = sol.y.T
                tail = Y[max(0, int(math.floor(0.7 * len(Y))) - 1):]
                size = np.mean(np.abs(tail), axis=0)
                info["amp"] = float(np.max((tail.max(axis=0) - tail.min(axis=0))
                                           / (size + 1e-6 * np.max(size) + 1e-300)))
            return x
        T *= 10
    return x


def _count_limit(f, max_evals):
    """Right-hand side that counts its evaluations, and the terminal event that ends an integration
    at the time at which the limit max_evals was passed (the part computed so far is kept).
    Returns (rhs, event, t_cut); t_cut[0] is None while the limit has not been reached."""
    nev, t_cut = [0], [None]

    def rhs(t, x):
        nev[0] += 1
        if nev[0] > max_evals and t_cut[0] is None:
            t_cut[0] = t
        return f(t, x)

    def spent(t, x):
        return 1.0 if t_cut[0] is None else t_cut[0] - t
    spent.terminal = True
    return rhs, spent, t_cut


def simulate(model: Model, x0=None, t_end=1000.0, parameters=None, n_points=2000, method="LSODA", max_evals=1e6):
    """Time course. Returns (t, X) with X of shape (len(t), n).
    max_evals: limit of the work, the largest number of evaluations of the right-hand side (does not
    depend on the machine). When it is reached the time course ends there, a note is printed and
    the part computed so far is returned; raise max_evals to go on."""
    num = _Numeric(model, None, parameters or {})
    x0 = model.initial if x0 is None else np.asarray(x0, float)
    if np.any(~np.isfinite(x0)):
        raise ValueError("initial state missing; pass x0 or give 'init' values")
    te = np.linspace(0, t_end, n_points)
    rhs, spent, t_cut = _count_limit(lambda t, x: num.f(x, None), max_evals)
    sol = solve_ivp(rhs, (0, t_end), x0, method=method, t_eval=te, events=spent,
                    jac=lambda t, x: num.J(x, None), rtol=1e-8, atol=1e-12)
    if t_cut[0] is not None:
        print(f"simulate: stopped at t = {sol.t[-1]:.6g} (t_end = {t_end:g}): the limit of max_evals = {max_evals:g} "
              f"evaluations of the right-hand side was reached. The time course up to there is returned; "
              f"raise the option max_evals to go on.")
    return sol.t, sol.y.T


# ----------------------------------------------------------------------------------------------
# 5. Results
# ----------------------------------------------------------------------------------------------
@dataclass
class Branch:
    x: np.ndarray                  # (m, n) states
    lam: np.ndarray                # (m,)
    n_unstable: np.ndarray         # (m,) eigenvalues with Re > 0 (on the conservation manifold)
    physical: np.ndarray           # (m,) bool
    closed: bool
    ends: list
    source: str

    @property
    def stable(self):
        return self.n_unstable == 0


@dataclass
class Event:
    kind: str                      # LP, HB, BP
    lam: float
    x: np.ndarray
    branch: int
    info: dict = field(default_factory=dict)


class Result:
    def __init__(self, model, num, sys, lam_name, lam_range, branches, events, conservation, log):
        self.model, self.num, self.sys = model, num, sys
        self.lam_name, self.lam_range = lam_name, lam_range
        self.branches, self.events = branches, events
        self.conservation = conservation
        self.log = log
        self.oscillations = []                 # dict(lam, x, amp): simulations that kept oscillating

    # --------------------------------------------------------------- tables
    def events_table(self, kinds=("LP", "HB", "BP"), physical_only=False):
        rows = []
        for e in sorted(self.events, key=lambda e: e.lam):
            if e.kind not in kinds:
                continue
            ph = self.sys.physical(e.x, e.lam)
            if physical_only and not ph:
                continue
            rows.append(dict(type=e.kind, **{self.lam_name: e.lam}, branch=e.branch, physical=ph,
                             **{q: v for q, v in e.info.items() if not q.startswith("_")}))
        return rows

    def windows(self, physical_only=True, min_count=2):
        """Parameter intervals where >= min_count stable steady states coexist: list of (lo, hi, k).
        Exact sweep over all stable branch segments (event points are part of the branches)."""
        lo, hi = self.lam_range
        marks = []
        for b in self.branches:
            ok = b.stable & (b.physical if physical_only else True)
            for i in range(len(b.lam) - 1):
                if ok[i] and ok[i + 1]:
                    a, c = sorted((b.lam[i], b.lam[i + 1]))
                    if c > a:
                        marks.append((a, 1)); marks.append((c, -1))
        marks.sort(key=lambda t: t[0])
        tol = 1e-6 * (hi - lo)
        pieces, cnt = [], 0                       # (a, c, count) between consecutive marks
        for (v, d), (v2, _) in zip(marks, marks[1:] + [(np.inf, 0)]):
            cnt += d
            a, c = max(v, lo), min(v2, hi)
            if c - a > tol:
                pieces.append((a, c, cnt))
        out = []
        for a, c, k in pieces:
            if k < min_count:
                continue
            a = lo if a - lo <= 1e-6 * (hi - lo) else a
            c = hi if hi - c <= 1e-6 * (hi - lo) else c
            if out and abs(out[-1][1] - a) <= tol:
                out[-1] = (out[-1][0], c, max(out[-1][2], k))
            else:
                out.append((a, c, k))
        return out

    def summary(self, var=None):
        lo, hi = self.lam_range
        print(f"{self.model.name}: bifurcation parameter {self.lam_name} in [{lo:g}, {hi:g}]")
        if self.conservation.shape[0]:
            print(f"  conservation laws found and used: {self.conservation.shape[0]}")
            for c in self.conservation:
                terms = " + ".join(f"{v:g}*{nm}" for v, nm in zip(c, self.model.var_names) if v != 0)
                print(f"     {terms} = const")
        print(f"  branches: {len(self.branches)}  (closed curves / isolas: {sum(b.closed for b in self.branches)})")
        for k, b in enumerate(self.branches):
            print(f"   [{k}] {b.source:12s} {len(b.lam):5d} points, {self.lam_name} {b.lam.min():.6g} .. {b.lam.max():.6g}"
                  f", ends: {', '.join(b.ends)}{', CLOSED (isola)' if b.closed else ''}")
        ev = self.events_table()
        if ev:
            print(f"  events (refined):")
            lines = {}                                   # the same line is printed once, with the number of points
            for r in ev:
                extra = ""
                if r["type"] == "HB":
                    extra = f"  period = {r.get('period', float('nan')):.4g}, l1 = {r.get('l1', float('nan')):.3g} ({r.get('criticality', '?')})"
                line = (f"   {r['type']}  {self.lam_name} = {r[self.lam_name]:.6g}  branch {r['branch']}"
                        f"{'' if r['physical'] else '  (non-physical)'}{extra}")
                lines[line] = lines.get(line, 0) + 1
            for line, cnt in lines.items():
                print(line + (f"  ({cnt} points of the branch at this value)" if cnt > 1 else ""))
        w = self.windows()
        if w:
            print("  multistability windows (physical, stable states >= 2):")
            for a, c, k in w:
                print(f"     {a:.6g} .. {c:.6g}   ({k} stable states)")
        print("  shape: " + self.describe())
        rc = getattr(self, "root_check", [])
        if rc:
            miss = [(l, a, b) for l, a, b in rc if b < a]
            print(f"  exhaustive check (homotopy): {sum(a for _, a, _ in rc)} physical steady states at {len(rc)} "
                  f"parameter values; " + ("all lie on the traced branches" if not miss else
                  f"NOT on traced branches at {[round(l, 6) for l, _, _ in miss]}"))

    def shapes(self, var=None):
        """Named response shapes in var (default: last variable), physical part inside the range:
        every branch is 'main' (reaches the low end of the range), 'isola' (closed) or 'detached'
        (neither: it starts at a fold and is not connected to the main curve). Each pair of
        consecutive folds on a branch is 'S-shaped' (the fold at the lower parameter value has the
        higher var: jump up on increase, down on decrease) or 'Z-shaped' (the reverse). Returns
        a list of dicts (branch, kind, folds [(lam, var)], pairs ['S'|'Z'], monotone/biphasic for a
        fold-free main branch) and a one-line label such as 'main: S+Z (mushroom); detached: 1 fold'."""
        var = var or self.model.var_names[-1]
        lo, hi = self.lam_range
        eps = 1e-6 * (hi - lo) + (1e-6 * lo if self.sys.loglam else 0)
        wins = self.windows()
        out = []
        for k, b in enumerate(self.branches):
            ph = b.physical & (b.lam >= lo - eps) & (b.lam <= hi + eps)
            if not ph.any():
                continue
            if b.closed:
                kind = "isola"
            elif (b.lam[ph].min() <= lo + max(eps, 1e-3 * (hi - lo) if not self.sys.loglam else 1e-3 * lo)
                  or (b.lam[b.physical] < lo).any()):          # reaches / crosses the low end
                kind = "main"
            else:
                kind = "detached"
            if kind == "detached" and self._through_bp(b, lo, hi):
                kind = "via_bp"      # connected to another branch at a branch point, so not detached
            y = self.num.output(var, b.x, b.lam)
            folds = []
            # the pair of states born at a pitchfork: this branch turns round at a branch point
            from_bp = any(f.kind == "BP" and k in f.info.get("_tips", ()) and lo <= f.lam <= hi
                          and self.sys.physical(f.x, f.lam) for f in self.events)
            for e in self.events:
                if e.kind != "LP" or e.branch != k or not (lo <= e.lam <= hi) or not self.sys.physical(e.x, e.lam):
                    continue
                if any(f.kind == "BP" and abs(f.lam - e.lam) < 1e-4 * (hi - lo) and
                       _same_state(f.x, e.x)
                       for f in self.events):
                    from_bp = True
                    continue                                # tip of a pitchfork branch
                i = int(np.argmin(np.linalg.norm(b.x - e.x, axis=1)))
                folds.append((i, e.lam, float(self.num.output(var, e.x[None, :], [e.lam])[0])))
            folds.sort()
            # folds bound windows in pairs along the branch: (1,2), (3,4), ...; the pairs are named
            # in order of increasing parameter (a mushroom reads S+Z whatever the tracing direction)
            pp = []
            for (_, l1, y1), (_, l2, y2) in zip(folds[0::2], folds[1::2]):
                pn = "S" if (y1 if l1 < l2 else y2) > (y2 if l1 < l2 else y1) else "Z"
                a_, c_ = min(l1, l2), max(l1, l2)      # S/Z only where the pair bounds a bistable window
                if not any(min(c_, wc) - max(a_, wa) > 1e-3 * max(c_ - a_, 1e-300) for wa, wc, _ in wins):
                    pn += " (no bistability)"
                pp.append((0.5 * (l1 + l2), pn))
            pairs = [p for _, p in sorted(pp)]
            ok = ph & b.stable                       # stable physical stretches of this branch ...
            bist = any(min(max(b.lam[i], b.lam[i + 1]), wc) - max(min(b.lam[i], b.lam[i + 1]), wa) > 1e-6 * (hi - lo)
                       for i in range(len(b.lam) - 1) if ok[i] and ok[i + 1] for wa, wc, _ in wins)
            d = dict(branch=k, kind=kind, folds=[(l, v) for _, l, v in folds], pairs=pairs, from_bp=from_bp,
                     has_stable=bool(ok.any()), bistable=bool(bist))   # ... inside a window of >= 2 stable states
            if kind == "main" and not folds:
                o = np.argsort(b.lam[ph]); yy = y[ph][o]
                dd = np.diff(yy); dd = dd[np.abs(dd) > 1e-9 * (np.abs(yy).max() + 1e-300)]
                nmax = int(np.sum((dd[:-1] > 0) & (dd[1:] < 0)))
                d["trend"] = "biphasic" if nmax == 1 else ("monotone" if nmax == 0 else f"{nmax} maxima")
            out.append(d)
        parts = []
        for d in out:
            if d["kind"] == "main":
                if d["pairs"]:
                    seq = "+".join(d["pairs"])
                    name = {"S": "S-shaped", "Z": "Z-shaped", "S+Z": "S+Z (mushroom)", "Z+S": "Z+S (inverted mushroom)"}.get(seq, seq)
                    parts.append(f"main: {name}")
                elif d["folds"]:
                    parts.append(f"main: {len(d['folds'])} fold " + ("(window reaches the range end)" if d["bistable"] else "(no bistability)"))
                else:
                    parts.append(f"main: no fold ({d.get('trend', '')})")
            elif d["kind"] == "via_bp":
                nf = len(d["folds"])
                if d.get("from_bp") and nf == 0:
                    parts.append("pitchfork pair (born at a branch point)"); continue
                parts.append(f"through a branch point: {nf} fold{'s' if nf != 1 else ''} (connected, not detached)")
            elif d["kind"] == "detached":
                nf = len(d["folds"])
                if d["from_bp"] and nf == 0:
                    parts.append("pitchfork pair (born at a branch point)")
                    continue
                if not d["has_stable"]:              # adds no stable state: not bistability
                    parts.append(f"detached unstable branch ({nf} fold{'s' if nf != 1 else ''}, no stable part)")
                    continue
                parts.append("detached: " + (f"{nf} fold " + ("(detached bistability)" if d["bistable"] else "(no bistability)") if nf == 1 else
                             (f"{'+'.join(d['pairs'])}" if d["pairs"] else "no fold in range")))
            else:
                parts.append(f"isola ({len(d['folds'])} folds)" + ("" if d["has_stable"] else ", unstable throughout"))
        bps = []
        for e in self.events:                  # a branch point found on both crossing branches counts once
            if e.kind == "BP" and lo <= e.lam <= hi and self.sys.physical(e.x, e.lam) and not any(
                    abs(f.lam - e.lam) < 1e-4 * (hi - lo) and _same_state(f.x, e.x)
                    for f in bps):
                bps.append(e)
        nbp = len(bps)
        if nbp:
            parts.append(f"{nbp} branch point(s)")
        return out, "; ".join(parts)

    def _through_bp(self, b, lo, hi):
        """True if a physical branch point (BP) lies on branch b (distance from the BP to the polyline of
        the branch, in coordinates scaled by the parameter range and the size of the states): the branch
        is then connected to the branch it crosses (transcritical or pitchfork) and is not detached."""
        for e in self.events:
            if e.kind != "BP" or not (lo <= e.lam <= hi):
                continue
            X = np.asarray(b.x, float); sx = np.linalg.norm(e.x) + np.max(np.abs(X)) * 1e-2 + 1e-9
            sl = max(hi - lo, 1e-300)
            P = np.column_stack([np.asarray(b.lam) / sl, X / sx]); q = np.concatenate([[e.lam / sl], np.asarray(e.x) / sx])
            if len(P) == 1:
                d = np.linalg.norm(P[0] - q)
            else:
                A = P[:-1]; D = P[1:] - A
                t = np.clip(np.sum((q - A) * D, axis=1) / np.maximum(np.sum(D * D, axis=1), 1e-300), 0, 1)
                d = np.min(np.linalg.norm(A + t[:, None] * D - q, axis=1))
            if d <= 2e-2:
                return True
        return False

    def describe(self):
        """Plain-language description of the diagram (physical part, inside the range)."""
        w = w_all = self.windows()
        lo, hi = self.lam_range
        tol = 1e-3 * (hi - lo)
        lp_by_branch = {}
        for e in self.events:
            if e.kind == "LP" and self.sys.physical(e.x, e.lam) and lo <= e.lam <= hi:
                lp_by_branch[e.branch] = lp_by_branch.get(e.branch, 0) + 1
        iso = [k for k, b in enumerate(self.branches) if b.closed and b.physical.any()]
        parts = []
        if iso:
            parts.append(f"isola: {len(iso)} closed branch(es) detached from the main curve")
        if not w:
            parts.append("no multistability in range")
        else:
            txt = ", ".join(f"{a:.4g}-{c:.4g}" for a, c, _ in w)
            # branch points of the physical part only (a branch point on a non-physical branch creates no window)
            bpl = [e.lam for e in self.events if e.kind == "BP" and lo <= e.lam <= hi and self.sys.physical(e.x, e.lam)]
            pf = [(a, c) for a, c, _ in w if any(abs(a - b) < tol or abs(c - b) < tol for b in bpl)]
            if pf:
                parts.append("multistability created at a branch point (pitchfork: mirror-image asymmetric states) ["
                             + ", ".join(f"{a:.4g}-{c:.4g}" for a, c in pf) + "]")
                w = [x for x in w if (x[0], x[1]) not in pf]
                txt = ", ".join(f"{a:.4g}-{c:.4g}" for a, c, _ in w)
            if not w:
                pass
            elif any(a <= lo + tol for a, c, _ in w) or any(c >= hi - tol for a, c, _ in w):
                parts.append(f"multistability extending to the end of the scanned range (irreversible within the range) [{txt}]")
            elif len(w) == 1:
                parts.append(f"one bistable window (S-shaped/hysteresis) [{txt}]")
            else:
                main = [k for k, n in lp_by_branch.items() if n >= 4 and k not in iso]
                shape = "mushroom (two bistable windows on one connected curve)" if main else "two or more bistable windows"
                parts.append(f"{shape} [{txt}]")
        if max((k for _, _, k in w_all), default=0) >= 3:
            parts.append("tristability present")
        hb = [e for e in self.events if e.kind == "HB" and self.sys.physical(e.x, e.lam) and lo <= e.lam <= hi]
        if hb:
            parts.append(f"{len(hb)} Hopf point(s): oscillations possible (check by following the limit cycles)")
        bp = []                                # physical branch points; one found on both crossing branches counts once
        for e in self.events:
            if e.kind == "BP" and lo <= e.lam <= hi and self.sys.physical(e.x, e.lam) and not any(
                    abs(f.lam - e.lam) < 1e-4 * (hi - lo) and _same_state(f.x, e.x) for f in bp):
                bp.append(e)
        if bp:
            parts.append(f"{len(bp)} branch point(s) (pitchfork/transcritical)")
        return "; ".join(parts)

    def to_csv(self, path, outputs=None):
        """All branch points (branch, parameter, stability, physical, variables, outputs) in path, and
        the events in <path>_events.csv. The two files have the format of MATLAB's bk_to_csv: numbers
        with 15 significant digits, branches numbered from 1 (branch k of the file is
        self.branches[k - 1]), events file with the columns period and l1 (NaN where not defined)."""
        outputs = outputs or []

        def g(v):
            v = float(v)
            if np.isnan(v):
                return "NaN"
            if np.isinf(v):
                return "Inf" if v > 0 else "-Inf"
            return "%.15g" % v

        with open(path, "w", newline="", encoding="utf-8") as fh:
            fh.write(",".join(["branch", self.lam_name, "n_unstable", "stable", "physical"] + list(self.model.var_names) + list(outputs)) + "\n")
            for k, b in enumerate(self.branches):
                extra = [self.num.output(o, b.x, b.lam) for o in outputs]
                for i in range(len(b.lam)):
                    row = ["%d" % (k + 1), g(b.lam[i]), "%d" % b.n_unstable[i], "%d" % int(b.stable[i]), "%d" % int(b.physical[i])]
                    row += [g(v) for v in b.x[i]] + [g(e[i]) for e in extra]
                    fh.write(",".join(row) + "\n")
        evp = path.rsplit(".", 1)[0] + "_events.csv"
        with open(evp, "w", newline="", encoding="utf-8") as fh:
            fh.write(",".join(["type", self.lam_name, "branch", "physical", "period", "l1"] + list(self.model.var_names)) + "\n")
            for e in sorted(self.events, key=lambda e: e.lam):
                per, l1 = e.info.get("period"), e.info.get("l1")
                row = [e.kind, g(e.lam), "%d" % (e.branch + 1), "%d" % int(self.sys.physical(e.x, e.lam)),
                       g(np.nan if per is None else per), g(np.nan if l1 is None else l1)]
                fh.write(",".join(row + [g(v) for v in e.x]) + "\n")
        return path, evp

    # --------------------------------------------------------------- plot
    def plot(self, var=None, ax=None, logx=False, logy=False, show_events=True, show_nonphysical=True,
             xlim=None, ylim=None, title=None, color=None, label=None, legend=False):
        """Stable states solid, unstable dashed, non-physical dotted grey. show_nonphysical: True (default)
        draws the non-physical part of every branch that also has a physical part; a branch that is
        non-physical everywhere is not drawn (such branches are found from chance starting points, and the
        search is complete for the physical states only); "all" draws these branches too; False draws no
        non-physical state (as 'show_nonphysical' in MATLAB bk_plot). With color= both stable
        and unstable parts use that color (to overlay several variables); label= adds a legend entry;
        legend=True adds a key for the line styles and event markers that appear in the figure
        (style_legend; as 'legend' in MATLAB bk_plot). title: optional (none by default).
        Colours are those of MATLAB bk_plot, so both languages draw the same figure."""
        import matplotlib.pyplot as plt
        if ax is None:
            _, ax = plt.subplots(figsize=(5.8333, 4.375))   # 560 x 420 points at 96 dpi: the default figure size of MATLAB
        var = var or self.model.var_names[-1]
        show_all = isinstance(show_nonphysical, str) and show_nonphysical == "all"
        hidden = set()                               # branches that are non-physical everywhere
        for kb, b in enumerate(self.branches):
            if not show_all and not np.any(b.physical):
                hidden.add(kb)
                continue
            y = self.num.output(var, b.x, b.lam)
            cls = np.where(~b.physical, 2, np.where(b.stable, 0, 1))      # 0 stable, 1 unstable, 2 non-physical
            # split segments whose ends differ in class, so no piece is lost: at the bifurcation point
            # (LP, HB, BP) that lies within the segment, where the stability changes; otherwise at the midpoint
            L, Y, K = [b.lam[0]], [y[0]], [cls[0]]
            for i in range(1, len(y)):
                if cls[i] != cls[i - 1]:
                    lm, ym = 0.5 * (b.lam[i] + b.lam[i - 1]), 0.5 * (y[i] + y[i - 1])
                    if cls[i] != 2 and cls[i - 1] != 2:
                        p0, p1 = np.r_[b.lam[i - 1], b.x[i - 1]], np.r_[b.lam[i], b.x[i]]
                        seg, best = np.linalg.norm(p1 - p0), np.inf
                        for e in self.events:
                            pe = np.r_[e.lam, e.x]
                            d0, d1 = np.linalg.norm(pe - p0), np.linalg.norm(pe - p1)
                            if max(d0, d1) <= seg and d0 + d1 < best:
                                best = d0 + d1
                                lm, ym = e.lam, self.num.output(var, e.x[None, :], [e.lam])[0]
                    L += [lm, np.nan, lm]; Y += [ym, np.nan, ym]; K += [cls[i - 1], -1, cls[i]]
                L.append(b.lam[i]); Y.append(y[i]); K.append(cls[i])
            L, Y, K = np.array(L), np.array(Y), np.array(K)
            styles = {0: dict(color=color or _C_STABLE, lw=3, ls="-"), 1: dict(color=color or _C_UNSTABLE, lw=2.25, ls="--"),
                      2: dict(color="0.6", lw=1.5, ls=":")}
            for c, kw in styles.items():
                if c == 2 and not show_nonphysical:
                    continue
                if np.any(K == c):
                    ax.plot(L, np.where(K == c, Y, np.nan), gid=("bk:stable", "bk:unstable", "bk:nonphysical")[c], **kw)
        if show_events:
            for e in self.events:
                if not show_nonphysical and not self.sys.physical(e.x, e.lam):
                    continue
                if e.branch in hidden:
                    continue
                yv = self.num.output(var, e.x[None, :], [e.lam])[0]
                if e.kind == "LP":
                    ax.plot(e.lam, yv, "ko", ms=8, zorder=5, mew=2.5, gid="bk:LP")
                elif e.kind == "HB":
                    ax.plot(e.lam, yv, "s", color=(1, 0, 1), ms=8, zorder=5, mew=2.5, gid="bk:HB")
                elif e.kind == "BP":
                    ax.plot(e.lam, yv, "^", color=_C_BP, ms=8, zorder=6, mew=2.5, gid="bk:BP")   # above an LP dot at the same point (pitchfork)
        if logx:
            ax.set_xscale("log")
        if logy:
            ax.set_yscale("log")
        lo, hi = self.lam_range
        ax.set_xlim(xlim or (lo, hi))
        if ylim:
            ax.set_ylim(ylim)
        else:
            vals = []
            for b in self.branches:
                y = self.num.output(var, b.x, b.lam)
                m = b.physical & (b.lam >= lo) & (b.lam <= hi)
                if m.any():
                    vals.append(y[m])
            if vals:
                v = np.concatenate(vals)
                a, c = np.nanmin(v), np.nanmax(v)
                pad = max(0.06 * (c - a), 0.05 * max(abs(a), abs(c)), 1e-12)
                if not logy:
                    ax.set_ylim(a - pad, c + pad)
        if label:
            ax.plot([], [], color=color or _C_STABLE, lw=3, label=label)
        _pub_axes(ax)
        ax.set_xlabel(self.lam_name)
        ax.set_ylabel(var)
        if title:                                    # no title unless one is given
            ax.set_title(title)
        if legend:                                   # key of the line styles and markers that appear
            style_legend(ax)
        return ax


# ----------------------------------------------------------------------------------------------
# 6. The driver
# ----------------------------------------------------------------------------------------------
def _detrandn(seed, n):
    """n standard-normal numbers from an integer seed; identical to bkx_detrandn in MATLAB
    (32-bit LCG + Box-Muller), so seeding does not depend on the platform's random stream."""
    a, c, m = 1664525, 1013904223, 4294967296
    s = ((abs(int(round(seed))) % 1000003) * 2654435761 + 12345) % m
    u = np.empty(2 * ((n + 1) // 2))
    for j in range(u.size):
        s = (a * s + c) % m
        u[j] = (s + 0.5) / m
    u1, u2 = u[0::2], u[1::2]
    r = np.sqrt(-2 * np.log(u1))
    return np.concatenate([r * np.cos(2 * np.pi * u2), r * np.sin(2 * np.pi * u2)])[:n]


@_one_blas_thread
def bifurcation(model: Model, parameter: str, prange, parameters=None, initial=None, positive=None,
                constraints=None, log_parameter=None, n_grid=12, n_starts=20, n_roots=6, simulate_seeds=True,
                extra_seeds=None, ds_max=0.1, max_steps=6000, branch_switching=True, seed=0, verbose=False,
                margin=0.05, sim_budget=float("inf"), exhaustive="auto", max_paths=4096, n_sim_starts=8):
    """All steady-state branches of `model` for parameter in prange = (pmin, pmax).

    parameters    : dict of parameter values overriding the model's (e.g. {'k2': 0.038}).
    initial       : initial state (dict or array) used for simulations, scales and the totals of
                    automatically detected conservation laws (default: model initial values).
    positive      : treat states as non-negative concentrations (non-positive parts are drawn
                    grey). Default: True if all initial values are >= 0.
    constraints   : list of expressions (names of definitions or strings) that must be >= 0 for a
                    state to be physical, e.g. free species ['MK3', 'PP5']. 'definitions' = all
                    definitions of the model.
    log_parameter : continue in log(parameter) (default: when 0 < pmin and pmax/pmin > 100).
    n_grid        : parameter values used for seeding; n_starts starts each; n_roots
                    distinct roots searched per value by deflation. Starts are deterministic
                    (_detrandn, identical to the MATLAB version), not drawn from a random stream.
    n_sim_starts  : extra simulations per grid value from spread-out initial conditions (stable
                    states on isolas or detached branches are reached from one of them).
    extra_seeds   : list of (parameter value, state) pairs to start from.
    exhaustive    : 'auto' (default) | True | False. For polynomial and rational models, find ALL
                    steady states at every grid value by homotopy continuation and seed from them,
                    so no branch that crosses a grid value can be missed (detached branches
                    included); 'auto' uses it when the model is polynomial or rational and the Bezout number is
                    at most max_paths. res.root_check reports, per grid value, the number of
                    physical states found by homotopy and on the traced branches.
    """
    rng = np.random.default_rng(seed)
    t_start = __import__("time").time()
    log = []
    say = (lambda *a: print(*a)) if verbose else (lambda *a: log.append(" ".join(map(str, a))))
    pmin, pmax = map(float, prange)
    num = _Numeric(model, parameter, parameters or {})
    lam_name = num.lam
    # initial state
    x0 = model.initial.copy()
    if initial is not None:
        if isinstance(initial, dict):
            for k, v in initial.items():
                x0[model.var_names.index(model.key(k))] = float(v)
        else:
            x0 = np.asarray(initial, float)
    if np.any(~np.isfinite(x0)):
        x0 = np.where(np.isfinite(x0), x0, 0.1)
        say("initial values missing for some variables: 0.1 used")
    if positive is None:
        positive = bool(np.all(x0 >= 0))
    loglam = log_parameter if log_parameter is not None else (pmin > 0 and pmax / max(pmin, 1e-300) > 100)
    lscale = max(abs(pmax - pmin), abs(pmax), 1e-12)
    # conservation laws: totals declared in the model (may be parameters, even the bifurcation
    # parameter) + laws detected automatically (totals taken from the initial state)
    lam_mid = math.sqrt(pmin * pmax) if loglam else 0.5 * (pmin + pmax)
    Cu = np.array([row for row in model.totals.values()]).reshape(-1, model.n)
    tnames = list(model.totals)
    typ0 = np.maximum(np.abs(x0), 1e-6 * max(np.max(np.abs(x0)), 1e-12) + 1e-300)
    Cd = num.conservation(typ0, rng, lam_range=(pmin, pmax) if pmax > pmin else None)
    rows = [r for r in Cu]
    for r in Cd:                                   # keep detected laws not spanned by the declared ones
        if rows:
            Q = np.linalg.qr(np.array(rows).T)[0]
            rr = r - Q @ (Q.T @ r)
        else:
            rr = r
        if np.linalg.norm(rr) > 1e-8 * np.linalg.norm(r):
            rows.append(r)
    C = np.array(rows).reshape(-1, model.n)
    totals = np.array([num.pars[t] for t in tnames] + [float(r @ x0) for r in C[len(tnames):]])
    trow = tnames.index(lam_name) if lam_name in tnames else None
    T_at = lambda lam: (np.where(np.arange(len(totals)) == trow, lam, totals) if trow is not None else totals)
    if C.shape[0]:
        say(f"{C.shape[0]} conservation law(s): {len(tnames)} declared, {C.shape[0] - len(tnames)} detected")
    project = lambda x, lam: _project(x, C, T_at(lam), positive) if C.shape[0] else x
    # typical scales from the initial state and a simulation at mid-range
    typ = np.abs(project(x0, lam_mid)).copy()
    xm = _settle(num, project(x0, lam_mid), lam_mid, t_max=1e6, positive=positive) if simulate_seeds else None
    if xm is not None:
        typ = np.maximum(typ, np.abs(xm))
    typ = np.ones_like(typ) if np.max(typ) == 0 else typ   # no size information -> size 1
    floor = 1e-6 * max(np.max(typ), 1e-12)
    typ = np.maximum(typ, floor)
    # constraints
    cons_fns = []
    cons_exprs = []                       # kept on the result for the exporters
    if constraints == "definitions":
        constraints = list(model.def_full)
    elif isinstance(constraints, str):    # one expression given as text
        constraints = [constraints]
    for cexpr in constraints or []:
        e = model.def_full.get(model.key(cexpr)) if isinstance(cexpr, str) and model.key(cexpr) in model.def_full else \
            _sympify(model.key(cexpr), dict(model.symbols), model.functions)
        e = _expand_defs(e, {model.symbols[k]: v for k, v in model.def_full.items()})
        subs = {model.symbols[k]: (num.L if k == lam_name else sp.Float(v)) for k, v in num.pars.items()}
        cons_fns.append(_Constraint(e.xreplace(subs), num.xs, num.L))
        cons_exprs.append(e)
    sys = _System(num, typ, C, totals, loglam, lscale, positive, cons_fns, trow=trow)
    l_lo, l_hi = sys.l_of(pmin), sys.l_of(pmax)
    span = l_hi - l_lo
    opts = _Opts(ds=0.01, ds_max=ds_max, max_steps=max_steps, lmin=l_lo - margin * span, lmax=l_hi + margin * span)

    # ---------------- seeds
    seeds = []                                       # (u, source)
    lam_grid = (np.exp(np.linspace(math.log(pmin), math.log(pmax), n_grid)) if loglam
                else np.linspace(pmin, pmax, n_grid))
    lam_grid = np.unique(np.clip(lam_grid, pmin + 1e-9 * lscale if not loglam else pmin, pmax))
    if simulate_seeds:
        starts = [x0]
        for fac in (0.05, 20.0):
            starts.append(x0 * fac if positive else x0 + (fac - 1) * typ)
        for j in range(1, n_sim_starts + 1):
            zj = _detrandn(7919 * seed + 101 * j, model.n)
            starts.append(np.maximum(np.abs(x0), typ) * np.exp(1.5 * zj) if positive else x0 + 1.5 * typ * zj)
        t_sim0 = __import__("time").time()
        oscill = []                                  # states where a simulation kept oscillating
        for lam in lam_grid:
            if __import__("time").time() - t_sim0 > sim_budget:
                say("simulation seeding stopped (time budget)")
                break
            for xs0 in starts:
                xe, osc_, amp_ = _settle(num, project(xs0, lam), lam, t_max=1e7, positive=positive, info=True)
                if xe is None:
                    continue
                if osc_:
                    oscill.append(dict(lam=float(lam), x=np.array(xe, float), amp=amp_))
                z = _newton_fixed(sys, sys.z_of(xe), sys.l_of(lam))
                if z is not None:
                    seeds.append((np.append(z, sys.l_of(lam)), "simulation"))
    known = [sys.x_of(u[:-1]) for u, _ in seeds]
    for g, lam in enumerate(lam_grid, start=1):
        l = sys.l_of(lam)
        roots = []
        for k in range(n_starts):
            centre = typ if (not known or k % 2 == 0) else known[(7 * k + g) % len(known)]
            spread = [0.5, 1.0, 2.0, 4.0][k % 4]
            zr = _detrandn(7919 * seed + 1000 * g + k, model.n)
            if positive:
                xr = np.abs(centre) * np.exp(spread * zr)
            else:
                xr = centre + typ * spread * zr
            xr = project(xr, lam)
            z = _newton_fixed(sys, sys.z_of(xr), l, roots=roots)
            if z is not None:
                roots.append(z)
                seeds.append((np.append(z, l), "deflated Newton"))
            if len(roots) >= n_roots:
                break
    root_counts = []
    hom_info = None
    if exhaustive:
        for lam in lam_grid:
            try:
                Xh, hom_info = steady_states_at(sys, lam, max_paths=max_paths, seed=seed)
            except Exception as err:
                hom_info = {"applies": False, "reason": f"homotopy failed: {err}"}
            if not hom_info.get("applies"):
                if exhaustive is True:
                    say(f"exhaustive search not possible: {hom_info.get('reason')}")
                break
            root_counts.append((lam, Xh))
            for x in Xh:
                z = _newton_fixed(sys, sys.z_of(x), sys.l_of(lam))
                if z is not None:
                    seeds.append((np.append(z, sys.l_of(lam)), "homotopy"))
        if root_counts:
            say(f"homotopy: all steady states at {len(root_counts)} parameter values "
                f"(Bezout number {hom_info.get('bezout')})")
    for lam, xs0 in extra_seeds or []:
        z = _newton_fixed(sys, sys.z_of(project(np.asarray(xs0, float), lam)), sys.l_of(lam))
        if z is not None:
            seeds.append((np.append(z, sys.l_of(lam)), "user seed"))
    say(f"{len(seeds)} seeds")

    # ---------------- trace
    branches, events, covered, kept = [], [], np.zeros((0, model.n + 1)), []
    queue = list(seeds)
    while queue:
        u0, src, *rest = queue.pop(0)
        t0 = rest[0] if rest else None
        if covered.shape[0] and np.min(np.linalg.norm(covered - u0, axis=1)) < 1.5 * ds_max:
            continue
        U, T, closed, ends = _trace(sys, u0, opts, t0)
        if U.shape[0] < 3:
            continue
        if covered.shape[0]:
            d = np.array([np.min(np.linalg.norm(covered - p, axis=1)) for p in U[:: max(1, len(U) // 50)]])
            if np.mean(d < 1.5 * ds_max) > 0.8:
                continue
        # a part of the trace that runs along a branch traced before is not kept a second time
        parts = _new_parts(U, kept)
        whole = parts == [(0, len(U))]
        covered = np.vstack([covered, U])
        for i0, i1 in parts:
            Up, Tp, endp, closedp = U[i0:i1], T[i0:i1], list(ends), closed
            if not whole:
                closedp = False
                first, last = (endp[-1], endp[0]) if len(endp) == 2 else ("start", endp[0])
                if i0 > 0:
                    first = "joins a branch traced before"
                if i1 < len(U):
                    last = "joins a branch traced before"
                endp = [last, first] if len(ends) == 2 else [last]
                say(f"points {i0}..{i1 - 1} of a trace of {len(U)} points kept (the rest runs along a branch traced before)")
            kept.append(Up)
            k = len(branches)
            b, evs, bps = _analyse_branch(sys, Up, Tp, closedp, endp, src, k)
            branches.append(b)
            events += evs
            if branch_switching:
                for ub, tb in bps:
                    for sgn in (1, -1):
                        queue.append((ub + sgn * 0.02 * tb, "branch point", sgn * tb))
            say(f"branch {k}: {len(Up)} points from {src}, ends {endp}{' closed' if closedp else ''}")
    say(f"done in {__import__('time').time() - t_start:.1f} s")
    events = _merge_branch_points(events, pmax - pmin, float(np.linalg.norm(sys.typ)))
    res = Result(model, num, sys, lam_name, (pmin, pmax), branches, events, C, log)
    res.constraint_exprs = cons_exprs
    res.oscillations = oscill if simulate_seeds else []   # starting points for limit_cycles (as MATLAB)
    # verification: every steady state found by homotopy must lie on a traced branch
    res.root_check = []
    for lam, Xh in root_counts:
        on = 0
        for x in Xh:
            hit = False
            for b in branches:
                for i in range(len(b.lam) - 1):
                    if (b.lam[i] - lam) * (b.lam[i + 1] - lam) <= 0 and b.lam[i] != b.lam[i + 1]:
                        tt = (lam - b.lam[i]) / (b.lam[i + 1] - b.lam[i])
                        xb = (1 - tt) * b.x[i] + tt * b.x[i + 1]
                        if np.linalg.norm((xb - x) / sys.typ) <= 1e-2 * (1 + np.linalg.norm(x / sys.typ)):
                            hit = True; break
                if hit:
                    break
            on += hit
        res.root_check.append((float(lam), len(Xh), on))
    res.exhaustive = bool(root_counts)
    return res


def _new_parts(U, kept):
    """Index ranges (i0, i1) of the parts of a traced curve U (points x coordinates, in the continuation
    coordinates) that do not run along a branch traced before (kept: list of their point arrays); as
    bkx_new_parts.m. A trace that starts on a new curve can run onto a curve that is already traced (the
    two meet at a branch point) and follow it; that part would be a second copy of the same steady states.
    A point lies on an earlier branch when its distance to one of the segments of that branch is below a
    tenth of the length of the segment. Only three or more such points in a row count (two curves that
    merely cross share at most a point or two), and fewer than three new points between two such parts
    are not kept. At each end of a removed part its first point is kept, so that the new part stays joined
    to the earlier branch. Returns [(0, n)] when nothing runs along an earlier branch."""
    n = len(U)
    if not kept or n < 3:
        return [(0, n)]
    dup = np.zeros(n, bool)
    for Q in kept:
        if len(Q) < 2:
            continue
        A, D = Q[:-1], Q[1:] - Q[:-1]
        len2 = np.sum(D * D, axis=1)
        step = max(1, int(2e6 // max(1, A.size)))
        for j in range(0, n, step):
            W = U[j:j + step, None, :] - A[None, :, :]                       # points x segments x coordinates
            t = np.clip(np.sum(W * D[None], axis=2) / np.maximum(len2, 1e-300)[None], 0.0, 1.0)
            d2 = np.sum((W - t[:, :, None] * D[None]) ** 2, axis=2)
            dup[j:j + step] |= np.any(d2 <= 0.01 * len2[None] + 1e-16, axis=1)
    if not dup.any():
        return [(0, n)]

    def runs_of(mask):                               # (first, last + 1) of every run of True
        out, i = [], 0
        while i < n:
            if mask[i]:
                j = i
                while j < n and mask[j]:
                    j += 1
                out.append((i, j)); i = j
            else:
                i += 1
        return out
    for i, j in runs_of(~dup):                       # fewer than three new points between two doubled parts
        if j - i < 3 and i > 0 and j < n:
            dup[i:j] = True
    for i, j in runs_of(dup):                        # fewer than three doubled points: the curves only cross
        if j - i < 3:
            dup[i:j] = False
    if not dup.any():
        return [(0, n)]
    parts = []
    for i, j in runs_of(~dup):
        if j - i < 3:
            continue
        parts.append((max(i - 1, 0), min(j + 1, n)))  # with the first point of each neighbouring doubled part
    return parts


def _analyse_branch(sys: _System, U, T, closed, ends, src, k):
    m = len(U)
    X = np.array([sys.x_of(u[:-1]) for u in U])
    lam = np.array([sys.lam_of(u[-1]) for u in U])
    nun = np.zeros(m, int)
    psi = np.zeros(m, int)                     # sign of the Hopf test function at every point
    for i in range(m):
        with np.errstate(all="ignore"):
            ev = sys.stability(X[i], lam[i])
        nun[i] = _n_unstable(ev)
        psi[i] = _hopf_test_sign(ev)
    phys = np.array([sys.physical(X[i], lam[i]) for i in range(m)])
    b = Branch(X, lam, nun, phys, closed, ends, src)
    events, bps = [], []
    idx = list(range(m - 1))
    detsgn = np.array([np.sign(np.linalg.slogdet(np.vstack([sys.GJ(U[i]), T[i]]))[0]) for i in range(m)])
    def hopf_between(ua, ub, i, pa, pb, na, nb, wa, wb):
        """Hopf point on the curve between ua and ub (pa, pb: sign of psi_H there; na, nb: number of
        unstable eigenvalues there, None when not used); wa, wb are the two points of the step, which
        give the place of the event on the branch."""
        by_count = na is not None and nb is not None and abs(na - nb) == 2
        if not (pa * pb < 0 or by_count):
            return

        def cnt(u, t):
            x, l = sys.x_of(u[:-1]), sys.lam_of(u[-1])
            if by_count:                           # the pair is bracketed by the count of unstable eigenvalues
                return _n_unstable(sys.stability(x, l)) == na
            return _hopf_test_sign(sys.stability(x, l)) == pa   # the same test as at the two points
        ue = _bisect(sys, ua, ub, cnt)
        if ue is None:
            return
        ue = _hopf_refine(sys, ua, ub, ue)         # Re of the pair = 0, not = the count threshold
        x, l = sys.x_of(ue[:-1]), sys.lam_of(ue[-1])
        ev = sys.stability(x, l)
        # the critical eigenvalue is chosen among the complex ones only
        cplx = np.flatnonzero(np.abs(ev.imag) > 1e-10 * max(1.0, np.max(np.abs(ev))))
        kc = cplx[np.argmin(np.abs(ev[cplx].real))] if cplx.size else None
        w = abs(ev[kc].imag) if kc is not None else 0.0
        # a Hopf point needs the complex pair itself on the imaginary axis
        # (Kuznetsov, 2nd ed., Sect. 5.4); two real eigenvalues crossing in one step are not a Hopf point
        on_axis = kc is not None and abs(ev[kc].real) <= 1e-6 * max(1.0, np.max(np.abs(ev)))
        if w > 1e-10 and on_axis:
            try:
                l1 = lyapunov_coefficient(sys, x, l)[0]
            except Exception:
                l1 = np.nan
            crit = "supercritical" if l1 < 0 else ("subcritical" if l1 > 0 else "degenerate/unknown")
            events.append(Event("HB", l, x, k, {"omega": w, "period": 2 * np.pi / w, "l1": l1,
                                                "criticality": crit, "_seg": i, "_pos": float((ue - wa) @ (wb - wa))}))

    for i in idx:
        j = (i + 1) % m
        ua, ub = U[i], U[j]
        u_fold = None
        # limit point (fold): the parameter component of the tangent changes sign at a REGULAR point of
        # the curve, where the bordered Jacobian [G_u; t] is not singular (Kuznetsov, 2nd ed., Sect. 10.2.2).
        # Where this determinant changes sign in the same step, the step can hold a fold, a branch point
        # and the tip of the pair of states born at a pitchfork (the curve passes through the branch
        # point with a tangent that has no parameter component: a branch point, not a fold). Such a
        # step is examined in parts (_resolve_step).
        turn = T[i][-1] * T[j][-1] < 0
        sing = detsgn[i] * detsgn[j] < 0
        tip = False
        found = _resolve_step(sys, ua, ub) if sing else None
        if found is not None:
            for kind, ue in found:
                pos = float((ue - ua) @ (ub - ua))
                if kind == "TIP":
                    tip = True
                    events.append(Event("BP", sys.lam_of(ue[-1]), sys.x_of(ue[:-1]), k, {"_tip": True, "_seg": i, "_pos": pos}))
                elif kind == "LP":
                    events.append(Event("LP", sys.lam_of(ue[-1]), sys.x_of(ue[:-1]), k, {"_seg": i, "_pos": pos}))
                    if u_fold is None:
                        u_fold = ue
        elif turn:
            ue = _bisect(sys, ua, ub, lambda u, t: np.sign(t[-1]) == np.sign(T[i][-1]))
            if ue is not None:
                events.append(Event("LP", sys.lam_of(ue[-1]), sys.x_of(ue[:-1]), k, {"_seg": i, "_pos": float((ue - ua) @ (ub - ua))}))
                u_fold = ue
        # Hopf: the test function psi_H changes sign between the two points (Kuznetsov, 2nd ed.,
        # Sect. 10.2.2). It does not depend on the fold test, so a Hopf point is also found when a
        # fold lies between the same two points. (A change of the number of unstable eigenvalues by 2
        # is also examined: psi_H keeps its sign when two such changes fall between the two points.)
        if psi[i] * psi[j] < 0 or abs(nun[i] - nun[j]) == 2:
            hopf_between(ua, ub, i, psi[i], psi[j], nun[i], nun[j], ua, ub)
        elif u_fold is not None:
            # A fold lies between the two points and neither test responds. psi_H can have changed sign
            # twice (a Hopf point, and two real eigenvalues mu and -mu next to the fold), so the test is
            # repeated on the two parts of the step, before and after the fold. psi_H is defined at the
            # fold itself (a fold does not change it).
            with np.errstate(all="ignore"):
                pf = _hopf_test_sign(sys.stability(sys.x_of(u_fold[:-1]), sys.lam_of(u_fold[-1])))
            if pf != 0:
                hopf_between(ua, u_fold, i, psi[i], pf, None, None, ua, ub)
                hopf_between(u_fold, ub, i, pf, psi[j], None, None, ua, ub)
        # branch point: determinant of the bordered Jacobian changes sign (a step that holds the tip of
        # a pitchfork pair was handled above; a step with a fold and a separate branch point is examined here)
        if sing and not tip and T[i][-1] * T[j][-1] != 0:
            ue = _bisect_bp(sys, ua, ub, T[i], T[j])   # stays on this branch, zero of the determinant interpolated
            if ue is not None:
                A = sys.GJ(ue)
                _, sv, Vt = np.linalg.svd(A)
                tb = Vt[-2:]                                     # 2-D null space at a BP
                tcur = T[i] / np.linalg.norm(T[i])
                v = tb[0] - (tb[0] @ tcur) * tcur
                if np.linalg.norm(v) < 0.3:
                    v = tb[1] - (tb[1] @ tcur) * tcur
                v /= np.linalg.norm(v)
                events.append(Event("BP", sys.lam_of(ue[-1]), sys.x_of(ue[:-1]), k))
                bps.append((ue, v))
    # insert LP/HB points and the tip of a pitchfork pair into the branch (between the two points that
    # bracket them) so plots and multistability windows end exactly at the events
    ins = []
    for e in events:
        if (e.kind in ("LP", "HB") or e.info.get("_tip")) and "_seg" in e.info:
            i = e.info.pop("_seg")
            j = i + 1
            ins.append((i, e.x, e.lam, min(nun[i], nun[j]), sys.physical(e.x, e.lam), e.info.pop("_pos", 0.0)))
    if ins:
        Xl, Ll, Nl, Pl = list(X), list(lam), list(nun), list(phys)
        # from the end of the branch to its start; two events between the same two points in their order on the curve
        for a, x, l, nu, ph, _ in sorted(ins, key=lambda r: (-r[0], -r[5])):
            Xl.insert(a + 1, x); Ll.insert(a + 1, l); Nl.insert(a + 1, nu); Pl.insert(a + 1, ph)
        b = Branch(np.array(Xl), np.array(Ll), np.array(Nl, int), np.array(Pl, bool), closed, ends, src)
    return b, events, bps


def _bisect(sys, ua, ub, same_as_a, iters=40):
    """Bisection on the curve between ua and ub; same_as_a(u, tangent) is True on ua's side."""
    d = ub - ua
    if np.linalg.norm(d) == 0:
        return None
    dn = d / np.linalg.norm(d)
    lo, hi, best = 0.0, 1.0, None
    for _ in range(iters):
        s = 0.5 * (lo + hi)
        u, ok, _ = _corrector(sys, ua + s * d, dn)
        if not ok:
            return best if best is not None else ua + 0.5 * d
        try:
            t, _ = _tangent(sys, u, dn)
        except Exception:
            return best
        if same_as_a(u, t):
            lo = s
        else:
            hi = s
        best = u
        if (hi - lo) * np.linalg.norm(d) < 1e-11:
            break
    return best


def _corrector_exact(sys, up, t, maxit=60):
    """Newton on [G(u); t.(u - up)] = 0, continued until the correction reaches round-off. Next to a
    branch point the matrix of this system is nearly singular, and a point accepted at the usual
    tolerance of the corrector can lie off the curve by much more than that tolerance. The tests that
    separate a fold from the tip of a pitchfork pair need points on the curve. Returns (u, ok)."""
    u = up.copy()
    for _ in range(maxit):
        with np.errstate(all="ignore"):
            g = sys.G(u)
            A = sys.GJ(u)
        if not (np.all(np.isfinite(g)) and np.all(np.isfinite(A))):
            return u, False
        try:
            du = np.linalg.solve(np.vstack([A, t]), -np.append(g, t @ (u - up)))
        except np.linalg.LinAlgError:
            return u, False
        if not np.all(np.isfinite(du)):
            return u, False
        u = u + du
        if np.linalg.norm(du) <= 1e-13 * (1.0 + np.linalg.norm(u)):
            return u, bool(sys.converged(u, None, 1e-9))
    return u, False


def _resolve_step(sys, ua, ub, parts=10, depth=3, near=1e-2):
    """Folds, branch points and tips of pitchfork pairs inside one step in which det [G_u; t] changes sign.

    Two test functions are used along the curve between ua and ub (Kuznetsov, 2nd ed., Sect. 10.2.2):
    the parameter component of the tangent, t_lam, and the determinant of the bordered Jacobian,
    det [G_u; t]. With t_lam = det G_u / det [G_u; t]:
      - fold (LP): t_lam changes sign and det [G_u; t] does not (a regular point of the curve);
      - branch point crossed by this curve: det [G_u; t] changes sign and t_lam does not;
      - tip of the pair of states born at a pitchfork: both change sign at the same point. The curve
        passes through the branch point with a tangent that has no parameter component. This point is
        a branch point and not a fold.
    One step can hold several of these (a fold next to a branch point; a fold, the tip and the mirror
    fold of a pair that is born backwards). The step is therefore divided into `parts` parts, with
    points corrected onto the curve to round-off, and a part in which both functions change sign is
    divided again, `depth` times. Every sign change is then located by bisection. Sign changes that lie
    closer together than `near` (a fraction of the step) are one point: at a branch point the Jacobian
    is singular, so the zeros of the two functions cannot be located more closely than that. At such
    a point an odd number of sign changes of a function is one change, an even number none.

    Returns a list of (kind, u) in the order along the curve, kind 'LP', 'TIP' or 'BP', or None when
    the step cannot be examined (the caller then uses the tests at the two ends of the step only)."""
    d = ub - ua
    L = float(np.linalg.norm(d))
    if L == 0:
        return None
    dn = d / L

    def point(sv):
        u, ok = (ua, True) if sv <= 0 else (ub, True) if sv >= 1 else _corrector_exact(sys, ua + sv * d, dn)
        if not ok:
            return None
        try:
            t, A = _tangent(sys, u, dn)
        except Exception:
            return None
        if not np.all(np.isfinite(t)) or abs(t @ dn) < 0.7:      # the corrector reached the crossing branch
            return None
        return u, np.sign(t[-1]), np.sign(np.linalg.slogdet(np.vstack([A, t]))[0])

    def locate(s0, p0, s1, p1, which):
        """bisection on the sign of test function `which` (1: t_lam, 2: det [G_u; t])"""
        lo, hi, best = s0, s1, None
        for _ in range(60):
            sm = 0.5 * (lo + hi)
            pm = point(sm)
            if pm is None:
                break
            best = pm[0]
            if pm[which] == p0[which]:
                lo = sm
            else:
                hi = sm
            if (hi - lo) * L < 1e-11:
                break
        return best if best is not None else 0.5 * (p0[0] + p1[0])

    pa, pb = point(0.0), point(1.0)
    if pa is None or pb is None:
        return None
    turns, sings = [], []                       # points where t_lam and det [G_u; t] change sign

    def walk(s0, p0, s1, p1, level):
        sp, pp = s0, p0
        for q in range(1, parts + 1):
            sq = s0 + (s1 - s0) * q / parts
            pq = p1 if q == parts else point(sq)
            if pq is None:
                continue
            turn, sing = pp[1] * pq[1] < 0, pp[2] * pq[2] < 0
            if turn and sing and level < depth:
                walk(sp, pp, sq, pq, level + 1)
            else:
                if turn:
                    turns.append(locate(sp, pp, sq, pq, 1))
                if sing:
                    sings.append(locate(sp, pp, sq, pq, 2))
            sp, pp = sq, pq

    walk(0.0, pa, 1.0, pb, 0)
    # sign changes closer together than `near` are one point; an even number of changes of one test
    # function at that point cancels (the function has the same sign on both sides of it)
    pos = lambda u: float((u - ua) @ d) / (L * L)
    raw = sorted([(pos(u), 1, u) for u in turns] + [(pos(u), 2, u) for u in sings], key=lambda r: r[0])
    groups = []
    for r in raw:
        if groups and r[0] - groups[-1][-1][0] < near:
            groups[-1].append(r)
        else:
            groups.append([r])
    out = []
    for g in groups:
        nt, ns = sum(r[1] == 1 for r in g) % 2, sum(r[1] == 2 for r in g) % 2
        if nt and ns:
            out.append(("TIP", next(r[2] for r in g if r[1] == 2)))     # the zero of the determinant
        elif nt:
            out.append(("LP", next(r[2] for r in g if r[1] == 1)))
        elif ns:
            out.append(("BP", next(r[2] for r in g if r[1] == 2)))
    return out


def _merge_branch_points(events, span, xscale=0.0):
    """One event for one branch point. A branch point is met on every branch that passes through it:
    as a sign change of det [G_u; t] on a branch that crosses it, and as the turn of the parameter on
    the pair of states born at a pitchfork (the tip of the pair). The first crossing event is kept;
    it is marked as a pitchfork when a tip lies on it (the bifurcating branch has no parameter component
    in its tangent there) and as a crossing of two branches when a second branch crosses it
    (transcritical). A tip with no crossing event at the same point is kept as the branch point."""
    kept = []
    for e in events:                                   # crossings first
        if e.kind != "BP" or e.info.get("_tip"):
            continue
        twin = next((f for f in kept if abs(f.lam - e.lam) < 1e-4 * span and _same_state(f.x, e.x)), None)
        if twin is None:
            kept.append(e)
        else:
            twin.info["_crossing"] = True
    tips = []
    for e in events:
        if e.kind != "BP" or not e.info.get("_tip"):
            continue
        # the tip is located less sharply than a crossing (the curve is singular there): parameter within
        # 1e-4 of the range and state within 1 % (of the state, or of the typical size of the states when
        # the state itself is near zero)
        twin = next((f for f in kept if abs(f.lam - e.lam) < 1e-4 * span and
                     np.linalg.norm(np.asarray(f.x) - np.asarray(e.x)) <= 1e-2 * max(np.linalg.norm(f.x), xscale, 1e-300)), None)
        if twin is None:
            twin = next((f for f in tips if abs(f.lam - e.lam) < 1e-4 * span and
                         np.linalg.norm(np.asarray(f.x) - np.asarray(e.x)) <= 1e-2 * max(np.linalg.norm(f.x), xscale, 1e-300)), None)
            if twin is None:
                e.info["_pitchfork"] = True
                tips.append(e)
                twin = e
        else:
            twin.info["_pitchfork"] = True
        twin.info.setdefault("_tips", []).append(e.branch)      # the branches that turn round at this point
    keep = set(map(id, kept)) | set(map(id, tips))
    return [e for e in events if e.kind != "BP" or id(e) in keep]


def _same_state(x, y):
    """True when two states are the same point: every component agrees to 2.5e-4 of its size, plus 1e-4.
    The test is made component by component because a norm of the whole state lets one large component
    hide a difference in a small one, so that a fold could be taken for a nearby branch point. Measured on the tests and tutorials: the same point
    found twice agrees to 3.7e-5 or better, so 2.5e-4 keeps a margin of about 7 on both sides."""
    x, y = np.asarray(x, float).ravel(), np.asarray(y, float).ravel()
    return bool(np.all(np.abs(x - y) <= 2.5e-4 * (np.abs(x) + np.abs(y)) + 1e-4))


def _bisect_bp(sys, ua, ub, ta, tb, iters=40):
    """Branch point between ua and ub: bisection on the sign of det [GJ(u); t(u)].

    Near a branch point the corrector can land on the branch that crosses this one, and close to the
    point itself it fails because [GJ; t] is singular there. Both stopped the old bisection early or
    on the wrong branch (MAPK set 242: 0.4 in ATOT off). Here a corrected point counts only if its
    tangent stays along the chord (|t . d| >= 0.7), and the zero of the determinant is interpolated
    linearly between the last points on either side."""
    d = ub - ua
    L = float(np.linalg.norm(d))
    if L == 0:
        return None
    dn = d / L

    def val(u, t):
        return np.linalg.slogdet(np.vstack([sys.GJ(u), t]))

    sa, la = val(ua, ta)
    sb, lb = val(ub, tb)
    if sa * sb >= 0:
        return None
    ref = max(la, lb)
    va, vb = sa * np.exp(la - ref), sb * np.exp(lb - ref)
    lo, hi, ulo, uhi = 0.0, 1.0, ua, ub
    for _ in range(iters):
        sv = 0.5 * (lo + hi)
        u, ok, _ = _corrector(sys, ua + sv * d, dn)
        if not ok:
            break
        try:
            t, _ = _tangent(sys, u, dn)
        except Exception:
            break
        if not np.all(np.isfinite(t)) or abs(t @ dn) < 0.7:
            break                                # corrector reached the crossing branch
        sg, lg = val(u, t)
        if sg == 0:
            return u
        v = sg * np.exp(lg - ref)
        if sg == sa:
            lo, ulo, va = sv, u, v
        else:
            hi, uhi, vb = sv, u, v
        if (hi - lo) * L < 1e-11:
            break
    w = va / (va - vb) if va != vb else 0.5
    return ulo + min(max(w, 0.0), 1.0) * (uhi - ulo)


def _hopf_refine(sys, ua, ub, ue, iters=30):
    """Hopf point refined to Re mu = 0 of the complex pair nearest the imaginary axis.

    The bisection before it stops where the count of eigenvalues with Re mu > 1e-10 max(1, max |mu|)
    changes, so Re mu of the pair there equals that threshold, not 0; when Re mu changes slowly along
    the branch this moves the Hopf point (HSP90: relative 3e-5). Here Re mu of the pair is driven to 0
    by regula falsi (Illinois) on the same curve between ua and ub. ue is returned unchanged when the
    pair does not change sign between ua and ub or a corrector step fails."""
    d = ub - ua
    dd = float(d @ d)
    if dd == 0:
        return ue
    dn = d / np.sqrt(dd)

    def g(sv):
        if sv <= 0:
            u, ok = ua, True
        elif sv >= 1:
            u, ok = ub, True
        else:
            u, ok, _ = _corrector(sys, ua + sv * d, dn)
        if not ok:
            return np.nan, u
        with np.errstate(all="ignore"):
            ev = sys.stability(sys.x_of(u[:-1]), sys.lam_of(u[-1]))
        c = ev[ev.imag > 1e-10 * max(1.0, np.max(np.abs(ev)))] if ev.size else ev
        return (float(c[np.argmin(np.abs(c.real))].real) if c.size else np.nan), u

    a, b = 0.0, 1.0
    ga, _ = g(a)
    gb, _ = g(b)
    ge, _ = g(float(np.clip((ue - ua) @ d / dd, 0.0, 1.0)))
    if not (np.isfinite(ga) and np.isfinite(gb) and np.isfinite(ge)) or ga * gb >= 0:
        return ue
    best, gbest = ue, abs(ge)
    s0 = float(np.clip((ue - ua) @ d / dd, 0.0, 1.0))
    if 0 < s0 < 1:                                   # start from the bracket the bisection found
        if np.sign(ge) == np.sign(ga):
            a, ga = s0, ge
        else:
            b, gb = s0, ge
    for _ in range(iters):
        sv = (a * gb - b * ga) / (gb - ga)
        gs, u = g(sv)
        if not np.isfinite(gs):
            break
        if abs(gs) < gbest:
            best, gbest = u, abs(gs)
        if gs == 0 or abs(b - a) * np.sqrt(dd) < 1e-14:
            break
        if gs * gb < 0:
            a, ga = b, gb
        else:
            ga *= 0.5
        b, gb = sv, gs
        if abs(gs) <= 1e-13 * max(1.0, abs(ga), abs(gb)):
            break
    return best


# ----------------------------------------------------------------------------------------------
# 6b. Hopf criticality (first Lyapunov coefficient), symmetry analysis, periodic orbits
# ----------------------------------------------------------------------------------------------
def _hopf_test_sign(ev):
    """Sign of the Hopf test function psi_H = product of mu_i + mu_j over all pairs i > j of
    eigenvalues (Kuznetsov, Elements of Applied Bifurcation Theory, 2nd ed., Sect. 10.2.2, eq. (10.40)).
    psi_H is real and changes sign where a complex pair crosses the imaginary axis (Hopf point) and
    where two real eigenvalues are mu and -mu (neutral saddle, not a Hopf point). A fold does not
    change it. The sums that are not real come in complex-conjugate pairs with a positive product,
    so the sign is the product of the signs of the real sums. Returns 1, -1, or 0 (not defined)."""
    ev = np.asarray(ev, complex).ravel()
    if ev.size < 2 or not np.all(np.isfinite(ev)):
        return 0
    i, j = np.triu_indices(ev.size, 1)
    sm = ev[i] + ev[j]
    real = np.abs(sm.imag) <= 1e-10 * max(1.0, float(np.max(np.abs(ev))))
    return int(np.prod(np.sign(sm.real[real]))) if np.any(real) else 1


def _n_unstable(ev):
    """Number of eigenvalues with Re mu > 1e-10 max(1, max |mu|): the one "unstable" test."""
    ev = np.asarray(ev)
    return 0 if ev.size == 0 else int(np.sum(ev.real > 1e-10 * max(1.0, np.max(np.abs(ev)))))


def _reduced_ops(sys: _System, x, lam):
    """Jacobian and multilinear forms of the dynamics restricted to the conservation manifold
    x = x* + N y (exact, since the manifold is affine)."""
    num = sys.num
    N = sys.N if sys.m else np.eye(sys.n)
    J = num.J(x, lam)
    A = N.T @ J @ N
    scale = np.maximum(np.abs(x), sys.typ)
    scale = np.where(scale < 1e-9, 1.0, scale)   # absolute floor of the difference-step scale

    def Jdir(xx, v):                         # J(xx) applied ... returns derivative of J along real v
        h = 1e-4 / max(np.max(np.abs(v) / scale), 1e-300)
        return (num.J(xx + h * v, lam) - num.J(xx - h * v, lam)) / (2 * h)

    def B_full(xx, u, v):                    # second derivative D^2 f(xx)[u, v] for complex u, v
        out = Jdir(xx, v.real) @ u
        if np.any(v.imag != 0):
            out = out + 1j * (Jdir(xx, v.imag) @ u)
        return out

    def B(u, v):
        return N.T @ B_full(x, N @ u, N @ v)

    def C3(u, v, w):                          # third derivative by differencing B along w
        Wf = N @ w
        res = 0
        for part, fac in ((Wf.real, 1.0), (Wf.imag, 1j)):
            if np.all(part == 0):
                continue
            h = 1e-3 / max(np.max(np.abs(part) / scale), 1e-300)
            res = res + fac * (B_full(x + h * part, N @ u, N @ v) - B_full(x - h * part, N @ u, N @ v)) / (2 * h)
        return N.T @ res if not np.isscalar(res) else np.zeros(N.shape[1], complex)
    return A, B, C3, N


def lyapunov_coefficient(sys: _System, x, lam):
    """First Lyapunov coefficient l1 at a Hopf point (Kuznetsov, Elements of Applied Bifurcation
    Theory, 2nd ed., eq. (5.62), scaled so that the Cartesian normal form with cubic coefficient s and frequency w
    gives l1 = s / w; only the sign is coordinate independent). l1 < 0: supercritical (stable small cycles on the side where the
    equilibrium is unstable); l1 > 0: subcritical (unstable small cycles, usually followed by a
    fold of cycles and a jump). Returns (l1, omega, q, p) with q, p in reduced coordinates."""
    A, B, C3, N = _reduced_ops(sys, x, lam)
    ev, V = np.linalg.eig(A)
    cand = np.where(ev.imag > 1e-12)[0]
    if cand.size == 0:
        return np.nan, np.nan, None, None
    k = cand[np.argmin(np.abs(ev[cand].real))]
    w = ev[k].imag
    q = V[:, k] / np.linalg.norm(V[:, k])
    evl, W = np.linalg.eig(A.T)
    kl = np.argmin(np.abs(evl - (-1j * w)))
    p = W[:, kl]
    p = p / np.conj(np.vdot(p, q))           # normalise so that <p, q> = conj(p) . q = 1
    n = A.shape[0]
    h11 = np.linalg.solve(A, B(q, np.conj(q)))
    h20 = np.linalg.solve(2j * w * np.eye(n) - A, B(q, q))
    term = (np.vdot(p, C3(q, q, np.conj(q))) - 2 * np.vdot(p, B(q, h11)) + np.vdot(p, B(np.conj(q), h20)))
    l1 = term.real / (4 * w)   # Kuznetsov's value with <q, q> = 1, halved so that the normal form
    return float(l1), float(w), q, p   # x' = mu x - w y + s x r^2, y' = w x + mu y + s y r^2 gives l1 = s / w


def _perm_matrix(model, swaps):
    n = model.n
    S = np.eye(n)
    if not swaps:
        return S
    S = np.zeros((n, n))
    mapping = {}
    for a, b in swaps.items():
        a, b = model.key(a), model.key(b)
        for v in (a, b):
            if v not in model.var_names:
                raise KeyError(f"symmetry map: {v!r} is not a state variable")
        mapping[a], mapping[b] = b, a
    for i, v in enumerate(model.var_names):
        j = model.var_names.index(mapping.get(v, v))
        S[j, i] = 1.0
    return S


def symmetry_analysis(res, swaps, tol=1e-6):
    """Classify every event with respect to a reflection symmetry sigma given as variable swaps,
    e.g. {'A00': 'A11', 'A01': 'A10', 'K': 'P', ...}. At a symmetric state the Jacobian commutes
    with sigma, so its eigenvectors are either symmetric (sigma v = v) or antisymmetric
    (sigma v = -v):
       real eigenvalue 0,  antisymmetric eigenvector -> symmetry-breaking pitchfork
       real eigenvalue 0,  symmetric eigenvector     -> fold inside the symmetric subspace
       pair +-i w,        symmetric eigenvector      -> symmetric Hopf (orbits stay symmetric)
       pair +-i w,        antisymmetric eigenvector  -> symmetry-breaking Hopf: the cycle obeys
                                                        x(t + T/2) = sigma x(t)
    Returns a list of dicts."""
    S = _perm_matrix(res.model, swaps)
    sys = res.sys
    span = res.lam_range[1] - res.lam_range[0]
    out = []
    for e in sorted(res.events, key=lambda e: e.lam):
        x, lam = e.x, e.lam
        sym_state = np.linalg.norm(S @ x - x) / (np.linalg.norm(x) + 1e-300) < 1e-3
        J = sys.num.J(x, lam)
        N = sys.N if sys.m else np.eye(sys.n)
        A = N.T @ J @ N
        ev, V = np.linalg.eig(A)
        if e.kind == "HB":
            cand = np.where(ev.imag > 1e-12)[0]
            k = cand[np.argmin(np.abs(ev[cand].real))]
        else:
            k = int(np.argmin(np.abs(ev)))
        v = N @ V[:, k]
        v = v / np.linalg.norm(v)
        sp_ = np.linalg.norm(S @ v - v)
        sm_ = np.linalg.norm(S @ v + v)
        parity = "symmetric" if sp_ < sm_ else "antisymmetric"
        # the tip of the asymmetric pair is a fold that lies on the pitchfork, but near the branch
        # point the fold is located only to 0.07-0.3 % in the state (dual phosphorylation example, Fig 3A-1/3A-2), so the strict
        # _same_state test (2.5e-4, needed for the fold counts of classify, MAPK sets 242/257) is too tight
        # here; this test is used only for symmetric models: parameter within 1e-4 of the range, state within 1 %
        at_bp = e.kind == "LP" and any(b.kind == "BP" and abs(b.lam - lam) < 1e-4 * span and
                                       np.linalg.norm(np.asarray(b.x) - x) <= 1e-2 * np.linalg.norm(b.x)
                                       for b in res.events)
        if at_bp:
            kind = "vertex of the asymmetric pair at the pitchfork (not a separate fold)"
        elif not sym_state:
            kind = {"LP": "fold (asymmetric state)", "HB": "Hopf (asymmetric state)", "BP": "branch point (asymmetric state)"}[e.kind]
        elif e.kind == "HB":
            kind = "symmetric Hopf" if parity == "symmetric" else "symmetry-breaking Hopf (x(t+T/2) = sigma x(t))"
        else:
            kind = "symmetry-breaking pitchfork" if parity == "antisymmetric" else "fold within the symmetric subspace"
            if e.kind == "BP" and parity == "antisymmetric":
                crit = pitchfork_type(res, e)
                if crit:
                    kind += f" ({crit})"
        out.append(dict(event=e.kind, lam=lam, physical=bool(sys.physical(x, lam)), symmetric_state=bool(sym_state), eigenvector=parity,
                        parity_error=float(min(sp_, sm_)), classification=kind))
    return out


def pitchfork_type(res, bp, window=0.02):
    """Type of a branch point: pitchfork (super- or subcritical) or transcritical, see _pitchfork_type.
    A branch point at which a branch turns round in the parameter (the tip of a pair) is a pitchfork
    also when the side and the stability of the pair cannot be read from the branches."""
    txt = _pitchfork_type(res, bp, window)
    if (not txt or txt.startswith("undetermined")) and getattr(bp, "info", {}).get("_pitchfork"):
        return "pitchfork (side and stability of the new pair not determined)"
    return txt


def _pitchfork_type(res, bp, window=0.02):
    """Super- or subcritical character of a branch point from the branches that meet there.
    At a pitchfork one real eigenvalue of the original branch crosses zero, so the number of unstable
    eigenvalues differs by one between the two sides. The bifurcating branch lies on one side:
    on the side where the original (symmetric) branch is stable to the critical mode it is
    subcritical (born unstable; it usually turns at folds, giving hysteresis), on the side where it
    is unstable it is supercritical (it inherits the stability lost by the symmetric branch). When
    the symmetric branch is already unstable on both sides (e.g. after a Hopf point) the stability of
    the new branch at inception is reported instead."""
    lo, hi = res.lam_range
    dl = window * (hi - lo)
    xn = np.linalg.norm(bp.x) + 1e-300
    main_side, new_side = {}, {}
    # a branch point found only as the tip of a pair (the original branch has two branch points in one
    # step, so its own test did not respond): the event lies on the new branch, the others are the original
    info0 = getattr(bp, "info", {})
    tips = set(info0.get("_tips", [bp.branch])) if info0.get("_tip") else None
    is_main = (lambda k: k not in tips) if tips is not None else (lambda k: k == bp.branch)
    big = [np.linalg.norm(b.x[np.abs(b.lam - bp.lam) < dl], axis=1) for b in res.branches]
    big = max([float(v.max()) for v in big if v.size] + [0.0])
    xn = max(xn, float(np.max(res.sys.typ)), big)
    for k, b in enumerate(res.branches):
        d = np.linalg.norm(b.x - bp.x, axis=1) / xn
        near = (np.abs(b.lam - bp.lam) < dl) & (d < 0.2) & (d > 1e-7) & (np.abs(b.lam - bp.lam) > 1e-6 * (hi - lo))
        near &= b.physical
        if is_main(k):                           # coarse branches: nearest point on each side
            for sgn in (1, -1):
                side_pts = np.where(b.physical & (sgn * (b.lam - bp.lam) > 1e-9 * (hi - lo)) &
                                    (np.abs(b.lam - bp.lam) < 0.25 * (hi - lo)))[0]
                if side_pts.size and not (near & (sgn * (b.lam - bp.lam) > 0)).any():
                    near[side_pts[np.argmin(np.abs(b.lam[side_pts] - bp.lam))]] = True
        for i in np.where(near)[0]:
            side = 1 if b.lam[i] > bp.lam else -1
            (main_side if is_main(k) else new_side).setdefault(side, []).append(int(b.n_unstable[i]))
    if not new_side or not main_side:
        return ""
    counts = {sd: len(v) for sd, v in new_side.items()}
    # pitchfork: the bifurcating branch turns round in the parameter at the branch point (its tangent has
    # no parameter component there); transcritical: both branches cross it with a parameter component.
    # These marks come from the branches themselves (_merge_branch_points). Without them (the second branch
    # was not traced through the point) the side on which the new branch has points decides.
    info = getattr(bp, "info", {})
    if not info.get("_pitchfork"):
        if info.get("_crossing") or (len(counts) == 2 and min(counts.values()) > 0.25 * max(counts.values())):
            return "transcritical (new branch on both sides)"
    sd = max(counts, key=counts.get)
    nn = new_side[sd]
    if sd not in main_side or -sd not in main_side:
        return ""
    rnd = lambda v: int(np.floor(np.median(v) + 0.5))     # median rounded to the nearest whole number
    n_here, n_other = rnd(main_side[sd]), rnd(main_side[-sd])
    side = "below" if sd < 0 else "above"
    n_new = rnd(nn)
    stab = " (stable there)" if n_new == 0 else ""
    if n_here > 0 and n_other > 0:
        return (f"pitchfork on an already unstable state (n_unstable = {n_here} {side}, {n_other} on the other side): "
                f"new pair born {side} with {n_new} unstable eigenvalue(s)")
    if n_here < n_other:     # critical real eigenvalue is negative where the new branch lives
        return f"subcritical pitchfork: new pair exists {side}, where the original state is stable to the critical mode{stab}"
    if n_here > n_other:
        return f"supercritical pitchfork: new pair exists {side}, where the original state is unstable to the critical mode{stab}"
    return f"undetermined (new branch {side})"

def check_symmetry(model, swaps, parameters=None, trials=5, seed=0):
    """Relative equivariance error max |sigma f(x) - f(sigma x)| / |f(x)| over random positive x
    for the variable swap sigma under the given parameters (0 up to round-off: sigma is a symmetry
    of the model, so symmetry_analysis applies). Declared totals must also be swapped consistently."""
    num = _Numeric(model, None, parameters or {})
    S = _perm_matrix(model, swaps)
    rng = np.random.default_rng(seed)
    lam = 0.0
    err = 0.0
    for _ in range(trials):
        x = rng.uniform(0.1, 2.0, model.n)
        fx = num.f(x, lam)
        err = max(err, np.linalg.norm(S @ fx - num.f(S @ x, lam)) / (np.linalg.norm(fx) + 1e-300))
    # declared totals: sigma must map every total onto a total with the same value
    for name, row in getattr(model, "totals", {}).items():
        row = np.asarray(row, float)
        img = row @ S.T
        match = [nm for nm, r2 in model.totals.items() if np.allclose(np.asarray(r2, float), img)]
        if not match or not np.isclose(num.pars.get(name, np.nan), num.pars.get(match[0], np.nan), equal_nan=True):
            err = max(err, 1.0)
    return float(err)


@dataclass
class Cycles:
    lam: np.ndarray            # parameter
    period: np.ndarray
    xmin: np.ndarray           # (m, n) minimum of each variable over the orbit
    xmax: np.ndarray           # (m, n) maximum
    stable: np.ndarray         # (m,) bool (Floquet multipliers inside the unit circle)
    multipliers: list          # nontrivial Floquet multipliers per point
    events: list               # LPC (fold of cycles), PD (period doubling), NS (torus)
    orbits: list               # (t, X) samples of every 5th orbit
    end: str
    hopf: Event
    final_orbit: tuple = None   # (lam, t, X) of the last orbit
    end_type: str = ""          # 'SNIPER' | 'homoclinic (saddle-loop, SLC)' | 'Hopf-Hopf connection' | 'Hopf point' | 'isola' | ''
    end_info: dict = None       # lam_end, r2 of both scaling laws, exponent, nearest equilibrium, basis
    end2: str = ""              # cycles started from a simulation: reason, type and details of the
    end_type2: str = ""         # backward end (end, end_type, end_info describe the forward end)
    end_info2: dict = None
    physical: np.ndarray = None  # (m,) bool: every state of the orbit satisfies the constraints of the model
    limit_hits: int = 0          # integrations stopped at the limit max_evals (0: the limit was never reached)
    limit_lam: float = None      # parameter value of the first of them

    def is_physical(self, lam=None):
        """True where the cycle is physical (all points when lam is None, else the point nearest to
        the parameter value lam). A cycle without the information counts as physical."""
        if self.physical is None or not len(self.lam):
            return True if lam is not None else np.ones(len(self.lam), bool)
        ph = np.asarray(self.physical, bool)
        if lam is None:
            return ph
        return bool(ph[int(np.argmin(np.abs(np.asarray(self.lam) - lam)))])

    def plot(self, res, var, ax=None, color=(0.13, 0.55, 0.13), fill=True, label=None, show_nonphysical=True):
        """Min and max of var over each periodic orbit: solid where the cycle is stable, dotted where
        unstable, thin grey dotted where the cycle is non-physical (some state of the orbit breaks a
        constraint of the model); fill=True shades the stable oscillation band; on the curve of the
        maxima, diamonds mark folds of cycles (LPC),
        orange stars period doubling (PD), purple hexagons Neimark-Sacker (NS) points. Colours and
        markers as MATLAB bk_plot_cycles."""
        import matplotlib.pyplot as plt
        if ax is None:
            _, ax = plt.subplots()
        k = res.model.var_names.index(res.model.key(var)) if res.model.key(var) in res.model.var_names else None
        if k is None:
            raise KeyError("limit-cycle envelopes are available for state variables")
        ph = np.asarray(self.is_physical(), bool)
        st = np.asarray(self.stable, bool)
        cls = np.where(~ph, 2, np.where(st, 0, 1))             # 0 stable, 1 unstable, 2 non-physical
        lam_ = np.asarray(self.lam, float)
        if not len(lam_):                                      # an empty branch: nothing to draw
            return ax
        lo_, hi_ = self.xmin[:, k], self.xmax[:, k]
        # a segment whose ends differ in class is split inside it, so no piece is lost
        L, YL, YH, K = [lam_[0]], [lo_[0]], [hi_[0]], [cls[0]]
        for i in range(1, len(lam_)):
            if cls[i] != cls[i - 1]:
                w = 0.5                                        # at the bifurcation of cycles located there, else halfway
                for ev in self.events:
                    if lam_[i] != lam_[i - 1] and 0 < (ev[1] - lam_[i - 1]) / (lam_[i] - lam_[i - 1]) < 1:
                        w = (ev[1] - lam_[i - 1]) / (lam_[i] - lam_[i - 1]); break
                lm = lam_[i - 1] + w * (lam_[i] - lam_[i - 1])
                yl, yh = lo_[i - 1] + w * (lo_[i] - lo_[i - 1]), hi_[i - 1] + w * (hi_[i] - hi_[i - 1])
                L += [lm, np.nan, lm]; K += [cls[i - 1], -1, cls[i]]
                YL += [yl, np.nan, yl]; YH += [yh, np.nan, yh]
            L.append(lam_[i]); YL.append(lo_[i]); YH.append(hi_[i]); K.append(cls[i])
        L, YL, YH, K = np.array(L), np.array(YL), np.array(YH), np.array(K)
        if fill:                                               # band of the stable oscillation, as far as the solid curves
            ax.fill_between(L, YL, YH, where=(K == 0), color=color, alpha=0.15, lw=0, label=label)
        for Y in (YL, YH):
            if np.any(K == 0):
                ax.plot(L, np.where(K == 0, Y, np.nan), "-", color=color, lw=3, gid="bk:cycle_stable")
            if np.any(K == 1):
                ax.plot(L, np.where(K == 1, Y, np.nan), ":", color=color, lw=2.25, gid="bk:cycle_unstable")
            if show_nonphysical and np.any(K == 2):
                ax.plot(L, np.where(K == 2, Y, np.nan), ":", color=(0.6, 0.6, 0.6), lw=1.5,
                        gid="bk:cycle_nonphysical")
        for ev in self.events:
            if not len(lam_) or not self.is_physical(ev[1]):
                continue
            ye = self.xmax[int(np.argmin(np.abs(lam_ - ev[1]))), k]   # marker on the curve of the maxima
            if ev[0] == "LPC":
                ax.plot(ev[1], ye, "D", color=color, ms=8, mfc="white", mew=2.5, gid="bk:LPC")
            elif ev[0] == "PD":
                ax.plot(ev[1], ye, marker=(5, 1, 0), color=(0.9, 0.5, 0), ms=9, ls="", mew=2.5, gid="bk:PD")   # five-pointed star (MATLAB "p")
            elif ev[0] == "NS":
                ax.plot(ev[1], ye, marker=(6, 1, 0), color=(0.5, 0, 0.7), ms=8, ls="", mew=2.5, gid="bk:NS")   # six-pointed star (MATLAB "h")
        if len(self.lam):                       # widen the y-axis so the whole cycle envelope is visible
            x0, x1 = sorted(ax.get_xlim())
            m = (np.asarray(self.lam) >= x0) & (np.asarray(self.lam) <= x1)
            v = np.concatenate([self.xmin[m, k], self.xmax[m, k]]) if m.any() else np.array([])
            v = v[np.isfinite(v)]
            if ax.get_yscale() == "log":
                v = v[v > 0]
            if v.size:
                y0, y1 = ax.get_ylim(); a, c = min(y0, v.min()), max(y1, v.max())
                if (a, c) != (y0, y1):
                    pad = 0.0 if ax.get_yscale() == "log" else 0.04 * (c - a)
                    ax.set_ylim(a - (pad if a < y0 else 0), c + (pad if c > y1 else 0))
        _pub_axes(ax)
        return ax


PORTRAIT_EVALS = 100000   # default limit of right-hand-side evaluations for one curve of a phase portrait


def phase_portrait(res, xvar, yvar, lam, cycles=None, n_starts=5, xlim=None, ylim=None, t_end=None, x0=None,
                   nullclines=True, show_nonphysical=False, ax=None, arrows=True, separatrix=True, max_evals=PORTRAIT_EVALS,
                   logx=False, logy=False):
    """Phase portrait at one value of the bifurcation parameter: the plane of two state variables with
    trajectories, steady states, nullclines and the limit cycle (as MATLAB bk_phase_portrait).
      res      result of bifurcation(); its branches give the steady states at lam and their stability
      xvar, yvar  the two state variables on the axes
      lam      value of the bifurcation parameter
      cycles   optional: result(s) of limit_cycles(); the limit cycle at lam is drawn
      n_starts trajectories start on an n_starts x n_starts grid of the plotted window
      xlim, ylim  window (default: around the steady states and the cycle)
      t_end    integration time of every trajectory (default: from the slowest eigenvalue at the
               steady states and the period of the cycle)
      x0       values of the other variables at the starting points, for models with more than two
               variables (default: the first steady state at lam); the portrait is then a projection.
               With conservation laws every start is moved onto the conservation manifold.
      nullclines  drawn for models with exactly two variables (dx/dt = 0 and dy/dt = 0)
      arrows      an arrowhead on every trajectory, at half of its length, shows the direction of time
      separatrix  for models with exactly two variables: the stable manifold of every saddle (the
                  curve that separates the starting states going to different attractors), found by
                  integration backward in time from the saddle along its stable eigenvector
      max_evals   limit of the work for one curve: largest number of evaluations of the right-hand
                  side (does not depend on the machine). A trajectory that reaches it is drawn up to
                  there, and a note is printed; raise max_evals (or give t_end) to follow it longer.
      logx, logy  logarithmic axis for xvar, yvar (positive states spread over several decades): the
                  window, the starting grid, the arrowheads and the nullcline grid are then laid out
                  in the logarithm of the variable
    Drawn: trajectories thin grey with a dot at the start; stable steady states filled circles,
    unstable ones open circles; the limit cycle green (solid stable, dotted unstable). All items have
    labels, so ax.legend() or savefig lists them. Returns the axes."""
    import matplotlib.pyplot as plt
    model, num, sys = res.model, res.num, res.sys
    names = model.var_names
    ix, iy = names.index(model.key(xvar)), names.index(model.key(yvar))
    lam = float(lam)
    if ax is None:
        _, ax = plt.subplots(figsize=(5.6, 4.8))
    n_cut = [0]                                    # curves stopped at the limit max_evals

    def limited(f, jac, t_stop, s0):
        """Integration to t_stop with the limit max_evals: when the limit is reached the integration
        ends at that time (event), so the part computed so far is kept. Returns the solution with
        dense output, or None after a failure."""
        nev, t_cut = [0], [None]

        def rhs(t, x):
            nev[0] += 1
            if nev[0] > max_evals and t_cut[0] is None:
                t_cut[0] = t
            return f(t, x)

        def spent(t, x):
            return 1.0 if t_cut[0] is None else t_cut[0] - t
        spent.terminal = True
        try:
            sol = solve_ivp(rhs, (0, t_stop), s0, method="LSODA", jac=jac, rtol=1e-8, atol=1e-11,
                            dense_output=True, events=[spent])
        except Exception:
            return None
        if t_cut[0] is not None:
            n_cut[0] += 1
        return sol if sol.t[-1] > 0 else None

    def stepped(f, jac, t_stop, s0, leave):
        """Integration to t_stop, step by step, that ends where leave(x) becomes negative (the curve
        leaves a region), where the solver cannot go on, or at the limit max_evals. After every step
        the solution inside the step (the solver's own interpolation) is looked at in 20 points; the
        end point is located by bisection between the last point inside and the first point outside.
        Returns the points of the curve as an array (one column per point), or None."""
        nev = [0]

        def rhs(t, x):
            nev[0] += 1
            return f(t, x)
        pts = [np.asarray(s0, float)]
        try:
            slv = _scipy_LSODA(rhs, 0.0, np.asarray(s0, float), t_stop, jac=jac, rtol=1e-8, atol=1e-11)
            while slv.status == "running":
                if nev[0] > max_evals:
                    n_cut[0] += 1
                    break
                slv.step()
                if slv.status == "failed" or slv.t_old is None or slv.t <= slv.t_old:
                    break
                inner = slv.dense_output()
                tt = np.linspace(slv.t_old, slv.t, 21)
                out = False
                for k in range(1, 21):
                    xk = inner(tt[k])
                    if not np.all(np.isfinite(xk)) or leave(xk) < 0:
                        ta, tb = tt[k - 1], tt[k]          # inside at ta, outside at tb
                        for _ in range(50):
                            tm = 0.5 * (ta + tb)
                            xm = inner(tm)
                            if not np.all(np.isfinite(xm)) or leave(xm) < 0:
                                tb = tm
                            else:
                                ta = tm
                        pts.append(inner(ta))
                        out = True
                        break
                    pts.append(xk)
                if out:
                    break
        except Exception:
            pass
        return np.array(pts).T if len(pts) > 1 else None

    # steady states at lam: every crossing of a branch with the parameter value
    eq = []
    for b in res.branches:
        for i in range(len(b.lam) - 1):
            a, c = b.lam[i], b.lam[i + 1]
            if (a - lam) * (c - lam) <= 0 and a != c:
                t = (lam - a) / (c - a)
                j = i if t < 0.5 else i + 1
                if b.physical[j] or show_nonphysical:
                    eq.append(((1 - t) * b.x[i] + t * b.x[i + 1], bool(b.stable[j])))
    eq = [e for k, e in enumerate(eq) if not any(_same_state(e[0], f[0]) for f in eq[:k])]
    # limit cycles at lam: for the stable and for the unstable part of the branches that cover lam, the
    # stored orbit nearest to lam (so both cycles are drawn where a stable and an unstable cycle coexist,
    # as after a fold of cycles). A stable cycle is then relaxed onto the cycle at lam itself by
    # integration over 20 periods; an unstable one is drawn only when a stored orbit lies within 2 % of
    # the parameter range of lam
    found = {}
    lo, hi = res.lam_range
    for cy in ([] if cycles is None else (list(cycles) if isinstance(cycles, (list, tuple)) else [cycles])):
        if cy is None or not len(cy.lam):
            continue
        cl, cs = np.asarray(cy.lam, float), np.asarray(cy.stable, bool)
        for (lo_, tt, X) in cy.orbits:
            k = int(np.argmin(np.abs(cl - lo_)))
            st = bool(cs[k])
            part = cl[cs == st]                         # the part of the branch with this stability must cover lam
            if not (part.min() - 0.02 * (hi - lo) <= lam <= part.max() + 0.02 * (hi - lo)):
                continue
            if st not in found or abs(lo_ - lam) < abs(found[st][0] - lam):
                found[st] = (lo_, X, st, float(cy.period[k]))
    orbits = []
    if True in found:
        T = found[True][3]
        with warnings.catch_warnings():
            warnings.simplefilter("ignore")
            sol = limited(lambda t, x: num.f(x, lam), lambda t, x: num.J(x, lam), 21.2 * T, found[True][1][0])
        if sol is not None and sol.status == 0:
            orbits.append((lam, sol.sol(np.linspace(20 * T, 21.2 * T, 800)).T, True, T))
    if False in found and abs(found[False][0] - lam) <= 0.02 * (hi - lo):
        orbits.append(found[False])
    orbit = max(orbits, key=lambda q: q[3]) if orbits else None   # the longest period sets the integration time
    # window: around the steady states and the cycle
    pts = [e[0][[ix, iy]] for e in eq] + [q[1][:, [ix, iy]] for q in orbits]
    P = np.vstack(pts) if pts else np.array([[model.initial[ix], model.initial[iy]]])
    lim = []
    logs = (bool(logx), bool(logy))
    for k, given in ((0, xlim), (1, ylim)):
        if given is not None:
            lim.append(tuple(map(float, given))); continue
        a, c = P[:, k].min(), P[:, k].max()
        if logs[k]:                                      # one decade, or 3/4 of the covered decades, on each side
            if a <= 0:
                raise ValueError("phase_portrait: a logarithmic axis needs positive states; give xlim / ylim or use a linear axis")
            half = max(0.75 * np.log10(c / a), 1.0)
            lim.append((a / 10 ** half, c * 10 ** half)); continue
        half = max(0.75 * (c - a), 0.5 * max(abs(a), abs(c)), 1e-3 * float(sys.typ[(ix, iy)[k]]))
        a, c = a - half, c + half
        if P[:, k].min() >= 0:
            a = max(a, 0.0)                              # no negative part when the states are non-negative
        lim.append((a, c))
    # integration time
    if t_end is None:
        rate = []
        for xe, _ in eq:
            ev = np.linalg.eigvals(num.J(xe, lam))
            r = np.abs(ev.real); r = r[r > 1e-12]
            if len(r):
                rate.append(r.min())
        t_end = min(max(10.0 / min(rate) if rate else 50.0, 3 * (orbit[3] if orbit else 0.0)), 1e5)
    base = np.array(x0, float) if x0 is not None else (eq[0][0].copy() if eq else np.array(model.initial, float))
    Nb = sys.N if sys.m else None
    if any(logs[k] and lim[k][0] <= 0 for k in (0, 1)):
        raise ValueError("phase_portrait: the window of a logarithmic axis must be positive")

    def to_axis(v, k):                              # position on axis k: the value, or its logarithm on a log axis
        return np.log10(np.maximum(v, 1e-300)) if logs[k] else np.asarray(v, float)

    def from_axis(v, k):
        return 10.0 ** np.asarray(v, float) if logs[k] else np.asarray(v, float)
    alim = [tuple(float(q) for q in to_axis(np.array(lim[k]), k)) for k in (0, 1)]       # window in axis positions
    gx = from_axis(np.linspace(alim[0][0], alim[0][1], n_starts + 2)[1:-1], 0)
    gy = from_axis(np.linspace(alim[1][0], alim[1][1], n_starts + 2)[1:-1], 1)
    first = True
    for xs in gx:
        for ys in gy:
            s0 = base.copy(); s0[ix], s0[iy] = xs, ys
            if Nb is not None:                          # onto the conservation manifold
                xp = sys.x_particular(lam)
                s0 = xp + Nb @ (Nb.T @ (s0 - xp))
            with warnings.catch_warnings():
                warnings.simplefilter("ignore")
                sol = limited(lambda t, x: num.f(x, lam), lambda t, x: num.J(x, lam), t_end, s0)
            if sol is None:
                continue
            tt = np.linspace(0, sol.t[-1], 3000)
            if any(logs):                               # on a log axis also the fast first part of a trajectory
                tt = np.union1d(tt, sol.t[-1] * np.logspace(-6, 0, 600))
            sol.y = sol.sol(tt)
            ax.plot(sol.y[ix], sol.y[iy], "-", color=(0.55, 0.55, 0.55), lw=1.0, zorder=1,
                    label="trajectory" if first else None)
            ax.plot(sol.y[ix, 0], sol.y[iy, 0], "o", color=(0.55, 0.55, 0.55), ms=3.5, zorder=1,
                    label="start of a trajectory" if first else None)
            first = False
            if arrows:                                  # arrowhead at half of the length drawn in the window
                wx, wy = alim[0][1] - alim[0][0], alim[1][1] - alim[1][0]
                u, v = to_axis(sol.y[ix], 0) / wx, to_axis(sol.y[iy], 1) / wy   # in units of the window
                arc = np.concatenate([[0.0], np.cumsum(np.hypot(np.diff(u), np.diff(v)))])
                if arc[-1] > 0.05:
                    k = int(np.searchsorted(arc, 0.5 * arc[-1]))
                    k = min(max(k, 1), len(arc) - 2)
                    du, dv = u[k + 1] - u[k - 1], v[k + 1] - v[k - 1]
                    nrm = np.hypot(du, dv)
                    if nrm > 0:
                        du, dv = du / nrm, dv / nrm
                        tip = np.array([u[k], v[k]]) + 0.015 * np.array([du, dv])
                        back = np.array([u[k], v[k]]) - 0.015 * np.array([du, dv])
                        side = 0.011 * np.array([-dv, du])
                        tri = np.array([tip, back + side, back - side])
                        ax.fill(from_axis(tri[:, 0] * wx, 0), from_axis(tri[:, 1] * wy, 1), color=(0.4, 0.4, 0.4), lw=0, zorder=1)
    if separatrix and model.n == 2:
        # stable manifold of every saddle: backward in time from the saddle along the stable eigenvector.
        # The integration ends where the curve leaves 1.5 times the window.
        cx, cy_ = 0.5 * (alim[0][0] + alim[0][1]), 0.5 * (alim[1][0] + alim[1][1])
        hx, hy = 0.75 * (alim[0][1] - alim[0][0]), 0.75 * (alim[1][1] - alim[1][0])

        def back(t, x):
            return -num.f(x, lam)

        def leaves(x):
            if (logs[0] and x[ix] <= 0) or (logs[1] and x[iy] <= 0):
                return -1.0
            return min(hx - abs(float(to_axis(x[ix], 0)) - cx), hy - abs(float(to_axis(x[iy], 1)) - cy_))
        first_s = True
        hs0 = np.array([hx, hy])[np.argsort([ix, iy])]
        for xe, _ in eq:
            hs = hs0.copy()                             # scale of the two variables: the window, on a log axis the state itself
            for k, i in ((0, ix), (1, iy)):
                if logs[k]:
                    hs[i] = abs(xe[i])
            # the steady state read from the branch lies between two computed points (straight line); the
            # start of the separatrix needs the steady state itself, so it is corrected here by Newton's
            # method at lam (kept only when it stays the same point of the picture)
            xr = np.array(xe, float)
            try:
                for _it in range(20):
                    dx = np.linalg.solve(num.J(xr, lam), -np.asarray(num.f(xr, lam), float))
                    xr = xr + dx
                    if np.max(np.abs(dx) / hs) <= 1e-13:
                        break
                if np.all(np.isfinite(xr)) and np.max(np.abs(xr - xe) / hs) <= 0.02:
                    xe = xr
            except np.linalg.LinAlgError:
                pass
            ev, V = np.linalg.eig(num.J(xe, lam))
            if np.max(np.abs(ev.imag)) > 0 or not (ev.real.min() < 0 < ev.real.max()):
                continue                                # not a saddle
            ks = int(np.argmin(ev.real))
            vs = np.real(V[:, ks]); vs = vs / np.linalg.norm(vs / hs)
            for sgn in (1.0, -1.0):
                s0 = xe + sgn * 1e-4 * vs
                t_sep = max(t_end, 40.0 / abs(ev.real[ks]))
                with warnings.catch_warnings():
                    warnings.simplefilter("ignore")
                    with _quiet_solver():
                        curve = stepped(back, lambda t, x: -num.J(x, lam), t_sep, s0, leaves)
                if curve is None:
                    continue
                ax.plot(curve[ix], curve[iy], "-", color="k", lw=1.6, zorder=2,
                        label="separatrix of the saddle" if first_s else None)
                first_s = False
    if nullclines and model.n == 2:
        X1, X2 = np.meshgrid(from_axis(np.linspace(alim[0][0], alim[0][1], 201), 0),
                             from_axis(np.linspace(alim[1][0], alim[1][1], 201), 1))
        F = np.zeros((2,) + X1.shape)
        for i in range(X1.shape[0]):
            for j in range(X1.shape[1]):
                v = np.zeros(2); v[ix], v[iy] = X1[i, j], X2[i, j]
                F[:, i, j] = num.f(v, lam)
        for k, col in ((ix, (0.93, 0.69, 0.13)), (iy, (0.49, 0.18, 0.56))):
            with warnings.catch_warnings():
                warnings.simplefilter("ignore")
                ax.contour(X1, X2, F[k], levels=[0.0], colors=[col], linewidths=1.8, linestyles="--", zorder=2)
            ax.plot([], [], "--", color=col, lw=1.8, label=f"nullcline d{names[k]}/dt = 0")
    for q in orbits:
        Xo = q[1]
        ax.plot(Xo[:, ix], Xo[:, iy], "-" if q[2] else ":", color=(0.13, 0.55, 0.13), lw=3, zorder=3,
                label=("stable" if q[2] else "unstable") + " limit cycle")
    for flag, lab, kw in ((True, "stable steady state", dict(mfc=_C_STABLE, mec=_C_STABLE)),
                          (False, "unstable steady state", dict(mfc="white", mec=_C_UNSTABLE))):
        sel = [e[0] for e in eq if e[1] == flag]
        if sel:
            S = np.array(sel)
            ax.plot(S[:, ix], S[:, iy], "o", ms=9, mew=2, ls="", zorder=4, label=lab, **kw)
    if logs[0]:
        ax.set_xscale("log")
    if logs[1]:
        ax.set_yscale("log")
    ax.set_xlim(*lim[0]); ax.set_ylim(*lim[1])
    ax.set_xlabel(names[ix]); ax.set_ylabel(names[iy])
    _pub_axes(ax)
    if n_cut[0]:
        print(f"phase_portrait ({res.lam_name} = {lam:g}): {n_cut[0]} curve(s) stopped at the limit of max_evals = "
              f"{max_evals:g} evaluations of the right-hand side and are drawn up to there. To follow them longer "
              f"raise the option max_evals; to make them shorter give t_end.")
    return ax


def plot_cycle_scaling(cy, axes=None, name="lam", npts=40, end=None):
    """Period scaling at the end of a branch of limit cycles: the evidence for SNIPER versus homoclinic
    (saddle-loop, SLC), as MATLAB bk_plot_cycle_scaling.
      SNIPER      T ~ a (lam_end - lam)^(-1/2)       -> straight line of slope -1/2 on log-log axes
      homoclinic  T ~ -(1/lambda_u) ln(lam_end - lam) -> straight line on a log-x axis
    Both laws are fitted on the last npts cycles, each with its own lam_end (cy.end_info), and drawn
    over the data with R^2 (on the plotted points), the fitted log-log slope and lambda_u.
    axes = (log-log axis, log-x axis); a new figure if None. Returns the two axes. No text is written
    into the figure; the classification is cy.end_type.
    end: 1 the forward end (cy.end_type, cy.end_info), 2 the backward end of a branch started from a
    simulated cycle (cy.end_type2, cy.end_info2); None: the forward end, or the backward one if only it
    has an infinite-period end (as 'end' of MATLAB bk_plot_cycle_scaling)."""
    import matplotlib.pyplot as plt
    if axes is None:
        fig = plt.figure(figsize=(11.5, 4.8))
        axes = (fig.add_axes([0.07, 0.13, 0.39, 0.68]), fig.add_axes([0.57, 0.13, 0.39, 0.68]))
    ax_s, ax_h = axes
    if end is None:
        end = 2 if (not cy.end_type and getattr(cy, "end_type2", "")) else 1
    info = (cy.end_info if end == 1 else getattr(cy, "end_info2", None)) or {}
    m = len(cy.lam)
    Ls, Lh = info.get("lam_end_sniper", np.nan), info.get("lam_end_homoclinic", np.nan)
    if m < 6 or not np.isfinite(Ls):
        print("plot_cycle_scaling: no infinite-period end on this branch")
        return axes
    k = min(npts, m)
    idx = slice(m - k, m) if end == 1 else slice(0, k)     # the side of the branch that runs into the end value
    L = np.asarray(cy.lam, float)[idx]
    T = np.asarray(cy.period, float)[idx]
    Ds, Dh = np.abs(Ls - L), np.abs(Lh - L)
    ok_s, ok_h = Ds > 0, Dh > 0
    As = np.c_[Ds[ok_s] ** -0.5, np.ones(ok_s.sum())]
    Ah = np.c_[-np.log(Dh[ok_h]), np.ones(ok_h.sum())]
    cs = np.linalg.lstsq(As, T[ok_s], rcond=None)[0]
    ch = np.linalg.lstsq(Ah, T[ok_h], rcond=None)[0]
    slope = np.polyfit(np.log(Ds[ok_s]), np.log(T[ok_s]), 1)[0]
    r2 = lambda y, fit: 1 - np.sum((y - fit) ** 2) / max(np.sum((y - y.mean()) ** 2), 1e-300)
    r2s, r2h = r2(T[ok_s], As @ cs), r2(T[ok_h], Ah @ ch)
    sub = "$_{end}$"
    # left: log-log (the SNIPER law is a line of slope -1/2)
    ax_s.cla()
    ax_s.loglog(Ds[ok_s], T[ok_s], "o", color=_C_STABLE, ms=8, mfc="none", label="continuation")
    d = np.logspace(np.log10(Ds[ok_s].min()), np.log10(Ds[ok_s].max()), 100)
    ax_s.loglog(d, cs[0] * d ** -0.5 + cs[1], "-", color=(0.85, 0.33, 0.1), lw=3, label="fit a D$^{-1/2}$ + c")
    ax_s.set_xlabel(f"|{name}{sub} - {name}|\n({name}{sub} = {Ls:.6g})")   # two short lines: clear of the axis exponent
    ax_s.set_ylabel("period T")
    ax_s.set_title(f"SNIPER law T ~ a|{name}{sub}-{name}|$^{{-1/2}}$\nR$^2$ = {r2s:.5f}, slope {slope:.3f}")
    ax_s.legend(loc="upper right")
    # right: log-x (the homoclinic law is a straight line)
    ax_h.cla()
    ax_h.semilogx(Dh[ok_h], T[ok_h], "o", color=_C_STABLE, ms=8, mfc="none", label="continuation")
    d = np.logspace(np.log10(Dh[ok_h].min()), np.log10(Dh[ok_h].max()), 100)
    ax_h.semilogx(d, -ch[0] * np.log(d) + ch[1], "-", color=(0.47, 0.67, 0.19), lw=3, label="fit -b ln D + c")
    ax_h.set_xlabel(f"|{name}{sub} - {name}|\n({name}{sub} = {Lh:.6g})")   # two short lines: clear of the axis exponent
    ax_h.set_ylabel("period T")
    lu = 1.0 / ch[0] if ch[0] != 0 else np.nan
    ax_h.set_title(f"homoclinic law T ~ -(1/$\\lambda_u$) ln|{name}{sub}-{name}|\nR$^2$ = {r2h:.5f}, $\\lambda_u$ = {lu:.3g}")
    ax_h.legend(loc="upper right")
    print(f"period scaling: SNIPER law R2 = {r2s:.5f}, slope {slope:.3f}, end value {Ls:.6g}; "
          f"homoclinic law R2 = {r2h:.5f}, lambda_u = {lu:.3g}, end value {Lh:.6g}")
    from matplotlib.ticker import NullFormatter, FormatStrFormatter

    def few_log_ticks(axis, v):                    # less than a decade: 4 plain labels, none overlapping
        v = np.asarray(v, float); v = v[np.isfinite(v) & (v > 0)]
        if v.size and v.max() / v.min() < 10:
            t = np.unique([float("%.2g" % u) for u in np.geomspace(v.min(), v.max(), 4)])
            axis.set_ticks(t); axis.set_major_formatter(FormatStrFormatter("%.3g"))
            axis.set_minor_formatter(NullFormatter())
        else:
            axis.set_minor_formatter(NullFormatter())   # labels on the decades only
    few_log_ticks(ax_s.xaxis, Ds[ok_s]); few_log_ticks(ax_s.yaxis, T[ok_s]); few_log_ticks(ax_h.xaxis, Dh[ok_h])
    for a in axes:
        _pub_axes(a)
    return axes


@_one_blas_thread
def limit_cycles(*args, message=True, **kw):
    """Continue the branch of periodic orbits born at a Hopf point; see _limit_cycles. BLAS is kept
    single-threaded meanwhile: the many small dense solves inside the stiff integrator otherwise
    slow down by an order of magnitude when threads compete.
    message: print a note when an integration was stopped at the limit max_evals (the number of such
    integrations is also returned as limit_hits)."""
    cy = _limit_cycles(*args, **kw)
    cut = cy.__dict__.pop("_cut", None)
    if cut is not None and cut[0]:
        cy.limit_hits, cy.limit_lam = int(cut[0]), float(cut[1])
        if message:
            print(f"limit_cycles: {cut[0]} integration(s) stopped at the limit of max_evals = {cut[2]:g} "
                  f"evaluations of the right-hand side (first at {args[0].lam_name} = {cut[1]:.6g}). "
                  f"The continuation went on with smaller steps where it could. If the branch ends too "
                  f"early, raise the option max_evals.")
    return cy


def _find_orbit(num, x, lam, rtol=1e-8, atol=1e-11, max_evals=1e6):
    """A point on a stable cycle and its period, by simulation from x at parameter lam (as
    bkx_find_orbit.m): the variable with the largest swing is followed, and the period is the mean
    time between its upward crossings of the mid level (after a transient). max_evals: largest
    number of right-hand-side evaluations of the search (does not depend on the machine).
    Returns (x0, T); raises RuntimeError when no sustained oscillation is found."""
    nev = [0]

    def f(t, y):
        nev[0] += 1
        if nev[0] > max_evals or (nev[0] % 200 == 0 and _deadline_passed()):
            raise _Budget()
        return num.f(y, lam)

    jac = lambda t, y: num.J(y, lam)
    x = np.array(x, float).ravel()
    tw = 100.0
    for attempt in range(8):
        with warnings.catch_warnings():
            warnings.simplefilter("ignore")
            try:
                s1 = solve_ivp(f, (0, tw), x, method="LSODA", jac=jac, rtol=rtol, atol=atol, t_eval=[tw])   # transient
                if not s1.success or s1.y.shape[1] != 1:
                    break
                x = s1.y[:, -1]
                t = np.linspace(0, tw, 20000)
                s2 = solve_ivp(f, (0, tw), x, method="LSODA", jac=jac, rtol=rtol, atol=atol, t_eval=t)
                if not s2.success or s2.y.shape[1] != len(t):
                    break
            except _Budget:
                if nev[0] > max_evals:
                    raise RuntimeError("evaluation limit of the search by simulation reached")
                raise
        Y = s2.y.T
        rng_ = Y.max(axis=0) - Y.min(axis=0)
        j = int(np.argmax(rng_))
        mid = 0.5 * (Y[:, j].max() + Y[:, j].min())
        up = np.where((Y[:-1, j] < mid) & (Y[1:, j] >= mid))[0]
        if len(up) >= 4 and rng_[j] > 1e-6 * max(1.0, np.max(np.abs(Y[:, j]))):
            tc = t[up] + (mid - Y[up, j]) / (Y[up + 1, j] - Y[up, j]) * (t[up + 1] - t[up])
            T = float(np.mean(np.diff(tc[-3:])))
            k = up[-1]
            a = (mid - Y[k, j]) / (Y[k + 1, j] - Y[k, j])
            return Y[k] + a * (Y[k + 1] - Y[k]), T
        x = Y[-1]
        tw *= 10
    raise RuntimeError(f"no sustained oscillation found by simulation at {lam:g}")


def _limit_cycles(res, hopf, max_steps=400, ds=None, ds_max=None, amp0=1e-2, lam_range=None, t_max_factor=50.0,
                 rtol=1e-8, atol=1e-11, verbose=False, flow_wall=float("inf"), wall=float("inf"), max_evals=500000,
                 orbit_evals=1e6):
    """Continue a branch of periodic orbits (single shooting with the monodromy matrix from the
    variational equations, phase condition, pseudo-arclength in (y0, T, parameter), restricted to
    the conservation manifold). The same algorithm, tolerances and printed values as MATLAB
    bk_limit_cycles; the integrator is LSODA.
    hopf: a Hopf event (res.events[k], kind 'HB'), or a start near a cycle found by simulation, a
    dict(lam=value, x=state) such as res.oscillations[k]: the orbit is then located by simulation
    and continued in both directions (cycles born at a fold of cycles, at a SNIPER or at a
    homoclinic orbit, not at a Hopf point).
    Returns Cycles with min/max of every variable, period, stability (Floquet multipliers), physical
    (True where every state of the orbit satisfies the constraints of the model), folds
    of cycles (LPC), period doublings (PD) and Neimark-Sacker points (NS), end (reason), end_type
    and, for a start from a simulation, end2 / end_type2 / end_info2 for the backward end. A branch
    started from a simulated cycle that returns to its starting orbit after two folds of cycles is
    an isola of limit cycles: it is traced once, end = 'closed isola of cycles ...'.
    Limits: max_steps (continuation steps), max_evals (right-hand-side evaluations of one
    integration, default 500000) and orbit_evals (search for a cycle by simulation) do not depend
    on the machine; wall and flow_wall (seconds) do, and are inf by default. An integration that
    reaches max_evals is stopped and the continuation tries a smaller step; limit_cycles() then
    prints a note and returns the number of such integrations as limit_hits."""
    from scipy.linalg import block_diag
    from types import SimpleNamespace
    t_all = _time.time()                           # 'wall' bounds the whole call (as MATLAB)
    cut = [0, None, max_evals]                     # integrations stopped at max_evals: number, first parameter value, limit
    sys, num = res.sys, res.num
    n = sys.n
    N = sys.N if sys.m else np.eye(n)
    nr = N.shape[1]
    lo, hi = lam_range or res.lam_range
    lam_scale = max(abs(hi - lo), 1e-12)
    if isinstance(hopf, dict):
        hopf = SimpleNamespace(**hopf)
    from_hopf = getattr(hopf, "kind", None) == "HB"
    xH, lamH = np.array(hopf.x, float).ravel(), float(hopf.lam)
    if from_hopf:
        l1, w, q, p = lyapunov_coefficient(sys, xH, lamH)
        T0 = 2 * np.pi / w
    else:
        xH, T0 = _find_orbit(num, xH, lamH, rtol, atol, orbit_evals)   # a point on a simulated cycle, period
    xpH = sys.x_particular(lamH)
    yH = N.T @ (xH - xpH)
    yscale = float(np.max(np.maximum(np.abs(xH), sys.typ)))
    res_tol = max(1e-9, 30 * rtol)          # the shooting residual cannot beat the integration error
    Wb = [np.concatenate([np.full(nr, 1 / yscale), [1 / T0, 1 / lam_scale]])]   # scaling of the unknowns (Wb[0] changes)
    ds0 = ds or 0.02
    ds_max = ds_max or 0.1

    def dxp(lam):
        h = 1e-6 * max(abs(lam), 1e-3)
        return (sys.x_particular(lam + h) - sys.x_particular(lam - h)) / (2 * h)

    def flow(y0, T, lam):
        x0 = sys.x_particular(lam) + N @ y0
        t_start = _time.time()
        bound = 1e3 * (np.max(np.abs(x0)) + yscale)
        nev = [0]
        stall = [0.0, 0]                           # last time seen, evaluations in a row at this time

        def rhs(t, z):
            x = z[:n]
            nev[0] += 1
            # a step smaller than the resolution of the time (16 eps |t|) no longer advances the
            # integration: the solution has a singularity there. The MATLAB stiff solver stops with
            # an error at the same step size; LSODA would go on without end, so it is stopped here.
            if abs(t - stall[0]) <= 16 * np.finfo(float).eps * abs(t):
                stall[1] += 1
                if stall[1] > 1000:
                    raise _Budget()
            else:
                stall[0], stall[1] = t, 0
            if nev[0] > max_evals:
                if not cut[0]:
                    cut[1] = lam
                cut[0] += 1
                raise _Budget()
            if (_time.time() - t_start > flow_wall or _time.time() - t_all > wall
                    or _deadline_passed() or not np.all(np.abs(x) < bound)):
                raise _Budget()
            J = num.J(x, lam)
            Phi = z[n:n + n * n].reshape(n, n)
            S = z[n + n * n:]
            return np.concatenate([num.f(x, lam), (J @ Phi).ravel(), J @ S + num.fl(x, lam)])

        def jac(t, z):
            J = num.J(z[:n], lam)
            return block_diag(J, np.kron(J, np.eye(n)), J)
        z0 = np.concatenate([x0, np.eye(n).ravel(), np.zeros(n)])
        with warnings.catch_warnings():
            warnings.simplefilter("ignore")
            try:
                sol = solve_ivp(rhs, (0, T), z0, method="LSODA", jac=jac, rtol=rtol, atol=atol,
                                t_eval=[T])   # only the end point is stored (memory)
            except (_Budget, FloatingPointError, OverflowError, ValueError):
                return None
        if not sol.success or sol.y.shape[1] < 1:
            return None
        zT = sol.y[:, -1]
        if not np.all(np.isfinite(zT)):
            return None
        return x0, zT[:n], zT[n:n + n * n].reshape(n, n), zT[n + n * n:]

    def residual_jac(U, yref, fref, extra):
        y0, T, lam = U[:nr], U[nr], U[nr + 1]
        fl_ = flow(y0, T, lam)
        if fl_ is None:
            return None
        x0, xT, Phi, S = fl_
        R = N.T @ (xT - x0)
        dR_dy = N.T @ Phi @ N - np.eye(nr)
        dR_dT = N.T @ num.f(xT, lam)
        dxl = dxp(lam)
        dR_dl = N.T @ (S + Phi @ dxl - dxl)
        g = np.concatenate([R, [(y0 - yref) @ fref]])
        Jm = np.vstack([np.hstack([dR_dy, dR_dT[:, None], dR_dl[:, None]]),
                        np.concatenate([fref, [0.0, 0.0]])[None, :]])
        e_val, e_row = extra(U)
        return np.append(g, e_val), np.vstack([Jm, e_row]), Phi

    def newton(U, yref, fref, extra, maxit=15):
        for it in range(maxit):
            out = residual_jac(U, yref, fref, extra)
            if out is None:
                return U, False, None
            g, Jm, Phi = out
            gs = np.concatenate([g[:nr] / yscale, g[nr:]])
            if np.max(np.abs(gs)) < res_tol and it > 0:
                return U, True, Phi
            try:
                dU = np.linalg.solve(Jm, -g)
            except np.linalg.LinAlgError:
                return U, False, None
            if not np.all(np.isfinite(dU)) or np.max(np.abs(dU * Wb[0])) > 0.5:
                return U, False, None             # wild Newton step: let the caller shrink ds
            U = U + dU
            if np.max(np.abs(dU * Wb[0])) < 1e-9:
                out = residual_jac(U, yref, fref, extra)
                return U, out is not None, (out[2] if out else None)
        return U, False, None

    def null_tangent(V, sec):
        y0_, lam_ = V[:nr], V[nr + 1]
        x0_ = sys.x_particular(lam_) + N @ y0_
        fr = N.T @ num.f(x0_, lam_)
        fr = fr / (np.linalg.norm(fr) + 1e-300)
        out = residual_jac(V, y0_, fr, lambda V_: (0.0, np.zeros((1, nr + 2))))
        if out is None:
            return sec
        Jm = out[1][:-1] / Wb[0][None, :]          # derivative w.r.t. scaled unknowns
        _, _, vt = np.linalg.svd(Jm)
        t_ = vt[-1]
        return t_ if t_ @ sec >= 0 else -t_

    def genuine(Phi_):
        mu_ = np.linalg.eigvals(N.T @ Phi_ @ N)
        return np.min(np.abs(mu_ - 1)) < 1e-3

    def _npos_mu(mu_):
        return int(np.sum((np.abs(np.imag(mu_)) < 1e-8) & (np.real(mu_) > 1)))

    def npos(Phi_):
        mu_ = np.linalg.eigvals(N.T @ Phi_ @ N)
        return _npos_mu(np.delete(mu_, np.argmin(np.abs(mu_ - 1))))

    def _nfold_mu(mu_):
        # real multipliers beyond +1 (trivial multiplier removed), with the tolerance of the stability flag
        return int(np.sum((np.abs(np.imag(mu_)) < 1e-8) & (np.real(mu_) > 1 + 1e-6)))

    def nfold(Phi_):
        mu_ = np.linalg.eigvals(N.T @ Phi_ @ N)
        return _nfold_mu(np.delete(mu_, np.argmin(np.abs(mu_ - 1))))

    def new_store(events=None):
        return dict(lam=[], per=[], mins=[], maxs=[], stab=[], mults=[], phys=[], events=list(events or []),
                    orbits=[], final=None)
    st = [new_store()]                             # the branch being recorded (st[0] is replaced for the second half)

    def record(U, Phi, check=False):
        """Store one cycle of the branch. check=True (steps of the continuation): the orbit is stored only
        if the plain integration over one period returns to its start (within a tenth of the size of the
        orbit); otherwise st[0]["open"] is set and nothing is stored. Next to a saddle a cycle is so
        sensitive that this integration leaves it, and its minimum and maximum would be those of another
        trajectory."""
        c = st[0]
        y0, T, lam = U[:nr], U[nr], U[nr + 1]
        x0 = sys.x_particular(lam) + N @ y0
        tt = np.linspace(0, T, 600)
        X = None
        with warnings.catch_warnings():         # the orbit itself only (no variational equations)
            warnings.simplefilter("ignore")
            try:
                sol = solve_ivp(lambda t, x: num.f(x, lam), (0, T), x0, method="LSODA", t_eval=tt,
                                jac=lambda t, x: num.J(x, lam), rtol=rtol, atol=atol)
                if sol.success and sol.y.shape[1] == len(tt):
                    X = sol.y.T
            except (FloatingPointError, OverflowError, ValueError):
                X = None
        if X is None:
            X = np.vstack([x0, x0])
        mu = np.linalg.eigvals(N.T @ Phi @ N)
        mu = np.delete(mu, np.argmin(np.abs(mu - 1)))         # trivial multiplier
        if check and np.linalg.norm(X[-1] - X[0]) > 0.1 * max(np.linalg.norm(X.max(0) - X.min(0)), 1e-300):
            c["open"] = True
            return mu
        c["lam"].append(lam); c["per"].append(T); c["mins"].append(X.min(0)); c["maxs"].append(X.max(0))
        c["stab"].append(bool(np.all(np.abs(mu) < 1 - 1e-6))); c["mults"].append(mu)
        # the cycle is physical when every state of the orbit satisfies the constraints of the model
        c["phys"].append(all(sys.physical(xj, lam, SIM_TOL) for xj in X))
        if len(c["lam"]) % 5 == 1:
            c["orbits"].append((lam, tt, X))
        c["final"] = (lam, tt, X)
        return mu

    def out_of_time():
        return _time.time() - t_all > wall or _deadline_passed()

    hb_lams = [e.lam for e in res.events if e.kind == "HB"]
    eps = amp0 * yscale

    def run_dir(U, tdir, mu):
        """Pseudo-arclength continuation from U along tdir until an end is met; returns the reason."""
        c = st[0]
        ds = ds0
        endr = "max steps"
        prev_mult = None
        lamS, TS, nev0 = U[nr + 1], U[nr], len(c["events"])      # closure test
        amp_peak, amp_hist, lpc_T = 0.0, [], []
        for step in range(1, max_steps + 1):
            if out_of_time():
                endr = "wall-clock budget reached"; break
            # measure period changes relative to the current period (long periods take few steps)
            Wold = Wb[0]
            W = Wold.copy(); W[nr] = 1 / max(T0, U[nr])
            Wb[0] = W
            tdir = (tdir / Wold) * W
            tdir = tdir / np.linalg.norm(tdir)
            yc, lamc = U[:nr], U[nr + 1]
            xc = sys.x_particular(lamc) + N @ yc
            fref = N.T @ num.f(xc, lamc)
            fref = fref / (np.linalg.norm(fref) + 1e-300)
            yref = yc.copy()
            Ucur = U.copy()
            accepted = False
            npos_cur = _npos_mu(mu)
            while ds >= 1e-6 and not out_of_time():
                Up = Ucur + ds * tdir / W
                arcl = lambda V, Up=Up, tdir=tdir: (((V - Up) * W) @ tdir, (tdir * W)[None, :])
                Un, ok, Phin = newton(Up, yref, fref, arcl)
                if verbose == 2:
                    print('   try ds', ds, ok, Un[nr])
                if ok and Un[nr] > 0 and np.linalg.norm((Un - Up) * W) < 0.6 * ds and genuine(Phin):
                    # guard against jumping to a nearby branch: a real multiplier may cross +1 only at a
                    # fold of cycles (dlam/ds changes sign); otherwise retry with a smaller step
                    if npos(Phin) != npos_cur and ds > 1e-4:
                        sc = (Un - Ucur) * W
                        tt_ = null_tangent(Un, sc / np.linalg.norm(sc))
                        if tt_ @ tdir < 0:
                            tt_ = -tt_
                        if np.sign(tt_[-1]) == np.sign(tdir[-1]):
                            ds *= 0.5
                            continue
                    accepted = True
                    break
                ds *= 0.5
            if not accepted:
                endr = "wall-clock budget reached" if out_of_time() else "continuation stalled"
                break
            sec = (Un - Ucur) * W
            sec = sec / np.linalg.norm(sec)
            tnew = null_tangent(Un, sec)
            if tnew @ tdir < 0:
                tnew = -tnew
            # examined from the first step on: a fold of cycles can lie directly after the Hopf point
            if np.sign(tnew[-1]) != np.sign(tdir[-1]):
                # fold of cycles: dlam/ds changes sign between Ucur and Un; parabola with that slope change
                S_ = np.linalg.norm((Un - Ucur) * W)
                t0_, t1_ = tdir[-1], tnew[-1]
                sstar = S_ * t0_ / (t0_ - t1_)
                lam_turn = float(Ucur[nr + 1] + (t0_ * sstar / 2) / W[-1])
                # a fold of cycles is a point where a real multiplier passes through +1:
                # a turn of the parameter without it is no fold - the branch has passed through a Hopf point
                # or has turned round, and would only retrace itself
                if nfold(Phin) == _nfold_mu(mu):
                    if (c["maxs"] and float(np.max(c["maxs"][-1] - c["mins"][-1])) < 0.5 * amp_peak and hb_lams
                            and min(abs(h - lam_turn) for h in hb_lams) < 0.02 * lam_scale):
                        endr = "amplitude returned to zero (another Hopf point)"
                    else:
                        endr = "continuation stalled (the parameter turned back without a fold of cycles)"
                    break
                c["events"].append(("LPC", lam_turn, None))
            mu_new = record(Un, Phin, check=True)
            if c.get("open"):
                # the orbit of this step cannot be integrated reliably: the branch ends at the last good cycle
                if c["events"] and c["events"][-1][0] == "LPC" and c["events"][-1][2] is None:
                    c["events"].pop()
                endr = "continuation stalled (the cycle is too sensitive to integrate: one period does not return to its start)"
                break
            tdir, U = tnew, Un
            if c["events"] and c["events"][-1][0] == "LPC" and c["events"][-1][2] is None:
                c["events"][-1] = ("LPC", c["events"][-1][1], 0.5 * (c["mins"][-1] + c["maxs"][-1]))
                lpc_T.append(U[nr])
                # the same fold of cycles (parameter and period) passed again in this direction: the
                # branch retraces itself; stop instead of going round until the step budget is spent
                prev = [ev[1] for ev in c["events"][nev0:-1] if ev[0] == "LPC"]
                if len(lpc_T) >= 2 and any(abs(l_ - c["events"][-1][1]) < 1e-4 * lam_scale
                                           and abs(T_ - lpc_T[-1]) < 1e-2 * lpc_T[-1]
                                           for l_, T_ in zip(prev, lpc_T[:-1])):
                    endr = "branch retraces itself (fold of cycles passed twice)"; break
            if prev_mult is not None:
                # period doubling (PD) and torus (NS): the number of nontrivial multipliers outside the unit
                # circle changes over the step. The multiplier that crossed is the one just outside the circle
                # on the side with more of them: real and negative (through -1) is a period doubling, a
                # complex pair is a torus; real and positive (through +1) is a fold of cycles, counted at
                # the turn of the parameter above. A planar system has one real nontrivial multiplier, so
                # it has no torus.
                out_old, out_new = mu[np.abs(mu) > 1 + 1e-6], mu_new[np.abs(mu_new) > 1 + 1e-6]
                if len(out_old) != len(out_new):
                    l0, l1_ = Ucur[nr + 1], U[nr + 1]
                    xm = 0.5 * (c["mins"][-1] + c["maxs"][-1])
                    grew = len(out_new) > len(out_old)
                    m_out = (out_new if grew else out_old)
                    m_x = m_out[int(np.argmin(np.abs(m_out)))]          # the multiplier just outside the circle
                    m_in = mu if grew else mu_new                       # multipliers on the side where it is inside
                    l_in, l_out = (l0, l1_) if grew else (l1_, l0)
                    if abs(m_x.imag) > 1e-6:
                        # complex pair through the unit circle: torus; value interpolated in |mu|
                        cin = np.abs(m_in[(np.abs(m_in.imag) > 1e-6) & (np.abs(m_in) <= 1 + 1e-6)])
                        lamE = l1_
                        if len(cin) and abs(m_x) != float(np.max(cin)):
                            a_in = float(np.max(cin))
                            lamE = l_in + (l_out - l_in) * (1 - a_in) / (abs(m_x) - a_in)
                        c["events"].append(("NS", float(lamE), xm))
                    elif m_x.real < 0:
                        # real multiplier through -1: period doubling; value interpolated in the multiplier
                        rin = np.real(m_in[(np.abs(m_in.imag) < 1e-6) & (np.real(m_in) >= -1 - 1e-6)])
                        lamE = l1_
                        if len(rin) and float(m_x.real) != float(np.min(rin)):
                            r_in = float(np.min(rin))
                            lamE = l_in + (l_out - l_in) * (-1 - r_in) / (float(m_x.real) - r_in)
                        c["events"].append(("PD", float(lamE), xm))
            prev_mult, mu = mu_new, mu_new
            ds = min(ds_max, ds * 1.3)
            lamU, TU = U[nr + 1], U[nr]
            if verbose and step % 20 == 0:
                print(f"  cycle step {step}: {res.lam_name} = {lamU:.6g}, T = {TU:.6g}, stable = {int(c['stab'][-1])}")
            # closed isola of cycles: back at the starting parameter, on the starting orbit (same period),
            # after passing two folds of cycles in this direction
            nlpc = sum(1 for ev in c["events"][nev0:] if ev[0] == "LPC")
            if not from_hopf and nlpc >= 2 and (Ucur[nr + 1] - lamS) * (lamU - lamS) <= 0:
                Tc = Ucur[nr] + (TU - Ucur[nr]) * (lamS - Ucur[nr + 1]) / (lamU - Ucur[nr + 1] + 2.2250738585072014e-308)
                if abs(Tc - TS) < 1e-2 * TS:
                    endr = "closed isola of cycles (returned to the starting orbit)"; break
            if not (lo - 0.05 * lam_scale <= lamU <= hi + 0.05 * lam_scale):
                endr = "left parameter range"; break
            if TU > t_max_factor * T0:
                endr = f"period > {t_max_factor:g} x initial period (approaching a homoclinic/heteroclinic orbit)"; break
            amp_now = float(np.max(c["maxs"][-1] - c["mins"][-1])); amp_peak = max(amp_peak, amp_now)
            amp_hist.append(amp_now)
            # passed through another Hopf point between steps: deep local minimum of the amplitude next to a
            # Hopf point of the diagram (otherwise the branch continues through it and retraces itself)
            if (len(amp_hist) >= 3 and amp_hist[-2] < amp_hist[-3] and amp_hist[-2] < amp_hist[-1]
                    and amp_hist[-2] < 0.1 * amp_peak and hb_lams
                    and min(abs(h - c["lam"][-2]) for h in hb_lams) < 0.02 * lam_scale and step > 5):
                endr = "amplitude returned to zero (another Hopf point)"; break
            if step > 5 and (amp_now < 0.2 * eps or (amp_now < 0.02 * amp_peak and amp_now < 5 * eps)):
                endr = "amplitude returned to zero (another Hopf point)"; break
        return endr

    def make(c, end):
        m = len(c["lam"])
        cy = Cycles(np.array(c["lam"], float), np.array(c["per"], float),
                    np.array(c["mins"], float).reshape(m, n), np.array(c["maxs"], float).reshape(m, n),
                    np.array(c["stab"], bool), list(c["mults"]), list(c["events"]), list(c["orbits"]),
                    end, hopf, final_orbit=c["final"], physical=np.array(c["phys"], bool))
        cy._cut = cut                              # read and removed by limit_cycles()
        return cy

    def fill_events(c, row):
        for i, ev in enumerate(c["events"]):
            if ev[2] is None:
                c["events"][i] = (ev[0], ev[1], 0.5 * (c["mins"][row] + c["maxs"][row]))

    if from_hopf:
        # first orbit: amplitude constraint along Re(q), phase: no component along Im(q)
        qr_, qi_ = q.real / np.linalg.norm(q.real), q.imag / (np.linalg.norm(q.imag) + 1e-300)
        UH = np.concatenate([yH, [T0, lamH]])
        ampl = lambda V: ((V[:nr] - yH) @ qr_ - eps, np.concatenate([qr_, [0.0, 0.0]])[None, :])
        # the amplitude of the cycle goes to zero at the Hopf point, so a small enough first orbit
        # exists: when it is not found at the amplitude amp0, a third of it is tried (at most 4 times)
        for _attempt in range(5):
            U, ok, Phi = newton(np.concatenate([yH + eps * qr_, [T0, lamH]]), yH, qi_, ampl)
            if ok:
                break
            eps = eps / 3
        if not ok:
            return make(st[0], "could not start from the Hopf point")
        # second orbit at twice the amplitude, then the tangent from the null space of the
        # shooting Jacobian (oriented by the secant); a secant alone points back onto the trivial
        # (equilibrium) solution family, which also satisfies x(T) = x(0)
        U1 = U.copy()
        ampl2 = lambda V: ((V[:nr] - yH) @ qr_ - 2 * eps, np.concatenate([qr_, [0.0, 0.0]])[None, :])
        U2, ok2, Phi2 = newton(U1 + (U1 - UH), yH, qi_, ampl2)
        used2 = bool(ok2 and abs(U2[nr + 1] - lamH) > 0)
        if used2:
            U, Phi = U2, Phi2
        Uprev = U1 if used2 else UH
        sec = (U - Uprev) * Wb[0]
        sec = sec / np.linalg.norm(sec)
        tdir = null_tangent(U, sec)
        mu = record(U, Phi)
        end = run_dir(U, tdir, mu)
        fill_events(st[0], -1)
        cy = make(st[0], end)
        cy.end_type, cy.end_info = cycle_end_type(res, cy)
        return cy

    # cycle found by simulation: correct it at fixed parameter, then continue both ways
    fr0 = N.T @ num.f(xH, lamH)
    fr0 = fr0 / (np.linalg.norm(fr0) + 1e-300)
    fixl = lambda V: (V[nr + 1] - lamH, np.concatenate([np.zeros(nr), [0.0, 1.0]])[None, :])
    U, ok, Phi = newton(np.concatenate([yH, [T0, lamH]]), yH, fr0, fixl)
    if not ok:
        return make(st[0], "could not converge on the simulated cycle")
    t0 = null_tangent(U, np.concatenate([np.zeros(nr + 1), [1.0]]))
    W0 = Wb[0].copy()
    mu = record(U, Phi)
    endb = run_dir(U, -t0, mu)
    back = st[0]
    if endb.startswith("closed isola"):              # the whole isola in one direction: done
        for key in ("lam", "per", "mins", "maxs", "stab", "mults", "phys", "orbits"):
            back[key] = back[key][::-1]
        fill_events(back, 0)
        cy = make(back, endb)
        _, info0 = cycle_end_type(res, make(new_store(), ""))
        cy.end2, cy.end_type, cy.end_info, cy.end_type2, cy.end_info2 = endb, "isola", info0, "isola", dict(info0)
        return cy
    # the backward half: its end is classified with its own reason text
    end_type2, end_info2 = cycle_end_type(res, make(back, endb))
    Wb[0] = W0
    st[0] = new_store(events=back["events"])
    mu = record(U, Phi)
    end = run_dir(U, t0, mu)
    fwd = st[0]
    # merge: backward part reversed (without its first point, which is the start) + forward part
    for key in ("lam", "per", "mins", "maxs", "stab", "mults", "phys"):
        fwd[key] = back[key][1:][::-1] + fwd[key]
    fwd["orbits"] = back["orbits"][::-1] + fwd["orbits"]
    fill_events(fwd, -1)
    cy = make(fwd, end)
    cy.end2, cy.end_type2, cy.end_info2 = endb, end_type2, end_info2
    cy.end_type, cy.end_info = cycle_end_type(res, cy)
    return cy


def _more_cycles(res, cycles, cyco=None, max_new=2, max_tries=3):
    """Continue cycles that simulations found (res.oscillations) but that are not on a branch
    already computed from a Hopf point (e.g. cycles born at a fold of cycles, a SNIPER or a
    homoclinic orbit). At most max_new new branches (as bkx_more_cycles.m).
    Rules: only simulations with a physical final state are used (a state on a physical cycle
    satisfies the constraints of the model), and not those with a relative amplitude below 1e-4
    (slowly damped foci). At one parameter value they are tried with the larger final amplitude
    first, at most max_tries of them, until one gives a cycle. A cycle is kept only if it is
    physical somewhere (all states of the orbit satisfy the constraints of the model)."""
    extra = []
    lo, hi = res.lam_range
    covered = [(float(np.min(cy.lam)), float(np.max(cy.lam))) for cy in cycles if cy is not None and len(cy.lam)]
    osc = list(getattr(res, "oscillations", []) or [])
    for v in sorted(set(o["lam"] for o in osc)):
        if len(extra) >= max_new or _deadline_passed():
            break
        if v < lo or v > hi:
            continue
        idx = [i for i, o in enumerate(osc) if o["lam"] == v and o.get("amp", 0.0) >= 1e-4
               and res.sys.physical(np.asarray(o["x"], float), v, SIM_TOL)]
        idx.sort(key=lambda i: (-osc[i].get("amp", 0.0), i))
        for k in idx[:max_tries]:
            if _deadline_passed() or any(a <= v <= b for a, b in covered):
                break
            rec = osc[k]
            try:
                cy = limit_cycles(res, rec, message=False, **(cyco or {}))
            except Exception:
                continue
            if len(cy.lam) < 3 or np.max(cy.xmax - cy.xmin) < 1e-4 * np.max(np.abs(rec["x"])):
                continue
            if not np.any(cy.is_physical()):
                continue
            extra.append(cy)
            covered.append((float(np.min(cy.lam)), float(np.max(cy.lam))))
            break
    return extra


def _r2fit(xv, yv):
    A = np.column_stack([xv, np.ones(len(xv))])
    if not np.all(np.isfinite(A)):
        return -np.inf
    c = np.linalg.lstsq(A, yv, rcond=None)[0]
    r = yv - A @ c
    return 1 - np.sum(r ** 2) / max(np.sum((yv - yv.mean()) ** 2), 1e-300)


def cycle_end_type(res, cy):
    """How a branch of limit cycles ends (same rules as bkx_cycle_end in the MATLAB version).
    SNIPER: a fold of equilibria lies on the cycle at the end value (period ~ (lam_end-lam)^-1/2);
    homoclinic (saddle-loop, SLC): the cycle touches an existing saddle (period ~ -ln(lam_end-lam));
    '' when the period does not diverge or no saddle/fold is near the cycle."""
    info = dict(lam_end=np.nan, lam_end_sniper=np.nan, lam_end_homoclinic=np.nan, r2_sniper=np.nan,
                r2_homoclinic=np.nan, alpha=np.nan, nearest_equilibrium="", distance=np.nan,
                fold_on_cycle=False, basis="")
    m = len(cy.lam)
    if m < 2:
        return "", info
    if "amplitude returned" in cy.end:
        # a branch that started at a Hopf point and ends at another one connects two Hopf points;
        # a branch that started from a simulated cycle only ends at a Hopf point
        info["basis"] = "amplitude"
        return ("Hopf-Hopf connection" if getattr(cy.hopf, "kind", None) == "HB" else "Hopf point"), info
    T = cy.period
    # the period counts as still growing only when each of the last steps raises it by more than the
    # accuracy of a computed cycle (changes below 1e-7 of the period are numerical noise)
    grow = m >= 6 and np.all(np.diff(T[-5:]) > 1e-7 * T[-1])
    infinite = ("period >" in cy.end) or (grow and T[-1] > 5 * T[0]) or (grow and T[-1] > 2 * T[0] and "stalled" in cy.end)
    if not infinite or m < 6:
        return "", info
    K = min(15, m)
    L, TT = cy.lam[-K:], T[-K:]
    dirn = np.sign(L[-1] - L[-2]) or 1.0
    span = max(abs(L[-1] - L[0]), 1e-9 * max(1, abs(L[-1])))
    best, bestL = [-np.inf, -np.inf], [np.nan, np.nan]
    for d in np.logspace(-6, 3, 600) * span:
        Linf = L[-1] + dirn * d
        D = np.abs(Linf - L)
        r_sn, r_hc = _r2fit(D ** -0.5, TT), _r2fit(-np.log(D), TT)
        if r_sn > best[0]:
            best[0], bestL[0] = r_sn, Linf
        if r_hc > best[1]:
            best[1], bestL[1] = r_hc, Linf
    info.update(r2_sniper=best[0], r2_homoclinic=best[1], lam_end_sniper=bestL[0], lam_end_homoclinic=bestL[1])
    alpha = np.polyfit(np.log(np.abs(bestL[0] - L)), np.log(TT), 1)[0]
    info["alpha"] = alpha
    lamF, X = cy.lam[-1], cy.final_orbit[2]
    sys = res.sys
    sc = np.maximum(X.max(0) - X.min(0), 1e-6 * np.maximum(np.abs(X).max(0), 1e-12))
    Zo = X / sc
    diam = np.max(Zo.max(0) - Zo.min(0)) + 1e-12
    eqs = []
    for b in res.branches:
        for i in range(len(b.lam) - 1):
            a, c = b.lam[i], b.lam[i + 1]
            if (a - lamF) * (c - lamF) <= 0 and a != c:
                t = (lamF - a) / (c - a)
                eqs.append((1 - t) * b.x[i] + t * b.x[i + 1])
    dist, kinds = [], []
    for xe in eqs:
        dist.append(np.min(np.linalg.norm(Zo - xe / sc, axis=1)) / diam)
        Nm = sys.N if sys.m else np.eye(sys.n)
        ev = np.linalg.eigvals(Nm.T @ sys.num.J(xe, lamF) @ Nm)
        rp = ev.real                      # all eigenvalues, so a saddle-focus counts as a saddle
        kinds.append("saddle" if (np.any(rp > 0) and np.any(rp < 0)) else ("stable" if np.all(ev.real < 0) else "unstable"))
    lamE = bestL[1] if best[1] > best[0] else bestL[0]
    info["lam_end"] = lamE
    lo, hi = res.lam_range
    # "at the end value": within 1e-3 of the parameter range, measured on the axis of the diagram
    # (the logarithm of the parameter when the diagram uses a logarithmic parameter axis)
    logax = bool(sys.loglam) and lo > 0
    def gap(u, v):
        return abs(math.log(u / v)) if (logax and u > 0 and v > 0) else abs(u - v)
    tolL = max(5 * gap(lamE, lamF), 1e-3 * (math.log(hi / lo) if logax else (hi - lo)))
    fold_near = lp_near = False
    for e in res.events:
        if e.kind == "LP" and sys.physical(e.x, e.lam):
            if gap(e.lam, lamE) < tolL and np.min(np.linalg.norm(Zo - e.x / sc, axis=1)) / diam < 0.15:
                fold_near = True
            if gap(e.lam, bestL[0]) < tolL:
                lp_near = True
    info["fold_on_cycle"] = fold_near
    if dist:
        kk = int(np.argmin(dist))
        info["distance"], info["nearest_equilibrium"] = dist[kk], kinds[kk]
    saddle_near = bool(dist) and info["nearest_equilibrium"] == "saddle"
    if fold_near:
        info["basis"] = "a fold of equilibria lies on the cycle at the end value"; return "SNIPER", info
    if saddle_near and info["distance"] < 0.15:
        info["basis"] = "the cycle touches an existing saddle, no fold there"; return "homoclinic (saddle-loop, SLC)", info
    if saddle_near and info["distance"] < 0.3 and best[1] > best[0] + 1e-3:
        info["basis"] = "period scaling -ln(lam_end - lam), saddle close to the cycle"; return "homoclinic (saddle-loop, SLC)", info
    if lp_near and best[0] > best[1] + 1e-3 and -0.75 < alpha < -0.3:
        info["basis"] = "period scaling (lam_end - lam)^(-1/2), fold of equilibria at the end value"; return "SNIPER", info
    info["basis"] = "period grew, but no saddle or fold of equilibria is near the cycle"
    return "", info


SIM_TOL = 1e-6      # tolerance of the physical test for states obtained by numerical integration (see _System.physical)
CLASS_TYPES = ["LP", "HB_super", "HB_sub", "BP_pitchfork", "BP_transcritical", "LPC", "PD", "NS", "SNIPER", "HOM",
               "HB_unknown", "BP_unknown"]
# order of the types in a label (HB_unknown: Hopf point whose first Lyapunov coefficient is zero or could not be
# computed; BP_unknown: branch point whose type could not be decided from the branches that meet there)
LABEL_ORDER = ["LP", "HB_super", "HB_sub", "HB_unknown", "BP_pitchfork", "BP_transcritical", "BP_unknown", "LPC", "PD", "NS",
               "SNIPER", "HOM"]


def classify(res, cycles=(), shape_var=None):
    """Codimension-1 bifurcations of one diagram (physical, inside the range), as bk_classify in
    MATLAB: counts of LP, HB_super, HB_sub, BP_pitchfork, BP_transcritical, LPC, PD, NS, SNIPER, HOM,
    HB_unknown (Hopf point, type not determined) and BP_unknown (branch point, type not determined),
    the label ('non-singular' if none), an event list with locations, and the shape label.
    Cycles: folds of cycles, period doublings, torus points and ends are counted only where the
    cycle is physical (every state of the orbit satisfies the constraints of the model)."""
    lo, hi = res.lam_range
    span = hi - lo
    cnt = dict.fromkeys(CLASS_TYPES, 0)
    events = []
    for e in res.events:
        if not (lo <= e.lam <= hi) or not res.sys.physical(e.x, e.lam):
            continue
        if e.kind == "LP":
            vertex = any(b.kind == "BP" and abs(b.lam - e.lam) < 1e-4 * span and
                         _same_state(b.x, e.x)
                         for b in res.events)
            if not vertex:
                cnt["LP"] += 1; events.append(dict(type="LP", lam=e.lam, branch=e.branch, source="equilibria"))
        elif e.kind == "HB":
            # supercritical: first Lyapunov coefficient l1 < 0; subcritical: l1 > 0; l1 zero or not computed: type not determined
            l1v = e.info.get("l1")
            l1v = float("nan") if l1v is None else float(l1v)
            t = "HB_sub" if l1v > 0 else ("HB_super" if l1v < 0 else "HB_unknown")
            cnt[t] += 1
            events.append(dict(type=t, lam=e.lam, branch=e.branch, source="equilibria", l1=e.info.get("l1"),
                               period=e.info.get("period"), detail=e.info.get("criticality", "")))
        elif e.kind == "BP":
            if any(d["type"].startswith("BP") and abs(d["lam"] - e.lam) < 1e-4 * span and
                   _same_state(d["x"], e.x)
                   for d in events):
                continue                       # the same branch point found on both crossing branches
            pt = pitchfork_type(res, e)
            t = "BP_transcritical" if "transcritical" in pt else ("BP_unknown" if (not pt or pt.startswith("undetermined")) else "BP_pitchfork")
            cnt[t] += 1; events.append(dict(type=t, lam=e.lam, branch=e.branch, source="equilibria", detail=pt, x=e.x))
    ends = []
    for k, cy in enumerate(cycles):
        if cy is None or not len(cy.lam):
            continue
        # as for steady states, only the physical part of a branch of cycles is counted
        ph = cy.is_physical() if hasattr(cy, "is_physical") else np.ones(len(cy.lam), bool)
        for ev in cy.events:
            if lo <= ev[1] <= hi and ev[0] in ("LPC", "PD", "NS") and ph[int(np.argmin(np.abs(cy.lam - ev[1])))]:
                cnt[ev[0]] += 1; events.append(dict(type=ev[0], lam=ev[1], branch=k, source="cycles"))
        pairs = [(cy.end_type, cy.end_info, bool(ph[-1]))]
        if getattr(cy, "end_type2", ""):                       # backward end of a cycle started from a simulation
            pairs.append((cy.end_type2, cy.end_info2, bool(ph[0])))
        for et, ei, phys_end in pairs:
            if not et or not phys_end:
                continue
            ends.append(et)
            le = (ei or {}).get("lam_end", np.nan)
            if lo <= le <= hi:
                if et == "SNIPER":
                    cnt["SNIPER"] += 1; events.append(dict(type="SNIPER", lam=le, branch=k, source="cycles", detail=(ei or {}).get("basis", "")))
                elif "homoclinic" in et:
                    cnt["HOM"] += 1; events.append(dict(type="HOM", lam=le, branch=k, source="cycles", detail=(ei or {}).get("basis", "")))
    present = [t for t in LABEL_ORDER if cnt[t]]
    w = res.windows()
    return dict(counts=cnt, label="+".join(present) if present else "non-singular", events=events,
                cycle_ends=ends, n_windows=len(w),
                # no window of coexistence: 1 if a stable physical state exists at all, else 0
                max_stable=max([c for _, _, c in w]) if w else int(any((bb.stable & bb.physical).any() for bb in res.branches)),
                n_isolas=sum(1 for b in res.branches if b.closed and b.physical.any()),
                shape=res.describe(), shape_label=res.shapes(shape_var)[1])


def spatiotemporal_symmetry(model, swaps, t, X):
    """For a periodic orbit sampled at times t over one period: the time shift tau (as a fraction
    of the period) minimising |sigma x(t) - x(t + tau)|, and the relative mismatch. tau = 0: the
    orbit is pointwise symmetric; tau = 1/2: x(t + T/2) = sigma x(t) (symmetry-breaking Hopf)."""
    S = _perm_matrix(model, swaps)
    Y = X @ S.T
    m = len(t) - 1                      # last sample repeats the first
    Xc, Yc = X[:m], Y[:m]
    errs = [np.linalg.norm(Yc - np.roll(Xc, -k, axis=0)) / np.linalg.norm(Xc) for k in range(m)]
    k = int(np.argmin(errs))
    return k / m, float(errs[k])


# ----------------------------------------------------------------------------------------------
# 7. Oscillations (brute force) and two-parameter scans
# ----------------------------------------------------------------------------------------------
def orbit_diagram(model: Model, parameter, values, var, parameters=None, x0=None, t_transient=None,
                  t_record=None, both_directions=True, max_evals=1e6):
    """Max/min of `var` on the attractor reached by simulation, sweeping the parameter (and
    back). Shows stable limit cycles (amplitude envelope) that steady-state analysis cannot.
    Returns list of (value, min, max, direction).
    max_evals: limit of the work of one simulation, the largest number of evaluations of the
    right-hand side (does not depend on the machine). A simulation that reaches it ends there and
    a note is printed; raise max_evals, or give t_transient and t_record, when that happens."""
    n_cut, first_cut = 0, None
    num = _Numeric(model, parameter, parameters or {})
    x = model.initial.copy() if x0 is None else np.asarray(x0, float)
    out = []
    seqs = [np.asarray(values, float)] + ([np.asarray(values, float)[::-1]] if both_directions else [])
    for dirn, seq in enumerate(seqs):
        for lam in seq:
            J = num.J(x, lam)
            ev = np.linalg.eigvals(J)
            slow = max(np.min(np.abs(ev.real[np.abs(ev.real) > 1e-12])) if np.any(np.abs(ev.real) > 1e-12) else 1.0, 1e-8)
            tt = t_transient or min(50.0 / slow, 1e7)
            tr = t_record or min(20.0 / slow, 1e6)
            with warnings.catch_warnings():
                warnings.simplefilter("ignore")
                rhs, spent, c1 = _count_limit(lambda t, y: num.f(y, lam), max_evals)
                s1 = solve_ivp(rhs, (0, tt), x, method="LSODA", jac=lambda t, y: num.J(y, lam), rtol=1e-8, atol=1e-12, events=spent)
                x = s1.y[:, -1]
                rhs, spent, c2 = _count_limit(lambda t, y: num.f(y, lam), max_evals)
                s2 = solve_ivp(rhs, (0, tr), x, method="LSODA", jac=lambda t, y: num.J(y, lam), rtol=1e-8, atol=1e-12,
                               t_eval=np.linspace(0, tr, 4000), events=spent)
            if c1[0] is not None or c2[0] is not None:
                n_cut += 1
                first_cut = lam if first_cut is None else first_cut
            y = num.output(var, s2.y.T, np.full(s2.y.shape[1], lam))
            out.append((lam, float(np.min(y)), float(np.max(y)), "forward" if dirn == 0 else "backward"))
            x = s2.y[:, -1]
    if n_cut:
        print(f"orbit_diagram: at {n_cut} parameter value(s) (first at {parameter} = {first_cut:.6g}) a simulation "
              f"stopped at the limit of max_evals = {max_evals:g} evaluations of the right-hand side, so the "
              f"minimum and maximum there come from a shorter simulation. Raise the option max_evals, or give "
              f"t_transient and t_record.")
    return out


def _mp_context():
    """Start method of the worker processes. Linux: fork (no re-import of the calling script, so no
    __main__ guard is needed); Windows/macOS: spawn (the platform default), which needs the calling
    script's parallel part inside `if __name__ == "__main__":`. The environment variable
    BIFKIT_START_METHOD (fork, spawn or forkserver) overrides the choice, for example to check on
    Linux that a script also runs with spawn, as on Windows."""
    import multiprocessing as mp, sys as _sys
    m = os.environ.get("BIFKIT_START_METHOD")
    if m:
        return mp.get_context(m)
    if _sys.platform.startswith("linux") and "fork" in mp.get_all_start_methods():
        return mp.get_context("fork")
    return mp.get_context()


def two_parameter_scan(model: Model, parameter, prange, second, values, parameters=None, n_jobs=1, **kw):
    """Run bifurcation() for each value of a second parameter and collect the LP and HB points:
    returns list of (second value, kind, parameter value, physical). Plot with plot_two_parameter().
    n_jobs: worker processes (1 = one diagram after the other; -1 = all cores this process may use,
    see available_cores(); N = N processes). The result does not depend on n_jobs."""
    if n_jobs is None or n_jobs == 0:
        n_jobs = 1
    if n_jobs < 0:
        n_jobs = available_cores()
    jobs = [(model, parameter, prange, dict(parameters or {}, **{second: v}), kw, v) for v in values]
    t1 = __import__("time").time()
    if n_jobs == 1:
        res = [_scan_one(j) for j in jobs]
    else:
        with _mp_context().Pool(n_jobs) as pool:       # same start method as lhs_classify
            res = pool.map(_scan_one, jobs)
    w = __import__("time").time() - t1
    _runlog_add(w, w if n_jobs == 1 else w * n_jobs, n_jobs if n_jobs > 1 else 0)   # pool: wall x workers (upper bound)
    return [r for rr in res for r in rr]


def _scan_one(job):
    model, parameter, prange, pars, kw, v = job
    try:
        r = bifurcation(model, parameter, prange, parameters=pars, **kw)
    except Exception as err:
        return [(v, "error", float("nan"), False)]
    return [(v, e.kind, e.lam, r.sys.physical(e.x, e.lam)) for e in r.events if e.kind in ("LP", "HB")]


def plot_two_parameter(points, parameter, second, ax=None, physical_only=True):
    import matplotlib.pyplot as plt
    if ax is None:
        _, ax = plt.subplots(figsize=(5.5, 4.2))
    for kind, kw in (("LP", dict(color="k", marker="o", ls="", ms=8)), ("HB", dict(color=(1, 0, 1), marker="s", ls="", ms=8))):
        P = [(lam, v) for v, k, lam, ph in points if k == kind and (ph or not physical_only)]
        if P:
            a = np.array(P)
            ax.plot(a[:, 0], a[:, 1], label=kind, **kw)
    ax.set_xlabel(parameter); ax.set_ylabel(second); ax.legend(); _pub_axes(ax)
    return ax


# ----------------------------------------------------------------------------------------------
# 8. Command line:  python -m bifkit model.ode --par kstress --range 0 1.5 --plot hsp90cl
# ----------------------------------------------------------------------------------------------
# =====================================================================================================
# Latin hypercube sampling, parallel classification, merging and CSV export (as in MATLAB bifkit)
# =====================================================================================================
def _detrand(seed, n, streams=(0,)):
    """Uniform numbers in (0,1), shape (n, len(streams)): the 32-bit linear congruential generator of
    MATLAB's bkx_detrand, bit for bit, so a Latin hypercube design is the same in Python and
    MATLAB."""
    a, c, m = 1664525, 1013904223, 4294967296
    st = [((abs(int(round(seed))) % 1000003) * 2654435761 + (int(round(s)) % 1000003) * 40503 + 12345) % m
          for s in streams]
    for _ in range(8):
        st = [(a * s + c) % m for s in st]
    u = np.empty((n, len(st)))
    for j in range(n):
        st = [(a * s + c) % m for s in st]
        u[j, :] = [(s + 0.5) / m for s in st]
    return u


def lhs(n, ranges, log=None, integer=None, seed=0, criterion="maximin", iterations=20):
    """Latin hypercube of n points (McKay et al. 1979); identical to MATLAB's bk_lhs.

    ranges   : d x 2 array of [lo, hi] per parameter.
    log      : length-d booleans, sample uniformly in log10 (positive bounds).
    integer  : length-d booleans, integer parameter (each integer of lo..hi drawn equally often).
    criterion: 'maximin' keeps, out of `iterations` candidates, the design with the largest minimum
               distance between points on the unit cube (n <= 2000); 'none' takes the first.
    Returns X (n x d, physical units), U (unit cube) and info (min_distance, iteration, seed)."""
    ranges = np.atleast_2d(np.asarray(ranges, float))
    d = ranges.shape[0]
    lg = np.zeros(d, bool) if log is None else np.broadcast_to(np.asarray(log, bool), (d,)).copy()
    ig = np.zeros(d, bool) if integer is None else np.broadcast_to(np.asarray(integer, bool), (d,)).copy()
    if np.any(ranges[:, 1] < ranges[:, 0]):
        raise ValueError("every range needs lo <= hi")
    iters = max(1, int(round(iterations))) if (criterion == "maximin" and n > 1) else 1
    best, U, ibest = -np.inf, None, 1
    for it in range(1, iters + 1):
        R = _detrand(seed, n, [(it - 1) * 2 * d + k for k in range(1, 2 * d + 1)])
        Uc = np.empty((n, d))
        for j in range(d):
            perm = np.argsort(R[:, j], kind="stable") + 1           # random permutation of 1..n
            Uc[:, j] = (perm - R[:, d + j]) / n
        score = 0.0
        if iters > 1 and n <= 2000:
            sq = (Uc ** 2).sum(1)
            D = np.sqrt(np.maximum(sq[:, None] + sq[None, :] - 2 * Uc @ Uc.T, 0))
            np.fill_diagonal(D, np.inf)
            score = D.min()
        if U is None or score > best:
            best, U, ibest = score, Uc, it
    X = np.empty((n, d))
    for j in range(d):
        lo, hi = ranges[j]
        if ig[j]:
            X[:, j] = np.minimum(hi, np.maximum(lo, np.floor(round(lo) + U[:, j] * (round(hi) - round(lo) + 1))))
        elif lg[j]:
            if lo <= 0 or hi <= 0:
                raise ValueError(f"log sampling needs positive bounds (parameter {j + 1})")
            X[:, j] = 10 ** (np.log10(lo) + U[:, j] * (np.log10(hi) - np.log10(lo)))
        else:
            X[:, j] = lo + U[:, j] * (hi - lo)
    return X, U, dict(min_distance=best, iteration=ibest, seed=seed)


class LHSResult(dict):
    """Result of lhs_classify / lhs_merge: a dict with attribute access. Keys: names, ranges, scales,
    X, index, n_samples, seed, criterion, iterations, design, par_names, P, sampled, fixed, types,
    label, counts, samples (list of dicts), classes, class_counts, elapsed, sample_seconds, n_jobs."""
    def __getattr__(self, k):              # AttributeError (not KeyError) for a missing key, so that
        try:                                 # pickle works on Python 3.9 and 3.10
            return self[k]
        except KeyError:
            raise AttributeError(k)

    def __setattr__(self, k, v):
        self[k] = v


_DEADLINE = [float("inf")]   # end of the time limit of the cycle stage (per process; lhs_classify, cycle_time="short")


def _deadline_passed():
    return _time.time() > _DEADLINE[0]


def _lhs_one(job):
    """One LHS sample in a worker process: diagram, cycles from every physical Hopf point in range,
    classification. Plain data in and out, so it runs under multiprocessing."""
    (model, parameter, prange, names, xrow, fixed, bifo, docyc, cyco, shape_var, idx, keep, swall) = job
    t0 = _time.time()
    s = dict(index=int(idx), params=list(map(float, xrow)), label="error", counts=[0] * len(CLASS_TYPES),
             events=[], cycle_ends=[], shape="", shape_label="", max_stable=np.nan, n_isolas=np.nan,
             n_windows=np.nan, amplitude=[], exhaustive=False, roots_found=0, roots_on_branches=0,
             branches=[], points=[], error="", seconds=np.nan, cycles_time_limit=False)
    try:
        pars = dict(fixed)
        pars.update({k: float(v) for k, v in zip(names, xrow)})
        res = bifurcation(model, parameter, prange, parameters=pars, **bifo)
        rc = getattr(res, "root_check", None)
        if rc is not None and len(rc):
            rc = np.asarray(rc, float)
            s["exhaustive"] = True
            s["roots_found"], s["roots_on_branches"] = int(rc[:, 1].sum()), int(rc[:, 2].sum())
        if keep:
            s["branches"] = [dict(lam=b.lam.copy(), x=b.x.copy(), stable=np.asarray(b.stable, bool).copy(),
                                  physical=b.physical.copy(), closed=bool(b.closed)) for b in res.branches]
            s["points"] = [dict(kind=e.kind, lam=float(e.lam), x=np.asarray(e.x).copy(), branch=e.branch)
                           for e in res.events]
        cycles = []
        if docyc and np.isfinite(swall):
            _DEADLINE[0] = _time.time() + swall            # "short": limit for the cycle stage only
        if docyc:
            lo, hi = res.lam_range
            for e in res.events:
                if e.kind == "HB" and lo <= e.lam <= hi and res.sys.physical(e.x, e.lam):
                    try:
                        cy = limit_cycles(res, e, message=False, **cyco)
                    except Exception:
                        cy = None
                    cycles.append(cy)
                    if cy is not None and len(cy.lam):
                        iv = model.var_names.index(model.key(shape_var)) if shape_var else model.n - 1
                        s["amplitude"].append(dict(hopf_lam=float(e.lam), lam=cy.lam, xmin=cy.xmin[:, iv],
                                                   xmax=cy.xmax[:, iv], stable=cy.stable, period=cy.period,
                                                   end=cy.end, end_type=cy.end_type))
        if docyc:                     # cycles seen in simulations but not born at a Hopf point in range (as MATLAB)
            more = _more_cycles(res, cycles, cyco)
            cycles = cycles + more
            iv = model.var_names.index(model.key(shape_var)) if shape_var else model.n - 1
            for cy in more:
                if len(cy.lam):
                    s["amplitude"].append(dict(hopf_lam=float("nan"), lam=cy.lam, xmin=cy.xmin[:, iv],
                                               xmax=cy.xmax[:, iv], stable=cy.stable, period=cy.period,
                                               end=cy.end, end_type=cy.end_type + "/" + cy.end_type2))
        if docyc and np.isfinite(swall):
            s["cycles_time_limit"] = _deadline_passed()
        _DEADLINE[0] = float("inf")
        c = classify(res, cycles, shape_var)
        s.update(label=c["label"], counts=[c["counts"][t] for t in CLASS_TYPES], events=c["events"],
                 cycle_ends=c["cycle_ends"], shape=c["shape"], shape_label=c["shape_label"],
                 max_stable=c["max_stable"], n_isolas=c["n_isolas"], n_windows=c["n_windows"])
    except Exception as err:                                   # the sample is kept, labelled 'error'
        s["error"] = f"{type(err).__name__}: {err}"
    _DEADLINE[0] = float("inf")
    s["seconds"] = _time.time() - t0
    return s


def lhs_classify(model, parameter, prange, spec, n_samples=200, seed=0, criterion="maximin", iterations=20,
                 fixed=None, bif_options=None, cycles=True, cycle_options=None, amplitude_var=None,
                 n_jobs=1, indices=None, store_branches=False, csv_file=None, save_file=None, verbose=True,
                 cycle_time="long", sample_wall=600.0):
    """Latin-hypercube sampling of parameters and codimension-1 classification of every sample, in
    parallel (as MATLAB's bk_lhs_classify).

    spec        : list of (name, (lo, hi), scale) with scale 'lin', 'log' or 'int'.
    fixed       : dict of other parameter values used for every sample.
    bif_options : dict for bifurcation(); added to lighter defaults (n_grid=8, n_starts=10,
                  n_roots=4, max_steps=3000; no time limit).
    cycles      : continue the cycles of every physical Hopf point in range (cycle_options: dict for
                  limit_cycles(); defaults max_steps=150, t_max_factor=30, max_evals=500000, and no
                  time limit (wall=flow_wall=inf), so the labels are the same on every machine).
    n_jobs      : worker processes (1 = serial; -1 = all cores this process may use, see
                  available_cores(); on a shared computer give a number, or set the environment
                  variable BIFKIT_JOBS). Samples are independent; results do not depend on n_jobs
                  or on the order in which samples finish.
    cycle_time  : "long" (default) runs every cycle continuation to its end, as before; "short" gives the
                  cycle stage of each sample at most sample_wall seconds (default 600): its steady states are
                  always computed in full, the cycle results found before the limit are kept, and the sample
                  is marked (samples[i]["cycles_time_limit"], "(cycles: time limit)" in the progress lines).
    indices     : run only these design indices (1-based, as in MATLAB) of the n_samples design, so
                  separate sessions or cluster jobs can each run a block; join with lhs_merge.
    store_branches : keep every sample's branches and LP/HB/BP points.
    csv_file / save_file : write the CSV files (lhs_to_csv) / the result itself. A
                  save_file ending in '.mat' is written as a MATLAB v7 file that MATLAB
                  opens; any other extension is pickled (save_result).
    On Windows and macOS (spawn start method) call this from inside `if __name__ == "__main__":`."""
    t_start = _time.time()
    names = [s[0] for s in spec]
    ranges = np.array([s[1] for s in spec], float)
    scales = [s[2].lower() for s in spec]
    bad = [nm for nm, sc in zip(names, scales) if sc not in ("lin", "log", "int")]
    if bad:
        raise ValueError(f"scale of {bad[0]} must be 'lin', 'log' or 'int'")
    lg = np.array([sc == "log" for sc in scales]); ig = np.array([sc == "int" for sc in scales])
    Xall, _, dinfo = lhs(n_samples, ranges, log=lg, integer=ig, seed=seed, criterion=criterion,
                         iterations=iterations)
    idx = sorted(set(int(i) for i in (indices if indices is not None else range(1, n_samples + 1))))
    if idx and (idx[0] < 1 or idx[-1] > n_samples):
        raise ValueError(f"indices must lie in 1..n_samples ({n_samples})")
    X = Xall[np.array(idx, int) - 1, :]
    bifo = dict(n_grid=8, n_starts=10, n_roots=4, max_steps=3000)   # sim_budget (seconds) removed: same result on every machine
    bifo.update(bif_options or {})
    cyco = dict(max_steps=150, t_max_factor=30.0, wall=float("inf"), flow_wall=float("inf"), max_evals=500000)   # step limits only (same result on every machine)
    cyco.update(cycle_options or {})
    fixed = dict(fixed or {})
    shape_var = amplitude_var or model.var_names[-1]
    if cycle_time not in ("long", "short"):
        raise ValueError("cycle_time must be 'long' or 'short'")
    swall = float(sample_wall) if cycle_time == "short" else float("inf")    # long (default): no limit, as before
    jobs = [(model, parameter, tuple(prange), names, X[k], fixed, bifo, cycles, cyco, shape_var, idx[k],
             store_branches, swall) for k in range(len(idx))]
    if n_jobs is None or n_jobs == 0:
        n_jobs = 1
    if n_jobs < 0:
        n_jobs = available_cores()
    if verbose:
        part = f"samples {idx[0]}..{idx[-1]} ({len(idx)} of a {n_samples}-point design)" if len(idx) < n_samples \
            else f"{n_samples} samples"
        print(f"LHS: {part} of {len(names)} parameters; bifurcation parameter {parameter} in "
              f"[{prange[0]:g}, {prange[1]:g}]; workers: {n_jobs}", flush=True)
    results = [None] * len(jobs)
    if n_jobs == 1:
        for k, j in enumerate(jobs):
            results[k] = _lhs_one(j)
            if verbose:
                print(f"  sample {idx[k]} of {n_samples}: {results[k]['label']:<30s} {results[k]['seconds']:6.1f} s"
                      + ("  (cycles: time limit)" if results[k].get("cycles_time_limit") else ""), flush=True)
    else:
        from concurrent.futures import ProcessPoolExecutor, as_completed
        with ProcessPoolExecutor(max_workers=n_jobs, mp_context=_mp_context()) as ex:
            fut = {ex.submit(_lhs_one, j): k for k, j in enumerate(jobs)}
            for f in as_completed(fut):                      # progress in completion order
                k = fut[f]
                results[k] = f.result()
                if verbose:
                    print(f"  sample {idx[k]} of {n_samples}: {results[k]['label']:<30s} "
                          f"{results[k]['seconds']:6.1f} s" + ("  (cycles: time limit)" if results[k].get("cycles_time_limit")
                                                                else ""), flush=True)
    # every parameter of every sample: model default < fixed < sampled
    pn = list(model.parameters); pv = dict(model.parameters)
    for k, v in fixed.items():
        k2 = model.key(k)
        if k2 not in pv:
            pn.append(k2)
        pv[k2] = float(v)
    keep = [p for p in pn if p != model.key(parameter)]
    P = np.array([[pv[p] for p in keep]] * len(idx), float).reshape(len(idx), len(keep))
    for q, nm in enumerate(names):
        nm2 = model.key(nm)
        if nm2 in keep:
            P[:, keep.index(nm2)] = X[:, q]
        else:
            keep.append(nm2); P = np.column_stack([P, X[:, q]])
    out = LHSResult(model_name=model.name, parameter=parameter, prange=tuple(prange), names=names,
                    ranges=ranges, scales=scales, X=X, index=np.array(idx), n_samples=n_samples, seed=seed,
                    criterion=criterion, iterations=iterations, design=dinfo, par_names=keep, P=P,
                    sampled=[p in [model.key(n) for n in names] for p in keep], fixed=fixed,
                    name_keys=[model.key(n) for n in names],
                    types=list(CLASS_TYPES), samples=results, bif_options=bifo, cycle_options=cyco,
                    amplitude_var=shape_var, n_jobs=n_jobs)
    _lhs_stats(out)
    out.elapsed = _time.time() - t_start
    out.sample_seconds = float(sum(s["seconds"] for s in results))
    _runlog_add(out.elapsed, out.sample_seconds, n_jobs if n_jobs > 1 else 0)   # for run_report (core-hours)
    if verbose:
        _lhs_print(out)
    if save_file:
        save_result(out, save_file)
    if csv_file:
        lhs_to_csv(out, csv_file)
    return out


def save_result(out, path):
    """Write an LHS result to `path`, choosing the format from the extension.

    '.mat' writes a MATLAB v7 file that MATLAB opens, so a study run in Python can
    be read by a MATLAB user (and bkx_save does the same in the other direction). Anything else is
    pickled. Without this, save_file='out.mat' would quietly write a pickle under a .mat name.
    """
    if str(path).lower().endswith(".mat"):
        from scipy.io import savemat
        savemat(path, {"out": _matlab_safe(dict(out))}, do_compression=True, oned_as="column")
    else:
        import pickle
        with open(path, "wb") as fh:
            pickle.dump(out, fh)
    return path


def _matlab_safe(v):
    """Convert a result to something scipy.io.savemat can write (no None, no bool, no empty dict)."""
    if isinstance(v, dict):
        return {k: _matlab_safe(x) for k, x in v.items() if x is not None} or {"empty": 0}
    if isinstance(v, (list, tuple)):
        if not len(v):
            return np.zeros((0, 0))
        conv = [_matlab_safe(x) for x in v]
        if all(isinstance(x, str) for x in conv):
            return np.array(conv, dtype=object)
        try:
            return np.array(conv)
        except Exception:
            return np.array(conv, dtype=object)
    if isinstance(v, bool):
        return int(v)
    if v is None:
        return np.zeros((0, 0))
    return v


def _lhs_stats(out):
    out.label = [s["label"] for s in out.samples]
    out.counts = np.array([s["counts"] for s in out.samples], int).reshape(len(out.samples), len(CLASS_TYPES))
    u, cnt = np.unique(out.label, return_counts=True) if out.label else (np.array([]), np.array([]))
    o = np.argsort(-cnt, kind="stable")
    out.classes, out.class_counts = [str(x) for x in u[o]], [int(x) for x in cnt[o]]


def _lhs_print(out):
    n = len(out.samples)
    print(f"done in {out.elapsed:.1f} s ({out.elapsed / max(n, 1):.2f} s per sample, wall clock; summed sample "
          f"time {out.sample_seconds:.1f} s, speed-up {out.sample_seconds / max(out.elapsed, 1e-9):.2f})")
    lim = [s_["index"] for s_ in out.samples if s_.get("cycles_time_limit")]
    if lim:
        print(f"{len(lim)} of {n} samples reached the time limit of the limit-cycle stage (cycle_time='short'): {lim}")
    print(f"{'class':<45s} {'count':>8s} {'percent':>8s}")
    for c, k in zip(out.classes, out.class_counts):
        print(f"{c:<45s} {k:8d} {100 * k / n:7.1f}%")


def lhs_merge(parts, save_file=None, csv_file=None, verbose=True):
    """Join LHS results computed in blocks (lhs_classify with `indices`) in separate sessions or
    cluster jobs. parts: list of LHSResult objects, of pickle file names, or a glob pattern such as
    'part*.pkl'. The parts must share model, parameter, range, spec, n_samples, seed and criterion;
    rows are sorted by design index, duplicates kept once, statistics recomputed; out.missing lists
    the design indices not present."""
    import pickle, glob
    if isinstance(parts, str):
        parts = sorted(glob.glob(parts))
    P = []
    for p in parts:
        if isinstance(p, str):
            with open(p, "rb") as fh:
                P.append(pickle.load(fh))
        else:
            P.append(p)
    if not P:
        raise ValueError("no parts given")
    ref = P[0]
    for k, q in enumerate(P[1:], 2):
        same = (q.model_name == ref.model_name and q.parameter == ref.parameter and tuple(q.prange) == tuple(ref.prange)
                and q.names == ref.names and np.array_equal(q.ranges, ref.ranges) and q.scales == ref.scales
                and q.n_samples == ref.n_samples and q.seed == ref.seed and q.criterion == ref.criterion
                and q.par_names == ref.par_names)
        if not same:
            raise ValueError(f"part {k} was computed with a different design or model")
    rows = {}
    for q in P:
        for r, i in enumerate(q.index):
            rows.setdefault(int(i), (q, r))
    idx = sorted(rows)
    out = LHSResult(ref)
    out.index = np.array(idx)
    out.X = np.array([rows[i][0].X[rows[i][1]] for i in idx])
    out.P = np.array([rows[i][0].P[rows[i][1]] for i in idx])
    out.samples = [rows[i][0].samples[rows[i][1]] for i in idx]
    _lhs_stats(out)
    out.elapsed = max(q.elapsed for q in P)
    out.sample_seconds = float(sum(q.sample_seconds for q in P))
    out.n_parts = len(P)
    out.missing = sorted(set(range(1, out.n_samples + 1)) - set(idx))
    if verbose:
        print(f"merged {len(P)} parts: {len(idx)} of {out.n_samples} samples"
              + (f" ({len(out.missing)} missing)" if out.missing else ""))
        for c, k in zip(out.classes, out.class_counts):
            print(f"  {c:<45s} {k:6d}")
    if save_file:
        save_result(out, save_file)
    if csv_file:
        lhs_to_csv(out, csv_file)
    return out


def lhs_plot_sample(model, out, i, var=None, fixed=None, bif_options=None, cycle_options=None, ax=None):
    """Recompute LHS sample i (same parameters and options as the LHS run) and plot its bifurcation
    diagram with the min/max envelopes of the limit cycles from every Hopf point and of the cycles
    that simulations found away from a Hopf point (the same cycles as the classification uses), as
    MATLAB bk_lhs_plot_sample. i is the design index of the sample (out.samples[r]["index"]),
    so the sample is the same in both languages. Nothing saved is needed: the design is fixed by the
    seed. By default the fixed parameters and the options stored in out are used; options given here
    are added to them. The parameter axis is the range of the study, logarithmic when the study
    continued in log(parameter); the figure has no title (the label is printed) and a legend of the
    styles that appear. Returns (res, cycles)."""
    import matplotlib.pyplot as plt
    rows = [int(v) for v in (out.index if "index" in out else range(1, len(out.X) + 1))]
    if i not in rows:
        raise ValueError(f"lhs_plot_sample: i must be one of the sample indices in out ({min(rows)}..{max(rows)})")
    r = rows.index(i)
    p = dict(out.get("fixed", {}) if fixed is None else fixed)
    p.update({k: float(v) for k, v in zip(out.names, np.asarray(out.X)[r])})
    bifo = dict(out.get("bif_options") or dict(n_grid=8, n_starts=10, n_roots=4, max_steps=3000))
    bifo.update(bif_options or {})
    cyco = dict(out.get("cycle_options") or dict(max_steps=150, t_max_factor=30.0, wall=float("inf"), flow_wall=float("inf"), max_evals=500000))
    cyco.update(cycle_options or {})
    res = bifurcation(model, out.parameter, tuple(out.prange), parameters=p, **bifo)
    if ax is None:
        _, ax = plt.subplots(figsize=(5.8333, 4.375))   # 560 x 420 points at 96 dpi: the default figure size of MATLAB
    var = var or model.var_names[-1]
    lo, hi = float(out.prange[0]), float(out.prange[1])
    logx = bifo.get("log_parameter")
    if logx is None:                                   # the default rule of bifurcation()
        logx = lo > 0 and hi / max(lo, 1e-300) > 100
    print(f"sample {i}: {out.label[r]}")
    res.plot(var, ax=ax, logx=bool(logx), xlim=(lo, hi))
    cycles = []
    for e in res.events:
        if e.kind == "HB" and res.sys.physical(e.x, e.lam) and lo <= e.lam <= hi:
            cy = limit_cycles(res, e, message=False, **cyco)
            cycles.append(cy)
            cy.plot(res, var, ax=ax)
    for cy in _more_cycles(res, cycles, cyco):         # cycles seen in simulations, not born at a Hopf point in range
        cycles.append(cy)
        if len(cy.lam):
            cy.plot(res, var, ax=ax)
    ax.set_xlim(lo, hi)
    style_legend(ax)
    _pub_axes(ax)
    return res, cycles


# MATLAB's default colour order ("lines"), so that both languages colour the classes the same way
_MATLAB_LINES = [(0, 0.447, 0.741), (0.85, 0.325, 0.098), (0.929, 0.694, 0.125), (0.494, 0.184, 0.556),
                 (0.466, 0.674, 0.188), (0.301, 0.745, 0.933), (0.635, 0.078, 0.184)]


def lhs_report(out, pair=(0, 1), top=10, max_envelopes=50, path=None, title=None):
    """Figures for an LHS classification, as MATLAB bk_lhs_report: class frequencies
    (the top classes), how often each codimension-1 type occurs, a scatter of two sampled parameters
    coloured by class, and the Hopf amplitude envelopes (min/max of amplitude_var) of up to
    max_envelopes cycle branches (solid stable, dotted unstable); this fourth panel is left out when no
    sample has a branch of limit cycles. More than seven classes: the colours repeat with another marker
    (circle, square, triangle, diamond), so every class has its own sign. pair = indices of the two sampled
    parameters, counted from 0 (MATLAB counts from 1). path: save the figure there (500 dpi, without titles).
    Returns the figure."""
    import matplotlib.pyplot as plt
    fig, ax = plt.subplots(2, 2, figsize=(13.5, 8.3))
    ax = ax.ravel()
    k = min(top, len(out.classes))
    ax[0].barh(range(1, k + 1), list(out.class_counts[:k])[::-1], color=_MATLAB_LINES[0])
    ax[0].set_yticks(range(1, k + 1))
    ax[0].set_yticklabels([c.replace("_", "-") for c in out.classes[:k]][::-1])
    ax[0].set_xlabel("number of samples in the class (%d samples in total)" % len(out.label))
    C = np.asarray(out.counts)
    nt = len(out.types)
    ax[1].barh(range(1, nt + 1), (C > 0).sum(axis=0)[::-1], color=_MATLAB_LINES[0])
    ax[1].set_yticks(range(1, nt + 1))
    ax[1].set_yticklabels([t.replace("_", "-") for t in out.types][::-1])
    ax[1].set_xlabel("number of samples with the bifurcation")
    X = np.asarray(out.X)
    a = min(pair[0], X.shape[1] - 1)
    b = min(pair[1] if len(pair) > 1 else pair[0], X.shape[1] - 1)
    one = (a == b)                 # one sampled parameter only: it is drawn against the sample number
    Yb = np.asarray(out.index, float) if one else X[:, b]
    for c, u in enumerate(sorted(set(out.label))):
        m = np.array([lab == u for lab in out.label])
        ax[2].plot(X[m, a], Yb[m], "os^D"[(c // 7) % 4], ms=8, color=_MATLAB_LINES[c % 7], mec="none", label=u.replace("_", "-"))
    if out.scales[a] == "log":
        ax[2].set_xscale("log")
    if not one and out.scales[b] == "log":
        ax[2].set_yscale("log")
    ax[2].set_xlabel(out.names[a]); ax[2].set_ylabel("sample number" if one else out.names[b])
    ax[2].legend(loc="center left", bbox_to_anchor=(1.02, 0.5))
    cnt = 0
    for smp in out.samples:
        for A in smp.get("amplitude") or []:
            lam = np.asarray(A["lam"], float)
            st = np.asarray(A["stable"], bool)
            for key in ("xmax", "xmin"):
                y = np.asarray(A[key], float)
                ax[3].plot(lam, np.where(st, y, np.nan), "-", color=(0.45, 0.72, 0.45), lw=2.5)
                ax[3].plot(lam, np.where(~st, y, np.nan), ":", color=(0.8, 0.3, 0.1), lw=2.5)
            cnt += 1
            if cnt >= max_envelopes:
                break
        if cnt >= max_envelopes:
            break
    ax[3].set_xlabel(out.parameter)
    ax[3].set_ylabel("min, max of %s over the limit cycle" % (out.get("amplitude_var") or "the variable"))
    if cnt:                                          # legend only for the styles that appear
        from matplotlib.lines import Line2D
        hs, ls_ = [], []
        if any(l.get_linestyle() == "-" and np.any(np.isfinite(l.get_ydata())) for l in ax[3].lines):
            hs.append(Line2D([], [], ls="-", color=(0.45, 0.72, 0.45), lw=2.5)); ls_.append("stable limit cycle")
        if any(l.get_linestyle() == ":" and np.any(np.isfinite(l.get_ydata())) for l in ax[3].lines):
            hs.append(Line2D([], [], ls=":", color=(0.8, 0.3, 0.1), lw=2.5)); ls_.append("unstable limit cycle")
        ax[3].legend(hs, ls_, loc="best")
    else:                                            # no limit cycles in any sample: no empty panel
        ax[3].remove()
        ax = ax[:3]
    from matplotlib.ticker import NullFormatter, FixedLocator, FixedFormatter
    for axis, is_log, lim_ in ((ax[2].xaxis, ax[2].get_xscale() == "log", ax[2].get_xlim()),
                               (ax[2].yaxis, ax[2].get_yscale() == "log", ax[2].get_ylim())):
        if is_log:                                   # labels on the decades only; an axis that holds less than
            axis.set_minor_formatter(NullFormatter())  # two decades: plain labels at 1, 2, 5 times a power of
            lo, hi = min(lim_), max(lim_)              # ten (the same rule as bk_savefig.m)
            if lo > 0 and np.floor(np.log10(hi) + 1e-9) - np.ceil(np.log10(lo) - 1e-9) + 1 < 2:
                k10 = np.arange(np.floor(np.log10(lo)) - 1, np.ceil(np.log10(hi)) + 2)
                v = np.sort(np.outer([1.0, 2.0, 5.0], 10.0 ** k10).ravel())
                v = v[(v >= lo * (1 - 1e-9)) & (v <= hi * (1 + 1e-9))]
                if v.size >= 2:
                    axis.set_major_locator(FixedLocator(v))
                    axis.set_major_formatter(FixedFormatter(["%g" % u for u in v]))
    for a_ in ax:
        _pub_axes(a_)
    fig.tight_layout()                               # title: kept for old calls, not drawn (no figure titles)
    fig.subplots_adjust(hspace=0.34)                 # room for the panel letters of the lower row
    if path:
        savefig(fig, path)                           # one legend below the figure: the classes and the cycle styles
    return fig


def lhs_to_csv(out, path):
    """Write an LHS classification as three CSV files in the same format as MATLAB's bk_lhs_to_csv:
    <path>.csv (one row per sample, every parameter), <path>_events.csv (one row per counted
    bifurcation point) and <path>_parameters.csv (how each parameter was set). Numbers are written
    with 10 significant digits and text in double quotes; branches are numbered from 1 in the
    events file, as in the MATLAB file (branch k of the file is res.branches[k - 1])."""
    import os
    base, ext = os.path.splitext(path)
    ext = ext or ".csv"
    f1, f2, f3 = base + ext, base + "_events" + ext, base + "_parameters" + ext

    def g(v):                                    # number with 10 significant digits; NaN and Inf written out
        v = float(v)
        return "NaN" if np.isnan(v) else (("Inf" if v > 0 else "-Inf") if np.isinf(v) else f"{v:.10g}")

    def num(v):                                  # as g; nothing for a missing value
        return "" if (v is None or v == "") else g(v)

    def nan(v):                                  # as g; NaN for a missing value
        return "NaN" if (v is None or v == "") else g(v)

    def q(t):                                    # text in double quotes
        return '"' + str(t if t is not None else "").replace('"', "'") + '"'

    with open(f1, "w", newline="\n", encoding="utf-8") as fh:
        fh.write(",".join(["index", "bif_parameter", "range_lo", "range_hi"] + list(out.par_names) + ["label"] + list(out.types)
                          + ["n_events", "max_stable", "n_isolas", "n_windows", "cycle_ends", "shape_label", "shape",
                             "error", "seconds"]) + "\n")
        for r, s in enumerate(out.samples):
            row = [str(int(s["index"])), q(out.parameter), g(out.prange[0]), g(out.prange[1])] + [g(v) for v in out.P[r]]
            row += [q(s["label"])] + [str(int(c)) for c in s["counts"]]
            row += [str(len(s["events"])), num(s["max_stable"]), num(s["n_isolas"]), num(s["n_windows"]),
                    q(";".join(s["cycle_ends"])), q(s["shape_label"]), q(s["shape"]), q(s["error"]), "%.3f" % s["seconds"]]
            fh.write(",".join(row) + "\n")
    with open(f2, "w", newline="\n", encoding="utf-8") as fh:
        fh.write("index,type,lam,branch,source,l1,period,detail\n")
        for s in out.samples:
            for e in s["events"]:
                per = e.get("period")
                if e["type"] in ("SNIPER", "HOM"):
                    per = float("inf")
                br = e.get("branch", "")
                br = "" if br in ("", None) else str(int(br) + 1)
                fh.write(",".join([str(int(s["index"])), e["type"], g(e["lam"]), br, e.get("source", ""),
                                   nan(e.get("l1")), nan(per), q(e.get("detail", ""))]) + "\n")
    with open(f3, "w", newline="\n", encoding="utf-8") as fh:
        fh.write("name,sampled,lo,hi,scale,value\n")
        fh.write(f"{out.parameter},0,{out.prange[0]:.10g},{out.prange[1]:.10g},axis,\n")
        for j, p in enumerate(out.par_names):
            keys = out.get("name_keys", out.names)
            if p in keys:
                k = keys.index(p)
                fh.write(f"{p},1,{out.ranges[k, 0]:.10g},{out.ranges[k, 1]:.10g},{out.scales[k]},\n")
            else:
                fh.write(f"{p},0,,,,{out.P[0, j]:.10g}\n" if len(out.P) else f"{p},0,,,,\n")
    return [f1, f2, f3]


# =====================================================================================================
# Export to AUTO-07P
# =====================================================================================================
def _auto_par_index(k):
    """k-th model parameter (0-based) -> AUTO PAR index, skipping 11-14 (PAR(11) is the period of
    periodic orbits; 12-14 are used by AUTO internally in some problem types)."""
    i = k + 1
    return i if i <= 10 else i + 4


def to_auto(model, name, res=None, parameter=None, second=None, parameters=None, directory=".", jac=True,
            nmx=5000, ds=None, dsmax=None, npr=0):
    """Write the model for AUTO-07P (Doedel & Oldeman): the equations file <name>.f90 (FUNC with
    the analytic Jacobian, STPNT), the constants file c.<name> (with parnames/unames, so AUTO's
    Python interface can use the model's names), and, given a diagram res, <name>_starts.json with
    one starting point per branch (isolas flagged) and a driver script <name>_auto.py.

    parameter : bifurcation parameter (default res.lam_name); it becomes PAR(1).
    second    : optional second parameter for two-parameter continuation; it becomes PAR(2).
                The other parameters follow in PAR(3..10), PAR(15...) (PAR(11) is AUTO's period).
    parameters: dict overriding parameter values (default: the values used for res).
    jac       : write the analytic Jacobian (DFDU, DFDP; JAC=1). Falls back to JAC=0 (AUTO's
                finite differences) if a derivative cannot be written in Fortran.
    Conservation laws must be eliminated in the model (declare totals as definitions), as for MatCont:
    a warning is given when res used conservation laws the model does not declare.
    Returns a dict with the file names and the parameter map {name: PAR index}."""
    import os, json
    from sympy.printing.fortran import fcode
    if res is not None and parameter is None:
        parameter = res.lam_name
    if parameter is None:
        raise ValueError("give the bifurcation parameter or a diagram res")
    parameter = model.key(parameter)
    pvals = dict(model.parameters)
    if res is not None:
        pvals.update(res.num.pars)
    for k, v in (parameters or {}).items():
        if model.key(k) not in pvals:
            raise KeyError(f"unknown parameter {k!r}")
        pvals[model.key(k)] = float(v)
    order = [parameter] + ([model.key(second)] if second else [])
    order += [p for p in model.parameters if p not in order]
    pmap = {p: _auto_par_index(k) for k, p in enumerate(order)}
    npar = max(pmap.values())
    Us = {i + 1: sp.Symbol(f"bkU_{i + 1}") for i in range(model.n)}        # printed as U(i), PAR(k)
    Ps = {k: sp.Symbol(f"bkPAR_{k}") for k in pmap.values()}
    subs = {model.symbols[v]: Us[i + 1] for i, v in enumerate(model.var_names)}
    subs.update({model.symbols[p]: Ps[pmap[p]] for p in order})
    _un = lambda txt: re.sub(r"\bbkPAR_(\d+)\b", r"PAR(\1)", re.sub(r"\bbkU_(\d+)\b", r"U(\1)", txt))
    heav = lambda a, *r: sp.Piecewise((0, a < 0), (1, True))
    rhs = [e.replace(sp.Heaviside, heav).xreplace(subs) for e in model.rhs]
    fc = lambda e, target: _un(fcode(sp.sympify(e), assign_to=sp.Symbol("bkTARGET"), source_format="free",
                                     standard=95)).replace("bkTARGET", target)
    body = [fc(e, f"F({i + 1})") for i, e in enumerate(rhs)]
    jac_lines = []
    if jac:
        try:
            for i, e in enumerate(rhs):
                for j in range(model.n):
                    dj = sp.diff(e, Us[j + 1])
                    if dj != 0:
                        jac_lines.append(fc(dj, f"DFDU({i + 1},{j + 1})"))
            dp = []
            for i, e in enumerate(rhs):
                for p in order:
                    dj = sp.diff(e, Ps[pmap[p]])
                    if dj != 0:
                        dp.append(fc(dj, f"DFDP({i + 1},{pmap[p]})"))
            if any(("DiracDelta" in l) or ("Derivative" in l) or ("Not supported" in l) for l in jac_lines + dp):
                raise ValueError("derivative not expressible in Fortran")
        except Exception:
            jac, jac_lines, dp = False, [], []
    if any("Not supported" in l for l in body):
        raise ValueError("the model uses a function that cannot be written in Fortran:\n" + "\n".join(body))
    x0 = np.nan_to_num(model.initial, nan=0.0)
    if res is not None and res.branches:
        b0 = res.branches[0]; x0 = b0.x[0]; pvals[parameter] = float(b0.lam[0])
    ind = lambda s: "\n".join("  " + l for l in s.splitlines())
    f90 = [f"!---------------------------------------------------------------------------------------------",
           f"! AUTO-07P equations file written by bifkit (to_auto) for model '{model.name}'",
           f"! states   U(i): " + ", ".join(f"{i + 1}={v}" for i, v in enumerate(model.var_names)),
           f"! parameters PAR(k): " + ", ".join(f"{k}={p}" for p, k in pmap.items()),
           f"!---------------------------------------------------------------------------------------------",
           "SUBROUTINE FUNC(NDIM,U,ICP,PAR,IJAC,F,DFDU,DFDP)",
           "  IMPLICIT NONE",
           "  INTEGER, INTENT(IN) :: NDIM, ICP(*), IJAC",
           "  DOUBLE PRECISION, INTENT(IN) :: U(NDIM), PAR(*)",
           "  DOUBLE PRECISION, INTENT(OUT) :: F(NDIM)",
           "  DOUBLE PRECISION, INTENT(INOUT) :: DFDU(NDIM,NDIM), DFDP(NDIM,*)"]
    f90 += [ind(b) for b in body]
    if jac:
        f90 += ["  IF (IJAC == 0) RETURN", "  DFDU(:,:) = 0.0d0"] + [ind(l) for l in jac_lines]
        f90 += ["  IF (IJAC == 1) RETURN", f"  DFDP(:,1:{npar}) = 0.0d0"] + [ind(l) for l in dp]
    f90 += ["END SUBROUTINE FUNC", "",
            "SUBROUTINE STPNT(NDIM,U,PAR,T)",
            "  IMPLICIT NONE",
            "  INTEGER, INTENT(IN) :: NDIM",
            "  DOUBLE PRECISION, INTENT(INOUT) :: U(NDIM), PAR(*)",
            "  DOUBLE PRECISION, INTENT(IN) :: T"]
    f90 += [f"  PAR({k}) = {_fnum(pvals[p])}" for p, k in pmap.items()]
    f90 += [f"  U({i + 1}) = {_fnum(v)}" for i, v in enumerate(x0)]
    f90 += ["END SUBROUTINE STPNT", ""]
    for sub, args in (("BCND", "NDIM,PAR,ICP,NBC,U0,U1,FB,IJAC,DBC"),
                      ("ICND", "NDIM,PAR,ICP,NINT,U,UOLD,UDOT,UPOLD,FI,IJAC,DINT"),
                      ("FOPT", "NDIM,U,ICP,PAR,IJAC,FS,DFDU,DFDP"),
                      ("PVLS", "NDIM,U,PAR")):
        f90 += [f"SUBROUTINE {sub}({args})", f"END SUBROUTINE {sub}", ""]
    os.makedirs(directory, exist_ok=True)
    feq = os.path.join(directory, f"{name}.f90")
    with open(feq, "w", encoding="utf-8") as fh:
        fh.write("\n".join(f90))
    lo, hi = (res.lam_range if res is not None else (pvals[parameter] - 1, pvals[parameter] + 1))
    span = abs(hi - lo)
    ds = ds if ds is not None else 1e-3 * span
    dsmax = dsmax if dsmax is not None else 2e-2 * span
    parnames = "{" + ", ".join(f"{k}: '{p}'" for p, k in pmap.items()) + "}"
    unames = "{" + ", ".join(f"{i + 1}: '{v}'" for i, v in enumerate(model.var_names)) + "}"
    cfile = os.path.join(directory, f"c.{name}")
    with open(cfile, "w", encoding="utf-8") as fh:
        fh.write(f"""# AUTO-07P constants written by bifkit (to_auto) for model '{model.name}'
parnames = {parnames}
unames   = {unames}
NDIM = {model.n}, IPS = 1, IRS = 0, ILP = 1
ICP = ['{parameter}']
NTST = 50, NCOL = 4, IAD = 3, ISP = 2, ISW = 1, IPLT = 0, NBC = 0, NINT = 0
NMX = {nmx}, NPR = {npr}, MXBF = 10, IID = 2, ITMX = 8, ITNW = 7, NWTN = 3, JAC = {1 if jac else 0}
EPSL = 1e-07, EPSU = 1e-07, EPSS = 1e-05
DS = {ds:.6g}, DSMIN = {1e-7 * span:.6g}, DSMAX = {dsmax:.6g}, IADS = 1
NPAR = {npar}, THL = {{11: 0.0}}, THU = {{}}
UZSTOP = {{'{parameter}': [{lo:.10g}, {hi:.10g}]}}
""")
    info = dict(equations=feq, constants=cfile, par_map=pmap, starts=None, driver=None, jac=bool(jac))
    if res is None:
        return info
    if res.conservation is not None and len(res.conservation) and not model.totals:
        warnings.warn(f"the diagram used {len(res.conservation)} conservation law(s) the model does not declare; "
                      "AUTO will see a singular Jacobian. Declare the totals as definitions and export again.")
    starts = []
    for k, b in enumerate(res.branches):
        ok = np.where(b.physical & (b.lam >= lo) & (b.lam <= hi))[0]
        if not len(ok):
            continue
        st = ok[np.asarray(b.stable)[ok]]
        if len(st):
            ok = st
        i = int(ok[len(ok) // 2])
        par = {pmap[p]: float(pvals[p]) for p in order}
        par[pmap[parameter]] = float(b.lam[i])
        n_lp = sum(1 for e in res.events if e.kind == "LP" and e.branch == k)
        ds_k = float(min(ds, max(1e-3 * abs(b.lam[i]), 1e-7 * span)))   # first step scaled to the start
        starts.append(dict(branch=k, closed=bool(b.closed), n_lp=int(n_lp), ds=ds_k, stable=bool(np.asarray(b.stable)[i]),
                           lam=float(b.lam[i]),
                           U={str(j + 1): float(v) for j, v in enumerate(b.x[i])},
                           PAR={str(kk): vv for kk, vv in par.items()},
                           lam_range=[float(b.lam[b.physical].min()), float(b.lam[b.physical].max())]))
    fst = os.path.join(directory, f"{name}_starts.json")
    with open(fst, "w", encoding="utf-8") as fh:
        json.dump(dict(model=model.name, parameter=parameter, second=model.key(second) if second else None, par_map=pmap,
                       events=[dict(kind=e.kind, lam=float(e.lam), branch=e.branch) for e in res.events],
                       starts=starts), fh, indent=1)
    drv = os.path.join(directory, f"{name}_auto.py")
    with open(drv, "w", encoding="utf-8") as fh:
        fh.write(_AUTO_DRIVER.replace("@NAME@", name).replace("@MODEL@", model.name))
    info.update(starts=fst, driver=drv)
    return info




# ----------------------------------------------------------------------------------------------
# Hardware and computational cost (core-hours) of a run, for the methods section
# ----------------------------------------------------------------------------------------------
_RUNS = []          # stack of runs in progress: dict(name, t0, par_wall, par_task, workers)


def available_cores():
    """Number of worker processes used for n_jobs = -1: the value of the environment variable
    BIFKIT_JOBS when it is set (a limit chosen by the user, for example on a shared computer),
    otherwise the number of cores this process is allowed to use (on Linux this respects taskset and
    job schedulers), otherwise the number of cores of the computer."""
    v = os.environ.get("BIFKIT_JOBS", "").strip()
    if v:
        try:
            return max(1, int(v))
        except ValueError:
            raise ValueError(f"BIFKIT_JOBS must be a whole number, got {v!r}") from None
    try:
        return max(1, len(os.sched_getaffinity(0)))
    except (AttributeError, OSError):
        return os.cpu_count() or 1


def hardware():
    """Description of the computer: host, OS, processor, physical cores, logical processors,
    memory (GB), Python and NumPy versions."""
    import platform, subprocess
    hw = dict(host=platform.node(), os=f"{platform.system()} {platform.release()}", cpu=platform.processor() or "",
              cores=None, threads=os.cpu_count(), ram_gb=None, python=platform.python_version(), numpy=np.__version__)
    def sh(cmd):
        try:
            return subprocess.run(cmd, shell=True, capture_output=True, text=True, timeout=10).stdout.strip()
        except Exception:
            return ""
    sysname = platform.system()
    if sysname == "Linux":
        hw["os"] = sh('. /etc/os-release 2>/dev/null && echo "$PRETTY_NAME"') or hw["os"]
        hw["cpu"] = sh('grep -m1 "model name" /proc/cpuinfo | cut -d: -f2') or hw["cpu"]
        c = sh("lscpu -p=core,socket 2>/dev/null | grep -v '^#' | sort -u | wc -l")
        hw["cores"] = int(c) if c.isdigit() and int(c) > 0 else None
        m = sh("grep MemTotal /proc/meminfo | awk '{print $2}'")
        hw["ram_gb"] = float(m) / 2**20 if m else None
    elif sysname == "Darwin":
        hw["os"] = "macOS " + sh("sw_vers -productVersion")
        hw["cpu"] = sh("sysctl -n machdep.cpu.brand_string") or hw["cpu"]
        c = sh("sysctl -n hw.physicalcpu"); hw["cores"] = int(c) if c.isdigit() else None
        m = sh("sysctl -n hw.memsize"); hw["ram_gb"] = float(m) / 2**30 if m else None
    elif sysname == "Windows":
        hw["cpu"] = sh('powershell -NoProfile -Command "(Get-CimInstance Win32_Processor).Name"') or hw["cpu"]
        c = sh('powershell -NoProfile -Command "(Get-CimInstance Win32_Processor | Measure-Object NumberOfCores -Sum).Sum"')
        hw["cores"] = int(c) if c.isdigit() else None
        m = sh('powershell -NoProfile -Command "(Get-CimInstance Win32_ComputerSystem).TotalPhysicalMemory"')
        hw["ram_gb"] = float(m) / 2**30 if m.isdigit() else None
    if hw["cores"] is None:
        hw["cores"] = hw["threads"]
    return hw


_C_STABLE, _C_UNSTABLE, _C_BP = (0, 0.447, 0.741), (0.85, 0.1, 0.1), (0, 0.6, 0)   # as MATLAB bk_plot


def publication_style():
    """Publication style for every Matplotlib figure of bifkit (one place for all scripts and notebooks):
    full box, axes and ticks 1.5 pt, ticks outside, light grid, thick lines, sans-serif 13-15 pt,
    framed legends, and figures saved at 500 dpi with a tight bounding box. It is switched on when
    bifkit is imported (set the environment variable BIFKIT_NO_STYLE=1 to keep Matplotlib's defaults)
    and again by run_start()."""
    try:
        import matplotlib as mpl
        mpl.rcParams.update({
            "axes.linewidth": 1.5, "axes.edgecolor": "black", "axes.grid": True, "axes.axisbelow": True,
            "axes.spines.top": True, "axes.spines.right": True,
            "grid.color": "0.87", "grid.linewidth": 0.75, "grid.alpha": 1.0,   # as MATLAB (GridAlpha 0.15, 0.75 pt)
            "lines.linewidth": 2.5, "lines.markersize": 7,
            "xtick.direction": "out", "ytick.direction": "out",
            "xtick.major.width": 1.5, "ytick.major.width": 1.5, "xtick.minor.width": 1.0,
            "ytick.minor.width": 1.0, "xtick.major.size": 5, "ytick.major.size": 5,
            "xtick.labelsize": 13, "ytick.labelsize": 13,
            "font.size": 13, "font.weight": "normal", "font.family": "sans-serif",
            "font.sans-serif": ["Arial", "Liberation Sans", "Helvetica", "DejaVu Sans"],   # Liberation Sans has the letter widths of Arial
            "axes.labelsize": 14.3, "axes.titlesize": 14.3, "axes.labelweight": "normal",   # MATLAB: 13 pt x 1.1
            "axes.titleweight": "normal",
            "legend.fontsize": 12, "legend.frameon": True, "legend.framealpha": 1.0,
            "legend.edgecolor": "0.15", "legend.fancybox": False,   # as MATLAB: opaque legend, dark thin box
            "savefig.dpi": 500, "savefig.bbox": "tight", "savefig.pad_inches": 0.05})
    except Exception:
        pass


def _plain_tick_labels(ax):
    """Tick labels of linear axes without trailing zeros (0, 0.5, 1 and not 0.0, 0.5, 1.0), as MATLAB
    writes them. Only the default number format is replaced; a format set by the user is kept."""
    from matplotlib.ticker import ScalarFormatter

    class _Plain(ScalarFormatter):
        def __call__(self, x, pos=None):
            t = super().__call__(x, pos)
            if "." in t and "e" not in t.lower():
                t = t.rstrip("0").rstrip(".")
                if t in ("-0", "\u22120"):
                    t = "0"
            return t

    for axis in (ax.xaxis, ax.yaxis):
        if axis.get_scale() == "linear" and type(axis.get_major_formatter()) is ScalarFormatter:
            axis.set_major_formatter(_Plain())


def _pub_axes(ax):
    """The same publication style on one existing axes (full box, ticks outside, light grid)."""
    try:
        _plain_tick_labels(ax)
        for sp in ax.spines.values():
            sp.set_visible(True); sp.set_linewidth(1.5); sp.set_color("black")
        ax.tick_params(which="major", direction="out", width=1.5, length=5, labelsize=13)
        ax.tick_params(which="minor", direction="out", width=1.0)
        ax.grid(True, color="0.87", linewidth=0.75)
        ax.set_axisbelow(True)
        for t in ax.get_xticklabels() + ax.get_yticklabels():
            t.set_fontweight("normal")
        ax.xaxis.label.set_fontweight("normal"); ax.yaxis.label.set_fontweight("normal")
        ax.title.set_fontweight("normal")
    except Exception:
        pass


if not os.environ.get("BIFKIT_NO_STYLE"):       # one figure style for every script that imports bifkit
    publication_style()


# ----------------------------------------------------------------------------------------------
# Folders of an example and figure output: the same layout in MATLAB and Python
# ----------------------------------------------------------------------------------------------
_STYLE_KEY = [("bk:stable", "stable steady state"), ("bk:unstable", "unstable steady state"),
              ("bk:nonphysical", "non-physical steady state"), ("bk:LP", "LP (fold)"), ("bk:HB", "HB (Hopf)"),
              ("bk:BP", "BP (branch point)"), ("bk:cycle_stable", "stable limit cycle (min, max)"),
              ("bk:cycle_unstable", "unstable limit cycle (min, max)"),
              ("bk:cycle_nonphysical", "non-physical limit cycle (min, max)"), ("bk:LPC", "LPC (fold of cycles)"),
              ("bk:PD", "PD (period doubling)"), ("bk:NS", "NS (torus)")]


class ExampleFolders(dict):
    """Folders of one example (bk.example): a dict with attribute access (data, figures, logs, group, name, root)."""
    def __getattr__(self, k):
        try:
            return self[k]
        except KeyError:
            raise AttributeError(k)

    def file(self, kind, fname):
        """Path of a file in one of the folders: P.file("data", "x.csv"). The folder is created here, when
        it is first needed (an example without figures leaves no empty figures folder)."""
        os.makedirs(self[kind], exist_ok=True)
        return os.path.join(self[kind], fname)


def style_legend(ax, loc="best", **kw):
    """Legend that lists only the line styles and markers that appear on ax (drawn by Result.plot and
    Cycles.plot), followed by the entries that were given a label. Returns the legend, or None when
    there is nothing to list."""
    from matplotlib.lines import Line2D
    handles, labels = [], []
    x0, x1 = sorted(ax.get_xlim()); y0, y1 = sorted(ax.get_ylim())

    def shown(a):                                   # some point of the artist lies inside the axes
        try:
            x, y = np.asarray(a.get_xdata(), float).ravel(), np.asarray(a.get_ydata(), float).ravel()
            return bool(np.any(np.isfinite(x) & np.isfinite(y) & (x >= x0) & (x <= x1) & (y >= y0) & (y <= y1)))
        except Exception:
            return True
    for gid, text in _STYLE_KEY:
        arts = [a for a in ax.lines if a.get_gid() == gid and shown(a)]
        if not arts:
            continue
        a = arts[0]
        cols = {tuple(np.round(__import__("matplotlib").colors.to_rgba(b.get_color()), 3)) for b in arts}
        col = a.get_color() if len(cols) == 1 else "0.25"         # several colours (overlaid variables): neutral grey
        handles.append(Line2D([], [], color=col, ls=a.get_linestyle(), lw=a.get_linewidth(), marker=a.get_marker(),
                              ms=a.get_markersize(), mfc=a.get_markerfacecolor() if len(cols) == 1 else col,
                              mec=a.get_markeredgecolor() if len(cols) == 1 else col))
        labels.append(text)
    h2, l2 = ax.get_legend_handles_labels()
    for h, l in zip(h2, l2):
        if l and not l.startswith("_") and l not in labels:
            handles.append(h); labels.append(l)
    if not handles:
        return None
    return ax.legend(handles, labels, loc=loc, **kw)


def output(num, name, X, lam):
    """Values of a variable, definition, aux output or the parameter itself at the states X (one state per
    row) and the parameter values lam (one per row, or one number). `num` is the numeric layer of a result,
    res.num. The same call as bk_output(res.num, name, X, lam) in MATLAB."""
    return num.output(name, X, lam)


def expr_handle(model, expr):
    """Function h(X, P=None) that gives the value of an expression of the model, or of one of its
    definitions (given by name), at the states X (one state per row, or one state). P is a dictionary of
    parameter values; parameters that are not in P keep the values of the model. The same job as
    bk_expr_handle(model, expr) in MATLAB."""
    name = model.key(str(expr))
    if name in model.def_full:
        e = model.def_full[name]
    else:
        symbols = dict(model.symbols)
        known = set(symbols)
        e = _sympify(name, symbols, model.functions)
        new_names = sorted(set(symbols) - known)
        if new_names:
            raise ValueError(f"unknown name(s) in the expression {expr!r}: {new_names}")
        e = _expand_defs(e, {model.symbols[k]: v for k, v in model.def_full.items()})
    xs = [model.symbols[v] for v in model.var_names]
    pnames = list(model.parameters)
    fn = sp.lambdify((xs, [model.symbols[k] for k in pnames]), _real_nonsmooth(e), modules=_NUMPY_MODS)

    def h(X, P=None):
        vals = dict(model.parameters)
        for k, v in (P or {}).items():
            k2 = model.key(k)
            if k2 not in vals:
                raise KeyError(f"unknown parameter {k!r}")
            vals[k2] = float(v)
        pv = [vals[k] for k in pnames]
        X2 = np.atleast_2d(np.asarray(X, float))
        y = np.array([float(fn(list(x), pv)) for x in X2])
        return y if np.ndim(X) > 1 else float(y[0])
    return h


def bifkit_root():
    """Folder that holds data/, figures/ and logs/: the folder that holds the bifkit folder (the python/ folder of the
    package), or the folder named by the environment variable BIFKIT_OUT."""
    return os.path.abspath(os.environ.get("BIFKIT_OUT") or os.path.dirname(os.path.dirname(os.path.abspath(__file__))))


def example(group, name, console=True, log=None):
    """Folders of one example, created when missing, with no path to edit and no cd needed:
        P = bk.example("tutorial", "step01_fold_switch")
        P.data    = <root>/data/tutorial/step01_fold_switch
        P.figures = <root>/figures/tutorial/step01_fold_switch
        P.logs    = <root>/logs/tutorial/step01_fold_switch
    <root> is bifkit_root(). P.file("data", "x.csv") joins a file name and creates the folder when missing. console=True (default) also saves
    everything the script prints in P.logs/<name>.txt and adds a row to <root>/logs/runtime_report.csv
    when the script ends (as MATLAB bk_example). Worker processes started by the script do not log. A script
    may call bk.example several times, one example after another: each call ends the log of the one before.
    log="step": for an example made by several scripts (each one names its step): the console output goes to
    P.logs/<name>_<step>.txt, so that one script does not replace the log of another."""
    import atexit, multiprocessing
    root = bifkit_root()
    P = ExampleFolders(group=group, name=name, root=root)
    for k in ("data", "figures", "logs"):          # created when first used (P.file, bk.savefig, console log)
        P[k] = os.path.join(root, k, group, name)
    run = name + ("_" + log if log else "")
    if console and multiprocessing.current_process().name == "MainProcess" and not any(r["name"] == run for r in _RUNS):
        if len(_RUNS) == 1 and _RUNS[0].get("example"):      # a script that runs several examples one after
            run_report(_RUNS[0]["name"], os.path.join(root, "logs"))   # another: the earlier one ends here
        top = not _RUNS
        run_start(run)
        _RUNS[-1]["example"] = True
        if top and _CONSOLE:
            _CONSOLE["dest"] = os.path.join(P["logs"], run + ".txt")
        atexit.register(run_report, run, os.path.join(root, "logs"))
    return P


def panel_label(ax, text):
    """Short label of one panel of a figure with several panels, e.g. "(a)" or "Fig 2A", written in bold
    above and just left of the top-left corner of the axes (outside the plot area, so that it covers no
    curve and no axis exponent). It replaces
    panel titles: what each panel shows is given in the caption or in the console log."""
    # 4 points left of the corner and 9 points above it, so that it stays clear of the top tick label
    return ax.annotate(text, xy=(0, 1), xycoords="axes fraction", xytext=(-4, 9), textcoords="offset points",
                       fontsize=11, fontweight="bold", va="bottom", ha="right", gid="bk:panel", annotation_clip=False)


def _panels(fig):
    """The panels of a figure, in the order they were made: its axes without colourbars, without the axes
    of the shared legend, without twins of an earlier panel and without empty places of the grid (axes
    that are hidden, or switched off with nothing drawn in them)."""
    out, seen = [], []
    for ax in fig.axes:
        if ax.get_label() in ("<colorbar>", "bk:legendhost"):
            continue
        if not ax.get_visible() or (not ax.axison and not (ax.lines or ax.collections or ax.images
                                                           or ax.patches or ax.texts or ax.tables)):
            continue
        b = tuple(np.round(ax.get_position().bounds, 4))
        if b in seen:
            continue
        seen.append(b); out.append(ax)
    return out


def _shared_legend(fig, panels=None):
    """One legend for the whole figure, outside the axes and below them (as bkx_shared_legend.m). Removes the
    legends of the panels and an earlier shared legend. Returns the legend, or None when there is nothing to list."""
    import matplotlib
    from matplotlib.lines import Line2D
    panels = _panels(fig) if panels is None else panels
    for old in [l for l in fig.legends if l.get_gid() == "bk:legend"]:
        old.remove()
    handles, labels = [], []

    def shown(ax, a):                               # some point of the artist lies inside the axes
        try:
            x0, x1 = sorted(ax.get_xlim()); y0, y1 = sorted(ax.get_ylim())
            x, y = np.asarray(a.get_xdata(), float).ravel(), np.asarray(a.get_ydata(), float).ravel()
            return bool(np.any(np.isfinite(x) & np.isfinite(y) & (x >= x0) & (x <= x1) & (y >= y0) & (y <= y1)))
        except Exception:
            return True
    for gid, text in _STYLE_KEY:
        arts = [a for ax in panels for a in ax.lines if a.get_gid() == gid and shown(ax, a)]
        if not arts:
            continue
        a = arts[0]
        cols = {tuple(np.round(matplotlib.colors.to_rgba(b.get_color()), 3)) for b in arts}
        col = a.get_color() if len(cols) == 1 else "0.25"         # several colours (overlaid variables): neutral grey
        handles.append(Line2D([], [], color=col, ls=a.get_linestyle(), lw=a.get_linewidth(), marker=a.get_marker(),
                              ms=a.get_markersize(), mfc=a.get_markerfacecolor() if len(cols) == 1 else col,
                              mec=a.get_markeredgecolor() if len(cols) == 1 else col))
        labels.append(text)
    for ax in panels:
        old = ax.get_legend()
        if old is not None:
            h2 = list(getattr(old, "legend_handles", None) or getattr(old, "legendHandles", []))
            l2 = [t.get_text() for t in old.get_texts()]
            old.remove()
        else:
            h2, l2 = ax.get_legend_handles_labels()
        for h, l in zip(h2, l2):
            if l and not l.startswith("_") and l not in labels:
                handles.append(h); labels.append(l)
    if not handles:
        return None
    fig.canvas.draw()
    wfig = fig.bbox.width
    y0 = -0.01                                      # top of the legend: below the figure and below every axis label
    try:
        rend = fig.canvas.get_renderer()
        low = min(ax.get_tightbbox(rend).y0 for ax in fig.axes if ax.get_visible())
        y0 = min(y0, low / fig.bbox.height - 0.01)
    except Exception:
        pass
    lg = None
    for rows in range(1, len(handles) + 1):         # as few rows as fit the width of the figure
        if lg is not None:
            lg.remove()
        ncol = int(np.ceil(len(handles) / rows))
        lg = fig.legend(handles, labels, loc="upper center", bbox_to_anchor=(0.5, y0), ncol=ncol, frameon=True)
        lg.set_gid("bk:legend")
        fig.canvas.draw()
        if lg.get_window_extent().width <= 0.98 * wfig or ncol == 1:
            break
    return lg


_MAX_PIXELS = 3400     # largest width of a saved figure in pixels: 6.8 inch (journal page width) at 500 dpi


def _plain_text(s):
    """A figure text as plain text for the console log: the marks of the mathematical typesetting
    ($, _{..}, ^{..}, backslash names) are taken out, so 'lam$_{end}$' is printed as 'lam_end'
    (the same text as MATLAB bk_savefig prints)."""
    import re
    s = str(s).replace("$", "")
    s = re.sub(r"([_^])\{([^{}]*)\}", r"\1\2", s)
    s = s.replace("\\_", "_")
    return re.sub(r"\\([A-Za-z]+)", r"\1", s)


def savefig(fig, where, suffix="", legend=True, dpi=500, close=False):
    """Save a figure by the rules of the package: 500 dpi, no title (the file name and its
    folder identify the figure), and on every axes drawn by Result.plot / Cycles.plot a legend that lists
    only the styles that appear (legend=False: leave the legends as they are). There is ONE legend for the
    whole figure, outside the axes and below them, so that it never covers a curve (_shared_legend): the styles of Result.plot / Cycles.plot that appear in at least one panel, then the entries
    of the legends the panels had and the labelled lines of panels without a legend. The file is cropped
    to the drawing (as MATLAB exportgraphics). A figure wider than 6.8 inch (a journal page) is saved
    3400 pixels wide, which is 500 dpi when it is printed at full page width.
    where: the folders of an example (bk.example): the file is <figures>/<name>[_suffix].png; or a path.
    Titles: a title is removed before saving and printed (so it is kept in the console log). In a figure
    with several panels each panel that had a title gets a letter, (a), (b), ..., above its top-left
    corner (panel_label), and the letters are printed with the titles they replace (as MATLAB bk_savefig).
    Returns the path."""
    import matplotlib.pyplot as plt
    if isinstance(where, str):
        path = where
    else:
        path = os.path.join(where["figures"], where["name"] + ("_" + suffix if suffix else "") + ".png")
    os.makedirs(os.path.dirname(os.path.abspath(path)), exist_ok=True)
    base = os.path.splitext(os.path.basename(path))[0]
    try:
        if getattr(fig, "_suptitle", None) is not None:
            if fig._suptitle.get_text().strip():
                print(f"figure {base}: {_plain_text(' | '.join(fig._suptitle.get_text().split(chr(10))))}")
            fig._suptitle.set_text("")
    except Exception:
        pass
    panels = _panels(fig)
    for ax in fig.axes:
        tt = " | ".join(t.strip() for t in (ax.get_title(loc=k).replace("\n", " | ") for k in ("left", "center", "right")) if t.strip())
        ax.set_title(""); ax.set_title("", loc="left"); ax.set_title("", loc="right")
        lab = ""
        if len(panels) > 1 and ax in panels and not any(t.get_gid() == "bk:panel" for t in ax.texts):
            lab = "(%s)" % chr(ord("a") + panels.index(ax) % 26)
            panel_label(ax, lab)
        if tt:
            tt = _plain_text(tt)
            print(f"figure {base}, panel {lab}: {tt}" if lab else f"figure {base}: {tt}")
    if legend:
        try:
            _shared_legend(fig, panels)
        except Exception as err:                       # the figure is saved in any case
            warnings.warn(f"savefig: legend not adjusted ({err})")
    # a figure wider than a journal page (6.8 inch) is saved 3400 pixels wide, which is 500 dpi when
    # it is printed at full page width; narrower figures are saved at dpi (the same rule as bk_savefig.m)
    # (the width is that of the saved file: the drawing with legend and panel letters, after cropping)
    width = fig.get_size_inches()[0]
    try:
        width = fig.get_tightbbox(fig.canvas.get_renderer()).width + 2 * 0.05
    except Exception:
        pass
    dpi = min(dpi, _MAX_PIXELS / max(width, 1e-6))
    fig.savefig(path, dpi=dpi, bbox_inches="tight", pad_inches=0.05)   # cropped to the drawing, legend and panel letters included
    for _ in range(3):                                     # the width of the saved file is checked (as bk_savefig.m):
        try:                                               # a png file wider than 3400 pixels is saved again at a lower dpi
            with open(path, "rb") as fh:
                head = fh.read(24)
            wpx = int.from_bytes(head[16:20], "big") if head[1:4] == b"PNG" else 0
        except Exception:
            wpx = 0
        if wpx <= _MAX_PIXELS:
            break
        dpi = min(dpi * _MAX_PIXELS / wpx, dpi - 0.5)
        fig.savefig(path, dpi=dpi, bbox_inches="tight", pad_inches=0.05)
    fig._bk_saved = True                                   # savefigs skips it
    if close:
        plt.close(fig)
    return path


def savefigs(where, suffix="", **kw):
    """Save every open figure that was not saved yet, in the figures folder of an example (where from
    bk.example), by the rules of savefig. For figures made inside functions. Files: <name>_fig1.png,
    <name>_fig2.png, ... in the order the figures were made; with suffix='report': one new figure
    <name>_report.png, several <name>_report_1.png, _2, ... Extra arguments go to savefig. Returns the
    paths (as MATLAB bk_savefigs)."""
    import matplotlib.pyplot as plt
    figs = [plt.figure(n) for n in plt.get_fignums()]
    figs = [f for f in figs if not getattr(f, "_bk_saved", False)]
    files = []
    for i, f in enumerate(figs, 1):
        s = "fig%d" % i if not suffix else (suffix if len(figs) == 1 else "%s_%d" % (suffix, i))
        files.append(savefig(f, where, s, **kw))
    return files


def _runlog_add(wall, task, workers):
    for r in _RUNS:
        r["par_wall"] += wall; r["par_task"] += task; r["workers"] = max(r["workers"], workers)


class _Tee:
    """Writes to the terminal and to the console log of a run (as MATLAB's diary)."""
    def __init__(self, stream, fh):
        self.stream, self.fh = stream, fh
    def write(self, s):
        try:
            self.fh.write(s); self.fh.flush()
        except Exception:
            pass
        return self.stream.write(s)
    def flush(self):
        self.stream.flush()
    def __getattr__(self, a):
        return getattr(self.stream, a)


_CONSOLE_ATEXIT = []
_CONSOLE = {}      # console log of the top-level run: temporary file, saved streams


def _console_close(directory=None, complete=True):
    """Stop copying the output and move the console log to <directory>/console/ (default ./runtime_logs)."""
    import sys, shutil
    c = _CONSOLE.copy(); _CONSOLE.clear()
    if not c:
        return
    sys.stdout, sys.stderr = c["out"], c["err"]
    try:
        c["fh"].close()
        if c.get("dest"):                       # an example (bk.example): logs/<group>/<name>/<name>.txt
            d = os.path.dirname(c["dest"]); base = c["dest"][:-4]
            os.makedirs(d, exist_ok=True)
            for old in (base + ".txt", base + "_incomplete.txt"):      # the log of the latest run only
                if os.path.exists(old):
                    os.remove(old)
            f = base + ("" if complete else "_incomplete") + ".txt"
        else:
            d = os.path.normpath(os.path.join(directory or os.path.join(os.getcwd(), "runtime_logs"), "console"))
            os.makedirs(d, exist_ok=True)
            f = os.path.join(d, "%s_%s%s.txt" % (c["name"], c["stamp"], "" if complete else "_incomplete"))
        shutil.move(c["tmp"], f)
        print("console output of %s saved in %s" % (c["name"], f))
    except Exception as e:
        warnings.warn(f"could not save the console output ({e})")


def run_start(name):
    """Start timing a script for the hardware and core-hour report; end it with run_report(name).
    Also switches on the publication figure style (publication_style). A top-level run also saves
    everything it prints to <directory>/console/<name>_<date-time>.txt, where directory is the one
    given to run_report (as MATLAB's bk_runstart); a run that stops with an error
    leaves ./runtime_logs/console/<name>_<date-time>_incomplete.txt."""
    import sys, tempfile, datetime, atexit
    publication_style()
    _RUNS.append(dict(name=name, t0=__import__("time").time(), par_wall=0.0, par_task=0.0, workers=0))
    if len(_RUNS) == 1 and not _CONSOLE:
        try:
            fd, tmp = tempfile.mkstemp(prefix="bifkit_console_", suffix=".txt")
            fh = os.fdopen(fd, "w", encoding="utf-8")
            _CONSOLE.update(name=name, tmp=tmp, fh=fh, out=sys.stdout, err=sys.stderr,
                            stamp=datetime.datetime.now().strftime("%Y%m%d_%H%M%S"))
            sys.stdout, sys.stderr = _Tee(sys.stdout, fh), _Tee(sys.stderr, fh)
            if not _CONSOLE_ATEXIT:
                atexit.register(lambda: _console_close(complete=False)); _CONSOLE_ATEXIT.append(1)
        except Exception:
            _CONSOLE.clear()


def run_report(name, directory=None, quiet=False):
    """End the run started by run_start(name): prints wall-clock time, workers and core-hours and
    appends a row to <directory>/runtime_report.csv (default: ./runtime_logs). Core time = serial
    wall-clock time (one core) + the summed task times of every parallel loop inside the run."""
    import csv, datetime
    k = max((i for i, r in enumerate(_RUNS) if r["name"] == name), default=None)
    if k is None:
        return None
    r = _RUNS[k]; level = k + 1; del _RUNS[k:]
    wall = __import__("time").time() - r["t0"]
    serial = max(wall - r["par_wall"], 0.0)
    core_h = (serial + r["par_task"]) / 3600
    hw = hardware()
    if not quiet:
        par = f"{r['workers']} workers" if r["workers"] else "serial"
        print(f"[cost] {name}: {wall:.1f} s wall clock on {hw['cpu']} ({hw['cores']} cores, "
              f"{(hw['ram_gb'] or 0):.0f} GB RAM, Python {hw['python']}), {par}; {core_h:.4g} core-hours")
    try:
        d = directory or os.path.join(os.getcwd(), "runtime_logs")
        os.makedirs(d, exist_ok=True)
        f = os.path.join(d, "runtime_report.csv"); new = not os.path.exists(f)
        with open(f, "a", newline="", encoding="utf-8") as fh:
            w = csv.writer(fh)
            if new:
                w.writerow(["date", "run", "level", "wall_s", "workers", "core_hours", "serial_s", "parallel_wall_s",
                            "parallel_task_s", "host", "os", "cpu", "cores", "threads", "ram_gb", "python", "numpy"])
            w.writerow([datetime.datetime.now().strftime("%Y-%m-%d %H:%M:%S"), name, level, f"{wall:.3f}", r["workers"],
                        f"{core_h:.6f}", f"{serial:.3f}", f"{r['par_wall']:.3f}", f"{r['par_task']:.3f}", hw["host"],
                        hw["os"], hw["cpu"], hw["cores"], hw["threads"], f"{(hw['ram_gb'] or 0):.1f}", hw["python"], hw["numpy"]])
    except OSError as e:
        warnings.warn(f"could not write the runtime report ({e})")
    if level == 1:
        _console_close(directory)
    return dict(name=name, wall=wall, workers=r["workers"], core_hours=core_h, hardware=hw, level=level)


def runtime_summary(directory=None):
    """Table of the latest top-level run of each script in runtime_report.csv and a methods paragraph;
    also written to runtime_summary.txt in the same folder."""
    import csv
    d = directory or os.path.join(os.getcwd(), "runtime_logs")
    rows = [r for r in csv.DictReader(open(os.path.join(d, "runtime_report.csv"), encoding="utf-8")) if r["level"] == "1"]
    last = {}
    for r in rows:
        last[r["run"]] = r
    T = list(last.values())
    hms = lambda t: (f"{int(t // 3600)}h {int(t % 3600 // 60):02d}min" if t >= 3600 else
                     f"{int(t // 60)}min {t % 60:02.0f}s" if t >= 60 else f"{t:.1f}s")
    L = [f"{'run':36s} {'wall clock':>12s} {'workers':>8s} {'core-hours':>12s}"]
    for r in T:
        L.append(f"{r['run']:36s} {hms(float(r['wall_s'])):>12s} {int(r['workers']):8d} {float(r['core_hours']):12.4g}")
    tot_w = sum(float(r["wall_s"]) for r in T); tot_c = sum(float(r["core_hours"]) for r in T)
    L.append(f"{'total':36s} {hms(tot_w):>12s} {'':8s} {tot_c:12.4g}")
    big = max(T, key=lambda r: float(r["core_hours"]))
    W = max(int(r["workers"]) for r in T)
    L += ["", "Methods paragraph (edit as needed):",
          f"All computations were run on a computer with {big['cpu']} ({big['cores']} cores, {big['threads']} logical "
          f"processors) and {float(big['ram_gb']):.0f} GB RAM ({big['os']}), with Python {big['python']} and NumPy "
          f"{big['numpy']}. " + (f"The loops over parameter sets are embarrassingly parallel and were run on {W} worker "
          f"processes. " if W else "All runs used one core. ") + f"In total the {len(T)} scripts used {tot_c:.3g} core-hours ({hms(tot_w)} wall clock); the largest, "
          f"{big['run']}, used {float(big['core_hours']):.3g} core-hours ({hms(float(big['wall_s']))} wall clock"
          + (f" on {big['workers']} workers)." if int(big['workers']) else ").")]
    txt = "\n".join(L)
    print(txt)
    open(os.path.join(d, "runtime_summary.txt"), "w", encoding="utf-8").write(txt + "\n")
    return T

# The AUTO-07P driver written next to the exported model. The MATLAB exporter (bk_to_auto) writes the
# same text, so one driver serves both implementations.
_AUTO_DRIVER = '''"""AUTO-07P driver written by bifkit (to_auto / bk_to_auto) for model '@MODEL@'.

Run inside AUTO's Python environment (AUTO_DIR set, $AUTO_DIR/python on PYTHONPATH), e.g.
    python3 @NAME@_auto.py            or, in AUTO's shell:  auto @NAME@_auto.py
Every branch bifkit found is continued from its starting point, including isolas and detached
branches that a single AUTO run started from STPNT would not reach. Then, if a second parameter was
exported, the first fold is continued in two parameters, and limit cycles are continued from the
first Hopf point. Results: b./s./d.@NAME@ (branches), @NAME@_LP2 (fold curve), @NAME@_LC (cycles).
"""
import json
import auto

NAME = "@NAME@"
S = json.load(open(NAME + "_starts.json"))
P1, P2 = S["parameter"], S.get("second")


def branch(k, **kw):
    """Continue branch k of the bifkit diagram; returns an AUTO bifurcation diagram. An open branch
    is continued in both directions to the ends of the range. A closed branch (isola) is continued
    once around: in one direction until it has passed all its folds and reached the next one again
    (STOP at fold number n_lp + 1), so the curve is not traversed repeatedly."""
    s = S["starts"][k]
    U = {int(i): v for i, v in s["U"].items()}
    PAR = {int(i): v for i, v in s["PAR"].items()}
    kw.setdefault("DS", s["ds"])
    if s["closed"] and s["n_lp"] > 0:
        return auto.run(e=NAME, c=NAME, U=U, PAR=PAR, STOP=["LP%d" % (s["n_lp"] + 1)], **kw)
    fw = auto.run(e=NAME, c=NAME, U=U, PAR=PAR, **kw)
    kw["DS"] = -kw["DS"]
    bw = auto.run(e=NAME, c=NAME, U=U, PAR=PAR, **kw)
    return fw + bw


def fold_curve(lp, nmx=2000):
    """Continue a fold (an 'LP' solution of a diagram) in (P1, P2), both directions. Stops where P2
    reaches 0 or 100 times its value at the fold, or after nmx steps (closed fold curves)."""
    stop = {P2: [0.0, 100 * abs(lp[P2])]}
    c = auto.run(lp, ICP=[P1, P2], ISW=2, ILP=0, ISP=0, NMX=nmx, UZSTOP=stop)
    return c + auto.run(lp, ICP=[P1, P2], ISW=2, ILP=0, ISP=0, NMX=nmx, UZSTOP=stop, DS="-")


def hopf_curve(hb, nmx=2000):
    """Continue a Hopf point (an 'HB' solution) in (P1, P2), both directions."""
    stop = {P2: [0.0, 100 * abs(hb[P2])]}
    c = auto.run(hb, ICP=[P1, P2], ISW=2, ILP=0, ISP=0, NMX=nmx, UZSTOP=stop)
    return c + auto.run(hb, ICP=[P1, P2], ISW=2, ILP=0, ISP=0, NMX=nmx, UZSTOP=stop, DS="-")


def cycles(hb, nmx=200):
    """Continue the limit cycles born at a Hopf point (an 'HB' solution); the period is PAR(11)."""
    return auto.run(hb, IPS=2, ICP=[P1, 11], ISW=1, NMX=nmx, UZSTOP={})


if __name__ == "__main__":
    diagram = None
    for k in range(len(S["starts"])):
        b = branch(k)
        diagram = b if diagram is None else diagram + b
    diagram = auto.relabel(diagram)
    auto.save(diagram, NAME)
    seen = set()
    for lab in diagram("LP") + diagram("HB"):
        key = (lab["TY name"], round(lab[P1], 8))
        if key not in seen:
            seen.add(key)
            print(lab["TY name"], P1, "=", lab[P1])
    if P2 and diagram("LP"):
        auto.save(fold_curve(diagram("LP")[0]), NAME + "_LP2")
    if diagram("HB"):
        auto.save(cycles(diagram("HB")[0]), NAME + "_LC")
'''


def _fnum(v):
    """A double-precision Fortran literal."""
    s = f"{float(v):.17g}"
    if "e" in s or "E" in s:
        m, e = s.lower().split("e")
        if "." not in m:
            m += ".0"
        return f"{m}d{int(e)}"
    if "." not in s:
        s += ".0"
    return s + "d0"


def main(argv=None):
    import argparse
    ap = argparse.ArgumentParser(description="Steady-state bifurcation diagram of an ODE model (XPP .ode, SBML .xml/.sbml or bifkit text file).")
    ap.add_argument("model", help="XPPAUT .ode file, SBML file (.xml or .sbml) or text file with x' = ... lines")
    ap.add_argument("--sbml-events", choices=["error", "ignore"], default="error",
                    help="SBML models with events: refuse (default) or drop the events")
    ap.add_argument("--par", required=True, help="bifurcation parameter")
    ap.add_argument("--range", nargs=2, type=float, required=True, metavar=("MIN", "MAX"))
    ap.add_argument("--plot", nargs="*", default=None, help="variables/definitions to plot (default: last variable)")
    ap.add_argument("--set", nargs="*", default=[], help="parameter overrides, e.g. k2=0.038")
    ap.add_argument("--constraints", default="", help="comma-separated definitions that must be >= 0 (e.g. free species)")
    ap.add_argument("--log", action="store_true", help="log-scale parameter axis")
    ap.add_argument("--out", default=None, help="output prefix (png and csv)")
    a = ap.parse_args(argv)
    if a.model.lower().endswith(".ode"):
        model = Model.from_xpp(a.model)
    elif a.model.lower().endswith((".xml", ".sbml")):
        model = Model.from_sbml(a.model, events=a.sbml_events)
    else:
        model = Model.from_text(open(a.model, encoding="utf-8").read(), name=a.model)
    pars = {k: float(v) for k, v in (kv.split("=") for kv in a.set)}
    cons = [c for c in a.constraints.split(",") if c]
    res = bifurcation(model, a.par, tuple(a.range), parameters=pars, constraints=cons or None,
                      log_parameter=True if a.log else None)
    res.summary()
    out = a.out or a.model.rsplit(".", 1)[0] + "_" + a.par
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    vars_ = a.plot or [model.var_names[-1]]
    fig, axs = plt.subplots(1, len(vars_), figsize=(5.5 * len(vars_), 4.2), squeeze=False)
    for ax, v in zip(axs[0], vars_):
        res.plot(v, ax=ax, logx=a.log)
    fig.tight_layout()
    savefig(fig, out + ".png")
    res.to_csv(out + ".csv")
    print(f"written: {out}.png, {out}.csv, {out}_events.csv")


if __name__ == "__main__":
    main()
