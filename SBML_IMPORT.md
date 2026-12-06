# SBML import

bifkit 1.0.0 reads SBML files (Level 2 Versions 1-5 and Level 3 Versions 1-2, core only), for
example models from BioModels. The file is translated into bifkit's text model format, and the
text is read as usual. No extra package or toolbox is needed.

Python and MATLAB use the same rules. The MATLAB test checks that MATLAB makes the same text as
Python for every test file (numbers compared as numbers). The MATLAB test has 245 checks and the
Python test 251 (the Python test has 6 more checks, on the warnings).

bifkit reads a **subset** of SBML: models whose equations are ordinary differential equations that
do not depend on time, with fixed compartments. Each case outside this subset that bifkit checks
(the list below) is refused with a message that says why. bifkit does not validate everything the
SBML specification requires (see "Things to know"). Apart from the cases listed under "Things to
know", the model is not changed.

## Use

Python
```python
import bifkit as bk
model = bk.Model.from_sbml("BIOMD0000000010.xml")    # a file name as text or as a pathlib.Path
print(bk.sbml_to_text("BIOMD0000000010.xml"))        # the translated model, to read or edit
model.show()                                         # each equation with the definitions put in
res = bk.bifurcation(model, "J0_V1", (0.1, 5.0))
```
Command line: `python -m bifkit BIOMD0000000010.xml --par J0_V1 --range 0.1 5`

MATLAB
```matlab
model = bk_model_from_sbml('BIOMD0000000010.xml');   % a char vector or a string
disp(bk_sbml_to_text('BIOMD0000000010.xml'))         % the translated model, to read or edit
bk_show(model)                                       % each equation with the definitions put in
res = bk_bifurcation(model, 'J0_V1', [0.1 5]);
```

**To see what bifkit read**, print the translated text. It lists every variable, equation,
definition, parameter and initial value, then the warnings, the renamed ids and the SBML names.

## How the SBML model is translated

| SBML | bifkit text model |
|---|---|
| species changed by reactions | variable, `S' = (sum of stoichiometry * rate) / compartment size` |
| species with `hasOnlySubstanceUnits="true"` | variable in amount units: `S' = sum of stoichiometry * rate` |
| Level 2: species in a compartment with 0 dimensions | variable in amount units (Level 2 gives such a compartment no size) |
| Level 3: species in a compartment with 0 dimensions | as in any other compartment: the compartment's `size` is used, and `hasOnlySubstanceUnits` decides amount or concentration |
| boundary or constant species, species in no reaction | parameter |
| compartment (constant size) | parameter (a Level 2 compartment with 0 dimensions has no size and is left out) |
| global parameter | parameter |
| local parameter `k` of reaction `R1` | parameter `R1_k` |
| reaction `R1` | definition `v_R1` (its rate, can be plotted) |
| assignment rule | definition |
| rate rule | variable |
| function definition | written out where it is used (also a function that returns a condition, used in `piecewise`) |
| initial assignment | evaluated once to give the initial value (it may use reaction rates) |
| `piecewise(a, condition, b)` | `c*a + (1 - c)*b`, where `c` is exactly 1 or 0, written with `sign()` |
| conversion factor | multiplies the change of the species |
| Level 3 Version 2: a condition used as a number, `true`/`false` | 1 or 0 |

Names that clash with bifkit's own words (for example `lambda`, `p`, `d`, `exp`, `__lam__`) get
a trailing `_`; the list is written in the first lines of the text.

## What is refused (with a message saying why)

These are outside the supported subset. Some of them (for example some algebraic rules, or a
compartment set by a rule to a constant) could in principle be rewritten as plain ODEs, but
bifkit does not do this.

- events (`events="ignore"` in Python, `'events','ignore'` in MATLAB drops them, with a warning;
  the results then describe the model without events)
- algebraic rules, `delay()`, time `t` inside the equations, `rateOf()`
- reactions marked `fast`
- compartments set by a rule (even to a constant)
- stoichiometries set by `stoichiometryMath`, by a rule or by an initial assignment
- an assignment rule or a rate rule on a species that reactions also change (invalid SBML)
- missing values: a value needed at t = 0 that the file does not give (a missing size of a
  compartment that holds a concentration species, a parameter without a value, a Level 3
  stoichiometry without a value, `piecewise` without `otherwise`). bifkit never puts in 0 or 1
  for a missing value. A value that no equation uses is left out, with a warning.
- a compartment of size 0 or less that holds a concentration species
- numbers that are not finite: `NaN`, `INF`, a number too large for double precision (such as
  `1e309`, or `1e400` in `<cn type="e-notation">`), an initial value that becomes too large when
  converted between amount and concentration, or an initial value that evaluates to a value that
  is not finite (such as 0/0)
- an initial value that evaluates to a complex number (for example `sqrt(-1e-30)`); the value
  must be exactly real, in Python and in MATLAB
- numbers not written as the SBML schema requires (for example `1,500`, or `1.0` in
  `<cn type="integer">`)
- `piecewise` with a branch that divides (also by the number 0), takes a power (other than a
  whole number), a root, `log`, `tan`, `asin` or `acos`, or uses `exp`, `sinh` or `cosh` (they can
  overflow to infinity); also a branch that uses a definition (an assignment rule or a reaction
  rate) that can be undefined at some states. bifkit computes every branch, so such a branch
  could give NaN where SBML would use another branch (none of the 279 translated BioModels has
  one)
- malformed MathML: an empty `<otherwise/>`, a `<piece>` without a value and a condition,
  `<neq/>` with other than two arguments, an empty `<degree>` or `<logbase>`
- identifiers that are not valid SBML ids (letters, digits and `_`, not starting with a digit)
- unit conversions that SBML asks for inside the model: Level 2 `timeUnits`/`substanceUnits`
  on a rate law, and `spatialSizeUnits` different from the units of the compartment
- Level 3 Version 1: a condition used as a number outside `piecewise`
- MathML operators that bifkit does not have: `floor`, `ceiling`, `factorial`, `rem`, `quotient`
  and others (the message names the operator)
- SBML Level 1, Level 4 or a wrong namespace, SBML packages marked as required (for example
  `comp`); optional packages (for example `layout`) are ignored with a warning
- files that are not well-formed XML (also an attribute given twice in one element), not UTF-8
  (SBML files must be UTF-8; a file that declares another encoding is accepted only if all its
  characters are ASCII), or that contain a DOCTYPE or a CDATA section outside notes and
  annotations (the text `<!DOCTYPE` inside a comment is only a comment and is accepted)

## Things to know

- **Units are not converted.** The numbers are used as they are written in the file (like
  libRoadRunner and COPASI do). bifkit does not check that the units are consistent and does
  not keep the unit information in the translated text.
- **Invalid SBML is not fully detected.** bifkit checks what it needs (the list above), not
  everything that the SBML specification requires. To validate a file, use libSBML, for
  example the online validator at sbml.org.
- **SBML constraints are ignored**, with a warning in the translated text. bifkit does not check
  them during the analysis.
- A parameter set by an initial assignment (for example `K = 2*k1`) gets its value once. If you
  later change `k1`, `K` does not follow. Such parameters are listed in a warning.
- **`piecewise` computes every branch.** A branch that can be undefined or overflow, directly or
  through a definition it uses, is therefore refused (see above).
- **Switching points.** `piecewise`, comparisons, `abs`, `min` and `max` are not smooth where
  they switch. bifkit computes the equations exactly on each side, and at the switching point
  itself it uses the values of the formulas above. The Jacobian at a switching point is not a
  true derivative: Python takes the average of the two sides at a tie of `min`/`max` (for
  example -0.25 for `S' = -min(S, 2)/2` at `S = 2`), MATLAB takes the side of the first
  argument. Steady states, stability and bifurcations found exactly at a switching point should
  be checked by hand.
- **Rate-rule variables can be negative.** A variable that comes from a rate rule on a parameter
  can become negative. bifkit by default looks only for states with all values >= 0 when all
  initial values are >= 0. The translation then writes a warning that names these variables; for
  such a model, set `positive=False` (Python) or `'positive', false` (MATLAB) in the bifurcation
  call.
- Avogadro's number has the value fixed by the SBML Level 3 specification (Versions 1 and 2),
  6.02214179e23.

## Tests

- `python/tests/test_sbml.py` and `matlab/tests/test_bifkit_sbml.m` use the files in
  `tests/sbml/` (the same files in both). `tests/sbml/README_TEST_FILES.md` lists each file:
  14 BioModels models, each with its published paper (12 translated, 2 that must be refused),
  and 62 hand-made files, each checking one feature or one refusal.
- For 28 translated files (12 BioModels, 16 hand-made) the tests check the variables, the
  initial values, dx/dt at two states and every entry of the Jacobian against libRoadRunner, an
  SBML simulator that shares no code with bifkit. For 20 of these 28 files, dx/dt is also checked
  at the second state with one parameter changed; the parameter is chosen so that the change
  changes dx/dt (the other 8 files have no such parameter). For the 5 files with switches that the
  state can move (piecewise, comparisons, abs, min, max) they also check dx/dt at states on both
  sides of each switch.
- Which SBML quantities are variables is found from the SBML file itself (with libSBML) when the
  expected numbers are made; the script stops if bifkit's list of variables differs.
- They also check that the translated text is the same as `tests/sbml/expected_text`. This text
  is bifkit's own (Python) output. In Python it finds changes. In MATLAB it checks that MATLAB
  gives the same text as Python; the comparison is line by line, with the numbers compared as
  numbers (so `1` and `1.0` are the same). It does not by itself show that the text is right (the
  libRoadRunner comparisons do that).
- And: the warnings (Python), 49 files that must be refused with the expected reason, a file name
  given in two forms, the Hopf point of the Kholodenko (2000) model against the value found with
  libRoadRunner alone (0.384245286; the script that finds it checks that the steady state is one
  and that a complex pair of eigenvalues crosses), that every SBML file in `tests/sbml` is used,
  and that the number of checks is the expected one (removing a file or a line of a list makes the
  test fail).
- The expected numbers are made by `python/tests/sbml/make_sbml_reference.py`; the program versions
  and settings are in `tests/sbml/REFERENCE_VERSIONS.txt`.
- Expected result: Python `251/251 checks passed`, MATLAB `245/245 checks passed` (MATLAB has
  no separate warning checks; the warnings are compared as part of the text). Both tests end with
  an error if any check fails.
