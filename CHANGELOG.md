# Changelog

## 1.0.0

First public release. BIFKIT is written in MATLAB and in Python. Both implementations have the same
functions, the same option names and defaults, the same detection rules and thresholds, and write the
same output files.

### What the package does

- Bifurcation diagrams of ODE models in one parameter: all steady-state branches found automatically,
  including branches that are not connected to the main curve (isolas, mushrooms), with stability,
  folds (LP), Hopf points (HB, with the first Lyapunov coefficient) and branch points (BP, pitchfork
  or transcritical).
- For polynomial and rational models: all steady states at a parameter value by homotopy continuation
  (MATLAB: needs the Symbolic Math Toolbox).
- Limit cycles by single shooting, from a Hopf point or from a simulated cycle: folds of cycles (LPC),
  period doubling (PD) and torus (NS) points from the Floquet multipliers; the end of a cycle branch
  is named (Hopf-Hopf connection, SNIPER, homoclinic) where it can be identified.
- Conservation laws (declared totals or found automatically), symmetry analysis, physical constraints.
- Shape of the response curve (S, Z, isola, mushroom ...) and windows of multistability.
- Two-parameter scan (one diagram per value of a second parameter; no continuation of codimension-2
  points), phase portraits with separatrices, simulation and orbit diagrams.
- Latin hypercube sampling of the parameters with one diagram and one class label per sample, serial
  or parallel, with report figures and CSV tables.
- Four ways to give a model: text, XPPAUT `.ode` file, struct / dictionary, SBML (see `SBML_IMPORT.md`).
  The same functions can be used in the equations in both languages, including the step functions
  `floor`, `ceil` and `mod`; the equations can be printed (`Model.show`, `bk_show`) and the value of an
  output or of an expression can be computed (`output`, `expr_handle`; `bk_output`, `bk_expr_handle`).
- Export to AUTO-07p (both languages) and to MatCont (MATLAB).
- Examples, tutorial steps, LHS tutorial, benchmarks and tests in both languages; Jupyter notebooks in
  Python. Every script writes its data, figures and console output to its own folders.

### Tests

- MATLAB: `test_bifkit_matlab` 67 checks, `test_bifkit_sbml` 245 checks, `quick_tutorial_check` 28 checks.
- Python: `test_bifkit.py` 59 checks, `test_sbml.py` 251 checks, `quick_tutorial_check.py` 35 checks.

### Known limits

- Limit cycles use single shooting: very stiff relaxation oscillations and canard orbits can stop the
  continuation early.
- Homoclinic and SNIPER ends are identified from the growth of the period and the nearby equilibria;
  the homoclinic orbit itself is not computed. At the border of the rules the name of the end can
  differ between MATLAB and Python.
- Close to a homoclinic end the cycles become very long and the continuation stops after a different
  number of cycles on different computers and in the two languages. The end value agrees to about four
  digits (autophagy Model B: 4.92335 in MATLAB, 4.92311 in Python), but the points used for the period
  fits of `plot_cycle_scaling` / `bk_plot_cycle_scaling`, and so the quality of the fits, can differ.
- No continuation of codimension-2 points and no continuation of bifurcations of cycles.
- The search for branches that are not connected to the main curve uses random starting points
  (options `n_grid`, `n_starts`, `n_roots`); a branch can be missed when these are small. The search
  of all steady states by homotopy removes this limit for polynomial and rational models.
- Non-physical branches (a negative concentration, drawn grey and dotted) come from the same search
  with random starting points and are not part of the homotopy check, which counts the physical steady
  states. MATLAB and Python can therefore list a different set of non-physical branches in the logs
  and tables (autophagy Models B and D). The physical branches, their events and the class labels are
  the same. In the figures the non-physical part of a physical branch is drawn grey; a branch that is
  non-physical everywhere is not drawn (plot option `show_nonphysical` = `all` draws it).
- A branch of limit cycles that cannot be followed from a Hopf point is found only when a simulation
  at one of the `n_grid` search values of the parameter oscillates; a narrow window of oscillation
  between two search values can be missed.
- Events are located between neighbouring points of a branch. A Hopf point is also found when a fold
  lies between the same two points; two Hopf points between the same two points are not found.
