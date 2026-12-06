# BIFKIT for MATLAB

This is the MATLAB implementation of bifkit (MIT licence, see `LICENSE`). Models are written the same way and options have the same names as in Python; on the shared test models the results agree to within the stated tolerances. It adds Latin hypercube sampling with codimension-1 classification run under `parfor`. The code needs no toolbox, except the search of all steady states of polynomial and rational models, which needs the Symbolic Math Toolbox (without it the ordinary search is used). `parfor` runs in parallel when the Parallel Computing Toolbox is installed, and as an ordinary loop otherwise.

## Tutorial steps 9-12
- step09: Barik's four published ppMISA switches by the pseudo-potential method, the inverse method and bifkit (helpers in `examples/tutorial/ppmisa`).
- step10: LHS parameter sets of ppMISA, all three methods (`ppm_run_block`, `ppm_merge_blocks`, `bk_lhs_merge`): `step10_detached_lhs_parallel` runs a 60-point design, `step10_full1000` the full study of 1000 sets.
- step11: MAPK detached bistability over an LHS with the homotopy census.
- step12: export to AUTO-07P (`bk_to_auto`) and run of the generated driver (when AUTO-07P is installed); the isola followed in a second parameter with bifkit.
- step14: limit cycles beyond the Hopf point (`step14_cycles_beyond_hopf`): fold of cycles (Bautin), period doubling (Rossler), cycle born on a saddle-node (SNIC), FitzHugh-Nagumo; each with diagram and phase portrait.

## Folders
```
matlab/
  bifkit/       the toolbox: one file per function (bk_*.m for users, bkx_*.m internal helpers)
  templates/    TEMPLATE_my_model.m, TEMPLATE_lhs.m: copy one to start your own model
  examples/     tutorial, gallery, lhs_tutorial, detached, autophagy, dual_phosphorylation, p53_isolas, models
  benchmarks/   mapk
  tests/
  run_all.m     runs everything, block by block     check_outputs.m   lists missing output files
```
Every script writes into `matlab/data/`, `matlab/figures/` and `matlab/logs/`, in the folder `<group>/<example>/`
(created when needed), and saves its Command Window output there. Start a script of your own with
```matlab
EX = bk_example('my_models', 'my_first_model');     % EX.data, EX.figures, EX.logs
```

## Installation
Nothing to install: every script adds `matlab/bifkit` to the path by itself. For your own scripts:
```matlab
addpath('path/to/BIFKIT/matlab/bifkit')
```
First run:
```matlab
cd tests; test_bifkit_matlab         % 67 checks against exact answers
test_bifkit_sbml                     % checks of the SBML import (about 1 min)
cd ..; run_all('list')               % the blocks and their scripts
run_all([2 3])                       % tutorial steps and the gallery of diagrams
```
`RUN_STEPS.md` in the top folder lists all blocks.

## Figures
`bk_savefig(fig, EX)` saves a figure by the rules of the package: PNG at 500 dpi (figures wider than a journal
page: 3400 pixels wide), no title, panel letters (a), (b), ... on figures with several panels, and one legend
below the plot that lists only the items shown. `bk_phase_portrait(res, 'x', 'y', lam)` draws the phase plane (options 'logx', 'logy': logarithmic axes)
at one parameter value (trajectories, steady states, nullclines, limit cycle).

## Saved results

Every bifkit function that writes a `.mat` file goes through `bkx_save`, which writes MATLAB v7
format, which Python can also read (`scipy.io.loadmat`). The CSV files written alongside each
`.mat` hold the same results as plain text.

MATLAB R2016b or newer is needed, because the code relies on implicit expansion. `parfor` runs in
parallel with the Parallel Computing Toolbox and as an ordinary loop without it.

Cycle envelopes are read with `bkx_interp_branch` rather than `interp1`, because MATLAB's `interp1`
rejects branches that are empty, fold back or repeat a parameter value.

## The same input as Python
| Python (`import bifkit as bk`) | MATLAB |
|---|---|
| `bk.Model.from_text(text, name=...)` | `bk_model_from_text(text_or_cellstr, 'name', ...)` |
| `bk.Model({...}, parameters=..., initial=...)` | `bk_model(struct(...), 'parameters', struct(...), 'initial', struct(...))` |
| `bk.Model.from_xpp(path)` | `bk_model_from_xpp(path)` |
| `bk.Model.from_sbml(path, events=...)` | `bk_model_from_sbml(path, 'events', ...)` |
| `bk.sbml_to_text(path)` | `bk_sbml_to_text(path)` |
| `m.show()`: print the equations with the definitions put in | `bk_show(m)` |
| `bk.output(res.num, name, X, lam)`, `bk.expr_handle(m, expr)` | `bk_output(res.num, name, X, lam)`, `bk_expr_handle(m, expr)` |
| `bk.bifurcation(m, 'k', (lo, hi), parameters=..., constraints=[...])` | `bk_bifurcation(m, 'k', [lo hi], 'parameters', struct(...), 'constraints', {...})` |
| `res.summary()`, `res.describe()`, `res.windows()` | `bk_summary(res)`, `bk_describe(res)`, `bk_windows(res)` |
| `res.events_table()`, `res.to_csv(p)`, `res.plot('y')` | `bk_events_table(res)`, `bk_to_csv(res, p)`, `bk_plot(res, 'y')` |
| `bk.limit_cycles(res, hb)`, `cy.plot(res, 'x')` | `bk_limit_cycles(res, hb)`, `bk_plot_cycles(res, cy, 'x')` |
| `bk.plot_cycle_scaling(cy)`: period scaling at a cycle end, SNIPER vs SLC | `bk_plot_cycle_scaling(cy)` (log-log and log-x panels, both laws fitted, R², verdict) |
| `bk.symmetry_analysis`, `check_symmetry`, `pitchfork_type`, `spatiotemporal_symmetry` | `bk_symmetry_analysis`, `bk_check_symmetry`, `bk_pitchfork_type`, `bk_spatiotemporal_symmetry` |
| `bk.orbit_diagram`, `two_parameter_scan`, `plot_two_parameter`, `simulate` | `bk_orbit_diagram`, `bk_two_parameter_scan`, `bk_plot_two_parameter`, `bk_simulate` |
| `bk.phase_portrait(res, 'x', 'y', lam, cycles=cy)` | `bk_phase_portrait(res, 'x', 'y', lam, 'cycles', cy)` |
| `bk.example(group, name)`, `bk.savefig(fig, EX)` | `bk_example(group, name)`, `bk_savefig(fig, EX)` |
| `bk.lhs`, `lhs_classify`, `lhs_merge`, `classify`, `lhs_report`, `lhs_plot_sample`, `lhs_to_csv`, `to_auto` | `bk_lhs`, `bk_lhs_classify`, `bk_lhs_merge`, `bk_classify`, `bk_lhs_report`, `bk_lhs_plot_sample`, `bk_lhs_to_csv`, `bk_to_auto` |
| (MATLAB only: MatCont is a MATLAB program) | `bk_to_matcont` |

`bk_bifurcation` takes the same options as the Python version: parameters, initial, positive, constraints, log_parameter, n_grid, n_starts, n_roots, simulate_seeds, extra_seeds, ds_max, max_steps, branch_switching, seed, verbose, margin and sim_budget.

The text format is the same as Python's:

- `x' = ...`, `name = ...` (definition), `f(x,k) = ...` (user function);
- `par`, `init`, `aux`, and `total T = x + y`;
- `#` starts a comment, and `^` or `**` both work for powers.

## LHS + classification
```matlab
spec = {'gab', [1 100], 'log'; 'Jab', [100 5000], 'log'};      % parameters to sample
out = bk_lhs_classify(model, 'S', [0.1 2000], spec, 'n_samples', 1000, ...
                      'cycles', true, 'amplitude_var', 'B', 'csv_file', 'lhs.csv');
bk_lhs_report(out)
```
**Saved results.** `csv_file` writes three plain CSV files, and `save_file` writes the `.mat` with the full `out` struct (complete events, Hopf data, cycle amplitude envelopes):
- `lhs.csv`: one row per parameter set. It holds the bifurcation parameter and its range, **every** model parameter (sampled ones and those fixed by default or `fixed`), the label, the count of each codimension-1 type, the number of events, max stable states, isolas, windows, cycle-end types, the shape label and the description.
- `lhs_events.csv`: one row per bifurcation point counted in the label, linked to `lhs.csv` by `index`. It holds the type, the location in the bifurcation parameter, the branch, the source (equilibria or cycles), l1 and period for Hopf points, and a detail field (pitchfork vs transcritical, or the basis of a SNIPER/HOM call).
- `lhs_parameters.csv`: one row per parameter, saying whether it was sampled (range, log/lin) or fixed (value).

In `out`, `out.par_names` and `out.P` give the full parameter set of every sample, so any row can be recomputed.
Each sample gets a full bifurcation diagram. Limit cycles are continued from every Hopf point and their min/max amplitude is stored. The sample is then labelled with every codimension-1 bifurcation in range, or as `non-singular`:

| label | bifurcation | how it is detected |
|---|---|---|
| LP | fold (saddle-node) of equilibria | the parameter component of the branch tangent changes sign |
| HB_super / HB_sub | Hopf | two eigenvalues cross Re = 0; sign of the first Lyapunov coefficient l1 (negative: supercritical, positive: subcritical) |
| HB_unknown | Hopf, type not determined | as above, but l1 is zero or could not be computed |
| BP_pitchfork / BP_transcritical | branch points | bordered-Jacobian determinant changes sign; the new branch lies on one side (pitchfork) or both sides (transcritical) |
| BP_unknown | branch point, type not determined | as above, but the side of the new branch could not be decided |
| LPC | fold of limit cycles | the parameter turns back along the cycle branch and a real Floquet multiplier passes through +1 there |
| PD | period doubling | a real Floquet multiplier passes through −1 (also on a cycle that is already unstable) |
| NS | torus (Neimark–Sacker) | a complex pair of Floquet multipliers crosses the unit circle (also on a cycle that is already unstable) |
| SNIPER | saddle-node on invariant circle | the period diverges, and a fold of equilibria lies on the cycle at the end value; T ~ (λ_end − λ)^(−1/2) |
| HOM | homoclinic (saddle-loop, SLC) | the period diverges and the cycle touches an existing saddle, with no fold there; T ~ −ln(λ_end − λ) |

**Design.** `spec` rows are `{name, [lo hi], scale}` with scale `'lin'`, `'log'` or `'int'` (integer parameters such as Hill coefficients; every integer is drawn equally often). The design is built from a portable generator (`bkx_detrand`), so it depends only on `n_samples`, `spec` and `seed` and is identical in MATLAB and Python.

**Parallel runs.** Within one session `parfor` is used when asked for with `'n_jobs'`. The number of workers is the size of the pool: open it with `parpool(N)` before a script, or use `run_all(blocks, 'jobs', N)` (the same choice as `--jobs N` of the Python version); `bk_lhs_classify` and `bk_two_parameter_scan` take `'n_jobs'` with the same meaning and default as in Python (1 = one after the other, the default; -1 = all workers of the pool). Across sessions, machines or cluster jobs, give each its own `'indices'` of the same design and join the saved parts with `bk_lhs_merge('part*.mat')`; the parts are checked to belong to one design. `out.elapsed / out.sample_seconds` gives the achieved speed-up. `'store_branches', true` keeps every sample's branches for re-plotting without recomputation.

**AUTO-07P.** `bk_to_auto(model, 'my', res, 'second', 'b')` writes `my.f90`, `c.my`, `my_starts.json` and the driver `my_auto.py` (the same driver as the Python exporter). Run the driver in AUTO-07P's Python environment: it continues every branch bifkit found (isolas once around), the first fold in two parameters, and the cycles of the first Hopf point.

**MatCont.** `bk_to_matcont(model, 'my_mc.m', res)` writes a MatCont system file (same right-hand side) and one starting point per branch (isolas flagged), for codimension-2 or homoclinic continuation in MatCont.

**Speed.** The diagrams inside the LHS run use lighter seeding (n_grid 8, n_starts 10, n_roots 4; no time limit, so the labels are the same on every machine). Change this with `'bif_options'` and `'cycle_options'`. Use `'cycles', false` when only the steady-state bifurcations are wanted. By default the samples run one after the other (`'n_jobs', 1`); `'n_jobs', -1` uses all workers of the parallel pool and `'n_jobs', k` uses k workers.

## Exhaustive steady states (polynomial and rational models)
`bk_bifurcation(..., 'exhaustive', 'auto')` is the default. For a polynomial or rational model it finds every physical steady state at each grid value by total-degree homotopy continuation (`bk_steady_states_at`), and seeds continuation from each one. A physical branch that crosses a grid value therefore cannot be missed, including a detached branch that is not connected to the main curve. The search is not complete for non-physical states (a negative concentration, or a violated constraint): the non-physical part of a physical branch is followed and drawn grey, but a branch that is non-physical everywhere is found only from chance starting points and is not drawn unless `'show_nonphysical', 'all'` is given to `bk_plot`.

- `res.root_check` gives [λ, states found, states lying on traced branches] for each grid value.
- `bk_summary` prints the check.
- `bk_shapes(res, 'x2')` names the response:
  - main: S-shaped, Z-shaped, S+Z (mushroom), Z+S (inverted mushroom), or no fold (monotone or biphasic);
  - detached: 1 fold (detached bistability);
  - isola;
  - plus the number of branch points.
- The LHS output stores this name as `shape_label`.

A rational model (Michaelis–Menten terms, Hill functions with integer exponents) is made polynomial by replacing every equation by its numerator, as in the Python version; this one step needs the Symbolic Math Toolbox. If the model is neither polynomial nor rational in the states (a non-integer Hill exponent, exp, ...), the Symbolic Math Toolbox is not installed, or the Bézout number exceeds `max_paths`, simulation plus deflated Newton seeding is used, and `info.reason` of `bk_steady_states_at` says why.

Benchmark: 300 LHS sets of the distributive MAPK dual futile cycle (S-dominant, Z-dominant and kinase/phosphatase-symmetric bounds), compared with the exact Wang–Sontag parametrisation:
- all fold positions (300 of 300) and all 131 detached branches agree; the class is equal in 299 of 300 sets (in the other set the folds are at the same place and only the name of the class differs). The Python version gives the same numbers.

## Limit cycles not born at a Hopf point
`bk_bifurcation` records the simulations that kept oscillating in `res.oscillations`, as (lam, x) pairs. `bk_limit_cycles(res, res.oscillations(k))` finds that orbit by simulation and continues it in both directions. This picks up cycles born at a fold of cycles, at a SNIPER or at a homoclinic orbit. `bk_lhs_classify` does this automatically, for up to two such cycle branches per sample. The second end of the branch is reported in `cy.end2`, `cy.end_type2` and `cy.end_info2`.

**Isolas of limit cycles.** A cycle isola has no Hopf point, so it can only be reached this way.
- A branch that returns to its starting orbit after two folds of cycles is traced once. It ends with `cy.end = 'closed isola of cycles ...'` and `cy.end_type = 'isola'`.
- `bkx_more_cycles(res, cycles, options, max_new)` tries one oscillating simulation per parameter value. Slowly damped foci give false oscillation flags, and these fail at once.
- `res.oscillations(k).amp` is the final relative peak-to-peak range.

`examples/p53_isolas` reproduces all figures of Xu, Zhu, Lou & Wu (2026, *J. Dyn. Diff. Equat.*), in both languages:
- nested isolas of equilibria and of limit cycles;
- the bidirectional isolas of the ATM model;
- the published Floquet multipliers, to 4 digits.

## Tests (`tests/test_bifkit_matlab.m` and `tests/test_bifkit_matlab_cycles.m`, 67 checks)
| model | checked against |
|---|---|
| switch, pitchfork, Brusselator, FitzHugh–Nagumo, conserved switch | exact folds, branch point and Hopf points (the same cases as the Python tests) |
| Barik's ppMISA (4 sets), HSP90 from the XPP file (Figs 7, 8B, 11) | the published folds, Hopf point and isolas |
| Hopf normal form | l1 = σ for σ = −1 and +0.5; cycle radius √μ |
| Brusselator cycles | min/max amplitude equals simulation |
| phase portrait (Brusselator) | the steady state drawn at b = 1.5 and b = 2.5; the limit cycle drawn at b = 2.5 |
| SNIPER example | classified SNIPER; λ_end = 1; period exponent −1/2 |
| x' = y, y' = μy + x − x² + xy | classified homoclinic (SLC) at μ = −0.8645 |
| Bautin normal form | subcritical Hopf (l1 = 1); fold of cycles at μ = −1/4 |
| Rössler (a = b = 0.2) | period doubling at c = 2.832, on a cycle found by simulation |
| SNIC with no Hopf point | SNIPER at λ = 1, reached from a simulated cycle |
| dual phosphorylation, Fig 2A of Ramesh & Krishnan (2021) | equivariance; supercritical symmetry-breaking pitchfork at 3.245; invariant 0.375 |
| LHS | stratification of linear, log and integer columns; portable design (stored values); Brusselator labels equal the exact criterion; two blocks + `bk_lhs_merge` equal one run |
| exhaustive-search test | MAPK accepted as polynomial (degree 2); Hill model solved through its numerator (degree 11) |
| `bk_to_matcont` | exported right-hand side equals bifkit's; one starting point per branch |
| `bk_to_auto` | files written; Fortran right-hand side (compiled with gfortran) equals bifkit's |
| MAPK dual futile cycle | detached-branch fold at ATOT = 114.952 found by homotopy; all homotopy states on traced branches |

## How it differs from Python internally
The input format and results are the same; three things differ inside:

- **Jacobian.** It comes from complex-step differentiation, which is exact to round-off. The Symbolic Math Toolbox is not needed (only the search for all steady states of a rational model uses it, see above). The functions abs, min, max, heav, sign, floor, ceil and mod are mapped to complex-step-safe versions; for the step functions floor, ceil and mod (`mod(a, b) = a - b*floor(a/b)`) the derivative is 0 away from the jumps, as in Python.
- **Model compilation.** Each model is compiled to one vectorised anonymous function. These can be sent to `parfor` workers without generated files.
- **Integrator.** ODE integration uses `ode15s`, with a consistent initial slope. Limit cycles start with `ode45` and change to `ode15s` when the problem is stiff (option `cycle_solver`, see `SETTINGS.md`).
