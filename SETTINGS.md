# Default settings: MATLAB next to Python

The two versions of BIFKIT use the same method and the same default values. The table lists every default of
the main functions. An option is given by name in both languages, for example `'n_grid', 30` in MATLAB and
`n_grid=30` in Python. Where the two versions differ, the last column says how.

## Steady states: `bk_bifurcation` (MATLAB), `bk.bifurcation` (Python)

| Option | MATLAB | Python | Meaning |
|---|---|---|---|
| `n_grid` | 12 | 12 | parameter values at which starting points are searched |
| `n_starts` | 20 | 20 | random starts of the Newton search at each of these values |
| `n_roots` | 6 | 6 | largest number of steady states kept at each of these values |
| `simulate_seeds` | true | True | starting points also from simulations |
| `n_sim_starts` | 8 | 8 | simulations per parameter value |
| `sim_budget` | Inf | inf | limit of the simulation work (none by default) |
| `exhaustive` | 'auto' | "auto" | all steady states of a polynomial or rational model by homotopy |
| `max_paths` | 4096 | 4096 | largest number of homotopy paths |
| `ds_max` | 0.1 | 0.1 | largest continuation step |
| first step, smallest step | 0.01, 1e-7 | 0.01, 1e-7 | fixed inside the continuation |
| `max_steps` | 6000 | 6000 | largest number of steps of one branch |
| `margin` | 0.05 | 0.05 | the range is extended by this fraction on both sides |
| `branch_switching` | true | True | branches leaving a branch point are followed |
| `seed` | 0 | 0 | seed of the random starts |
| Newton tolerance | 1e-9 | 1e-9 | fixed |

## Limit cycles: `bk_limit_cycles` (MATLAB), `bk.limit_cycles` (Python)

| Option | MATLAB | Python | Meaning |
|---|---|---|---|
| `max_steps` | 400 | 400 | largest number of steps of the cycle branch |
| `ds` | 0.02 | 0.02 | first step |
| `ds_max` | 0.1 | 0.1 | largest step |
| `amp0` | 0.01 | 0.01 | size of the first cycle next to the Hopf point |
| `t_max_factor` | 50 | 50 | the branch stops when the period exceeds this factor times the first period |
| `rtol`, `atol` | 1e-8, 1e-11 | 1e-8, 1e-11 | tolerances of the integration |
| `orbit_evals` | 1e6 | 1e6 | limit of the search for a cycle by simulation |
| `max_evals` | 5e5 | 5e5 | largest number of right-hand-side evaluations of one integration; when it is reached that integration stops, a note is printed and the result fields `limit_hits`, `limit_lam` say how often and where; raise `max_evals` to go on |
| `message` | true | True | print the note when `max_evals` was reached |
| `wall`, `flow_wall` | Inf | inf | no time limit by default (step limits only) |
| integrator | ode45, then ode15s when ode45 fails (`cycle_solver` 'auto'; 'ode15s' forces the stiff one) | LSODA (switches between a non-stiff and a stiff method by itself) | the same equations are integrated; only the integrator of the language differs |

## Simulation: `bk_simulate` (MATLAB), `bk.simulate` (Python)

| Option | MATLAB | Python | Meaning |
|---|---|---|---|
| `t_end` | 1000 | 1000 | end time |
| `n_points` | 2000 | 2000 | number of output times |
| tolerances | RelTol 1e-8, AbsTol 1e-12 | rtol 1e-8, atol 1e-12 | fixed |
| `max_evals` | 1e6 | 1e6 | largest number of right-hand-side evaluations; the simulation stops there with a note (also in `bk_orbit_diagram` / `bk.orbit_diagram`, per parameter value) |
| integrator | ode15s | LSODA | integrator of the language |

## Phase portrait: `bk_phase_portrait` (MATLAB), `bk.phase_portrait` (Python)

| Option | MATLAB | Python | Meaning |
|---|---|---|---|
| `max_evals` | 1e5 | 1e5 | largest number of right-hand-side evaluations of one curve (trajectory or separatrix); the curve is drawn up to there and a note is printed |
| `arrows`, `separatrix` | true | True | arrowheads on the trajectories; stable manifold of each saddle |
| `n_starts` | 5 | 5 | trajectories start on a grid of `n_starts` by `n_starts` points of the window |
| `nullclines` | true | True | nullclines drawn for a model with two variables |
| `show_nonphysical` | false | False | steady states outside the constraints are not drawn |

## Latin hypercube: `bk_lhs`, `bk_lhs_classify` (MATLAB), `bk.lhs`, `bk.lhs_classify` (Python)

| Option | MATLAB | Python | Meaning |
|---|---|---|---|
| `n_samples` | 200 | 200 | number of samples |
| `seed` | 0 | 0 | seed of the design; the same seed gives the same samples in both languages |
| `criterion` | 'maximin' | "maximin" | the best of `iterations` designs by the smallest distance between samples |
| `iterations` | 20 | 20 | number of designs tried |
| `cycles` | true | True | limit cycles from every Hopf point of every sample |
| `cycle_time` | 'long' | "long" | 'long': step limits only; 'short': at most `sample_wall` seconds of limit cycles per sample |
| `sample_wall` | 600 | 600 | seconds, used only with 'short' |
| `store_branches` | false | False | keep the branches of every sample |
| number of workers | `'n_jobs', 1` (one sample after the other); `'n_jobs', -1` uses all workers of the parallel pool; `'n_jobs', N` a pool of N workers (needs the Parallel Computing Toolbox, otherwise serial) | `n_jobs=1` (serial); `n_jobs=-1` uses all cores; `n_jobs=N` | the same option and default in both; the examples of the package use -1; the results do not depend on it |

## Figures: `bk_savefig` (MATLAB), `bk.savefig` (Python)

Both save a PNG at 500 dpi without a title, with one legend below the plot that lists only the line styles
shown. A figure wider than 6.8 inches is saved 3400 pixels wide (500 dpi at the width of a journal page).

## Examples

Every example uses the same model, parameter values, ranges, Latin-hypercube sizes, seeds and step limits in
both languages. They are written at the top of each script.
