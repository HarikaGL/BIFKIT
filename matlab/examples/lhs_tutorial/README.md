# LHS examples (MATLAB)

Every tutorial model, sampled over a Latin hypercube.

A tutorial step computes **one** diagram and checks it. The `lhs0*.m` script of the same number
takes the same model, draws a Latin hypercube over its parameters, classifies **every** sample,
and — wherever the model has a closed-form criterion — compares the classification with the exact
answer sample by sample. That is the second half of what BIFKIT is for: not only naming the
bifurcations of one diagram, but counting them over a parameter space and being checkable while
doing it.

Run one, or all of them:

```matlab
lhs03_hopf_cycles        % one example
run_all                  % all of them, pass/fail and timings
```

Open a script and press Run (no path to edit, no `cd` needed). Output goes to
`matlab/data|figures|logs/lhs_tutorial/<script name>/` (figures, `.mat`, `.csv`, Command Window output).
The scripts pass `'n_jobs', -1` (as the Python scripts pass `n_jobs=-1`): the samples are computed on a
`parpool` when the Parallel Computing Toolbox is installed, otherwise one after the other; `'n_jobs', 1`
runs them one after the other.

## The examples

| Script | Model | Sampled | What the sampling establishes | Exact check per sample |
|---|---|---|---|---|
| `lhs01_fold_switch.m` | positive-feedback switch | `b1`, `a0` | for which parameters a bistable switch exists at all | folds exist iff `b1 > 1/max g`; the label must not depend on `a0` |
| `lhs02_pitchfork.m` | pitchfork normal form | `c` (both signs) | criticality is read correctly on either side of the cusp | `c > 0` supercritical, `c < 0` subcritical; BP stays at `mu = 0` |
| `lhs03_hopf_cycles.m` | Brusselator | `a` | Hopf location, criticality and period across a family | `b = 1 + a^2`, `T = 2*pi/a`, supercritical throughout |
| `lhs04_conservation_totals.m` | conserved switch | `k0`, `k1`, `k2` | folds in a **conserved total** as bifurcation parameter | turning points of `Tot(B) = B + k2*B/(k0 + k1*B^2/(1+B^2))` |
| `lhs05_symmetry.m` | ordered double phosphorylation | `kcA`, `kcB`, `kbB` | how often reflection symmetry breaks, and whether it is always a pitchfork | no transcritical BP is allowed; `Ap` is invariant on asymmetric branches |
| `lhs06_xpp_hsp90.m` | HSP90 chaperone (XPPAUT import, 15 states) | `k2`, `kd`, `k4`, `h5` | frequency of mushrooms and isolas near the published set | none (exploratory); the two published sets are reproduced as reference points |
| `lhs07_cycle_end.m` | homoclinic family | `c` | how a cycle branch ends, across a family | Hopf at `mu = -c`, `T = 2*pi`; every branch must end homoclinic, not SNIPER |
| `lhs09_published_robustness.m` | ppMISA, four published switches | 14 continuous parameters, +-25 % | how far each published switch can be perturbed and keep its name | fold count must match the exact inverse method on every sample |
| `lhs12_auto_export.m` | ppMISA around Barik's isola | `gab`, `gbb`, `Jab`, `Jbb` | selecting, by classification rather than by hand, which samples to continue in AUTO-07P | — (the selection rule is the point) |

No `lhs08`, `lhs10` or `lhs11`: tutorial steps 8, 10 and 11 are **already** Latin-hypercube
studies (`step08_lhs_classification.m`, `step10_detached_lhs_parallel.m`,
`step11_mapk_detached_lhs.m` in `../tutorial/`), so they have no separate companion.

## Python counterparts

Each script has a one-to-one counterpart in `python/examples/lhs_tutorial/` with the same number, the same
model, the same `n_samples` and the same `seed`. The Latin-hypercube generator is portable, so
sample *i* is the same parameter set in both languages and the labels should agree.
