# LHS examples (Python)

Every tutorial model, sampled over a Latin hypercube.

A tutorial step computes **one** diagram and checks it. The `lhs0*.py` script of the same number
takes the same model, draws a Latin hypercube over its parameters, classifies **every** sample,
and — wherever the model has a closed-form criterion — compares the classification with the exact
answer sample by sample. That is the second half of what BIFKIT is for: not only naming the
bifurcations of one diagram, but counting them over a parameter space and being checkable while
doing it.

Run one, or all of them:

```bash
python lhs03_hopf_cycles.py
python run_all.py                  # all of them, pass/fail and timings
python run_all.py lhs03 lhs07      # a subset
```

The scripts can be started from any folder. Output goes to `python/data|figures|logs/lhs_tutorial/<script name>/`
(figures, `.csv`, `.pkl`, console output).

## The examples

| Script | Model | Sampled | What the sampling establishes | Exact check per sample |
|---|---|---|---|---|
| `lhs01_fold_switch.py` | positive-feedback switch | `b1`, `a0` | for which parameters a bistable switch exists at all | folds exist iff `b1 > 1/max g`; the label must not depend on `a0` |
| `lhs02_pitchfork.py` | pitchfork normal form | `c` (both signs) | criticality is read correctly on either side of the cusp | `c > 0` supercritical, `c < 0` subcritical; BP stays at `mu = 0` |
| `lhs03_hopf_cycles.py` | Brusselator | `a` | Hopf location, criticality and period across a family | `b = 1 + a²`, `T = 2π/a`, supercritical throughout |
| `lhs04_conservation_totals.py` | conserved switch | `k0`, `k1`, `k2` | folds in a **conserved total** as bifurcation parameter | turning points of `Tot(B) = B + k2·B/(k0 + k1·B²/(1+B²))` |
| `lhs05_symmetry.py` | ordered double phosphorylation | `kcA`, `kcB`, `kbB` | how often reflection symmetry breaks, and whether it is always a pitchfork | no transcritical BP is allowed; `Ap` is invariant on asymmetric branches |
| `lhs06_xpp_hsp90.py` | HSP90 chaperone (XPPAUT import, 15 states) | `k2`, `kd`, `k4`, `h5` | frequency of mushrooms and isolas near the published set | none (exploratory); the two published sets are reproduced as reference points |
| `lhs07_cycle_end.py` | homoclinic family | `c` | how a cycle branch ends, across a family | Hopf at `mu = -c`, `T = 2π`; every branch must end homoclinic, not SNIPER |
| `lhs09_published_robustness.py` | ppMISA, four published switches | 14 continuous parameters, ±25 % | how far each published switch can be perturbed and keep its name | fold count must match the exact inverse method on every sample |
| `lhs12_auto_export.py` | ppMISA around Barik's isola | `gab`, `gbb`, `Jab`, `Jbb` | selecting, by classification rather than by hand, which samples to continue in AUTO-07P | — (the selection rule is the point) |

No `lhs08`, `lhs10` or `lhs11`: tutorial steps 8, 10 and 11 are **already** Latin-hypercube
studies (`step08_lhs_classification.py`, `step10_detached_lhs_parallel.py`,
`step11_mapk_detached_lhs.py` in `../tutorial/`), so they have no separate companion.

## MATLAB counterparts

Each script has a one-to-one counterpart in `matlab/examples/lhs_tutorial/` with the same number,
the same model, the same `n_samples` and the same `seed`. The Latin-hypercube generator is
portable, so sample *i* is the same parameter set in both languages and the labels should agree.

## Shared helpers

* `lhsreport.py` — `report(out, pair, path)`, the three-panel summary figure (the counterpart of
  MATLAB's `bk_lhs_report`), and `events_of(sample, kind)`.
* `../tutorial/ppmisa.py` — the ppMISA network, its published sets, and the exact inverse analysis
  (`inverse`, `signature`, `name`); the Python port of `matlab/examples/tutorial/ppmisa/*.m`. Used
  by `lhs09` and `lhs12`.
