bifkit analysis of the four autophagy models
=============================================
Uses bifkit (MATLAB version, matlab/ of this repository) to find and classify every codimension-1
bifurcation of each model against stress: folds (LP), Hopf points with criticality (l1),
branch points, limit-cycle branches with folds of cycles (LPC), period doubling (PD), torus (NS),
and how each cycle branch ends (SNIPER, homoclinic, Hopf-Hopf connection).

Files
  bk_autophagy_model.m     the four models in bifkit text format, with the physical constraints
  bk_autophagy_analyse.m   bk_bifurcation + bk_limit_cycles from every physical Hopf point +
                           bk_classify + figure + CSV, for one model
  run_bifkit_modelA.m      Model A (2018 NRF2)       HB_super x2, 4 folds, tristability
  run_bifkit_modelB.m      Model B (2021 general)    HB_super x2, HB_sub, LPC, PD, homoclinic
  run_bifkit_modelC.m      Model C (2025 ER stress)  folds only; TM, TG, DTT, inducer cases
  run_bifkit_modelD.m      Model D (2013 switch)     folds only; all feedback perturbations

Setup: none; each run script finds the BIFKIT functions in matlab/bifkit/ of this repository. Output: matlab/data,
matlab/figures and matlab/logs, each in autophagy/<name of the example>/ (see README.md).

Expected results are listed at the top of each script. They come from the Python bifkit
(bifkit.py, same equations, constraints and options); compare them with your MATLAB run. The physical constraints matter: without them bifkit also
reports the many steady states with a species above its total.

Seeding: use n_grid = 30 for Model C. With the default n_grid = 12 over stress [-0.4 30], bifkit
misses the isola that carries the autophagy state at thapsigargin TG = 0.25 (folds -0.076, 2.278).

LHS study (report section 15): run_lhs_modelA..H.m -> bk_autophagy_lhs.m (design) ->
bk_autophagy_lhs_analyse.m (regimes, features, parameter influence) -> run_lhs_figures.m
(prevalence, galleries via bk_autophagy_lhs_gallery.m, simulations via bk_autophagy_lhs_simulate.m).
bk_autophagy_param_table.m prints the published values and LHS ranges (report Table 1).

Model H (Holczer et al. 2020, Sci Rep 10:17803): bk_autophagy_model('H1'|'H2'|'H3').
  run_bifkit_modelH.m   both axes: starvation (bifkit 'stress' = STARV, log 0.001-100) and total
                        mTORC1 (bifurcation parameter 'mTORT', 0.01-1), n_grid = 30 to find the detached
                        resting branches of H2 and H3 along mTORT.
  run_lhs_modelH.m      LHS of the three variants (read-out ATG > 0.5 = autophagy induced).
