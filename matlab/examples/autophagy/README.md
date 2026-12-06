# Autophagy models (extra examples, Tutorials Part G2)

| File | What it is |
|---|---|
| `bk_autophagy_model.m` | Models A-F, H1-H3 and the rapamycin-axis variants H2m, H3m in bifkit's text format, with their physical constraints and stress ranges |
| `bk_autophagy_analyse.m` | steady states, limit cycles from every physical Hopf point, classification, figure and CSV for one model |
| `run_bifkit_modelA.m` ... `run_bifkit_modelH.m` | one script per model, expected values in their headers |
| `run_lhs_modelA.m` ... `run_lhs_modelH.m`, `bk_autophagy_lhs*.m`, `run_lhs_figures.m` | the Latin-hypercube studies |
| `run_autophagy_diagrams.m` | the ten diagrams of Tutorials Part G2, computed in parallel |

The scripts find the BIFKIT functions in `matlab/bifkit/` (no path to edit, no `cd` needed). Nothing is written next to
the scripts. Every script writes to the folders of its example, which are created automatically:

| Script | Output folders (under `matlab/data/`, `matlab/figures/`, `matlab/logs/`) |
|---|---|
| `run_autophagy_diagrams.m` | `autophagy/run_autophagy_diagrams/` |
| `run_bifkit_modelA.m` ... `run_bifkit_modelH.m` | `autophagy/run_bifkit_modelA/` ... (CSV of the diagram, figures, Command Window output) |
| `run_lhs_modelA.m` ... `run_lhs_modelH.m` | `autophagy/lhs_A/` ... `autophagy/lhs_H3/`, `autophagy/lhs_H2m/`, `autophagy/lhs_H3m/` (`lhs_<KEY>.mat`, `lhs_<KEY>_samples.csv` with `_events` and `_parameters`, `lhs_<KEY>_features.csv`, figures `lhs_<KEY>_influence.png`, `_report.png`, `_gallery.png`) |
| `run_lhs_figures.m` | `autophagy/lhs_all_models/` (reads the `lhs_<KEY>.mat` files) |

The expected values in the script headers come from Python BIFKIT (same equations and options).
