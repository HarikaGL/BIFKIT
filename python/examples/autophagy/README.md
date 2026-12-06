# Autophagy models (extra examples, Tutorials Part G2)

Eight published models of stress-induced autophagy and its crosstalk with apoptosis (Models A-H). No results
are shipped: every table and figure is made by running the scripts.

| Folder / file | What it is |
|---|---|
| `run_autophagy_diagrams.py` | the ten bifurcation diagrams of the Tutorials (Models A-F, H1-H3), checked values in its header |
| `run_bifkit_modelA.py` ... `run_bifkit_modelH.py` | one script per model: steady states, limit cycles from every physical Hopf point, classification, figures and CSV (expected values in their headers) |
| `autophagy_analyse.py` | the function used by the per-model scripts (as `bk_autophagy_analyse.m`) |
| `lhs/bkmodels.py`, `bkmodels_EF.py`, `bkmodels_H.py` | Models A-D, E-F and H1-H3 in BIFKIT's text format, with their physical constraints |
| `lhs/` | Latin-hypercube study: `run_lhs_model.py` (whole chain for one model), `lhs_run.py`, `analyse_lhs.py`, `infl.py`, `gallery.py`, `write_csv.py`, `figs_lhs.py`, `build_xlsx.py`, `gen_param_table.py`, `plot_sample.py`, `simcheck2.py`, `simfine.py`, `folders.py` |
| `models/` | `netH.py`: network scheme of Model H |

The MATLAB versions are in `matlab/examples/autophagy/` (same script names with `.m`, `run_lhs_modelA.m` ...).
The scripts find the toolbox in `python/bifkit/` of this package (no path to edit, no `cd` needed).
Model G (ATG13 events) is a hybrid, event-switched model and is not analysed with BIFKIT.

Nothing is written next to the scripts. Every script writes to the folders of its example:

| Script | Output folders (under `python/data/`, `python/figures/`, `python/logs/`) |
|---|---|
| `run_autophagy_diagrams.py` | `autophagy/run_autophagy_diagrams/` |
| `run_bifkit_modelA.py` ... `run_bifkit_modelH.py` | `autophagy/run_bifkit_modelA/` ... (CSV of the diagram, figures, console output) |
| `lhs/run_lhs_model.py KEY` | `autophagy/lhs_<KEY>/` (`lhs_<KEY>_*.pkl`, `an_<KEY>.pkl`, `infl_<KEY>.json`, `gal_<KEY>.json`, `lhs_<KEY>_samples.csv` with `_events` and `_parameters`, `lhs_<KEY>_features.csv`, figure `lhs_<KEY>_gallery.png`) |
| `lhs/figs_lhs.py`, `lhs/build_xlsx.py`, `lhs/gen_param_table.py` | `autophagy/lhs_all_models/` (read the files of all models) |

## Running the Latin-hypercube study

One model, the whole chain in one command (KEY: A B C D E F H1 H2 H3 H2m H3m):

```
python lhs/run_lhs_model.py A 64            # KEY [n_jobs [long|short]]
```

It runs, in this order,

```
python lhs/lhs_run.py A 120 1 120 lhs_A_1_120.pkl 64     # KEY N first last outfile n_jobs [long|short]
python lhs/analyse_lhs.py A                              # -> an_A.pkl
python lhs/infl.py A                                     # -> infl_A.json
python lhs/gallery.py A                                  # -> lhs_A_gallery.png, gal_A.json
python lhs/write_csv.py A                                # -> lhs_A_features.csv
```

Sample sizes: A 120, B 80, C 300, D 300, E 300, F 300, H1 H2 H3 100, H2m H3m 80 (the same designs as MATLAB).
After all models: `python lhs/figs_lhs.py` (prevalence and influence figures) and `python lhs/build_xlsx.py`.
All models at once: `python run_all.py 10 --jobs 64` from the folder `python/`.

`lhs/plot_sample.py KEY INDEX` draws the diagram of one sample of a finished study. `lhs/figs_lhs.py` also simulates unusual samples of this run (figure `lhs_simulation.png`, as section 4 of `run_lhs_figures.m`). `lhs/simcheck2.py` and
`lhs/simfine.py` are single-sample simulation checks (Model B); they are not part of `run_all.py`.
