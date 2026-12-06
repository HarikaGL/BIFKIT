# MAPK benchmark: does BIFKIT find every branch?

300 Latin-hypercube parameter sets of the distributive dual futile cycle: 120 from the S-dominant bounds, 120 from the Z-dominant bounds and 60 kinase/phosphatase-symmetric sets. The bifurcation parameter ATOT runs over [0.01, 1e4]. Every set is labelled twice: with the exact steady-state parametrisation of the model (Wang and Sontag 2008), and with BIFKIT. The benchmark runs completely in MATLAB or completely in Python; the two languages draw the same 300 sets and write the same files.

| step | MATLAB (`matlab/benchmarks/mapk/`) | Python (`python/benchmarks/mapk/`) | writes |
|---|---|---|---|
| 1 | `gen_exact` | `python gen_exact.py` | `P.txt` (the 300 sets), `exact.csv` (exact classes, folds, branch points) |
| 2 | `run_bifkit` | `python run_bifkit.py` | `mapk_bifkit_results.json` (BIFKIT class, folds, branch points, time for every set) |
| 3 | `compare` | `python compare.py` | printed comparison: class agreement, fold positions, detached branches |

The files are written to `data/benchmarks/mapk/` and the console output to `logs/benchmarks/mapk/` of the language used (`matlab/` or `python/`). `run_bifkit([242 280])` or `python run_bifkit.py 242 280` runs only these sets and writes `mapk_bifkit_sub.json`.

In the one known class difference (set 280) the fold agrees in position; the exact labelling calls a fold on the off-symmetric branch OTHER, BIFKIT calls it detached.
