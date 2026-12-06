# Run steps (fresh run of everything)

Every figure and table of BIFKIT is made by the steps below. The package holds no results: each script writes
into the folders of its own language,

```
matlab/data|figures|logs/<group>/<example>/        python/data|figures|logs/<group>/<example>/
```

and saves its console output in `logs/<group>/<example>/`. The run times of all scripts are collected in
`logs/runtime_report.csv`. No path has to be edited and the scripts can be started from any folder.

Both languages have the same blocks with the same numbers. A few scripts exist in one language only (Python: the pipeline figure in block 2, a parameter table and a network figure in block 6; MATLAB: one extra test in block 1), and block 10 covers the same models in both (Python runs each model as a separate script; MATLAB runs models H1 to H3 and their variants in one script):

| Block | Content |
|---|---|
| 1 | tests |
| 2 | tutorial steps 1 to 12 and 14 |
| 3 | gallery of diagrams |
| 4 | Latin-hypercube tutorial |
| 5 | detached branches |
| 6 | autophagy models (diagrams and per-model analysis) |
| 7 | dual phosphorylation |
| 8 | p53 isolas (the longest of blocks 1 to 9) |
| 9 | MAPK benchmark |
| 10 | autophagy Latin-hypercube study (long) |

## Python

Install once as in `README.md` (virtual environment `venv`), then

```bash
source venv/bin/activate                 # Windows: .\venv\Scripts\Activate.ps1
cd python
python run_all.py --list                 # prints the blocks and their scripts, runs nothing
python run_all.py                        # blocks 1 to 9; one line OK / FAIL per script
python run_all.py 2 3                    # only these blocks
python run_all.py 10 --jobs 64           # the autophagy Latin-hypercube study (--jobs = worker processes)
python check_outputs.py                  # lists expected output files that are missing
```

A single script is run in the same way, for example `python examples/tutorial/step01_fold_switch.py`.

Jupyter notebooks (28; they run the examples inside notebooks and write their results into Jupyter_Notebooks/outputs):

```bash
pip install jupyter ipykernel ipympl     # ipympl: figures with zoom and pan inside the notebooks
cd Jupyter_Notebooks
mkdir -p executed
for nb in [0-9]*.ipynb; do
  jupyter nbconvert --to notebook --execute --ExecutePreprocessor.timeout=-1 --output-dir executed "$nb" \
    > "executed/${nb%.ipynb}.log" 2>&1 && echo "OK   $nb" || echo "FAIL $nb"
done
```

## MATLAB

In MATLAB, open `matlab/run_all.m` and press Run, or type (with `matlab/` as the current folder or on the path)

```matlab
run_all('list')      % prints the blocks and their scripts, runs nothing
run_all              % blocks 1 to 9; one line OK / FAIL per script
run_all([2 3])       % only these blocks
run_all(10)          % the autophagy Latin-hypercube study
check_outputs        % lists expected output files that are missing
```

From a terminal: `cd matlab` and `matlab -batch "run_all"`. A single script is run by opening it and pressing
Run; it adds `matlab/bifkit` to the path by itself.

## Saving time on a computer with many cores

The blocks are independent, so they can be started at the same time, one command per block or group of blocks,
each in its own terminal:

```bash
python run_all.py 8 &            # p53 isolas (the longest block)
python run_all.py 7 &            # dual phosphorylation
python run_all.py 1 2 3 4 5 6 9  # the rest
```

and in MATLAB `matlab -batch "run_all(8)"`, `matlab -batch "run_all(7)"`, `matlab -batch "run_all([1:6 9])"`.
Each command saves its own list of OK / FAIL lines in `logs/run_all/run_all/run_all_blocks_<numbers>.txt`. The
results are the same as in one run; only the run times in `logs/runtime_report.csv` depend on the load.

On a computer shared with other users, limit the threads of the linear algebra, which otherwise take many
cores without a matching gain in speed (the systems solved are small):

- MATLAB: `maxNumCompThreads(8);` before `run_all` (for example `matlab -batch "maxNumCompThreads(8); run_all"`).
  One MATLAB then uses at most about 8 cores outside its parallel pool. Measured on a 64-core computer for
  the search for all steady states of a 14-variable model: 1 thread 1513 s, 8 threads 816 s.
- Python: BIFKIT keeps the linear algebra on one thread by itself (package `threadpoolctl`); the same time as
  with all threads was measured (242 s and 254 s). Parallel work is set with `--jobs` / `n_jobs`.
- Number of workers of the parallel scripts, the same choice in both languages: `python run_all.py --jobs 20`
  and `run_all([], 'jobs', 20)` in MATLAB (`run_all(10, 'jobs', 20)` for one block). With 1 everything runs one
  after the other. The results do not depend on the number of workers.

## Comparing the two languages

Both languages use the same models, parameter values, ranges, Latin-hypercube designs (same generator and
seeds) and step limits, so the outputs can be compared file by file:

- `data/tests/results_table/` of each language: the table of the common examples
  (`python tests/compare_results_tables.py <python csv> <matlab csv>` prints the differences);
- `data/benchmarks/mapk/`: BIFKIT against the exact answers of the MAPK benchmark, in each language;
- the CSV files of the Latin-hypercube studies have the same columns in both languages.

## Not run by `run_all`

- Scripts that need another program: `matlab/examples/tutorial/step13_matcont.m` and
  `matlab/examples/detached/embed_matcont.m` (MatCont). Tutorial step 12 writes the AUTO-07P files in any case
  and runs AUTO-07P only when `AUTO_DIR` is set.
- `fig7_explore` of the p53 study (prints only), and `simcheck2.py` / `simfine.py` of the autophagy study
  (single-sample simulations, see the autophagy README).
