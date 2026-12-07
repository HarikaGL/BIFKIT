<p align="center">
  <picture>
    <source media="(prefers-color-scheme: dark)" srcset="docs/logo/bifkit_logo_dark.png">
    <img src="docs/logo/bifkit_logo.png" alt="BIFKIT: bifurcation analysis, MATLAB and Python" width="560">
  </picture>
</p>

<p align="center">
  <b>Automated, exhaustive one-parameter bifurcation analysis of ODE models,<br>
  and classification of their dynamics across parameter space.</b><br>
  Two implementations with the same methods and options: <b>MATLAB</b> and <b>Python</b>.
</p>

<p align="center">
  <a href="https://doi.org/10.5281/zenodo.24908431"><img src="https://zenodo.org/badge/DOI/10.5281/zenodo.24908431.svg" alt="DOI"></a>
  <a href="LICENSE"><img src="https://img.shields.io/badge/licence-MIT-blue.svg" alt="MIT licence"></a>
  <img src="https://img.shields.io/badge/Python-%E2%89%A53.9-blue.svg" alt="Python 3.9+">
  <img src="https://img.shields.io/badge/MATLAB-tested%20R2026a-orange.svg" alt="MATLAB">
</p>

---

## Contents

1. [What BIFKIT does](#what-bifkit-does)
2. [Folder structure](#folder-structure)
3. [Installation and first diagram](#installation-and-first-diagram)
4. [Documentation](#documentation)
5. [Reproducing every result](#reproducing-every-result)
6. [Results of the reference run](#results-of-the-reference-run)
7. [Requirements](#requirements)
8. [Citing BIFKIT](#citing-bifkit)
9. [Licence and contact](#licence-and-contact)

---

## What BIFKIT does

One call looks for **every steady-state branch** of an ODE model in a parameter range, without a starting
point, including branches that are not connected to the main curve (isolas, mushrooms, detached
bistability). It returns:

- the branches with their stability;
- refined **folds (LP)**, **Hopf points (HB**, with the first Lyapunov coefficient and so the criticality) and
  **branch points (BP**, pitchfork or transcritical, with branch switching);
- the **limit cycles** born at Hopf points or found by simulation, with folds of cycles (LPC), period doubling
  (PD) and torus (NS) points, and how each cycle branch ends (**SNIPER** or **saddle-loop homoclinic**);
- a **label** of the diagram (for example `LP+HB_super+SNIPER`), a **named shape** for every branch
  (S, Z, mushroom, inverted mushroom, isola, detached bistability, biphasic, irreversible) and the windows of
  multistability.

For polynomial and rational models (mass action, Michaelis–Menten, Hill functions with integer exponents) a
total-degree homotopy finds, with probability one, every isolated steady state at each seeding value of the
parameter, and BIFKIT checks that each of them lies on a traced branch.

The same analysis runs over a **Latin-hypercube sample** of parameter sets, in parallel, and writes a
labelled CSV dataset. Models can be given as text equations, Python dictionaries or MATLAB structures,
XPPAUT `.ode` files or SBML files. Diagrams export to **AUTO-07P** and **MatCont**.

---

## Folder structure

The two languages are **independent**: use either folder on its own. Both have the same inner folders, the
same example scripts (same names) and give the same results.

```
BIFKIT/
├── README.md            this file
├── RUN_STEPS.md         the commands that reproduce every figure and table, in both languages
├── SETTINGS.md          the default settings of MATLAB and Python side by side
├── SBML_IMPORT.md       what the SBML import reads, and what it refuses
├── CHANGELOG.md         what version 1.0.0 contains, and its known limits
├── CITATION.cff         how to cite BIFKIT
├── LICENSE              MIT licence
│
├── docs/                the documents of BIFKIT
│   ├── BIFKIT_Tutorial_MATLAB.pdf     Quick tutorial and all examples, MATLAB edition
│   ├── BIFKIT_Tutorial_Python.pdf     Quick tutorial and all examples, Python edition
│   ├── BIFKIT_Package_Guide.pdf       folders, examples in tutorial order, every function MATLAB | Python
│   ├── BIFKIT_Supplementary_Material.pdf  theory, numerical methods, validation, MATLAB vs Python
│   └── logo/                          the BIFKIT logo: light, dark and labelled versions and the icon (SVG and PNG)
│
├── matlab/              the MATLAB implementation
│   ├── bifkit/          the toolbox: bk_*.m (user functions) and bkx_*.m (internal helpers)
│   ├── templates/       TEMPLATE_my_model.m, TEMPLATE_lhs.m: copy one to start your own model
│   ├── examples/        tutorial, gallery, lhs_tutorial, detached, autophagy,
│   │                    dual_phosphorylation, p53_isolas, models
│   ├── benchmarks/      mapk: the dual futile cycle against its exact parametrisation
│   ├── tests/           test_bifkit_matlab, test_bifkit_sbml, quick_tutorial_check, ...
│   ├── run_all.m        runs everything, block by block (OK / FAIL per script)
│   ├── check_outputs.m  lists any expected output file that is missing
│   └── README.md        MATLAB-specific notes
│
├── python/              the Python implementation
│   ├── bifkit/          the toolbox (bifkit.py); installed with  pip install ./python
│   ├── templates/       TEMPLATE_my_model.py, TEMPLATE_lhs.py
│   ├── examples/        the same groups and script names as in MATLAB
│   ├── benchmarks/      mapk
│   ├── tests/           test_bifkit.py, test_sbml.py, quick_tutorial_check.py, ...
│   ├── Jupyter_Notebooks/  28 notebooks, one per section of the Tutorial (list in INDEX.md)
│   ├── run_all.py       runs everything, block by block
│   ├── check_outputs.py lists any expected output file that is missing
│   ├── pyproject.toml   package description and dependencies
│   └── README.md        Python-specific notes
│
└── results/
    └── reference_run/   console logs and run-time reports of the reference run of version 1.0.0
```

### The example groups (the same in both languages)

| Folder `examples/...` | What it contains |
|---|---|
| `tutorial/` | tutorial steps 1–12 and 14 (`step01_fold_switch` … `step14_cycles_beyond_hopf`); MATLAB also has `step13_matcont.m` |
| `gallery/` | the diagrams of the example gallery (`plot_all_diagrams`) |
| `lhs_tutorial/` | Latin-hypercube classification, step by step |
| `detached/` | sixteen small models with a detached branch (D01–D16) and the Latin-hypercube study `jce_lhs` |
| `autophagy/` | eight published autophagy models: diagrams, per-model analysis and Latin-hypercube studies |
| `dual_phosphorylation/` | symmetry breaking in dual-site phosphorylation networks, with the symbolic appendix |
| `p53_isolas/` | isolas of steady states and of limit cycles in a p53 model |
| `models/` | model files shared by the examples |

### Where results go

The repository holds **no computed results** in the code folders. Every script writes into the folders of its
own language, which are created when needed:

```
matlab/data/<group>/<example>/      python/data/<group>/<example>/       tables (CSV), MAT / pickle files
matlab/figures/<group>/<example>/   python/figures/<group>/<example>/    figures (PNG, 500 dpi)
matlab/logs/<group>/<example>/      python/logs/<group>/<example>/       console output of the script
matlab/logs/runtime_report.csv      python/logs/runtime_report.csv       hardware and run time of every script
```

The Jupyter notebooks write into `python/Jupyter_Notebooks/outputs/` instead, so they never overwrite the
results of `run_all`.

---

## Installation and first diagram

Download the repository (green **Code** button → *Download ZIP*, or `git clone https://github.com/HarikaGL/BIFKIT.git`), or the
archived release from Zenodo (<https://doi.org/10.5281/zenodo.24908431>). Unpack it; you get one folder `BIFKIT`.

### Python

```bash
cd BIFKIT
python3 -m venv venv
source venv/bin/activate                 # Windows: .\venv\Scripts\Activate.ps1
pip install -e ./python                  # BIFKIT with NumPy, SciPy, SymPy, Matplotlib, threadpoolctl, openpyxl
cd python
python tests/quick_tutorial_check.py     # 35 checks of the Quick tutorial
python tests/test_bifkit.py              # 59 checks (about 6 min on a 64-core server)
python tests/test_sbml.py                # 251 checks of the SBML import
```

```python
import bifkit as bk
model = bk.Model.from_text("""
u' = s + a1/(1 + v^n1) - u
v' = a2/(1 + u^n2) - v
par s=0, a1=4, a2=4, n1=3, n2=3
init u=0.1, v=3
""")
res = bk.bifurcation(model, "s", (0, 3))
res.summary(); res.plot("u")
```

### MATLAB

Nothing to install: every script of the package adds `matlab/bifkit` to the path by itself.

```matlab
cd BIFKIT/matlab/tests
quick_tutorial_check      % 28 checks of the Quick tutorial
test_bifkit_matlab        % 67 checks
test_bifkit_sbml          % 245 checks of the SBML import
```

For your own scripts: `addpath('/path/to/BIFKIT/matlab/bifkit')`, or start from `matlab/templates/`.

---

## Documentation

| Document | What it is for |
|---|---|
| [`docs/BIFKIT_Tutorial_Python.pdf`](docs/BIFKIT_Tutorial_Python.pdf) | Quick tutorial (installation, first diagram, the four ways to give a model) and every example step by step, Python edition |
| [`docs/BIFKIT_Tutorial_MATLAB.pdf`](docs/BIFKIT_Tutorial_MATLAB.pdf) | the same, MATLAB edition |
| [`docs/BIFKIT_Supplementary_Material.pdf`](docs/BIFKIT_Supplementary_Material.pdf) | the theory, the numerical methods, the validation against exact and published results, and the comparison of the MATLAB and Python implementations (Supplementary data of the article) |
| [`docs/BIFKIT_Package_Guide.pdf`](docs/BIFKIT_Package_Guide.pdf) | the folder structure, which folders a run creates, the examples in tutorial order, and every function in a table MATLAB function \| Python function \| what it does |
| [`RUN_STEPS.md`](RUN_STEPS.md) | the commands that reproduce every result |
| [`SETTINGS.md`](SETTINGS.md) | every default setting, MATLAB next to Python |
| [`SBML_IMPORT.md`](SBML_IMPORT.md) | the SBML import |
| [`python/Jupyter_Notebooks/`](python/Jupyter_Notebooks/) | 28 notebooks that run the examples interactively |
| [`matlab/README.md`](matlab/README.md), [`python/README.md`](python/README.md) | notes on each implementation |

The theory, the numerical methods and the validation are described in the Supplementary material (`docs/BIFKIT_Supplementary_Material.pdf`).

### The logo

<p align="center"><img src="docs/logo/bifkit_logo_labeled.png" alt="BIFKIT logo with labels" width="520"></p>

Each letter of the logo carries a bifurcation in the style of BIFKIT's diagrams (stable solid, unstable dotted):
the **B** a fold (LP), the two **I**s a Hopf point, the **K** a pitchfork and the **T** an isola.
Logo designed by Guturu L. Harika.

---

## Reproducing every result

Both languages run the same ten blocks (details and options in [`RUN_STEPS.md`](RUN_STEPS.md)):

| Block | Content |
|---|---|
| 1 | tests |
| 2 | tutorial steps 1–12 and 14, and the pipeline figure |
| 3 | gallery of diagrams |
| 4 | Latin-hypercube tutorial |
| 5 | detached branches |
| 6 | autophagy models (diagrams and per-model analysis) |
| 7 | dual phosphorylation |
| 8 | p53 isolas |
| 9 | MAPK benchmark |
| 10 | autophagy Latin-hypercube study (long) |

```bash
# Python (in BIFKIT/python, with the environment above)
python run_all.py --jobs 20              # blocks 1-9
python run_all.py 10 --jobs 20           # block 10
python check_outputs.py                  # every expected output file present?
```

```matlab
% MATLAB (in BIFKIT/matlab)
run_all([], 'jobs', 20)                  % blocks 1-9
run_all(10, 'jobs', 20)                  % block 10
check_outputs                            % every expected output file present?
```

`--jobs` / `'jobs'` sets the number of parallel workers; the results do not depend on it.

---

## Results of the reference run

All numbers in the article, the Supplementary data and the Tutorials come from one complete run of version
1.0.0 in a new, empty folder on a Linux server (AMD EPYC 9334, 64 cores, 251 GB RAM, Red Hat Enterprise Linux
9.8; MATLAB R2026a; Python 3.9.25, NumPy 2.0.2, SciPy 1.13.1; 20 workers). Its console logs and run-time
reports are in [`results/reference_run/`](results/reference_run/).

| | MATLAB | Python |
|---|---|---|
| blocks 1–9 | 46 of 46 scripts, 61 min | 48 of 48 scripts, 86 min |
| block 10 (autophagy LHS study) | 8 of 8 scripts, 43 min | 13 of 13 scripts, 54 min |
| tests | 67/67, 245/245, 28/28 | 59/59, 251/251, 35/35 |

Over the 1860 samples of the autophagy Latin-hypercube study the two languages give the same class label in
1852; the other 8 differ only in the end of a limit-cycle branch (see `CHANGELOG.md`, Known limits).

---

## Requirements

- **Python** 3.9 or newer with NumPy, SciPy (1.11 or newer), SymPy, Matplotlib, threadpoolctl and openpyxl
  (all installed by `pip install ./python`). Notebooks: `pip install -e "./python[notebooks]"`.
- **MATLAB**: tested with R2026a. Optional: Parallel Computing Toolbox (parallel runs; otherwise serial),
  Symbolic Math Toolbox (only for the search of all steady states of polynomial and rational models).
- Optional: AUTO-07P and gfortran (to run the AUTO export), MatCont (MATLAB).
- Tested on Linux (Red Hat Enterprise Linux 9.8).

---

## Citing BIFKIT

If you use BIFKIT, please cite the article and the archived software (see also [`CITATION.cff`](CITATION.cff)):

> Singh A., Harika G.L. and Sriram K. BIFKIT: automated, exhaustive bifurcation analysis of ODE models and their
> classification across parameter space. *Bioinformatics* (submitted).

> Singh A., Harika G.L. and Sriram K. BIFKIT 1.0.0 (software). Zenodo. <https://doi.org/10.5281/zenodo.24908431>

---

## Licence and contact

BIFKIT is free software under the [MIT licence](LICENSE).

Authors: Alka Singh, Guturu L. Harika and Krishnamachari Sriram, Department of Computational Biology,
Indraprastha Institute of Information Technology Delhi (IIIT-Delhi), New Delhi, India.

**Contributions.** Krishnamachari Sriram conceived the study, wrote the manuscript and supervised the work.
Alka Singh (Python) and Guturu L. Harika (MATLAB) wrote, reviewed and tested the two implementations, ran the
computations and checked the results against each other. Guturu L. Harika designed the BIFKIT logo.

Contact: Krishnamachari Sriram, <sriramk@iiitd.ac.in>. Questions and bug reports: [GitHub issues](https://github.com/HarikaGL/BIFKIT/issues).
