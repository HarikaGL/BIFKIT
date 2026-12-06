# Reference run of BIFKIT 1.0.0

Every number, figure and run time in the article, the Supplementary data and the Tutorials comes from this run:
one complete run of the package in a new, empty folder on a Linux server (AMD EPYC 9334, 2 x 32 cores,
251 GB RAM, Red Hat Enterprise Linux 9.8), MATLAB R2026a and Python 3.9.25 (NumPy 2.0.2, SciPy 1.13.1,
SymPy 1.14.0, Matplotlib 3.9.4), 20 parallel workers and one maths thread per process.

| File | Content |
|---|---|
| `console_logs/matlab_blocks_1_9.txt` | MATLAB `run_all([], 'jobs', 20)`: one OK/FAIL line per script; 46 of 46 completed in 61 min |
| `console_logs/matlab_block_10.txt` | MATLAB `run_all(10, 'jobs', 20)`: the autophagy Latin-hypercube study; 8 of 8 in 43 min |
| `console_logs/python_blocks_1_9.txt` | Python `run_all.py --jobs 20`; 48 of 48 in 86 min |
| `console_logs/python_block_10.txt` | Python `run_all.py 10 --jobs 20`; 13 of 13 in 54 min |
| `runtime_reports/runtime_report_matlab.csv`, `runtime_report_python.csv` | `logs/runtime_report.csv` of each language: hardware and run time of every script |
| `runtime_reports/run_all_*.txt` | the OK/FAIL summary lines written by `run_all` in each language |

The figures and data tables are not stored here: they are made again by the commands in `RUN_STEPS.md`
(about 104 min in MATLAB and 140 min in Python on this server).
