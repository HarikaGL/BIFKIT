"""The whole Latin-hypercube study of one autophagy model, in one command (as MATLAB run_lhs_modelA.m ...):
    python run_lhs_model.py KEY [n_jobs [long|short]]        e.g.  python run_lhs_model.py A 64
runs, in this order, lhs_run.py (all samples of the design, sizes N_SAMPLES of lhs_run.py), analyse_lhs.py,
infl.py, gallery.py and write_csv.py (lhs_KEY_features.csv). Output: python/data|figures|logs/autophagy/lhs_KEY/ (see folders.py).
KEY: A B C D E F H1 H2 H3 H2m H3m; n_jobs: number of worker processes (default: all cores this process may use);
short: at most 600 s of limit cycles per parameter set (default long: step limits only).
Authors: Alka Singh, Guturu L. Harika, Krishnamachari Sriram
"""
import os, subprocess, sys
HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import lhs_run  # noqa: E402

if __name__ == "__main__":
    key = sys.argv[1]
    n_jobs = sys.argv[2] if len(sys.argv) > 2 else str(lhs_run.bk.available_cores())
    mode = sys.argv[3] if len(sys.argv) > 3 else "long"
    N = lhs_run.N_SAMPLES[key]
    steps = [["lhs_run.py", key, str(N), "1", str(N), "lhs_%s_1_%d.pkl" % (key, N), n_jobs, mode],
             ["analyse_lhs.py", key], ["infl.py", key], ["gallery.py", key], ["write_csv.py", key]]
    for st in steps:
        print("--- python " + " ".join(st), flush=True)
        r = subprocess.run([sys.executable, os.path.join(HERE, st[0])] + st[1:])
        if r.returncode:
            sys.exit("stopped: %s ended with an error (its console output is in python/logs/autophagy/lhs_%s/)" % (st[0], key))
    print("done: python/data|figures|logs/autophagy/lhs_%s/" % key)
