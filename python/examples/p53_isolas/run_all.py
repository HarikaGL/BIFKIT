"""Reproduce the figures of Xu, Zhu, Lou & Wu (2026), "Isolas dynamics: a potential mechanism underlying
DNA damage repair", J. Dyn. Diff. Equat., with Python bifkit (as run_all.m of the MATLAB version).
    python run_all.py              compute (resumable) and all figures
    python run_all.py plots        only the figures (the compute scripts were run before)
The compute scripts save to python/data/p53_isolas/p53_study/ and resume after an interruption; the plot
scripts only read that folder and write python/figures/p53_isolas/p53_study/ (event tables: the data folder).
Every step saves its console output in python/logs/p53_isolas/p53_study/p53_study_<step>.txt.
Authors: Alka Singh, Guturu L. Harika, Krishnamachari Sriram
"""
import os, subprocess, sys
HERE = os.path.dirname(os.path.abspath(__file__))
COMPUTE = ["fig4_compute",          # Fig 4: Hopf locus, cycle branches (isolas of cycles)
           "fig35689_compute",      # Figs 3, 5, 6, 8, 9
           "refine_compute"]        # finer scans near codimension-2 points, dense alpha0 = 0.052 isola
PLOTS = ["fig3_plot", "fig4_plot", "fig5_plot", "fig6_plot", "fig7_phase_portraits", "fig8_plot", "fig9_plot"]

if __name__ == "__main__":
    steps = PLOTS if "plots" in sys.argv[1:] else COMPUTE + PLOTS
    for st in steps:
        print("--- python %s.py" % st, flush=True)
        r = subprocess.run([sys.executable, os.path.join(HERE, st + ".py")])
        if r.returncode:
            sys.exit("stopped: %s.py ended with an error (its console output is in python/logs/p53_isolas/p53_study/)" % st)
    print("done: python/data|figures|logs/p53_isolas/p53_study/")
