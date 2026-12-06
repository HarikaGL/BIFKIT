"""
TEMPLATE: Latin hypercube sampling + codimension-1 classification (parallel), as matlab/TEMPLATE_lhs.m.
Edit the marked blocks and run:   python TEMPLATE_lhs.py
The design (n_samples, seed) gives the same parameter sets as the MATLAB template.
Output, in folders made automatically (no path to edit): python/data/my_models/<name>/ (.pkl, .csv),
python/figures/my_models/<name>/<name>_report.png and the console output in python/logs/my_models/<name>/.
Authors: Alka Singh, Guturu L. Harika, Krishnamachari Sriram
"""
import os, sys
sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), ".."))   # the python/ folder (it holds the bifkit folder)
import matplotlib.pyplot as plt
import bifkit as bk

EX = bk.example("my_models", "my_lhs")

# >>> 1. YOUR MODEL (text, XPPAUT file or dict) [BIFKIT] --------------------------------------------
model = bk.Model.from_text("""
H(x,J,n) = (x/J)^n/(1+(x/J)^n)
A' = ga0 + gas*H(S,Jas,nas) + gab*(1-H(B,Jab,nab)) - gma*A
B' = gb0 + gbs*H(S,Jbs,nbs) + gba*(1-H(A,Jba,nba)) + gbb*H(B,Jbb,nbb) - gmb*B
par S=1, ga0=5, gas=50, gab=50, gb0=5, gbs=50, gba=50, gbb=50, Jas=100, Jbs=100, Jab=1000, Jba=1000, Jbb=1000
par nas=4, nbs=4, nab=4, nba=4, nbb=4, gma=0.05, gmb=0.05
init A=100, B=100
""", name="ppMISA")

# >>> 2. BIFURCATION PARAMETER AND THE PARAMETERS TO SAMPLE ----------------------------------
parameter, prange = "S", (0.1, 2000)
spec = [("gab", (1, 100), "log"),           # name, (lo, hi), "log", "lin" or "int"
        ("gbb", (1, 100), "log"),
        ("Jab", (100, 5000), "log"),
        ("Jbb", (100, 5000), "log"),
        ("nbb", (1, 10), "int")]            # integer parameter (Hill coefficient)
fixed = {}                                  # other parameters changed for every sample

# >>> 3. RUN (worker processes; n_jobs=-1 uses all cores) [BIFKIT] ------------------------------------
if __name__ == "__main__":                  # needed on Windows and macOS (worker processes)
    out = bk.lhs_classify(model, parameter, prange, spec, n_samples=500, seed=0, fixed=fixed,
                          cycles=True, amplitude_var="B", n_jobs=-1,
                          save_file=EX.file("data", EX.name + ".pkl"), csv_file=EX.file("data", EX.name + ".csv"))
    bk.lhs_report(out, pair=(0, 1), path=EX.file("figures", EX.name + "_report.png"))
    # a sample in detail (recomputed): diagram + limit-cycle min/max
    # bk.lhs_plot_sample(model, out, 7, "B")
    plt.show()

# >>> 4. (optional) the same design in blocks: separate sessions, cores or cluster jobs ---------
# each session runs its own indices of the same design (same n_samples and seed) ...
#   bk.lhs_classify(model, parameter, prange, spec, n_samples=500, seed=0, fixed=fixed,
#                   indices=range(1, 251), save_file=EX.file("data", "lhs_part1.pkl"))      # session 1
#   bk.lhs_classify(..., indices=range(251, 501), save_file=EX.file("data", "lhs_part2.pkl"))  # session 2
# ... and one session joins them:
#   out = bk.lhs_merge(EX.file("data", "lhs_part*.pkl"), csv_file=EX.file("data", EX.name + ".csv"), save_file=EX.file("data", EX.name + ".pkl"))
