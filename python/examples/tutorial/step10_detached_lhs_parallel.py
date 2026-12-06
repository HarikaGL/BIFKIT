"""Tutorial step 10 - Detached (noncanonical) switches over a large number of parameter sets, in
parallel: bifkit, the inverse method and the pseudo-potential search on the same Latin hypercube
design of the 19 ppMISA parameters (the same study as step10_detached_lhs_parallel.m of the MATLAB version).

The design reproduces the ranges of Barik's parameter sampler (ppmisa.SPEC: uniform rates, integer
Hill coefficients 1..10 - the 'int' scale of bk.lhs - and log-uniform thresholds). Every parameter
set is analysed by
    bifkit            bk.lhs_classify (codimension-1 label, shape, all branches stored)
    inverse method    ppmisa.inverse (exact reference: it cannot miss a branch of this model)
    pseudo-potential  ppmisa.potential in 'search' mode (Barik's two-stage grid pipeline)
and all three are named with Barik's switch names (ppmisa.name).

Parallel execution, three ways (the results are identical, because the design depends only on
n_samples and seed, and every sample is computed deterministically):
  (a) one session, several processes: ppmisa.run_block(n, seed, range(1, n + 1)) (n_jobs = -1: all cores);
  (b) several sessions or cluster jobs, each with its own block of indices, e.g. job k of K:
          idx = range(k, n + 1, K)        # or a contiguous block
          ppmisa.run_block(n, seed, idx, "step10_block%d.pkl" % k)
      then ppmisa.merge_blocks joins the files (bk.lhs_merge checks they belong to one design);
  (c) serially: ppmisa.run_block(n, seed, range(1, n + 1), n_jobs=1) - slow for large n.
This script uses block files if they exist in the data folder of this example (step10_blocks/, produced
with (b); a block file is written as soon as it is finished, so an interrupted study resumes where it
stopped), and otherwise runs a small design of 60 parameter sets with (a).
On Windows/macOS keep the calls inside `if __name__ == "__main__":` (spawn start method).
Output: python/data|figures|logs/tutorial/step10_detached_lhs_parallel/
Model reference: ppMISA network, Das and Barik, iScience 26:106379 (2023)
Authors: Alka Singh, Guturu L. Harika, Krishnamachari Sriram
"""
import glob, os, sys
HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.join(HERE, "..", ".."))        # the python/ folder (it holds the bifkit folder)
sys.path.insert(0, HERE)
import numpy as np
import bifkit as bk
import ppmisa

if __name__ == "__main__":
    EX = bk.example("tutorial", "step10_detached_lhs_parallel")
    files = sorted(glob.glob(os.path.join(EX.data, "step10_blocks", "step10_block*.pkl")))
    if files:
        R = ppmisa.merge_blocks(files)
        print("merged %d blocks: %d samples of a %d-point design (seed %d)" % (R["n_blocks"], len(R["cmp"]), R["n"], R["seed"]))
    else:
        n = 60                                 # small default; step10_full1000.py runs the full study (n = 1000)
        # bifkit, inverse method and pseudo-potential search on every sample of the design [BIFKIT]
        R = ppmisa.run_block(n, 1, range(1, n + 1), EX.file("data", "step10_detached_lhs_parallel_small.pkl"))
    # agreement of the three methods, class counts, misses with their causes, two figures
    st = ppmisa.compare_report(R, EX)
    # bifkit's own shape labels for the same sets (detached branches = isolas in this model)
    lab = [s["shape_label"] for s in R["out"].samples]
    print("\nbifkit shape labels: %d with an isola, %d mushrooms (S+Z or Z+S)"
          % (sum("isola" in s for s in lab), sum("mushroom" in s for s in lab)))
    bk.lhs_to_csv(R["out"], EX.file("data", "step10_detached_lhs_parallel_bifkit.csv"))
    num = lambda v, d: " ".join("%.*g" % (d, x) for x in np.ravel(v))
    with open(EX.file("data", "step10_detached_lhs_parallel_comparison.csv"), "w") as fid:
        fid.write("index,name_inverse,name_bifkit,name_potential,folds_inverse,folds_bifkit,folds_potential,t_inverse,t_bifkit,t_potential\n")
        for c in R["cmp"]:
            fid.write('%d,"%s","%s","%s","%s","%s","%s",%.3f,%.3f,%.3f\n' % (
                c["index"], c["name_inv"], c["name_bk"], c["name_pot"], num(c["SN_inv"], 8), num(c["SN_bk"], 8),
                num(c["SN_pot"], 6), c["t_inv"], c["t_bk"], c["t_pot"]))
