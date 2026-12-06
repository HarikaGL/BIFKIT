"""Runs every Python script of BIFKIT in order and reports OK / FAIL for each.

    python run_all.py                 everything except the long autophagy Latin-hypercube study
    python run_all.py --list          only list the runs, with their numbers
    python run_all.py 3 4             only the blocks with these numbers (1 tests, 2 tutorial, 3 gallery,
                                      4 LHS tutorial, 5 detached, 6 autophagy diagrams, 7 dual phosphorylation,
                                      8 p53 isolas (the longest), 9 MAPK benchmark, 10 autophagy LHS study)
    python run_all.py 10 --jobs 64    the autophagy Latin-hypercube study (long)
    python run_all.py --jobs 20       --jobs N: every parallel script uses N worker processes (default: all cores
                                      this process may use; the MATLAB version has the same option:
                                      run_all(blocks, 'jobs', N))

It can be started from any folder. Each script writes into the folders of its own name,
python/figures|data|logs/<group>/<example>/, and saves its console output there. The lines printed here are
also saved in python/logs/run_all/run_all/run_all.txt (run_all_blocks_<numbers>.txt when blocks are named).
On a computer with many cores the blocks can be started at the same time, one command per block (for example
"python run_all.py 8" and "python run_all.py 2 3 4" in two terminals): the scripts write to different folders. Afterwards: python check_outputs.py lists what is missing.
Authors: Alka Singh, Guturu L. Harika, Krishnamachari Sriram
"""
import os, subprocess, sys, time
HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import bifkit as bk

E = os.path.join("examples")
LHS_KEYS = ["A", "B", "C", "D", "E", "F", "H1", "H2", "H3", "H2m", "H3m"]
BLOCKS = [
    (1, "tests", [["tests/test_bifkit.py"], ["tests/test_sbml.py"], ["tests/quick_tutorial_check.py"], ["tests/results_table.py"]]),
    (2, "tutorial", [[E + "/tutorial/step%02d_%s.py" % (k, n)] for k, n in (
        (1, "fold_switch"), (2, "pitchfork"), (3, "hopf_cycles"), (4, "conservation_totals"), (5, "symmetry"),
        (6, "xpp_import"), (7, "sniper_homoclinic"), (8, "lhs_classification"), (9, "potential_vs_inverse"),
        (10, "detached_lhs_parallel"), (10, "full1000"), (11, "mapk_detached_lhs"), (12, "auto07p"), (14, "cycles_beyond_hopf"))] + [[E + "/tutorial/make_pipeline_figure.py"]]),
    (3, "gallery", [[E + "/gallery/plot_all_diagrams.py"]]),
    (4, "lhs_tutorial", [[E + "/lhs_tutorial/" + n + ".py"] for n in (
        "lhs01_fold_switch", "lhs02_pitchfork", "lhs03_hopf_cycles", "lhs04_conservation_totals", "lhs05_symmetry",
        "lhs06_xpp_hsp90", "lhs07_cycle_end", "lhs09_published_robustness", "lhs12_auto_export")]),
    (5, "detached", [[E + "/detached/run_all_detached.py"], [E + "/detached/jce_lhs.py"]]),
    (6, "autophagy", [[E + "/autophagy/run_autophagy_diagrams.py"]]
        + [[E + "/autophagy/run_bifkit_model%s.py" % k] for k in "ABCDEFH"]
        + [[E + "/autophagy/lhs/gen_param_table.py"], [E + "/autophagy/models/netH.py"]]),
    (7, "dual_phosphorylation", [[E + "/dual_phosphorylation/dual_phosphorylation.py", "--cycles"],
                                 [E + "/dual_phosphorylation/appendix1_symbolic.py"]]),
    (8, "p53_isolas", [[E + "/p53_isolas/isola_variety.py"], [E + "/p53_isolas/run_all.py"]]),
    (9, "benchmarks", [["benchmarks/mapk/gen_exact.py"], ["benchmarks/mapk/run_bifkit.py"], ["benchmarks/mapk/compare.py"]]),
    (10, "autophagy LHS study (long)", [[E + "/autophagy/lhs/run_lhs_model.py", k, "@JOBS"] for k in LHS_KEYS]
         + [[E + "/autophagy/lhs/figs_lhs.py"], [E + "/autophagy/lhs/build_xlsx.py"]]),
]


def main(argv):
    jobs = str(bk.available_cores())      # all cores this process may use; --jobs or BIFKIT_JOBS sets a smaller number
    env = dict(os.environ)
    if "--jobs" in argv:
        i = argv.index("--jobs"); jobs = argv[i + 1]; argv = argv[:i] + argv[i + 2:]
        env["BIFKIT_JOBS"] = jobs         # the scripts started below read the number of workers from this variable
    listing = "--list" in argv
    which = [int(a) for a in argv if a.isdigit()] or [b[0] for b in BLOCKS if b[0] != 10]
    if listing:
        for num, name, runs in BLOCKS:
            print("%2d  %s" % (num, name))
            for r in runs:
                print("      python " + " ".join(r).replace("@JOBS", jobs))
        return 0
    # saves the lines printed here: run_all.txt, or run_all_blocks_<numbers>.txt when blocks are named, so that
    # several blocks can be started at the same time (one command per block) without mixing their lines
    chosen = [a for a in argv if a.isdigit()]
    bk.example("run_all", "run_all", log="blocks_" + "_".join(chosen) if chosen else None)
    nok = nrun = 0; failed = []
    t00 = time.time()
    for num, name, runs in BLOCKS:
        if num not in which:
            continue
        print("\n=== %d. %s" % (num, name), flush=True)
        for r in runs:
            cmd = [a.replace("@JOBS", jobs) for a in r]
            t = time.time()
            p = subprocess.run([sys.executable, os.path.join(HERE, cmd[0])] + cmd[1:], capture_output=True, text=True, env=env)
            ok = p.returncode == 0; nok += ok; nrun += 1
            last = ([ln for ln in p.stdout.splitlines() if "checks passed" in ln or "examples the same" in ln] or [""])[-1]
            print("%s %-62s %8.1f s  %s" % ("OK  " if ok else "FAIL", " ".join(cmd), time.time() - t, last.strip()), flush=True)
            if not ok:
                failed.append(" ".join(cmd)); print("exit code %d" % p.returncode, flush=True); print(p.stderr[-2000:], flush=True)
    print("\n%d of %d runs completed in %.0f min" % (nok, nrun, (time.time() - t00) / 60))
    for f in failed:
        print("FAILED: " + f)
    print("next: python check_outputs.py")
    return 0 if nok == nrun else 1


if __name__ == "__main__":
    sys.exit(main(sys.argv[1:]))
