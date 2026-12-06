"""Run every LHS example in order and report pass/fail. Usage: python run_all.py [name ...]

Each lhs0*.py script samples the model of the tutorial step of the same number over a Latin
hypercube, classifies every sample, and - where the model has a closed-form criterion - checks
the classification against the exact answer sample by sample. Each script writes into the folders of
its own name: python/figures/lhs_tutorial/<name>/ (figures), python/data/lhs_tutorial/<name>/ (.pkl, .csv)
and python/logs/lhs_tutorial/<name>/ (console output).
Authors: Alka Singh, Guturu L. Harika, Krishnamachari Sriram
"""
import os
import subprocess
import sys
import time

HERE = os.path.dirname(os.path.abspath(__file__))


def main(argv):
    if argv:
        scripts = [a if a.endswith(".py") else a + ".py" for a in argv]
    else:
        scripts = sorted(f for f in os.listdir(HERE)
                         if f.startswith("lhs0") or f.startswith("lhs1"))
        scripts = [f for f in scripts if f.endswith(".py")]
    print("running %d LHS examples\n" % len(scripts))
    nok = 0
    for f in scripts:
        t = time.time()
        p = subprocess.run([sys.executable, os.path.join(HERE, f)],
                           capture_output=True, text=True)
        ok = p.returncode == 0
        nok += ok
        print("%s %-34s %6.1f s" % ("OK  " if ok else "FAIL", f, time.time() - t))
        if not ok:
            print(p.stderr[-2000:])
    print("\n%d of %d examples completed; output in python/figures|data|logs/lhs_tutorial/<name>/" % (nok, len(scripts)))
    return 0 if nok == len(scripts) else 1


if __name__ == "__main__":
    sys.exit(main(sys.argv[1:]))
