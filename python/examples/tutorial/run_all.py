"""Runs every tutorial step in order and reports pass/fail. Usage: python run_all.py
Authors: Alka Singh, Guturu L. Harika, Krishnamachari Sriram
"""
import os, subprocess, sys, time
HERE = os.path.dirname(os.path.abspath(__file__))
steps = sorted(f for f in os.listdir(HERE) if f.startswith("step") and f.endswith(".py"))
for f in steps:
    t = time.time()
    p = subprocess.run([sys.executable, os.path.join(HERE, f)], capture_output=True, text=True)
    print(f"{'OK  ' if p.returncode == 0 else 'FAIL'} {f:34s} {time.time() - t:6.1f} s")
    if p.returncode:
        print(p.stderr[-2000:])
print("outputs in figures/tutorial/, data/tutorial/ and logs/tutorial/ of", os.path.abspath(os.path.join(HERE, "..", "..")))
