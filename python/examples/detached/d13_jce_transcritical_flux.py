"""D13. Transcritical example with a constant flux h (modified)
Expected: h = 0 is the transcritical example of the source; h = -0.05 separates it into two branches, the one with p > 0 starts at a fold at alpha = 1 - h + 2 sqrt(-h) = 1.49721 (p = 0.2236); equation modified: the term +h is new
Figure: python/figures/detached/d13_jce_transcritical_flux/d13_jce_transcritical_flux.png
Model reference: Sriram, J. Chem. Educ. 103:5574 (2026)
Authors: Alka Singh, Guturu L. Harika, Krishnamachari Sriram
"""
from detached_examples import run

if __name__ == "__main__":
    run("D13")
