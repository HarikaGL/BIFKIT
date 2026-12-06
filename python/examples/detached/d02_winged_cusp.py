"""D02. Winged cusp: main branch and isola
Expected: main branch x < -1.532 without folds; isola for -0.347 < x < 1.879, folds at lam = -sqrt(3) and sqrt(3)
Figure: python/figures/detached/d02_winged_cusp/d02_winged_cusp.png
Model reference: Golubitsky and Schaeffer, Singularities and Groups in Bifurcation Theory, Vol. I (1985), Ch. III-IV
Authors: Alka Singh, Guturu L. Harika, Krishnamachari Sriram
"""
from detached_examples import run

if __name__ == "__main__":
    run("D02")
