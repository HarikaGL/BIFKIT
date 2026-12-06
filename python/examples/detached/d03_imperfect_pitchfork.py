"""D03. Imperfect pitchfork: detached bistability
Expected: main branch x > 0; detached branch x < 0 that starts at a fold at lam = 3 (e/2)^(2/3) = 0.4072
Figure: python/figures/detached/d03_imperfect_pitchfork/d03_imperfect_pitchfork.png
Model reference: Golubitsky and Schaeffer, Singularities and Groups in Bifurcation Theory, Vol. I (1985), Ch. III-IV
Authors: Alka Singh, Guturu L. Harika, Krishnamachari Sriram
"""
from detached_examples import run

if __name__ == "__main__":
    run("D03")
