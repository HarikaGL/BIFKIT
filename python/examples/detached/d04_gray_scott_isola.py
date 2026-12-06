"""D04. Cubic autocatalysis with catalyst decay (Gray-Scott)
Expected: b = 0 for every tau (main branch); isola with folds at tau = 7.639 and 52.361 (exact: 4 k2^2 tau^2 + (8 k2 - 1) tau + 4 = 0)
Figure: python/figures/detached/d04_gray_scott_isola/d04_gray_scott_isola.png
Model reference: Gray and Scott, Chem. Eng. Sci. 38:29 (1983)
Authors: Alka Singh, Guturu L. Harika, Krishnamachari Sriram
"""
from detached_examples import run

if __name__ == "__main__":
    run("D04")
