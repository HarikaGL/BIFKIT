"""D08. Toggle switch with the Hill exponent as parameter
Expected: main branch for every d; isola, folds at d = 37.772 and 63.954 (found only with ds_max = 0.01: the isola states are within 7 % of the main branch)
Figure: python/figures/detached/d08_toggle_hill_isola/d08_toggle_hill_isola.png
Model reference: Kepley, Mischaikow and Queirolo, arXiv:2204.13739
Authors: Alka Singh, Guturu L. Harika, Krishnamachari Sriram
"""
from detached_examples import run

if __name__ == "__main__":
    run("D08")
