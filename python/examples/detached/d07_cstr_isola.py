"""D07. Non-adiabatic CSTR
Expected: main branch at low conversion; isola (ignited states), folds at Da = 0.0036207 and 0.17764
Figure: python/figures/detached/d07_cstr_isola/d07_cstr_isola.png
Model reference: Uppal, Ray and Poore, Chem. Eng. Sci. 31:205 (1976)
Authors: Alka Singh, Guturu L. Harika, Krishnamachari Sriram
"""
from detached_examples import run

if __name__ == "__main__":
    run("D07")
