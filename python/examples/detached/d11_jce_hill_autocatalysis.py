"""D11. Hill autocatalysis: saddle-node with detached bistability
Expected: p = 0 for every alpha (main branch); detached branch from a fold at alpha = 2, p = 1 (exact: alpha = p + 1/p)
Figure: python/figures/detached/d11_jce_hill_autocatalysis/d11_jce_hill_autocatalysis.png
Model reference: Sriram, J. Chem. Educ. 103:5574 (2026)
Authors: Alka Singh, Guturu L. Harika, Krishnamachari Sriram
"""
from detached_examples import run

if __name__ == "__main__":
    run("D11")
