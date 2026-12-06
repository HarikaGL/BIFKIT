"""D12. Mutual inhibition with a new parameter beta: broken pitchfork (modified)
Expected: main branch (p1 low); detached branch from a fold at alpha = 1.16707 (equation modified: beta multiplies the production of p2; beta = 1 is the paper's symmetric pitchfork)
Figure: python/figures/detached/d12_jce_mutual_inhibition/d12_jce_mutual_inhibition.png
Model reference: Sriram, J. Chem. Educ. 103:5574 (2026)
Authors: Alka Singh, Guturu L. Harika, Krishnamachari Sriram
"""
from detached_examples import run

if __name__ == "__main__":
    run("D12")
