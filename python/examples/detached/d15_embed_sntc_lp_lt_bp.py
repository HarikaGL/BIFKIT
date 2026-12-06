"""D15. SNTC (LP < BP) with a constant flux h (modified)
Expected: published: transcritical at s = 0 and a fold at s = -1/4; with h = 0.01 the branches separate and the lower branch is detached, starting at a fold at s = -0.230371
Figure: python/figures/detached/d15_embed_sntc_lp_lt_bp/d15_embed_sntc_lp_lt_bp.png (published | modified equation)
Model reference: Harika and Sriram, ACS Omega 11:57307 (2026)
Authors: Alka Singh, Guturu L. Harika, Krishnamachari Sriram
"""
from detached_examples import run

if __name__ == "__main__":
    run("D15")
