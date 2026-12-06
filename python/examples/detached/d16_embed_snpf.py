"""D16. SNPF with a constant flux h (modified)
Expected: published: pitchfork at s = 0 and two folds at s = 1/4; with h = 0.01 the pitchfork breaks into two disconnected branches, with folds at s = 0.08683, 0.235907 and 0.264193
Figure: python/figures/detached/d16_embed_snpf/d16_embed_snpf.png (published | modified equation)
Model reference: Harika and Sriram, ACS Omega 11:57307 (2026)
Authors: Alka Singh, Guturu L. Harika, Krishnamachari Sriram
"""
from detached_examples import run

if __name__ == "__main__":
    run("D16")
