"""Models E (Tavassoly et al. 2015) and F (Hajdu et al. 2023) in bifkit text format.
Model E: living-cell branch (CASP = 0, so total Beclin-1 BECN1T is constant); apoptosis is the
event BH3 >= BCL2mit, so its threshold in stress is where the stable BH3 crosses BCL2mit.
stress = cisplatin dose C (the paper's C, in the units where C = 20 matches 20 uM).
Authors: Alka Singh, Guturu L. Harika, Krishnamachari Sriram
"""
E = """
# Model E: Tavassoly et al. 2015, CPT Pharmacometrics Syst Pharmacol 4:263 (autophagy-apoptosis, cisplatin)
tATG5 = 1 - ATG5
BCL2U = BCL2ER - BCL2P
BECN1U = BECN1T - BECN1P
LIGT = IP3RT + BECN1U
LIGF = LIGT - BCL2U
IP3RF = IP3RT*LIGF/LIGT
BECN1F = BECN1U*LIGF/LIGT
fCa = CaT - Ca
ATG5' = cA*(1/(1 + exp(-rA*(wA0 - CALP))) - ATG5)
ATG13' = cG*(1/(1 + exp(-rG*(wG0 - MTOR))) - ATG13)
ATPHG' = ka*(BECN1F + BECN1P)*ATG13*ATG5 - kda*ATPHG
BCL2P' = cB*(BCL2ER/(1 + exp(-rB*(JNK - wB0))) - BCL2P)
BECN1P' = cL*(BECN1T/(1 + exp(-rL*(DAPK - wL0))) - BECN1P)
BH3' = cH*(1/(1 + exp(-rH*(-wH0 + wHS*S + wHCa*Ca + tATG5))) - BH3)
Ca' = kout*IP3RF*(CaT - Ca) - kin*Ca
CALP' = cC*(1/(1 + exp(-rC*(Ca - wC0))) - CALP)
DAPK' = cD*(1/(1 + exp(-rD*(S - wD0))) - DAPK)
JNK' = cJ*(1/(1 + exp(-rJ*(S - wJ0))) - JNK)
MTOR' = cT*(1/(1 + exp(-rT*(wT0 - Ca))) - MTOR)
S' = kc*stress + ksb - (krb + kra*ATPHG)*S
par stress=0, ka=1.77, kda=0.0948, kc=0.51, kout=6.31, kin=9.64, kra=3.83, krb=1.41, ksb=2.08
par wA0=0.215, wG0=0.144, wB0=0.614, wL0=0.647, wH0=1.26, wC0=0.514, wD0=2.98, wJ0=1.22, wT0=0.202
par wHS=0.08, wHCa=0.0003
par cA=0.524, cB=5.21, cC=1.95, cD=4.05, cG=1.04, cH=0.01, cJ=1.73, cL=3.43, cT=1.61
par rA=4.83, rB=4.57, rC=32.3, rD=1.01, rG=20.8, rH=2.89, rJ=2.42, rL=7.99, rT=3.51
par BCL2ER=3, CaT=2, IP3RT=1, BECN1T=3
init ATG5=0.7172, ATG13=0.0184, ATPHG=0.2851, BCL2P=0.5372, BECN1P=0.0382, BH3=0.0671, Ca=0.3970, CALP=0.0223, DAPK=0.1025, JNK=0.2808, MTOR=0.3353, S=0.8314
"""
F = """
# Model F: Hajdu et al. 2023, IJMS 24:7671 (AMPK-mTORC1-ULK1 with regulator REG); stress = STARV
fULK1 = ULK1T - ULK1
fAMPK = AMPKT - AMPK
fmTOR = mTORT - mTOR
fREG = REGT - REG
ULK1' = (kaulk + kaulk1*REG + kaulk2*AMPK)*(ULK1T - ULK1)/(Julk + ULK1T - ULK1) - (kiulk + kiulk1*mTOR)*ULK1/(Julk + ULK1)
AMPK' = (kaak + stress)*(AMPKT - AMPK)/(Jampk + AMPKT - AMPK) - (kiak + kiak1*ULK1 + kiak2*mTOR)*AMPK/(Jampk + AMPK)
mTOR' = kamtor*(mTORT - mTOR) - (kimtor + kimtor1*AMPK + kimtor2*ULK1 + kimtor3*REG)*mTOR
REG' = (kareg + kareg1*AMPK)*(REGT - REG)/(Jreg + REGT - REG) - kireg*REG/(Jreg + REG)
par stress=0, ULK1T=1, AMPKT=1, mTORT=1, REGT=1
par kaulk=0.101, kaulk1=25, kaulk2=0.03, kiulk=0.1, kiulk1=20, Julk=0.001
par kaak=0.2, kiak=0.1, kiak1=3, kiak2=10, Jampk=0.01
par kamtor=0.0175, kimtor=0.0125, kimtor1=10, kimtor2=0.1, kimtor3=0.1
par kareg=0.01, kareg1=10, kireg=20, Jreg=0.02
init ULK1=0.001, AMPK=0.00071, mTOR=0.02075, REG=0.001
"""
CONSTRAINTS = dict(E=['tATG5', 'BCL2U', 'LIGF', 'fCa'], F=['fULK1', 'fAMPK', 'fmTOR', 'fREG'])
