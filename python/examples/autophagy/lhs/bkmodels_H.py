"""Model H (Holczer et al. 2020, Sci Rep 10:17803) in bifkit text format; stress = STARV.
H1 direct AMPK -> ULK1 -| AMPK; H2 via quasi-steady AMPK substrate Prot (Goldbeter-Koshland);
H3 AMPK-driven multiphosphorylation of ULK1. mTORC1 is quasi-steady in all three; ATG is a read-out.
H2 uses kiau1 = 1 (consistent with the listing's initial ATG = 0.02075; the listing's 0.1 is not).
Authors: Alka Singh, Guturu L. Harika, Krishnamachari Sriram
"""
H1 = """
# Model H1: direct AMPK -> ULK1 -| AMPK negative feedback
mTOR = kamtor*mTORT/(kamtor + kimtor + kimtor1*AMPK + kimtor2*ULK1)
fULK1 = ULK1T - ULK1
fAMPK = AMPKT - AMPK
fATG = 1 - ATG
ULK1' = (kaulk + kaulk1*AMPK)*(ULK1T - ULK1)/(Julk + ULK1T - ULK1) - (kiulk + kiulk1*mTOR)*ULK1/(Julk + ULK1)
AMPK' = (kaak + stress)*(AMPKT - AMPK)/(Jampk + AMPKT - AMPK) - (kiak + kiak1*ULK1 + kiak2*mTOR)*AMPK/(Jampk + AMPK)
ATG' = (kaau + kaau1*ULK1)*(1 - ATG) - (kiau + kiau1*mTOR)*ATG
par stress=0, kaulk=0.01, kaulk1=1, kiulk=0.1, kiulk1=3, Julk=0.01, ULK1T=1
par kaak=0.3, kiak=0.1, kiak1=5, kiak2=5, AMPKT=1, Jampk=0.005
par kamtor=0.01, kimtor=0.01, kimtor1=0.25, kimtor2=0.25, mTORT=1
par kaau=0.01, kaau1=0.1, kiau=0.01, kiau1=0.1
init ULK1=0.00001, AMPK=0.00065, ATG=0.14287
"""
H2 = """
# Model H2: AMPK -> Prot -> ULK1 -| AMPK, Prot quasi-steady (Goldbeter-Koshland)
mTOR = kamtor*mTORT/(kamtor + kimtor + kimtor1*AMPK + kimtor2*ULK1)
va = kapr + kapr1*AMPK
GB = kipr - va + kipr*Jpr + va*Jpr
Prot = 2*va*Jpr/(GB + sqrt(GB^2 - 4*(kipr - va)*va*Jpr))
fULK1 = ULK1T - ULK1
fAMPK = AMPKT - AMPK
fATG = 1 - ATG
ULK1' = (kaulk + kaulk1*Prot)*(ULK1T - ULK1)/(Julk + ULK1T - ULK1) - (kiulk + kiulk1*mTOR)*ULK1/(Julk + ULK1)
AMPK' = (kaak + stress)*(AMPKT - AMPK)/(Jampk + AMPKT - AMPK) - (kiak + kiak1*ULK1 + kiak2*mTOR)*AMPK/(Jampk + AMPK)
ATG' = (kaau + kaau1*ULK1)*(1 - ATG) - (kiau + kiau1*mTOR)*ATG
par stress=0, kaulk=0.101, kaulk1=25, kiulk=0.075, kiulk1=20, Julk=0.001, ULK1T=1
par kaak=2, kiak=0.1, kiak1=3, kiak2=10, AMPKT=1, Jampk=0.001
par kamtor=0.0175, kimtor=0.0125, kimtor1=10, kimtor2=0.1, mTORT=1
par kapr=0.01, kapr1=10, kipr=20, Jpr=0.02
par kaau=0.01, kaau1=0.1, kiau=0.01, kiau1=1
init ULK1=0, AMPK=0.00071, ATG=0.02075
"""
H3 = """
# Model H3: AMPK-driven multiphosphorylation of ULK1 (P -> PP -> PPP -> A)
ULK1A = ULK1T - ULK1P - ULK1PP - ULK1PPP
mTOR = kamtor*mTORT/(kamtor + kimtor + kimtor1*AMPK + kimtor2*(alfa*ULK1A + beta*(ULK1T - ULK1A)) + RAP)
fAMPK = AMPKT - AMPK
fATG = 1 - ATG
ULK1P' = kiulk*mTOR*ULK1PP - kaulk*AMPK*ULK1P
ULK1PP' = kaulk*AMPK*ULK1P - kiulk*mTOR*ULK1PP - kaulk*AMPK*ULK1PP + kiulk*mTOR*ULK1PPP
ULK1PPP' = kaulk*AMPK*ULK1PP - kiulk*mTOR*ULK1PPP - kaulk*AMPK*ULK1PPP + kiulk*mTOR*ULK1A
AMPK' = (kaak + stress)*(AMPKT - AMPK)/(Jampk + AMPKT - AMPK) - (kiak + kiak1*ULK1A + kiak2*mTOR)*AMPK/(Jampk + AMPK)
ATG' = (kaau + kaau1*ULK1A)*(1 - ATG) - (kiau + kiau1*mTOR)*ATG
par stress=0, RAP=0, ULK1T=1, alfa=1, beta=0.1, kaulk=0.75, kiulk=2
par kaak=0.1, kiak=0.001, kiak1=0.4, kiak2=0.5, AMPKT=1, Jampk=0.001
par kamtor=0.3, kimtor=0.01, kimtor1=20, kimtor2=3, mTORT=1
par kaau=0.01, kaau1=1, kiau=0.01, kiau1=10
init ULK1P=0.99945, ULK1PP=0.00055, ULK1PPP=3.035e-7, AMPK=0.00071, ATG=0.00207
"""
CONSTRAINTS = dict(H1=['fULK1', 'fAMPK', 'fATG'], H2=['fULK1', 'fAMPK', 'fATG'],
                   H3=['ULK1A', 'ULK1P', 'ULK1PP', 'ULK1PPP', 'fAMPK', 'fATG'])

# rapamycin axis: 'stress' is mTORT (total mTORC1), STARV = 0
H1m = H1.replace('(kaak + stress)', '(kaak + STARV)').replace('mTORT', 'stress', 1).replace('par stress=0', 'par STARV=0').replace(', mTORT=1', ', stress=1')
H2m = H2.replace('(kaak + stress)', '(kaak + STARV)').replace('mTORT', 'stress', 1).replace('par stress=0', 'par STARV=0').replace(', mTORT=1', ', stress=1')
H3m = H3.replace('(kaak + stress)', '(kaak + STARV)').replace('mTORT', 'stress', 1).replace('par stress=0', 'par STARV=0').replace(', mTORT=1', ', stress=1')
CONSTRAINTS.update(H1m=CONSTRAINTS['H1'], H2m=CONSTRAINTS['H2'], H3m=CONSTRAINTS['H3'])
