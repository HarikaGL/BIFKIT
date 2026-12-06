"""The autophagy models A to D in the BIFKIT text format (the same equations as bk_autophagy_model.m of the MATLAB version).
Authors: Alka Singh, Guturu L. Harika, Krishnamachari Sriram
"""
A = """
# Model A: Kapuy et al. 2018, Antioxidants 7:39 (NRF2-AMPK-mTOR)
sig = stress/(1 + stress)
fNRF2 = NRF2T - NRF2
fmRNA = mRNAT - mRNA
fAMPK = AMPKT - AMPK
fmTOR = mTORT - mTOR
fAUTA = AUUT - AUTA
fDEATH = 1 - DEATH
NRF2' = (kanrf + kanrf2*AMPK)*(NRF2T - NRF2)/(Jnrf + NRF2T - NRF2) - (kinrf + kinrf1*mTOR)*NRF2/(Jnrf + NRF2)
mRNA' = (kamr + kamr1*sig)*(mRNAT - mRNA) - (kimr + kimr1*NRF2)*mRNA
AMPK' = kaak*mRNA*(AMPKT - AMPK)/(Jampk + AMPKT - AMPK) - kiak*AMPK/(Jampk + AMPK)
mTOR' = (kamtor + kamtor1*sig)*(mTORT - mTOR) - (kimtor + kimtor1*AMPK + kimtor2*NRF2)*mTOR
AUTA' = (kaau + kaau1*NRF2 + kaau2*AMPK)*(AUUT - AUTA)/(Jau + AUUT - AUTA) - (kiau + kiau1*mTOR + kiau2*DEATH)*AUTA/(Jau + AUTA)
DEATH' = (kade1*NRF2 + kade2*stress)*(1 - DEATH)/(Jdea + 1 - DEATH) - (kide + kide1*AUTA)*DEATH/(Jdea + DEATH)
par stress=0, kanrf=0.05, kanrf2=2, kinrf=0.01, kinrf1=15, Jnrf=0.001, NRF2T=1
par kamr=0.02, kamr1=1, kimr=0.25, kimr1=20, mRNAT=1
par kaak=7.5, kiak=1.5, AMPKT=1, Jampk=0.2
par kamtor=0.05, kamtor1=0.03, kimtor=0.01, kimtor1=0.5, kimtor2=10, mTORT=1
par AUUT=1, kaau=0.075, kaau1=0.001, kaau2=3, kiau=0.1, kiau1=10, kiau2=20, Jau=0.2
par kade1=0.5, kade2=0.05, kide=0.01, kide1=30, Jdea=0.1
init NRF2=3.187e-5, mRNA=0.074, AMPK=0.087, mTOR=0.482, AUTA=0.012, DEATH=6.991e-6
"""
B = """
# Model B: Kapuy et al. 2021, Cell Death Dis 12:309 (general AUCO/AUIN/mTORC1/AUEX)
sig = stress/(1 + stress)
fAUCO = AUCOT - AUCO
fpAUIN = pAUINT - pAUIN
fAUIN = AUINT - AUIN
fmTOR = mtoT - mTOR
fAUEX = AUEXT - AUEX
fDEATH = 1 - DEATH
AUCO' = (kaac + kaac1*AUIN)*(AUCOT - AUCO)/(JAUCO + AUCOT - AUCO) - (kiac + kiac1*mTOR)*AUCO/(JAUCO + AUCO)
pAUIN' = (kapai + kapai1*sig)*(pAUINT - pAUIN) - (kipai + kipai1*AUCO + kipai2*mTOR + kipai3*DEATH)*pAUIN
AUIN' = kaai*pAUIN*(AUINT - AUIN)/(JAUIN + AUINT - AUIN) - (kiai + kiai1*mTOR)*AUIN/(JAUIN + AUIN)
mTOR' = (kamtor + kamtor1*sig + kamtor2*DEATH)*(mtoT - mTOR) - (kimtor + kimtor1*AUIN + kimtor2*AUCO)*mTOR
AUEX' = (kaax + kaax1*AUCO + kaax2*AUIN)*(AUEXT - AUEX)/(JAUEX + AUEXT - AUEX) - (kiax + kiax1*mTOR + kiax2*DEATH)*AUEX/(JAUEX + AUEX)
DEATH' = (kade + kade1*AUCO + kade2*stress + kade3*mTOR)*(1 - DEATH)/(Jdea + 1 - DEATH) - (kide + kide1*AUEX)*DEATH/(Jdea + DEATH)
par stress=0, kaac=0.05, kaac1=2, kiac=0.01, kiac1=15, JAUCO=0.001, AUCOT=1
par kapai=0.02, kapai1=1, kipai=0.25, kipai1=20, kipai2=0, kipai3=2, pAUINT=1
par kaai=7.5, kiai=1.5, kiai1=2, AUINT=1, JAUIN=0.2
par kamtor=0.05, kamtor1=0.03, kamtor2=0.3, kimtor=0.01, kimtor1=0.5, kimtor2=10, mtoT=1
par kaax=0.075, kaax1=0.15, kaax2=2, kiax=0.1, kiax1=20, kiax2=20, AUEXT=1, JAUEX=0.2
par kade=0, kade1=0.5, kade2=0.05, kade3=0.005, kide=0.01, kide1=30, Jdea=0.1
init AUCO=1.3381e-5, pAUIN=0.0717, AUIN=0.0382, mTOR=0.6370, AUEX=0.0019, DEATH=0.0044
"""
C = """
# Model C: Holczer et al. 2025, IJMS 26:10961 (ER stress)
AUTIC = AUTT - AUTA - AUTI - AUTAC
freeBcl2 = Bcl2 - AUTAC - AUTIC
kdis = kdsau + kbau + kbau1*stress + kbau2*APOA
kact = kaua + kaua1*TG
kina = kaui + kaui1*APOA + kaui2*TG
fBax = BaxT - Bax
fAPOA = APOT - APOA
Bcl2' = kbcs - (kbcd + kbcd1*stress + kbcd2*APOA)*Bcl2
Bax' = kbaa*(BaxT - Bax) - (kbai + kbai1*Bcl2 + kbai2*APOA)*Bax
APOA' = (kapa + kapa1*AUTI + kapa2*Bax + kapa3*TG)*(APOT - APOA)/(Jap + APOT - APOA) - (kapi + kapi1*AUTA)*APOA/(Jap + APOA)
AUTA' = -kasau*freeBcl2*AUTA + kdis*AUTAC + kact*AUTI - kina*AUTA
AUTI' = -kasau*freeBcl2*AUTI + kdis*AUTIC - kact*AUTI + kina*AUTA
AUTAC' = kasau*freeBcl2*AUTA - kdis*AUTAC + kact*AUTIC - kina*AUTAC
par stress=0, TG=0, kbcs=10, kbcd=5, kbcd1=10, kbcd2=15
par kbaa=20, kbai=0.1, kbai1=20, kbai2=5, BaxT=1
par kaua=5, kaua1=2, kaui=0.5, kaui1=50, kaui2=5, AUTT=2, kdsau=1, kasau=100
par kbau=0, kbau1=0, kbau2=0
par kapa=0.01, kapa1=10, kapa2=150, kapa3=15, kapi=50, kapi1=100, APOT=1, Jap=0.01
init Bcl2=1.7997, Bax=0.3554, APOA=0.0371, AUTA=0.1806, AUTI=0.0851, AUTAC=1.1790
"""
D = """
# Model D: Kapuy et al. 2013, Mol BioSyst 9:296 (Bcl2-Beclin1-caspase switch)
Becic = Bect - Beca - Beci - Becac
kdeg = kdb2 + kdb21*stress + kdb22*Casp
fB = Bcl2t - Becac - Becic
kin = kibc + kibc1*Casp
fBax = Baxt - Baxc
fCasp = Caspt - Casp
fBclBax = Bcl2t - Baxc
Bcl2t' = ksb2 - kdeg*Bcl2t
Baxc' = kasbx*(Baxt - Baxc)*(Bcl2t - Baxc) - (kdsbx + kdeg)*Baxc
Casp' = (kacp + kacp1*Beci + kacp2*(Baxt - Baxc))*(Caspt - Casp)/(Jcp + Caspt - Casp) - (kicp + kicp1*Beca)*Casp/(Jcp + Casp)
Beca' = -kasbc*fB*Beca + (kdsbc + kdeg)*Becac + kabc*Beci - kin*Beca
Beci' = -kasbc*fB*Beci + (kdsbc + kdeg)*Becic - kabc*Beci + kin*Beca
Becac' = kasbc*fB*Beca - (kdsbc + kdeg)*Becac + kabc*Becic - kin*Becac
par stress=0, ksb2=0.05, kdb2=0.01, kdb21=0.4, kdb22=0.1, Baxt=1, kasbx=100, kdsbx=0.1
par kacp=0, kacp1=0.05, kacp2=0.4, kicp=0.1, kicp1=0.35, Caspt=1, Jcp=0.01
par kasbc=1, kdsbc=1, kabc=2, kibc=0.01, kibc1=5, Bect=1
init Bcl2t=4.9995, Baxc=0.9997, Casp=0, Beca=0.1931, Beci=0.0010, Becac=0.8019
"""

CONSTRAINTS = dict(
  A=['fNRF2','fmRNA','fAMPK','fmTOR','fAUTA','fDEATH'],
  B=['fAUCO','fpAUIN','fAUIN','fmTOR','fAUEX','fDEATH'],
  C=['AUTIC','freeBcl2','fBax','fAPOA'],
  D=['Becic','fB','fBax','fCasp','fBclBax'])
