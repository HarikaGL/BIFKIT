function [model, constraints, info] = bk_autophagy_model(key)
%BK_AUTOPHAGY_MODEL  The autophagy models of the package in the BIFKIT text format.
%   [model, constraints, info] = bk_autophagy_model(key), key = A | B | C | D | E | F | H1 | H2 | H3 | H2m | H3m
%     A  Kapuy et al. 2018, Antioxidants 7:39           NRF2-AMPK-mTOR (oxidative stress)
%     B  Kapuy et al. 2021, Cell Death Dis 12:309       general AUCO/AUIN/mTORC1/AUEX
%     C  Holczer et al. 2025, IJMS 26:10961              ER stress, BCL-2/BAX/AUT/APO
%     D  Kapuy et al. 2013, Mol BioSyst 9:296            Bcl2-Beclin1-caspase switch
%     E  Tavassoly et al. 2015, CPT PSP 4:263            autophagy-apoptosis under cisplatin (living branch)
%     F  Hajdu et al. 2023, IJMS 24:7671                 AMPK-mTORC1-ULK1-REG oscillator
%     H1-H3  Holczer et al. 2020, Sci Rep 10:17803       AMPK-ULK1-mTORC1 triangle: direct loop (H1),
%            extra AMPK substrate Prot (H2), multiphosphorylation of ULK1 (H3)
%     H2m, H3m  Models H2 and H3 along total mTORC1 (rapamycin axis): the bifurcation parameter 'stress'
%            is the total mTORC1 (mTORT of the equations) and the starvation term is the parameter STARV = 0
%   Parameter names as in the XPP files of the papers; XPP primes are written as digits.
%   constraints : definitions that must be >= 0 for a state to be physical (free amounts in
%                 Goldbeter-Koshland terms and conservation laws). Without them bifkit also
%                 reports the many steady states that lie outside [0, total].
%   info        : struct with the suggested stress range and the log-axis flag.
%   Requires the BIFKIT functions (matlab/bifkit) on the path.
%   Authors: Alka Singh, Guturu L. Harika, Krishnamachari Sriram

variant = any(strcmpi(key, {'H2m', 'H3m'}));      % rapamycin axis of H2 or H3: built from the equations of H2 / H3 below
base = upper(key); if variant, base = base(1:2); end
switch base
    case 'A'
        txt = {
            '# Model A: Kapuy et al. 2018, Antioxidants 7:39 (NRF2-AMPK-mTOR)'
            'sig = stress/(1 + stress)'
            'fNRF2 = NRF2T - NRF2'
            'fmRNA = mRNAT - mRNA'
            'fAMPK = AMPKT - AMPK'
            'fmTOR = mTORT - mTOR'
            'fAUTA = AUUT - AUTA'
            'fDEATH = 1 - DEATH'
            'NRF2'' = (kanrf + kanrf2*AMPK)*(NRF2T - NRF2)/(Jnrf + NRF2T - NRF2) - (kinrf + kinrf1*mTOR)*NRF2/(Jnrf + NRF2)'
            'mRNA'' = (kamr + kamr1*sig)*(mRNAT - mRNA) - (kimr + kimr1*NRF2)*mRNA'
            'AMPK'' = kaak*mRNA*(AMPKT - AMPK)/(Jampk + AMPKT - AMPK) - kiak*AMPK/(Jampk + AMPK)'
            'mTOR'' = (kamtor + kamtor1*sig)*(mTORT - mTOR) - (kimtor + kimtor1*AMPK + kimtor2*NRF2)*mTOR'
            'AUTA'' = (kaau + kaau1*NRF2 + kaau2*AMPK)*(AUUT - AUTA)/(Jau + AUUT - AUTA) - (kiau + kiau1*mTOR + kiau2*DEATH)*AUTA/(Jau + AUTA)'
            'DEATH'' = (kade1*NRF2 + kade2*stress)*(1 - DEATH)/(Jdea + 1 - DEATH) - (kide + kide1*AUTA)*DEATH/(Jdea + DEATH)'
            'par stress=0, kanrf=0.05, kanrf2=2, kinrf=0.01, kinrf1=15, Jnrf=0.001, NRF2T=1'
            'par kamr=0.02, kamr1=1, kimr=0.25, kimr1=20, mRNAT=1'
            'par kaak=7.5, kiak=1.5, AMPKT=1, Jampk=0.2'
            'par kamtor=0.05, kamtor1=0.03, kimtor=0.01, kimtor1=0.5, kimtor2=10, mTORT=1'
            'par AUUT=1, kaau=0.075, kaau1=0.001, kaau2=3, kiau=0.1, kiau1=10, kiau2=20, Jau=0.2'
            'par kade1=0.5, kade2=0.05, kide=0.01, kide1=30, Jdea=0.1'
            'init NRF2=3.187e-5, mRNA=0.074, AMPK=0.087, mTOR=0.482, AUTA=0.012, DEATH=6.991e-6'
        };
        constraints = {'fNRF2', 'fmRNA', 'fAMPK', 'fmTOR', 'fAUTA', 'fDEATH'};
        info = struct('range', [0.01 10], 'logx', true);
    case 'B'
        txt = {
            '# Model B: Kapuy et al. 2021, Cell Death Dis 12:309 (general AUCO/AUIN/mTORC1/AUEX)'
            'sig = stress/(1 + stress)'
            'fAUCO = AUCOT - AUCO'
            'fpAUIN = pAUINT - pAUIN'
            'fAUIN = AUINT - AUIN'
            'fmTOR = mtoT - mTOR'
            'fAUEX = AUEXT - AUEX'
            'fDEATH = 1 - DEATH'
            'AUCO'' = (kaac + kaac1*AUIN)*(AUCOT - AUCO)/(JAUCO + AUCOT - AUCO) - (kiac + kiac1*mTOR)*AUCO/(JAUCO + AUCO)'
            'pAUIN'' = (kapai + kapai1*sig)*(pAUINT - pAUIN) - (kipai + kipai1*AUCO + kipai2*mTOR + kipai3*DEATH)*pAUIN'
            'AUIN'' = kaai*pAUIN*(AUINT - AUIN)/(JAUIN + AUINT - AUIN) - (kiai + kiai1*mTOR)*AUIN/(JAUIN + AUIN)'
            'mTOR'' = (kamtor + kamtor1*sig + kamtor2*DEATH)*(mtoT - mTOR) - (kimtor + kimtor1*AUIN + kimtor2*AUCO)*mTOR'
            'AUEX'' = (kaax + kaax1*AUCO + kaax2*AUIN)*(AUEXT - AUEX)/(JAUEX + AUEXT - AUEX) - (kiax + kiax1*mTOR + kiax2*DEATH)*AUEX/(JAUEX + AUEX)'
            'DEATH'' = (kade + kade1*AUCO + kade2*stress + kade3*mTOR)*(1 - DEATH)/(Jdea + 1 - DEATH) - (kide + kide1*AUEX)*DEATH/(Jdea + DEATH)'
            'par stress=0, kaac=0.05, kaac1=2, kiac=0.01, kiac1=15, JAUCO=0.001, AUCOT=1'
            'par kapai=0.02, kapai1=1, kipai=0.25, kipai1=20, kipai2=0, kipai3=2, pAUINT=1'
            'par kaai=7.5, kiai=1.5, kiai1=2, AUINT=1, JAUIN=0.2'
            'par kamtor=0.05, kamtor1=0.03, kamtor2=0.3, kimtor=0.01, kimtor1=0.5, kimtor2=10, mtoT=1'
            'par kaax=0.075, kaax1=0.15, kaax2=2, kiax=0.1, kiax1=20, kiax2=20, AUEXT=1, JAUEX=0.2'
            'par kade=0, kade1=0.5, kade2=0.05, kade3=0.005, kide=0.01, kide1=30, Jdea=0.1'
            'init AUCO=1.3381e-5, pAUIN=0.0717, AUIN=0.0382, mTOR=0.6370, AUEX=0.0019, DEATH=0.0044'
        };
        constraints = {'fAUCO', 'fpAUIN', 'fAUIN', 'fmTOR', 'fAUEX', 'fDEATH'};
        info = struct('range', [0.01 20], 'logx', true);
    case 'C'
        txt = {
            '# Model C: Holczer et al. 2025, IJMS 26:10961 (ER stress)'
            'AUTIC = AUTT - AUTA - AUTI - AUTAC'
            'freeBcl2 = Bcl2 - AUTAC - AUTIC'
            'kdis = kdsau + kbau + kbau1*stress + kbau2*APOA'
            'kact = kaua + kaua1*TG'
            'kina = kaui + kaui1*APOA + kaui2*TG'
            'fBax = BaxT - Bax'
            'fAPOA = APOT - APOA'
            'Bcl2'' = kbcs - (kbcd + kbcd1*stress + kbcd2*APOA)*Bcl2'
            'Bax'' = kbaa*(BaxT - Bax) - (kbai + kbai1*Bcl2 + kbai2*APOA)*Bax'
            'APOA'' = (kapa + kapa1*AUTI + kapa2*Bax + kapa3*TG)*(APOT - APOA)/(Jap + APOT - APOA) - (kapi + kapi1*AUTA)*APOA/(Jap + APOA)'
            'AUTA'' = -kasau*freeBcl2*AUTA + kdis*AUTAC + kact*AUTI - kina*AUTA'
            'AUTI'' = -kasau*freeBcl2*AUTI + kdis*AUTIC - kact*AUTI + kina*AUTA'
            'AUTAC'' = kasau*freeBcl2*AUTA - kdis*AUTAC + kact*AUTIC - kina*AUTAC'
            'par stress=0, TG=0, kbcs=10, kbcd=5, kbcd1=10, kbcd2=15'
            'par kbaa=20, kbai=0.1, kbai1=20, kbai2=5, BaxT=1'
            'par kaua=5, kaua1=2, kaui=0.5, kaui1=50, kaui2=5, AUTT=2, kdsau=1, kasau=100'
            'par kbau=0, kbau1=0, kbau2=0'
            'par kapa=0.01, kapa1=10, kapa2=150, kapa3=15, kapi=50, kapi1=100, APOT=1, Jap=0.01'
            'init Bcl2=1.7997, Bax=0.3554, APOA=0.0371, AUTA=0.1806, AUTI=0.0851, AUTAC=1.1790'
        };
        constraints = {'AUTIC', 'freeBcl2', 'fBax', 'fAPOA'};
        info = struct('range', [-0.4 30], 'logx', false);
    case 'D'
        txt = {
            '# Model D: Kapuy et al. 2013, Mol BioSyst 9:296 (Bcl2-Beclin1-caspase switch)'
            'Becic = Bect - Beca - Beci - Becac'
            'kdeg = kdb2 + kdb21*stress + kdb22*Casp'
            'fB = Bcl2t - Becac - Becic'
            'kin = kibc + kibc1*Casp'
            'fBax = Baxt - Baxc'
            'fCasp = Caspt - Casp'
            'fBclBax = Bcl2t - Baxc'
            'Bcl2t'' = ksb2 - kdeg*Bcl2t'
            'Baxc'' = kasbx*(Baxt - Baxc)*(Bcl2t - Baxc) - (kdsbx + kdeg)*Baxc'
            'Casp'' = (kacp + kacp1*Beci + kacp2*(Baxt - Baxc))*(Caspt - Casp)/(Jcp + Caspt - Casp) - (kicp + kicp1*Beca)*Casp/(Jcp + Casp)'
            'Beca'' = -kasbc*fB*Beca + (kdsbc + kdeg)*Becac + kabc*Beci - kin*Beca'
            'Beci'' = -kasbc*fB*Beci + (kdsbc + kdeg)*Becic - kabc*Beci + kin*Beca'
            'Becac'' = kasbc*fB*Beca - (kdsbc + kdeg)*Becac + kabc*Becic - kin*Becac'
            'par stress=0, ksb2=0.05, kdb2=0.01, kdb21=0.4, kdb22=0.1, Baxt=1, kasbx=100, kdsbx=0.1'
            'par kacp=0, kacp1=0.05, kacp2=0.4, kicp=0.1, kicp1=0.35, Caspt=1, Jcp=0.01'
            'par kasbc=1, kdsbc=1, kabc=2, kibc=0.01, kibc1=5, Bect=1'
            'init Bcl2t=4.9995, Baxc=0.9997, Casp=0, Beca=0.1931, Beci=0.0010, Becac=0.8019'
        };
        constraints = {'Becic', 'fB', 'fBax', 'fCasp', 'fBclBax'};
        info = struct('range', [-0.5 3], 'logx', false);
    case 'E'
        txt = {
            '# Model E: Tavassoly et al. 2015, CPT Pharmacometrics Syst Pharmacol 4:263 (autophagy-apoptosis, cisplatin)'
            '# living-cell branch (CASP = 0, total Beclin-1 BECN1T constant); stress = cisplatin level C;'
            '# apoptosis commits where the stable BH3 reaches BCL2mit = 0.12'
            'tATG5 = 1 - ATG5'
            'BCL2U = BCL2ER - BCL2P'
            'BECN1U = BECN1T - BECN1P'
            'LIGT = IP3RT + BECN1U'
            'LIGF = LIGT - BCL2U'
            'IP3RF = IP3RT*LIGF/LIGT'
            'BECN1F = BECN1U*LIGF/LIGT'
            'fCa = CaT - Ca'
            'ATG5'' = cA*(1/(1 + exp(-rA*(wA0 - CALP))) - ATG5)'
            'ATG13'' = cG*(1/(1 + exp(-rG*(wG0 - MTOR))) - ATG13)'
            'ATPHG'' = ka*(BECN1F + BECN1P)*ATG13*ATG5 - kda*ATPHG'
            'BCL2P'' = cB*(BCL2ER/(1 + exp(-rB*(JNK - wB0))) - BCL2P)'
            'BECN1P'' = cL*(BECN1T/(1 + exp(-rL*(DAPK - wL0))) - BECN1P)'
            'BH3'' = cH*(1/(1 + exp(-rH*(-wH0 + wHS*S + wHCa*Ca + tATG5))) - BH3)'
            'Ca'' = kout*IP3RF*(CaT - Ca) - kin*Ca'
            'CALP'' = cC*(1/(1 + exp(-rC*(Ca - wC0))) - CALP)'
            'DAPK'' = cD*(1/(1 + exp(-rD*(S - wD0))) - DAPK)'
            'JNK'' = cJ*(1/(1 + exp(-rJ*(S - wJ0))) - JNK)'
            'MTOR'' = cT*(1/(1 + exp(-rT*(wT0 - Ca))) - MTOR)'
            'S'' = kc*stress + ksb - (krb + kra*ATPHG)*S'
            'par stress=0, ka=1.77, kda=0.0948, kc=0.51, kout=6.31, kin=9.64, kra=3.83, krb=1.41, ksb=2.08'
            'par wA0=0.215, wG0=0.144, wB0=0.614, wL0=0.647, wH0=1.26, wC0=0.514, wD0=2.98, wJ0=1.22, wT0=0.202'
            'par wHS=0.08, wHCa=0.0003'
            'par cA=0.524, cB=5.21, cC=1.95, cD=4.05, cG=1.04, cH=0.01, cJ=1.73, cL=3.43, cT=1.61'
            'par rA=4.83, rB=4.57, rC=32.3, rD=1.01, rG=20.8, rH=2.89, rJ=2.42, rL=7.99, rT=3.51'
            'par BCL2ER=3, CaT=2, IP3RT=1, BECN1T=3'
            'init ATG5=0.7172, ATG13=0.0184, ATPHG=0.2851, BCL2P=0.5372, BECN1P=0.0382, BH3=0.0671, Ca=0.3970, CALP=0.0223, DAPK=0.1025, JNK=0.2808, MTOR=0.3353, S=0.8314'
        };
        constraints = {'tATG5', 'BCL2U', 'LIGF', 'fCa'};
        info = struct('range', [0.01 1000], 'logx', true);
    case 'F'
        txt = {
            '# Model F: Hajdu et al. 2023, IJMS 24:7671 (AMPK-mTORC1-ULK1 with regulator REG); stress = STARV'
            'fULK1 = ULK1T - ULK1'
            'fAMPK = AMPKT - AMPK'
            'fmTOR = mTORT - mTOR'
            'fREG = REGT - REG'
            'ULK1'' = (kaulk + kaulk1*REG + kaulk2*AMPK)*(ULK1T - ULK1)/(Julk + ULK1T - ULK1) - (kiulk + kiulk1*mTOR)*ULK1/(Julk + ULK1)'
            'AMPK'' = (kaak + stress)*(AMPKT - AMPK)/(Jampk + AMPKT - AMPK) - (kiak + kiak1*ULK1 + kiak2*mTOR)*AMPK/(Jampk + AMPK)'
            'mTOR'' = kamtor*(mTORT - mTOR) - (kimtor + kimtor1*AMPK + kimtor2*ULK1 + kimtor3*REG)*mTOR'
            'REG'' = (kareg + kareg1*AMPK)*(REGT - REG)/(Jreg + REGT - REG) - kireg*REG/(Jreg + REG)'
            'par stress=0, ULK1T=1, AMPKT=1, mTORT=1, REGT=1'
            'par kaulk=0.101, kaulk1=25, kaulk2=0.03, kiulk=0.1, kiulk1=20, Julk=0.001'
            'par kaak=0.2, kiak=0.1, kiak1=3, kiak2=10, Jampk=0.01'
            'par kamtor=0.0175, kimtor=0.0125, kimtor1=10, kimtor2=0.1, kimtor3=0.1'
            'par kareg=0.01, kareg1=10, kireg=20, Jreg=0.02'
            'init ULK1=0.001, AMPK=0.00071, mTOR=0.02075, REG=0.001'
        };
        constraints = {'fULK1', 'fAMPK', 'fmTOR', 'fREG'};
        info = struct('range', [0.001 100], 'logx', true);
    case 'H1'
        txt = {
            '# Model H1: direct AMPK -> ULK1 -| AMPK negative feedback'
            'mTOR = kamtor*mTORT/(kamtor + kimtor + kimtor1*AMPK + kimtor2*ULK1)'
            'fULK1 = ULK1T - ULK1'
            'fAMPK = AMPKT - AMPK'
            'fATG = 1 - ATG'
            'ULK1'' = (kaulk + kaulk1*AMPK)*(ULK1T - ULK1)/(Julk + ULK1T - ULK1) - (kiulk + kiulk1*mTOR)*ULK1/(Julk + ULK1)'
            'AMPK'' = (kaak + stress)*(AMPKT - AMPK)/(Jampk + AMPKT - AMPK) - (kiak + kiak1*ULK1 + kiak2*mTOR)*AMPK/(Jampk + AMPK)'
            'ATG'' = (kaau + kaau1*ULK1)*(1 - ATG) - (kiau + kiau1*mTOR)*ATG'
            'par stress=0, kaulk=0.01, kaulk1=1, kiulk=0.1, kiulk1=3, Julk=0.01, ULK1T=1'
            'par kaak=0.3, kiak=0.1, kiak1=5, kiak2=5, AMPKT=1, Jampk=0.005'
            'par kamtor=0.01, kimtor=0.01, kimtor1=0.25, kimtor2=0.25, mTORT=1'
            'par kaau=0.01, kaau1=0.1, kiau=0.01, kiau1=0.1'
            'init ULK1=0.00001, AMPK=0.00065, ATG=0.14287'
        };
        constraints = {'fULK1', 'fAMPK', 'fATG'};
        info = struct('range', [0.001 100], 'logx', true);
    case 'H2'
        txt = {
            '# Model H2: AMPK -> Prot -> ULK1 -| AMPK, Prot quasi-steady (Goldbeter-Koshland)'
            'mTOR = kamtor*mTORT/(kamtor + kimtor + kimtor1*AMPK + kimtor2*ULK1)'
            'va = kapr + kapr1*AMPK'
            'GB = kipr - va + kipr*Jpr + va*Jpr'
            'Prot = 2*va*Jpr/(GB + sqrt(GB^2 - 4*(kipr - va)*va*Jpr))'
            'fULK1 = ULK1T - ULK1'
            'fAMPK = AMPKT - AMPK'
            'fATG = 1 - ATG'
            'ULK1'' = (kaulk + kaulk1*Prot)*(ULK1T - ULK1)/(Julk + ULK1T - ULK1) - (kiulk + kiulk1*mTOR)*ULK1/(Julk + ULK1)'
            'AMPK'' = (kaak + stress)*(AMPKT - AMPK)/(Jampk + AMPKT - AMPK) - (kiak + kiak1*ULK1 + kiak2*mTOR)*AMPK/(Jampk + AMPK)'
            'ATG'' = (kaau + kaau1*ULK1)*(1 - ATG) - (kiau + kiau1*mTOR)*ATG'
            'par stress=0, kaulk=0.101, kaulk1=25, kiulk=0.075, kiulk1=20, Julk=0.001, ULK1T=1'
            'par kaak=2, kiak=0.1, kiak1=3, kiak2=10, AMPKT=1, Jampk=0.001'
            'par kamtor=0.0175, kimtor=0.0125, kimtor1=10, kimtor2=0.1, mTORT=1'
            'par kapr=0.01, kapr1=10, kipr=20, Jpr=0.02'
            'par kaau=0.01, kaau1=0.1, kiau=0.01, kiau1=1'
            'init ULK1=0, AMPK=0.00071, ATG=0.02075'
        };
        constraints = {'fULK1', 'fAMPK', 'fATG'};
        info = struct('range', [0.001 100], 'logx', true);
    case 'H3'
        txt = {
            '# Model H3: AMPK-driven multiphosphorylation of ULK1 (P -> PP -> PPP -> A)'
            'ULK1A = ULK1T - ULK1P - ULK1PP - ULK1PPP'
            'mTOR = kamtor*mTORT/(kamtor + kimtor + kimtor1*AMPK + kimtor2*(alfa*ULK1A + beta*(ULK1T - ULK1A)) + RAP)'
            'fAMPK = AMPKT - AMPK'
            'fATG = 1 - ATG'
            'ULK1P'' = kiulk*mTOR*ULK1PP - kaulk*AMPK*ULK1P'
            'ULK1PP'' = kaulk*AMPK*ULK1P - kiulk*mTOR*ULK1PP - kaulk*AMPK*ULK1PP + kiulk*mTOR*ULK1PPP'
            'ULK1PPP'' = kaulk*AMPK*ULK1PP - kiulk*mTOR*ULK1PPP - kaulk*AMPK*ULK1PPP + kiulk*mTOR*ULK1A'
            'AMPK'' = (kaak + stress)*(AMPKT - AMPK)/(Jampk + AMPKT - AMPK) - (kiak + kiak1*ULK1A + kiak2*mTOR)*AMPK/(Jampk + AMPK)'
            'ATG'' = (kaau + kaau1*ULK1A)*(1 - ATG) - (kiau + kiau1*mTOR)*ATG'
            'par stress=0, RAP=0, ULK1T=1, alfa=1, beta=0.1, kaulk=0.75, kiulk=2'
            'par kaak=0.1, kiak=0.001, kiak1=0.4, kiak2=0.5, AMPKT=1, Jampk=0.001'
            'par kamtor=0.3, kimtor=0.01, kimtor1=20, kimtor2=3, mTORT=1'
            'par kaau=0.01, kaau1=1, kiau=0.01, kiau1=10'
            'init ULK1P=0.99945, ULK1PP=0.00055, ULK1PPP=3.035e-7, AMPK=0.00071, ATG=0.00207'
        };
        constraints = {'ULK1A', 'fAMPK', 'fATG'};
        info = struct('range', [0.001 100], 'logx', true);
    otherwise
        error('bk_autophagy_model:key', 'Unknown model ''%s'' (use A-F, H1, H2, H3, H2m, H3m).', key);
end
name = upper(key);
if variant
    % total mTORC1 becomes the bifurcation parameter 'stress'; the starvation term becomes the parameter STARV [BIFKIT]
    txt = strrep(txt, '(kaak + stress)', '(kaak + STARV)');
    first = find(~cellfun(@isempty, strfind(txt, 'mTORT')), 1);          % the mTOR equation
    txt{first} = regexprep(txt{first}, 'mTORT', 'stress', 'once');
    txt = strrep(txt, 'par stress=0', 'par STARV=0');
    txt = strrep(txt, ', mTORT=1', ', stress=1');
    info = struct('range', [0.01 1], 'logx', true);
    name = [base, 'm'];
end
model = bk_model_from_text(txt, 'name', ['Model ' name]);
end
