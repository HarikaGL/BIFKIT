function m = p53_model2()
%P53_MODEL2  Two-dimensional p53-Mdm2 model, system (1) of Xu, Zhu, Lou & Wu (2026), parameter set (6).
%   Authors: Alka Singh, Guturu L. Harika, Krishnamachari Sriram
txt = {'x'' = a0 - g1*x*y - g2*x', ...
       'y'' = a1*x^4/(k1 + x^4) - a2*x*y/(k2 + y^2) - g3*y', ...
       'par a0=0.051, g1=0.01, g2=0.0016, a1=3, k1=4, a2=2.5, k2=2, g3=0.001', 'init x=1, y=1'};
% model [BIFKIT]
m = bk_model_from_text(txt, 'name', 'p53-Mdm2 (2D)');
end
