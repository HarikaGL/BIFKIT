function T = bk_autophagy_param_table(key)
%BK_AUTOPHAGY_PARAM_TABLE  Published parameter values of one model and the range used in the LHS
%   study (report Table 1). Rate constants: log-uniform 0.1x-10x the published value. Fixed:
%   stress (bifurcation parameter), conserved totals, Michaelis constants J, zero-valued terms and
%   the drug terms of Model C (thapsigargin, kbau terms), and for Model E the sigmoid offsets w*0 and
%   steepnesses r* (analogue of the Michaelis constants).
%   T = bk_autophagy_param_table('A')      % table with columns name, value, lhs_lo, lhs_hi, status
%   Authors: Alka Singh, Guturu L. Harika, Krishnamachari Sriram

% model [BIFKIT]
[model, ~] = bk_autophagy_model(key);
totals = {'NRF2T','mRNAT','AMPKT','mTORT','AUUT','AUCOT','pAUINT','AUINT','mtoT','AUEXT', ...
          'BaxT','AUTT','APOT','Baxt','Caspt','Bect','BCL2ER','CaT','IP3RT','BECN1T','ULK1T','REGT'};
drug = {'TG','kaua1','kaui2','kapa3','kbau','kbau1','kbau2','alfa','beta','RAP'};
n = numel(model.par_names); lo = nan(n, 1); hi = nan(n, 1); st = cell(n, 1);
for i = 1:n
    nm = model.par_names{i}; v = model.par_values(i);
    if strcmp(nm, 'stress'),            st{i} = 'bifurcation parameter';
    elseif any(strcmp(nm, totals)),     st{i} = 'fixed: conserved total';
    elseif any(strcmp(nm, drug)),       st{i} = 'fixed: drug / inactive term';
    elseif nm(1) == 'J',                st{i} = 'fixed: Michaelis constant';
    elseif ~isempty(regexp(nm, '^(w[A-Z]0|r[A-Z])$', 'once')), st{i} = 'fixed: sigmoid offset/steepness (Model E)';
    elseif v <= 0,                      st{i} = 'fixed: zero';
    else, lo(i) = 0.1 * v; hi(i) = 10 * v; st{i} = 'sampled (log-uniform)';
    end
end
T = table(model.par_names(:), model.par_values(:), lo, hi, st, ...
          'VariableNames', {'name', 'published', 'lhs_lo', 'lhs_hi', 'status'});
fprintf('Model %s: %d parameters, %d sampled\n', key, n, sum(~isnan(lo)));
disp(T);
end
