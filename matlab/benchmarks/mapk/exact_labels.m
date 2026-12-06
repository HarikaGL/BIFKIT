function [L, LP, BP] = exact_labels(S)
%EXACT_LABELS  Class label from the exact steady-state structure (ss_structure output).
%   Authors: Alka Singh, Guturu L. Harika, Krishnamachari Sriram
LP = struct('ATOT',{},'x2',{},'type',{});
for f = S.folds
    LP(end+1) = struct('ATOT', f.ATOT, 'x2', f.x(2), 'type', S.branch(f.branch).type); %#ok<AGROW>
end
BP = struct('ATOT',{},'x2',{},'type',{});
for b = S.bp
    BP(end+1) = struct('ATOT', b.ATOT, 'x2', b.x(2), 'type', 'sym'); %#ok<AGROW>
end
L = classify_branches(LP, BP, S);
L.multistationary = S.multistationary;
L.bistable = S.bistable;
L.max_ss = S.max_ss;
L.has_detached = S.has_detached;
L.detached_fold_ATOT = S.detached_fold_ATOT;
L.degenerate = S.degenerate;
L.bistable_ATOT = S.bistable_ATOT;
end
