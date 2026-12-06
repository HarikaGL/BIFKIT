function e = bkx_event(kind, lam, x, branch, info)
%BKX_EVENT  Event record: kind 'LP' | 'HB' | 'BP', parameter value, state (row), branch index.
% tip: the event is the turn of the parameter on a branch point (tip of a pitchfork pair);
% pitchfork, crossing, tips: marks of a branch point, set by bkx_merge_branch_points
%   Authors: Alka Singh, Guturu L. Harika, Krishnamachari Sriram
base = struct('omega', NaN, 'period', NaN, 'l1', NaN, 'criticality', '', 'seg', NaN, ...
              'tip', false, 'pitchfork', false, 'crossing', false, 'tips', []);
if nargin >= 5
    f = fieldnames(info);
    for k = 1:numel(f), base.(f{k}) = info.(f{k}); end
end
e = struct('kind', kind, 'lam', lam, 'x', x(:)', 'branch', branch, 'info', base);
end
