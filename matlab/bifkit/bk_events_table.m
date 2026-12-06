function T = bk_events_table(res, physical_only)
%BK_EVENTS_TABLE  Struct array of events sorted by parameter value: type, value, branch, physical,
%   and for Hopf points period, l1 and criticality. (struct2table(T) gives a table in MATLAB.)
%   Authors: Alka Singh, Guturu L. Harika, Krishnamachari Sriram
if nargin < 2, physical_only = false; end
T = struct('type', {}, 'value', {}, 'branch', {}, 'physical', {}, 'period', {}, 'l1', {}, 'criticality', {});
if isempty(res.events), return; end
[~, ord] = sort([res.events.lam]);
for e = res.events(ord)
    ph = bkx_physical(res.sys, e.x', e.lam);
    if physical_only && ~ph, continue; end
    T(end+1) = struct('type', e.kind, 'value', e.lam, 'branch', e.branch, 'physical', ph, ...
                      'period', e.info.period, 'l1', e.info.l1, 'criticality', e.info.criticality); %#ok<AGROW>
end
end
