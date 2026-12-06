function files = bk_lhs_to_csv(out, path)
%BK_LHS_TO_CSV  Write the LHS classification as two plain CSV files (open, tool-independent).
%   files = bk_lhs_to_csv(out, 'lhs_results.csv') writes
%
%   lhs_results.csv         one row per sample (parameter set):
%       index, bif_parameter, range_lo, range_hi, EVERY model parameter (sampled and fixed; the
%       bifurcation parameter itself is the axis and is given by its range), label, counts of
%       each codimension-1 type (LP HB_super HB_sub BP_pitchfork BP_transcritical LPC PD NS
%       SNIPER HOM), n_events, max_stable, n_isolas, n_windows, cycle_ends, shape_label, shape,
%       error, seconds
%   lhs_results_events.csv  one row per bifurcation point (the points counted in the label):
%       index (= sample index in the first file), type, lam (location in the bifurcation
%       parameter; for SNIPER/HOM the end value of the cycle branch), branch, source
%       ('equilibria' or 'cycles'), l1 (Hopf first Lyapunov coefficient), period (Hopf period;
%       Inf for SNIPER/HOM), detail
%   lhs_results_parameters.csv  one row per parameter: name, sampled (1/0), lo, hi, scale
%       (log/lin/int) for sampled ones, value for fixed ones
%
%   Numbers are written with 10 significant digits; text fields are quoted.
%   Authors: Alka Singh, Guturu L. Harika, Krishnamachari Sriram
[d, b, e] = fileparts(path); if isempty(e), e = '.csv'; end
f1 = fullfile(d, [b, e]); f2 = fullfile(d, [b, '_events', e]); f3 = fullfile(d, [b, '_parameters', e]);
files = {f1, f2, f3};
q = @(t) ['"', strrep(char(t), '"', ''''), '"'];
% ---- samples
fid = fopen(f1, 'w');
if fid < 0, error('bk_lhs_to_csv: cannot write %s', f1); end
hdr = [{'index', 'bif_parameter', 'range_lo', 'range_hi'}, out.par_names, {'label'}, out.types, ...
       {'n_events', 'max_stable', 'n_isolas', 'n_windows', 'cycle_ends', 'shape_label', 'shape', 'error', 'seconds'}];
fprintf(fid, '%s\n', strjoin(hdr, ','));
for i = 1:numel(out.samples)
    s = out.samples(i);
    fprintf(fid, '%d,%s,%.10g,%.10g', s.index, q(out.parameter), out.prange(1), out.prange(2));
    fprintf(fid, ',%.10g', out.P(i, :));
    fprintf(fid, ',%s', q(s.label));
    fprintf(fid, ',%d', s.counts);
    fprintf(fid, ',%d,%s,%s,%s,%s,%s,%s,%s,%.3f\n', numel(s.events), num(s.max_stable), num(s.n_isolas), num(s.n_windows), ...
            q(strjoin(s.cycle_ends, ';')), q(s.shape_label), q(s.shape), q(s.error), s.seconds);
end
fclose(fid);
% ---- events
fid = fopen(f2, 'w');
fprintf(fid, 'index,type,lam,branch,source,l1,period,detail\n');
for i = 1:numel(out.samples)
    s = out.samples(i);
    for k = 1:numel(s.events)
        ev = s.events(k);
        fprintf(fid, '%d,%s,%.10g,%s,%s,%s,%s,%s\n', s.index, ev.type, ev.lam, num(ev.branch), ev.source, ...
                num(ev.l1), num(ev.period), q(ev.detail));
    end
end
fclose(fid);
% ---- parameter description
fid = fopen(f3, 'w');
fprintf(fid, 'name,sampled,lo,hi,scale,value\n');
fprintf(fid, '%s,0,%.10g,%.10g,%s,\n', out.parameter, out.prange(1), out.prange(2), 'axis');
for j = 1:numel(out.par_names)
    k = find(strcmp(out.names, out.par_names{j}), 1);
    if isempty(k)
        fprintf(fid, '%s,0,,,,%.10g\n', out.par_names{j}, out.P(1, j));
    else
        sc = 'lin'; if out.log(k), sc = 'log'; end
        if isfield(out, 'integer') && out.integer(k), sc = 'int'; end
        fprintf(fid, '%s,1,%.10g,%.10g,%s,\n', out.par_names{j}, out.ranges(k, 1), out.ranges(k, 2), sc);
    end
end
fclose(fid);
end

function t = num(v)
% number as text; empty, NaN and Inf written explicitly
if isempty(v), t = ''; elseif isnan(v), t = 'NaN'; elseif isinf(v), t = 'Inf'; else, t = sprintf('%.10g', v); end
end
