function r = ppm_potential(v, varargin)
%PPM_POTENTIAL  Pseudo-potential bifurcation analysis of the ppMISA network (Das & Barik, STAR
%   Protocols 2023), re-implemented for comparison (the original code is at
%   github.com/dbarikUoH/Protocol_NonCanonicalSwitch).
%
%   For each value of S on a grid, the pseudo-potential U(B; S) = -int_0^B f(b; S) db of the
%   reduced force (ppm_force) is computed on a B grid by the trapezoidal rule. Interior minima of
%   U are stable steady states, interior maxima unstable ones. Saddle-node (SN) points are
%   placed where the number of maxima changes between neighbouring grid values of S, and an SN
%   point is a "jump" when the lowest stable state changes there by more than jump_thr.
%
%   r = ppm_potential(v)                         1-parameter run (Barik's 1p code):
%                                                S = 0:0.1:1000, B = 0:1:10000
%   r = ppm_potential(v, 'mode', 'search')       the two-stage parameter-search pipeline:
%       low resolution (S = 0.5:0.5:1000, B = 0:8:10000); sets that are monostable there are
%       finished; otherwise a high-resolution run (B step 1, B up to the largest stable state
%       rounded + 500) over the region around the multistable window, with an S step chosen
%       from the window width (0.025 ... 0.5)
%   options: Smax (1000), dS (0.1), Bmax (10000), dB (1), jump_thr (4),
%            keep_U ([] or [kS kB]: keep U on every kS-th S and kB-th B grid value, for plots)
%   r fields: S, nstab, nuns, lowB (lowest stable state), SN (locations of SN points, grid
%   midpoints), jump (logical per SN; the lowest stable state changes by more than jump_thr and by
%   much more than in the neighbouring steps, so a steep but continuous branch is no jump), sig (signature, see ppm_signature), name (Barik's switch
%   name, ppm_name), seconds, stable (cell: stable B values per S), unstable (cell), and with
%   keep_U: U, U_S, U_B (the subsampled landscape and its grids)
%   Authors: Alka Singh, Guturu L. Harika, Krishnamachari Sriram
o = bkx_opts(struct('mode', '1p', 'Smax', 1000, 'dS', 0.1, 'Bmax', 10000, 'dB', 1, 'jump_thr', 4, ...
                    'keep_U', []), varargin{:});
t0 = tic;
if strcmpi(o.mode, 'search')
    lo = scan(v, (0.5:0.5:o.Smax)', 8, o.Bmax, []);
    if max(lo.nstab) <= 1                                   % monostable at low resolution
        r = finish(lo, o, t0); return
    end
    xmax = max(cellfun(@(c) max([c(:); 0]), lo.stable));
    Bmax = min(o.Bmax, round(xmax / 1000) * 1000 + 500);
    k0 = find(lo.nstab >= 2, 1, 'first'); k1 = find(lo.nstab >= 2, 1, 'last');
    w = k1 - k0;                                            % window width in low-res steps
    cut = [15 25 50 100]; cut = cut(find(w <= [50 100 200 inf], 1));
    dSn = [0.025 0.05 0.1 0.2 0.5]; dS = dSn(find(w <= [5 50 200 400 inf], 1));
    Sa = max(0.5, lo.S(max(1, k0 - cut))); Sb = min(o.Smax, lo.S(min(numel(lo.S), k1 + cut)));
    hi = scan(v, (Sa:dS:Sb)', 1, Bmax, []);
    keep = lo.S < Sa | lo.S > Sb;                           % low-res outside, high-res inside
    r = merge(lo, keep, hi);
    r = finish(r, o, t0);
else
    S = (0:o.dS:o.Smax)';
    r = scan(v, S, o.dB, o.Bmax, o.keep_U);
    r = finish(r, o, t0);
end
end

function r = scan(v, S, dB, Bmax, keepU)
B = (0:dB:Bmax);
n = numel(S);
r.S = S; r.nstab = zeros(n, 1); r.nuns = zeros(n, 1); r.lowB = NaN(n, 1);
r.stable = cell(n, 1); r.unstable = cell(n, 1); r.B = B;
ku = []; if ~isempty(keepU) && all(keepU > 0), ku = round(keepU); end
if ~isempty(ku)
    rS = 1:ku(1):n; cB = 1:ku(2):numel(B);
    r.U = zeros(numel(rS), numel(cB)); r.U_S = S(rS); r.U_B = B(cB);
end
for j = 1:n
    f = ppm_force(B, S(j), v);
    U = dB * cumtrapz(-f);                                  % pseudo-potential
    im = find(U(2:end-1) < U(1:end-2) & U(2:end-1) <= U(3:end)) + 1;   % interior minima
    iM = find(U(2:end-1) > U(1:end-2) & U(2:end-1) >= U(3:end)) + 1;   % interior maxima
    r.nstab(j) = numel(im); r.nuns(j) = numel(iM);
    r.stable{j} = B(im); r.unstable{j} = B(iM);
    if ~isempty(im), r.lowB(j) = B(im(1)); end
    if ~isempty(ku) && mod(j - 1, ku(1)) == 0, r.U((j - 1) / ku(1) + 1, :) = U(cB); end
end
end

function r = merge(a, keep, b)
r = struct('S', [a.S(keep); b.S], 'nstab', [a.nstab(keep); b.nstab], 'nuns', [a.nuns(keep); b.nuns], ...
           'lowB', [a.lowB(keep); b.lowB], 'stable', {[a.stable(keep); b.stable]}, ...
           'unstable', {[a.unstable(keep); b.unstable]}, 'B', b.B);
[r.S, o] = sort(r.S);
r.nstab = r.nstab(o); r.nuns = r.nuns(o); r.lowB = r.lowB(o); r.stable = r.stable(o); r.unstable = r.unstable(o);
end

function r = finish(r, o, t0)
d = diff(r.nuns);
k = find(d ~= 0);
SN = []; jump = false(0, 1);
for q = k(:)'
    m = abs(d(q));                                          % SN points between S(q) and S(q+1)
    SN = [SN; repmat((r.S(q) + r.S(q + 1)) / 2, m, 1)]; %#ok<AGROW>
    dl = abs(diff(r.lowB));                                 % a jump is a spike in the change of the
    nb = dl(max(1, q - 2):min(numel(dl), q + 2)); nb(nb == dl(q)) = [];   % lowest state, not a steep branch
    if isempty(nb), nb = 0; end
    jmp = dl(q) > o.jump_thr && dl(q) > 2 * max(nb) + o.jump_thr;
    jump = [jump; repmat(jmp, m, 1)]; %#ok<AGROW>
end
r.SN = SN; r.jump = jump;
r.sig = struct('n_start', r.nstab(1), 'n_end', r.nstab(end), 'max_stable', max(r.nstab), ...
               'SN', SN(:)', 'jump', jump(:)');
r.name = ppm_name(r.sig);
r.seconds = toc(t0);
end
