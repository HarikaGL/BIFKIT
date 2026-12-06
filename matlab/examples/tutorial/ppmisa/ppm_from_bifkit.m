function r = ppm_from_bifkit(br, pts, Srange, iB, jump_thr)
%PPM_FROM_BIFKIT  Barik-style signature and name from a bifkit diagram.
%   r = ppm_from_bifkit(res.branches, res.events, [0.01 1000], iB)
%   r = ppm_from_bifkit(out.samples(k).branches, out.samples(k).points, [0.01 1000], iB)
%   iB is the index of B among the model's states. Folds are bifkit's LP points on physical
%   states inside Srange; stable states at a given S are read from the stable parts of all
%   branches (isolas included).
%   Authors: Alka Singh, Guturu L. Harika, Krishnamachari Sriram
if nargin < 5, jump_thr = 4; end
if isempty(pts), lp = struct('lam', {}, 'x', {}); else, lp = pts(strcmp({pts.kind}, 'LP')); end
SN = [lp.lam];
ok = true(size(SN));
for q = 1:numel(lp), ok(q) = all(lp(q).x >= -1e-9); end
SN = SN(ok);
stableAt = @(S) stable_states(br, S, iB);
r.SN = sort(SN(SN > Srange(1) & SN <= Srange(2)));
r.sig = ppm_signature(SN, stableAt, Srange, jump_thr);
r.name = ppm_name(r.sig);
r.stableAt = stableAt;
end

function Bs = stable_states(br, S, iB)
Bs = [];
for b = br(:)'
    lam = b.lam(:); y = b.x(:, iB); st = b.stable(:) & b.physical(:);
    k = find((lam(1:end-1) - S) .* (lam(2:end) - S) <= 0 & lam(1:end-1) ~= lam(2:end) & st(1:end-1) & st(2:end));
    for q = k(:)'
        w = (S - lam(q)) / (lam(q+1) - lam(q));
        Bs(end+1) = (1 - w) * y(q) + w * y(q+1); %#ok<AGROW>
    end
end
Bs = sort(Bs);
if numel(Bs) > 1                                   % the same state seen on two touching branches
    Bs = Bs([true, diff(Bs) > 1e-6 * max(1, abs(Bs(2:end)))]);
end
end
