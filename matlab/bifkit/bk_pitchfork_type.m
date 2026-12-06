function txt = bk_pitchfork_type(res, bp, window)
%BK_PITCHFORK_TYPE  Character of a branch point from the branches that meet there. One real
%   eigenvalue of the original branch crosses zero; the bifurcating branch lies on one side (a
%   pitchfork) or on both sides (transcritical). Pitchfork: on the side where the original branch
%   is stable to the critical mode it is subcritical (born unstable), else supercritical.
%   Authors: Alka Singh, Guturu L. Harika, Krishnamachari Sriram
if nargin < 3, window = 0.02; end
lo = res.lam_range(1); hi = res.lam_range(2); dl = window * (hi - lo);
xb = bp.x(:)';
big = 0;
for b = res.branches
    sel = abs(b.lam - bp.lam) < dl;
    if any(sel), big = max(big, max(sqrt(sum(b.x(sel, :).^2, 2)))); end
end
xn = max([norm(xb), max(res.sys.typ), big]);
main = {[], []}; newb = {[], []};                 % {below, above}: n_unstable values
% a branch point found only as the tip of a pair (the original branch has two branch points in one
% step, so its own test did not respond): the event lies on the new branch, the others are the original
is_pf = isfield(bp, 'info') && isfield(bp.info, 'pitchfork') && bp.info.pitchfork;
tip_only = isfield(bp, 'info') && isfield(bp.info, 'tip') && bp.info.tip;
if tip_only
    tipset = bp.info.tips; if isempty(tipset), tipset = bp.branch; end
end
for k = 1:numel(res.branches)
    b = res.branches(k);
    d = sqrt(sum((b.x - xb).^2, 2)) / xn;
    near = abs(b.lam - bp.lam) < dl & d < 0.2 & d > 1e-7 & abs(b.lam - bp.lam) > 1e-6 * (hi - lo) & b.physical;
    if tip_only, is_main = ~any(tipset == k); else, is_main = k == bp.branch; end
    if is_main
        for sg = [1, -1]
            pts = find(b.physical & sg * (b.lam - bp.lam) > 1e-9 * (hi - lo) & abs(b.lam - bp.lam) < 0.25 * (hi - lo));
            if ~isempty(pts) && ~any(near & sg * (b.lam - bp.lam) > 0)
                [~, j] = min(abs(b.lam(pts) - bp.lam)); near(pts(j)) = true;
            end
        end
    end
    for i = find(near)'
        side = 1 + (b.lam(i) > bp.lam);
        if is_main, main{side}(end+1) = b.n_unstable(i); else, newb{side}(end+1) = b.n_unstable(i); end
    end
end
% a branch point at which a branch turns round in the parameter (the tip of a pair) is a pitchfork also
% when the side and the stability of the pair cannot be read from the branches
txt = ''; if is_pf, txt = 'pitchfork (side and stability of the new pair not determined)'; end
cn = cellfun(@numel, newb);
if all(cn == 0) || all(cellfun(@isempty, main)), return; end
% pitchfork: the bifurcating branch turns round in the parameter at the branch point (its tangent has
% no parameter component there); transcritical: both branches cross it with a parameter component.
% These marks come from the branches themselves (bkx_merge_branch_points). Without them (the second
% branch was not traced through the point) the side on which the new branch has points decides.
is_cr = isfield(bp, 'info') && isfield(bp.info, 'crossing') && bp.info.crossing;
if ~is_pf && (is_cr || (all(cn > 0) && min(cn) > 0.25 * max(cn)))
    txt = 'transcritical (new branch on both sides)'; return
end
[~, sd] = max(cn); other = 3 - sd;
if isempty(main{sd}) || isempty(main{other}), return; end
nh = round(median(main{sd})); no = round(median(main{other})); nn = round(median(newb{sd}));
names = {'below', 'above'}; side = names{sd};
stab = ''; if nn == 0, stab = ' (stable there)'; end
if nh > 0 && no > 0
    txt = sprintf('pitchfork on an already unstable state (n_unstable = %d %s, %d on the other side): new pair born %s with %d unstable eigenvalue(s)', nh, side, no, side, nn);
elseif nh < no
    txt = sprintf('subcritical pitchfork: new pair exists %s, where the original state is stable to the critical mode%s', side, stab);
elseif nh > no
    txt = sprintf('supercritical pitchfork: new pair exists %s, where the original state is unstable to the critical mode%s', side, stab);
elseif ~is_pf
    txt = sprintf('undetermined (new branch %s)', side);
end
end
