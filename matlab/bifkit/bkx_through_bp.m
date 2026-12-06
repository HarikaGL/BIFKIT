function tf = bkx_through_bp(res, b, lo, hi)
%BKX_THROUGH_BP  True if a branch point (BP) lies on branch b: the branch is then connected to the
%   branch it crosses (transcritical or pitchfork) and is not detached (used by bk_shapes). The test
%   uses the distance from the BP to the polyline of the branch (not only to its stored points), in
%   coordinates scaled by the parameter range and by the size of the states.
%   Authors: Alka Singh, Guturu L. Harika, Krishnamachari Sriram
tf = false;
for e = res.events
    if ~strcmp(e.kind, 'BP') || e.lam < lo || e.lam > hi, continue; end
    X = b.x; if size(X, 2) ~= numel(e.x), X = X.'; end
    sx = norm(e.x) + max(abs(X(:))) * 1e-2 + 1e-9; sl = max(hi - lo, realmin);
    P = [b.lam(:) / sl, X / sx]; q = [e.lam / sl, e.x(:).' / sx];
    if size(P, 1) == 1, d = norm(P - q);
    else
        A = P(1:end-1, :); D = P(2:end, :) - A;
        t = max(0, min(1, sum((q - A) .* D, 2) ./ max(sum(D.^2, 2), realmin)));
        d = min(sqrt(sum((A + t .* D - q).^2, 2)));
    end
    if d <= 2e-2, tf = true; return; end
end
end
