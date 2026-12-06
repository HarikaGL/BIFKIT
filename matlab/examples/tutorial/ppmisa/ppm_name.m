function name = ppm_name(sig)
%PPM_NAME  Switch name of a signature (ppm_signature), following the naming of Das & Barik
%   (BS_switchType_189BS): Is isola, InIs inverted isola, BsF/BsB forward/backward bistable
%   switch, Msh mushroom, InMsh inverted mushroom, D... double, prefix L-/suffix -R for a switch
%   that is irreversible (bistable) at the left/right end of the range. The names of the
%   reversible switches with two or four saddle-node points, of the switches irreversible at one
%   end with one or three, and at both ends with two, are reproduced; other diagrams are named
%   by their signature, e.g.
%   'L-[SN 3; jumps at 1 3]'. Diagrams with three coexisting stable states are 'tristable'
%   (Barik's search discards them).
%   Authors: Alka Singh, Guturu L. Harika, Krishnamachari Sriram
nSN = numel(sig.SN); J = find(sig.jump); nJ = numel(J);
if sig.max_stable >= 3, name = 'tristable'; return; end
if nSN == 0
    if sig.max_stable <= 1, name = 'monostable'; else, name = 'L-Bs-R'; end
    return
end
L = sig.n_start > 1; R = sig.n_end > 1;
name = '';
if ~L && ~R
    if nSN == 2
        if nJ == 0, name = 'Is'; elseif nJ == 2, name = 'InIs';
        elseif J == 1, name = 'BsB'; else, name = 'BsF'; end
    elseif nSN == 4
        if nJ == 0, name = 'DIs';
        elseif nJ == 1, t = {'BsB-Is', 'BsF-Is', 'Is-BsB', 'Is-BsF'}; name = t{J};
        elseif nJ == 2
            key = J(1) * 10 + J(2);
            t = containers.Map({12, 13, 14, 23, 24, 34}, {'InIs-Is', 'DBsB', 'InMsh', 'Msh', 'DBsF', 'Is-InIs'});
            if isKey(t, key), name = t(key); end
        elseif nJ == 3
            key = J(1) * 100 + J(2) * 10 + J(3);
            t = containers.Map({123, 124, 134, 234}, {'InIs-BsB', 'InIs-BsF', 'BsB-InIs', 'BsF-InIs'});
            if isKey(t, key), name = t(key); end
        else
            name = 'DInIs';
        end
    end
elseif L && ~R && nSN == 1
    if nJ == 0, name = 'L-BsB'; else, name = 'L-BsF'; end
elseif R && ~L && nSN == 1
    if nJ == 0, name = 'BsF-R'; else, name = 'BsB-R'; end
elseif L && ~R && nSN == 3
    t = containers.Map({0, 1, 2, 3, 12, 13, 23, 123}, ...
        {'L-DIs', 'L-BsF-Is', 'L-Is-BsB', 'L-Is-BsF', 'L-Msh', 'L-DBsF', 'L-Is-InIs', 'L-BsF-InIs'});
    if isKey(t, code(J)), name = t(code(J)); end
elseif R && ~L && nSN == 3
    t = containers.Map({0, 1, 2, 3, 12, 13, 23, 123}, ...
        {'DIs-R', 'BsB-Is-R', 'BsF-Is-R', 'Is-BsB-R', 'InIs-Is-R', 'DBsB-R', 'Msh-R', 'InIs-BsB-R'});
    if isKey(t, code(J)), name = t(code(J)); end
elseif L && R && nSN == 2
    t = containers.Map({0, 1, 2, 12}, {'L-DIs-R', 'L-BsF-Is-R', 'L-Is-BsB-R', 'L-Msh-R'});
    if isKey(t, code(J)), name = t(code(J)); end
end
if isempty(name)
    pre = ''; suf = ''; if L, pre = 'L-'; end, if R, suf = '-R'; end
    name = sprintf('%s[SN %d; jumps at %s]%s', pre, nSN, num2str(J), suf);
end
end

function c = code(J)
% jump positions as one number: [] -> 0, [2] -> 2, [1 3] -> 13, [1 2 3] -> 123
c = 0; for q = J(:)', c = 10 * c + q; end
end
