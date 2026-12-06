function tf = bkx_same_state(x, y)
%BKX_SAME_STATE  True when two states are the same point: every component agrees to 2.5e-4 of its
%   size, plus 1e-4 (the same as _same_state in bifkit.py). The test is made component by
%   component because a norm of the whole state lets one large component hide a difference in a
%   small one, so that a fold could be taken for a nearby branch point. Measured on the tests and tutorials: the same point found twice agrees to 3.7e-5
%   or better, so 2.5e-4 keeps a margin of about 7 on both sides.
%   Authors: Alka Singh, Guturu L. Harika, Krishnamachari Sriram
x = x(:); y = y(:);
tf = all(abs(x - y) <= 2.5e-4 * (abs(x) + abs(y)) + 1e-4);
end
