function u = bkx_detrand(seed, n, streams)
%BKX_DETRAND  Uniform numbers in (0,1) from an integer seed, identical in MATLAB and Python.
%   u = bkx_detrand(seed, n)            n x 1, stream 0
%   u = bkx_detrand(seed, n, streams)   n x numel(streams), one independent column per stream
%   Uses the 32-bit linear congruential generator of bkx_detrandn (exact in double precision).
%   bk_lhs uses it so that a Latin hypercube design depends only on (n, ranges, seed) and not on
%   the platform's random stream: every MATLAB or Python session or cluster node that is
%   given the same arguments builds exactly the same design.
%   Authors: Alka Singh, Guturu L. Harika, Krishnamachari Sriram
if nargin < 3, streams = 0; end
streams = round(streams(:))';
a = 1664525; c = 1013904223; m = 4294967296;
s = mod(mod(abs(round(seed)), 1000003) * 2654435761 + mod(streams, 1000003) * 40503 + 12345, m);
for j = 1:8, s = mod(a * s + c, m); end          % decorrelate neighbouring streams
u = zeros(n, numel(streams));
for j = 1:n
    s = mod(a * s + c, m);
    u(j, :) = (s + 0.5) / m;
end
end
