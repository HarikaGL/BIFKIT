function z = bkx_detrandn(seed, n)
%BKX_DETRANDN  n standard-normal numbers from an integer seed, identical in MATLAB and Python
%   (32-bit linear congruential generator + Box-Muller; exact in double precision). Used for the
%   seeding of bk_bifurcation so that diagrams do not depend on the platform's random stream.
%   Authors: Alka Singh, Guturu L. Harika, Krishnamachari Sriram
a = 1664525; c = 1013904223; m = 4294967296;
s = mod(mod(abs(round(seed)), 1000003) * 2654435761 + 12345, m);   % product stays below 2^53
u = zeros(2 * ceil(n / 2), 1);
for j = 1:numel(u)
    s = mod(a * s + c, m);
    u(j) = (s + 0.5) / m;
end
u1 = u(1:2:end); u2 = u(2:2:end);
r = sqrt(-2 * log(u1));
z = [r .* cos(2 * pi * u2); r .* sin(2 * pi * u2)];
z = z(1:n);
end
