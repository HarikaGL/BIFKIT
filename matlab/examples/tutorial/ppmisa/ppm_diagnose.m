function d = ppm_diagnose(v, Srange)
%PPM_DIAGNOSE  Why the pseudo-potential search can differ from the inverse method for one set.
%   d = ppm_diagnose(v, [0.01 1000])
%   d.Bgrid_end    upper end of the B grid the search used in its high-resolution stage
%                  (low-resolution grid end, 10000, for sets that were monostable at low resolution)
%   d.maxB_stable  largest stable steady state for S in Srange (inverse method)
%   A stable state above the grid end is invisible to the potential method (truncation).
%   Authors: Alka Singh, Guturu L. Harika, Krishnamachari Sriram
q = ppm_potential(v, 'mode', 'search', 'Smax', Srange(2));
d.Bgrid_end = q.B(end);
a = ppm_inverse(v, 'Srange', Srange);
m = 0;
for c = a.curves
    sel = c.stable & c.S >= Srange(1) & c.S <= Srange(2);
    if any(sel), m = max(m, max(c.B(sel))); end
end
d.maxB_stable = m;
end
