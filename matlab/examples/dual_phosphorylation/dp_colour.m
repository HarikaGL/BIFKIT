function c = dp_colour(name)
%DP_COLOUR  Colour of a species in the figures of dual_phosphorylation.m: the same in all panels and
%   figures, so that one legend below a figure serves all its panels (as SPECIES_COLOUR of the Python version).
%   c = dp_colour('A00')     1 x 3 RGB
%   Authors: Alka Singh, Guturu L. Harika, Krishnamachari Sriram
names = {'A00', 'A01', 'A10', 'A11', 'A', 'Ap', 'App', 'Apartial', 'Aends'};
cols = [0.122 0.467 0.706; 0.173 0.627 0.173; 0.839 0.153 0.157; 1 0.498 0.055; 0.549 0.337 0.294; ...
        0.890 0.467 0.761; 0.498 0.498 0.498; 0.580 0.404 0.741; 0.090 0.745 0.812];
k = find(strcmpi(names, name), 1);
if isempty(k), c = [0 0 0]; else, c = cols(k, :); end
end
