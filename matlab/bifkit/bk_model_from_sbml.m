function model = bk_model_from_sbml(path, varargin)
%BK_MODEL_FROM_SBML  Model from an SBML file (Level 2 or 3), like bk_model_from_xpp for XPPAUT.
%   model = bk_model_from_sbml('model.xml')
%   model = bk_model_from_sbml('model.xml', 'name', 'my model', 'events', 'ignore')
%   The file is first translated into the bifkit text format by bk_sbml_to_text (see its help
%   for what is supported and what is refused); to see or edit that text:
%       txt = bk_sbml_to_text('model.xml'); disp(txt)
%   Species keep their SBML ids as variable names (concentrations, or amounts for species with
%   hasOnlySubstanceUnits); reaction rates are definitions v_<reaction id>; local parameters
%   are renamed <reaction id>_<parameter id>. Names are case-sensitive.
%   Authors: Alka Singh, Guturu L. Harika, Krishnamachari Sriram
path = char(path);                   % a string or a char vector
[~, nm, ext] = fileparts(path);
o = bkx_opts(struct('name', [nm, ext], 'events', 'error'), varargin{:});
txt = bk_sbml_to_text(path, 'events', o.events);
lines = regexp(txt, '\n', 'split');
kw = bkx_parse_statements(lines, true, false);
model = bkx_model_from_kw(kw, o.name, true);
end
