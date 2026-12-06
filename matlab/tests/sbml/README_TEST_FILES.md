# The SBML test files

This folder is the same in `python/tests/sbml` and `matlab/tests/sbml`.

## Models from BioModels

These are standard published models. The files are unchanged copies from BioModels (curated
branch). They are byte-identical to the GitHub mirror sys-bio/temp-biomodels, commit
6a09daf46af1bb89e4857436b623a7b8720863ad (SHA-256 sums in `REFERENCE_VERSIONS.txt`). Each paper
was checked in PubMed (PMID below). The Oregonator paper (a chemistry paper) is not in PubMed: it was
checked against the citation inside the BioModels file and the publisher's (AIP) record.

| File | BioModels name | Paper | Why it is in the tests |
|---|---|---|---|
| BIOMD0000000001 | Edelstein1996 - EPSP ACh event | Edelstein SJ, Schaad O, Henry E, Bertrand D, Changeux JP (1996). A kinetic mechanism for nicotinic acetylcholine receptors based on multiple allosteric transitions. *Biol Cybern* 75:361-379. PMID 8983160, doi:10.1007/s004220050302 | must be refused: it has an event |
| BIOMD0000000005 | Tyson1991 - Cell Cycle 6 var | Tyson JJ (1991). Modeling the cell division cycle: cdc2 and cyclin interactions. *PNAS* 88:7328-7332. PMID 1831270, doi:10.1073/pnas.88.16.7328 | local parameters, assignment rules, boundary species; a stiff oscillator |
| BIOMD0000000006 | Tyson1991 - Cell Cycle 2 var | the same paper as BIOMD0000000005 | rate rules, amount species (hasOnlySubstanceUnits) |
| BIOMD0000000010 | Kholodenko2000 - Ultrasensitivity and negative feedback bring oscillations in MAPK cascade | Kholodenko BN (2000). Negative feedback and ultrasensitivity can bring about oscillations in the mitogen-activated protein kinase cascades. *Eur J Biochem* 267:1583-1588. PMID 10712587, doi:10.1046/j.1432-1327.2000.01197.x | many local parameters, 3 conserved totals; the Hopf point test |
| BIOMD0000000012 | Elowitz2000 - Repressilator | Elowitz MB, Leibler S (2000). A synthetic oscillatory network of transcriptional regulators. *Nature* 403:335-338. PMID 10659856, doi:10.1038/35002125 | Level 2 Version 3; amount species; assignment rules |
| BIOMD0000000021 | Leloup1999_CircClock | Leloup JC, Goldbeter A (1999). Chaos and birhythmicity in a model for circadian oscillations of the PER and TIM proteins in Drosophila. *J Theor Biol* 198:445-459. PMID 10366496, doi:10.1006/jtbi.1999.0924 | Level 2 Version 1; two compartments; 44 local parameters |
| BIOMD0000000040 | Field1974_Oregonator | Field RJ, Noyes RM (1974). Oscillations in chemical systems. IV. Limit cycle behavior in a model of a real chemical reaction. *J Chem Phys* 60(5):1877. doi:10.1063/1.1681288 (not in PubMed) | must be refused: stoichiometryMath (variable stoichiometry) |
| BIOMD0000000079 | Goldbeter2006_weightCycling | Goldbeter A (2006). A model for the dynamics of human weight cycling. *J Biosci* 31:129-136. PMID 16595882, doi:10.1007/BF02705242 | function definitions |
| BIOMD0000000220 | Albeck2008_extrinsic_apoptosis | Albeck JG, Burke JM, Aldridge BB, Zhang M, Lauffenburger DA, Sorger PK (2008). Quantitative analysis of pathways controlling extrinsic apoptosis in single cells. *Mol Cell* 30:11-25. PMID 18406323, doi:10.1016/j.molcel.2008.02.012 | the largest model: 58 variables, 2 compartments |
| BIOMD0000000266 | Voit2003_Trehalose_Cycle | Voit EO (2003). Biochemical and genomic regulation of the trehalose cycle in yeast: review of observations and canonical model analysis. *J Theor Biol* 223:55-78. PMID 12782117, doi:10.1016/s0022-5193(03)00072-9 | no reactions: only rate rules and 28 assignment rules; piecewise |
| BIOMD0000000279 | Komarova2005_PTHaction_OsteoclastOsteoblastCoupling | Komarova SV (2005). Mathematical model of paracrine interactions between osteoclasts and osteoblasts predicts anabolic action of parathyroid hormone on bone. *Endocrinology* 146:3589-3595. PMID 15860557, doi:10.1210/en.2004-1642 | rate rules on species; piecewise |
| BIOMD0000000320 | Grange2001 - PK interaction of L-dopa and benserazide | Grange S, Holford NH, Guentert TW (2001). A pharmacokinetic model to predict the PK interaction of L-dopa and benserazide in rats. *Pharm Res* 18:1174-1184. PMID 11587490, doi:10.1023/a:1010935228654 | 7 compartments; initial assignments |
| BIOMD0000000336 | Jones1994_BloodCoagulation | Jones KC, Mann KG (1994). A model for the tissue factor pathway to thrombin. II. A mathematical simulation. *J Biol Chem* 269:23367-23373. PMID 8083242 (PubMed lists no DOI) | 18 variables; a rate rule together with reactions |
| BIOMD0000000353 | Nag2011_ChloroplasticStarchDegradation | Nag A, Lunacek M, Graf PA, Chang CH (2011). Kinetic modeling and exploratory numerical simulation of chloroplastic starch degradation. *BMC Syst Biol* 5:94. PMID 21682905, doi:10.1186/1752-0509-5-94 | Level 3; 28 amount species; 7 compartments; function definitions |

## Hand-made files (not published models)

These small files were written for these tests. Each one checks one feature or one refusal.

| File | What it checks |
|---|---|
| feature_l2.xml | every supported Level 2 feature in one model (function definitions, piecewise, rate and assignment rules, initial assignments, local parameter, amount and boundary species) |
| feature_l3.xml | every supported Level 3 feature (conversion factors, Avogadro, e-notation numbers, min/max) |
| l2_zero_dimension.xml | Level 2: a species in a compartment with 0 dimensions (amount, no division by a size) |
| l3_zero_dimension.xml | Level 3: a compartment with 0 dimensions and size 2 is used like any other (initial amount 4 gives concentration 2) |
| ia_uses_reaction_rate.xml | an initial assignment that uses a reaction rate |
| l3v2_boolean_as_number.xml | Level 3 Version 2: a condition used as a number |
| id_internal_name.xml | an SBML id equal to a name that bifkit uses inside (`__lam__`); it is renamed |
| name_with_line_break.xml | a species name with a line break; it stays inside one comment line |
| prefixed_annotation.xml | an annotation with a namespace prefix and CDATA; it is ignored |
| unused_species_no_value.xml | a species with no value that no equation uses; left out with a warning |
| optional_package.xml | an optional SBML package (layout); ignored with a warning |
| function_returns_condition.xml | a function definition that returns a condition, used in `piecewise` (Level 2) |
| ascii_file_latin1_declared.xml | a file that declares ISO-8859-1 but has only ASCII characters; accepted |
| comment_with_doctype.xml | an XML comment that contains the text `<!DOCTYPE`; it is only a comment and is accepted |
| rate_rule_parameter_sign.xml | `q' = -(q + k)` from a rate rule, `q(0) = 0`: accepted with the warning that `q` can become negative |
| refuse_*.xml (47 files) | each must be refused with the reason in `sbml_refusals.csv` (for example events, delay, time t, invalid identifiers, NaN or INF values, numbers too large for double precision, an initial value that is NaN (0/0) or complex, missing values, unit conversions, wrong namespace, UTF-16, DOCTYPE, an attribute given twice, the MathML operator floor, an empty `<otherwise/>`, `<neq/>` with three arguments, a `piecewise` branch `1/S` (undefined at the guard S = 0), a branch that uses an assignment rule `w = k/S`, a branch `exp(1000*S)` (overflows to infinity), a branch `S/0`, a non-ASCII file that declares ISO-8859-1) |

## Other files

- `sbml_reference.csv`, `sbml_jacobian.csv`, `hopf_reference.csv`: expected numbers from
  libRoadRunner, made by `python/tests/sbml/make_sbml_reference.py` (versions in `REFERENCE_VERSIONS.txt`).
- `sbml_switch_states.csv`: for files with switches, states on both sides of each switch, with
  dx/dt from libRoadRunner.
- `sbml_refusals.csv`: each file that must be refused and the start of the expected message.
- `expected_text/`: the text model that bifkit (Python) makes from each accepted file. MATLAB
  must make the same text.

## How to see what bifkit read from a file

Python: `print(bk.sbml_to_text("file.xml"))` prints the translated model, line by line;
`model.show()` prints each equation with the definitions put in; `model.parameters` and
`model.initial` give the values.
MATLAB: `disp(bk_sbml_to_text('file.xml'))` prints the translated model; `bk_show(model)` prints each
equation with the definitions put in; `model.var_names`,
`model.eq_exprs`, `model.def_names`, `model.def_exprs`, `model.par_names` and `model.par_values`
hold the equations, definitions and parameters.
