# DuoKin Portable v1.0.0
Exploratory frozen He2020-derived dual kinase inhibition model. Install bundled He2020 dependency first (unzip he2020-portable-v0.1.0.zip and pip install its project directory), then pip install .

from duokin import load_model

r = load_model().simulate(cdk2_inhibition=.9,cdk4_inhibition=.9,cyclinE_multiplier=2,cdk2_flux_multiplier=3,w4=.84)

Expected relative_cell 0.14607684139866245. Fractions represent imposed inhibition, not drug concentrations. Fixed hypothetical phenotypes; no PK, toxicity or independent biological validation. Armand M6 is separate, not included as a validated integrated model. Source: CDK_specific/resistance_v6.py. See bundled final report and scenario CSV.
