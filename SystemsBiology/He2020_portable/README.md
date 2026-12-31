# He2020 portable v0.1.1
Portable Package Developer and Maintainer: Anthony Peter (anthony.pete@udsm.ac.tz).
Source: He et al. (2020), DOI 10.1098/rsif.2020.0339. Original deposited materials CC BY 4.0; retain attribution. Adapted Python implementation and growth variants are research reconstructions, not clinically validated.
Install from extracted archive: python -m pip install .
Python: from he2020 import load_model; r=load_model().simulate(days=7,palbociclib=1)
Time hours, drug concentrations micromolar. deprivation=True uses deposited two-phase E2. MATLAB: load('parameters.mat'); use deposited E2ICIpalbo_model and helper with original protocol. SBML is original deposited model only, not resistance or Gompertz. Ensemble workbook is original 400 entries, not all unique. JSON is canonical portable Python representation. No pickle needed (unsafe for untrusted files). MATLAB variants and SBML cross-engine trajectory tests not included in this release. Original logistic Python day-7 smoke tests and variant finite-output tests run during build. No claim of superior external prediction.
