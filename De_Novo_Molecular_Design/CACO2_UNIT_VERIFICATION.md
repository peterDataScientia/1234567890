# Caco-2 unit verification

## Evidence
- ADMET-AI upstream metadata: https://github.com/swansonk14/admet_ai/blob/main/admet_ai/resources/data/admet.csv reports log(10^-6 cm/s).
- TDC benchmark paper: https://wenhao-gao.github.io/assets/publications/2021_tdc_neurips/paper.pdf reports cm/s.
- Published benchmark https://pmc.ncbi.nlm.nih.gov/articles/PMC12281724/ Table 1 describes Caco2_Wang as log(Papp).
- Original Wang et al. paper DOI: https://doi.org/10.1021/acs.jcim.5b00642 (raw experimental unit transformation not independently verified here).
- Numerical audit run https://github.com/peterDataScientia/CDK/actions/runs/51514905972: 100 records, MAE at offsets -6, 0, +6 = 6.030288593, 0.223445175, 5.969711407. This is scale alignment, not independent validation.
- Reconciliation run https://github.com/peterDataScientia/CDK/actions/runs/51516185078: 910 rows, 906 unique canonical SMILES, four repeated groups with different values.

## Decision
Use unshifted native Caco2_Wang scores for exploratory optimization. Working physical interpretation is log10(Papp / (1 cm/s)); this is supported but not conclusively verified against original raw measurements. Do not claim a clinically validated cutoff. Proposed sigmoid midpoint -5.5 and slope 2 are heuristic, pending sensitivity analysis. No reward code changed. Physical unit verification remains provisional; training provenance and independent validation remain pending.
