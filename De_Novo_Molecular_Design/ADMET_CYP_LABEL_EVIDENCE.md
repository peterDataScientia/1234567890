# CYP and AMES label evidence

Stage 14C.3B.5D.2 remains PARTIAL.

Veith et al. 2009 DOI 10.1038/nbt.1581 used recombinant CYP bioluminescent assays. https://pmc.ncbi.nlm.nih.gov/articles/PMC3684587/ reports AID 1851 AC50 cutoff 10 uM with inconclusive outcomes for poor fit or low efficacy. https://pmc.ncbi.nlm.nih.gov/articles/PMC4696407/ describes CPID curation with active AC50 <=10 uM and inactive AC50 >57 uM. These are related but not proof of exact TDC preprocessing. https://www.sciencedirect.com/science/article/pii/S0968089621003965 describes curve-class-based labeling.

Proposed sensitivity benchmark only: positive pIC50 >=5; negative pIC50 <4.244125 (57 uM); intermediate excluded. Confidence-bound sensitivity analysis may require lower bound >=5 for positives and upper bound <4.244125 for negatives. Preserve continuous values. Do not claim exact Veith equivalence or calibrated clinical risk. No labels transformed yet.

AMES: https://doi.org/10.1186/s13321-026-01343-x reports 14771 curated compounds with experimental labels and domain annotations; acquired workbook has 13714 records. Reconcile versions against published supporting information; polarity still requires explicit verification. Do not infer polarity from frequencies.

TDC task descriptions: https://tdcommons.ai/single_pred_tasks/adme/ . Exact historical training membership and label mapping remain unresolved.
