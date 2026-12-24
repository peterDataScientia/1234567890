# Harmonization decisions
Yoon et al. https://doi.org/10.1186/s13321-026-01343-x reports 14771 raw Ames records and 13560 final modelling compounds after quality filtering and conflict exclusion. Acquired intermediate workbook 13714 rows is not established as either final cohort. Do not infer its polarity from TDC. Alternative documented AMES source https://doi.org/10.17632/ktc6gbfsbh.1 has 5536 records, Overall 1 mutagenic, 0 nonmutagenic, -1 undefined; acquisition must be verified before use. TDC https://pytdc.arcell.ai/datasets/tox/AMES confirms 1 mutagenic and 0 nonmutagenic.
CYP: retain continuous pIC50 and evaluate separate sensitivity benchmark, positive >=5, negative < -log10(57e-6), intermediate excluded; not exact Veith replication.
HIA: preserve FA, use >30% as literature-supported sensitivity threshold pending original mapping.
Solubility: intrinsic logS0 is a related but not identical measurement domain.
Caco2: retain original logPapp pending external unit confirmation.
hERG and DILI: retain source labels pending polarity and original assay equivalence.
All endpoints: conservative parent connectivity overlap exclusion against reconstructed multitask reference; quarantine invalid structures and conflicting labels; no exact historical membership claim.
Status: literature review documented; harmonized datasets and validation not yet executed.
