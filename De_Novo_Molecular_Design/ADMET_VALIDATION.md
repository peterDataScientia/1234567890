# Stage 14C.2 — ADMET evidence audit

Source: https://github.com/swansonk14/admet_ai/blob/main/admet_ai/resources/data/admet.csv (retrieved 2026-12-24). See admet_benchmark_reference.csv. Upstream main metadata, not independently reproduced or yet matched to installed package version. Original paper DOI: 10.1093/bioinformatics/btae416; current release differs from paper version.

All nine endpoints have upstream performance metadata. Classification discrimination does not establish probability calibration. Regression units must be checked against training data before threshold selection; particularly Caco2 metadata unit convention. Endpoint-specific applicability domains and independent validation remain unverified. Use only exploratory soft objectives pending version match and domain assessment; do not claim safety. Preserve original RL experiments and compare matched seeds. No reward or models changed in this stage.
