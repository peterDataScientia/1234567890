# ADMET training provenance audit (14C.3B.4)

Status: PARTIAL. Upstream main inspected; exact release 2.0.1 training membership and checkpoint hashes not yet established.

Sources:
- https://github.com/swansonk14/admet_ai/blob/main/README.md
- https://github.com/swansonk14/admet_ai/blob/main/scripts/prepare_tdc_admet_all.py
- https://github.com/swansonk14/admet_ai/blob/main/scripts/merge_tdc_admet_multitask.py
- https://github.com/swansonk14/admet_ai/blob/main/scripts/prepare_tdc_admet_group.py
- https://github.com/swansonk14/admet_ai/blob/main/scripts/train_tdc_admet_all.py
- https://github.com/swansonk14/admet_ai/blob/main/admet_ai/admet_model.py

Upstream README explicitly distinguishes v2 (Chemprop v2, retrained from scratch, no RDKit fingerprints) from the published 2024 v1 model. Published v1 metrics must not be attributed to v2 without version-matched evidence.

All nine selected endpoints appear in the upstream TDC preparation script: Caco2_Wang, Solubility_AqSolDB (regression); HIA_Hou, CYP3A4_Veith, CYP2D6_Veith, CYP2C9_Veith, hERG, AMES, DILI (classification).
Preparation uses a dictionary keyed by raw SMILES: repeated identical strings retain the last label in input order, then missing labels are removed. This explains a plausible 910-to-906 reduction but exact release data/order remains unverified. Multitask merge uses outer joins on raw SMILES separately for regression and classification. Benchmark group preparation uses seeds 1–5 and fixed benchmark test data; this does not establish deployed checkpoint split membership.
Upstream tree contains five checkpoints per ensemble. Inference averages ensemble predictions.

External validation must exclude molecular identities from the entire relevant multitask training universe, not merely the endpoint dataset. Prefer exclusion against both ensembles' full source universes as a conservative protocol. Canonical isomeric SMILES, standard InChIKey and parent/connectivity identities should be audited. If exact historical data cannot be recovered, describe results as external-source evaluation with screened overlap, not proven independent validation.

Next: pin installed package and checkpoint SHA256; recover version-matched training manifests or reconstruct documented TDC source universe with hashes; verify labels and overlap. No model retraining or reward changes performed.
