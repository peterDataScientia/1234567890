# Hafner2019 validation freeze v14

Prior to retrieving or parsing numeric endpoints, freeze three candidates from v13, using the author-deposited calibration means:
* Original logistic: K=37.3859, s=1 (primary baseline).
* Gompertz: K=5492.80271653059, s=1.00071952871892 (primary candidate; best leave-one-calibration-regimen-out error).
* Recalibrated logistic: K=45.514105075652, s=0.969219574622229 (secondary).
* Exponential excluded from primary candidate set because v12 failed badly and v13 internal errors were higher.

Source: results/growth_audit_v13/calibration_metrics.csv, blob 140e2cab2e1ec9b6737ad07c3a7bbccf927e93ec. The 59 molecular parameters remain as in He2020. No future refinement on this benchmark then reuse as independent final evaluation. v12 He2023 is seen and remains archived. No MSc holdouts accessed.

Hafner et al. (2019), DOI 10.1016/j.chembiol.2019.05.005, PMCID PMC6936329, Harvard Medical School LINCS project, Synapse syn18488097 (time-dependent GR and dead-cell fraction), syn18488094/HMS 20343 (dose response). Source: https://lincs.hms.harvard.edu/hafner-mills-etal-2019/index.html . Data reuse terms: https://lincs.hms.harvard.edu/terms/index.html . Acknowledge authors and HMS LINCS, NIH grants P50-GM107618, U54 CA225088, U54 HL127365; public access is not assumed to grant unrestricted redistribution. Only metadata, hashes, schema and acquisition status are archived in this stage; raw data retained transiently if publicly retrievable. No authenticated Synapse access or paid compute.

Primary eligible assay: parental/drug-naive MCF7, palbociclib and matched vehicle, concentration/time known. Use time-dependent GR ONLY after confirming authors' time window and normalization; compute model GR using matching treated and control intervals and the documented GR definition, not a comparison between GR and raw cell fold change. Nonmatching hormone and culture conditions make this a cross-lab transfer, not an exact replicate. Do not fit any parameters. No new efficacy, safety or clinical claims.
