# Final exploratory mechanistic study — v1.0.0

Frozen 2027-01-02. No further model tuning in this phase.

## Objective
Assess conditional feasibility of CDK2/CDK4 inhibition with CDK6 sparing in a mechanistic breast cancer model.

## Final evidence
Therapeutic scenarios use resistance_v6, a He2020-derived hypothetical phenotype model, not the later M6 Armand calibration. The two analyses are separate and cannot be described as a validated integrated model. Recomputed from named relative_cell column (correcting earlier mislabeled v6 contrasts).

```json
{
  "rows": 1080,
  "groups": 180,
  "pass": 11,
  "maxSolverError": 0.000013419354502275382,
  "dualBetterThan46": 169,
  "dualBetterThan2": 180,
  "example": {
    "CDK2": 0.32676428972950605,
    "CDK4": 0.9992762389867917,
    "CDK6": 0.9999984668275427,
    "CDK46": 0.8538454086255735,
    "CDK24": 0.14607684139866245,
    "CDK246": 0.10318521283703404
  }
}
```

Primary post hoc criteria: dual incremental reduction vs CDK2 >=10%, absolute dual/triple residual gap <=0.05, CDK46 residual >=0.5, dual residual <=0.2. 81 threshold combinations previously evaluated in window_v7. Scenario counts are not probabilities or clinical efficacy estimates.

## Armand exploratory model audit
M6 frozen as reference; v2.35 transit-chain sensitivity: overall RMSE 24.727 (1 stage), 24.093 (2), 24.308 (4), 24.995 (8), 26.049 (16). Maintained treatment RMSE 19.755 to 8.101 with 8 stages, but withdrawn RMSE worsened 29.271 to 41.115. Do not select a new final model on these data. Digitized source values and conditional cohort mapping remain unverified. No independent biological validation. v2.32 E2F attenuation not selected. 

## Conclusion
The simulations support conditional mechanistic plausibility of dual targeting, not demonstrated efficacy or safety. CDK6 sparing is an imposed inhibition scenario, not a measured drug property. No PK, toxicity, clinical outcomes or dynamic acquired resistance modeled. Preserve original QSAR datasets and holdouts. This closes exploratory development; future validation is separate work.

## Reproducibility
- resistance_v6 run 52989015319
- window_v7 run 52990335653
- downstream_v2.35 run 53256057291
- source scenarios.csv and window_v7/audit.py retained.
