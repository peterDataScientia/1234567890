# Verified quantitative findings — figure audit v2

Run [52828861671](https://github.com/peterDataScientia/1234567890/actions/runs/52828861671), conclusion SUCCESS; public standard Ubuntu runner, 8-minute ceiling. Artifact 18273746333. Output committed by workflow. Original input models, calibration partitions and MSc holdouts untouched by workflow write guard.

## Raw normalization
The day-3 E2 control clamp resolves the principal Western blot discrepancy. For biological replicate r and protein P, define loading signal L as arithmetic mean of actin and beta-tubulin signals where both exist, or actin in the palbociclib blocks; normalize (P/L) within each treatment and control to their own day zero, then divide by normalized E2 control at min(t, day 3). Arithmetic mean is inferred by agreement with independently deposited MATLAB means, not explicitly specified as an arithmetic formula in the supplement. Use three biological replicate values and sample SD/sqrt(3) for SEM. No pooling across technical cell replicates.

* E2 deprivation, E2+ICI and E2 deprivation+ICI: 90/90 nonbaseline means within 0.001 of MATLAB means; RMSE 0.0002676; SEM RMSE 0.0003360. Without day-3 clamp, same loading rule RMSE 0.132396 (roughly 495-fold higher).
* Palbociclib condition and E2 deprivation+palbociclib: actin-only, 8/8 + 8/8 means within 0.001; respective RMSE 0.0002676 and 0.0002965. Combined condition-specific loading rule gives 106/106 nonbaseline protein means matched. Time labels remain discrepant for 18 points (workbook day 6 vs MATLAB day 5); matching is by ordinal rather than assuming identical time.
* Cell counting: workbook cached per-replicate means recovered exactly; 25/30 deposited MATLAB means match within 0.001, nonbaseline RMSE 0.2301. Five points remain discrepant.

## Figures 7 and S2
Published nominal vs digitized approximate reference: Fig7 cMyc Pearson 0.8650 / RMSE 1.649; total RB1 0.9469 / 0.6484; cell 0.8301 / 1.909. S2 cyclinD1 0.9986 / 0.02098; ER 0.9997 / 0.00361; p21 0.9570 / 0.3476; RB1-pp 0.9168 / 0.5556. These are numerical agreement metrics, not exact original figure data; digitization grid and colors contribute to residuals.

## Figure 8
Published nominal vs approximate 99 sampled values: cell number Pearson 0.6846 / RMSE 13.4457; total cyclinD1 0.9935 / RMSE 0.04036; RB1-pp 0.9807 / RMSE 0.04570. Lowest-cost published figure parameter identity not established; overlap/clipping and manual digitization affect comparison. Long-term cell proliferation is not successfully reproduced to the same degree as protein trajectories.

## Figure S3
Deposited parameter CV vs digitized CV: Pearson 0.9836, RMSE 3.705 percentage points. Locally reconstructed 400-set cohort vs digitized CV: Pearson -0.1541, RMSE 20.490 percentage points. Cohort objective min/median/max 77.960/120.746/198.137 vs published histogram approximate support 167–300. Objective conventions and acceptance rules differ. Original cohort distribution is NOT reproduced; the local ensemble is much narrower. Exact histogram bins not extracted.

## Figure S9
All four saved uncertainty MAT files (100 sets each) validated against stored ensemble cell median; max residual 3.02e-14. Calculate Bliss and HSA for each set and each raw biological replicate before averaging. Raw experiment vs plotted approximate means RMSE 0.5795 Bliss and 0.5663 HSA percentage points; reconstructed ensemble vs plotted simulated means RMSE 2.1526 Bliss and 3.1882 HSA percentage points. No claim that error-bar sizes reproduce: only plot center lines were digitized; per-set and replicate SD are in S9_summary.csv. Pairing of biological replicate IDs across treatment conditions is the workbook ordering assumption. Synergy is not a clinical conclusion.

Day 7: E2 deprivation+ICI experiment Bliss -5.781 / HSA +3.595; extension Bliss -2.375 / HSA +8.319. E2 deprivation+palbociclib experiment Bliss +0.791 / HSA +9.170; extension Bliss -3.192 / HSA +7.727. Positive HSA does not imply positive Bliss. Further reproduce original parameter cohort and reconcile cell count/time labels before claiming full reproduction.
