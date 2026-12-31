# Growth audit v13 — development only

The v12 He2023 transfer exposed serious overprediction by uncapped growth. It is now a seen benchmark, not an untouched test. v13 never accesses He2023 outcomes nor the two He2020 combined-treatment prediction conditions (E2dep+ICI, E2dep+palbociclib). Existing MSc files and previous results remain unchanged.

The deposited He2020 implementation has a 14th state, normalized cell number, with rate r(t) = p53/1000 * (1 + p54*ppRb^p56/(p55^p56+ppRb^p56)). Its logistic carrying capacity p57=37.3859. Cell number does not influence the first 13 equations. Let A(t)=integral of r(t) from time zero. With initial normalized cell number 1 and scale s, the closed forms are:
- exponential: exp(s*A)
- logistic: K/(1+(K-1)*exp(-s*A))
- Gompertz: exp(log(K)*(1-exp(-s*A/log(K)))). This scaling makes the initial per-cell rate equal to s*r(t).

These are alternative phenomenological growth laws, not new verified cellular mechanisms. Original He2020 logistic equation is reproduced against native MATLAB, with all biochemical parameters fixed. Fit only a shared growth-rate multiplier (0.25–4) and a capacity profile (25–10000; illustrative broad sensitivity domain, not literature-validated K). Fit log-cell RMSE on 16 post-baseline observations from four original calibration regimens, then repeat separately for author means and independently recomputed means. Omit each calibration regimen completely from the growth fit in turn as an internal diagnostic; the original molecular vector was previously fit, so this is not independent validation. K profile boundaries and flatness matter; seven days may not identify long-term K. No model selection based on the seen He2023 outcomes.

## Literature and independent data candidates
- Olea et al., Cell Prolif (1994), DOI 10.1111/j.1365-2184.1994.tb01418.x: logistic, Gompertz and Bertalanffy compared in MCF7 spheroids; supports investigating structural forms, not importing a capacity from 3D to 2D.
- Hafner et al., Cell Chem Biol (2019), DOI 10.1016/j.chembiol.2019.05.005, independent Harvard/Sorger group. Official catalogue https://lincs.hms.harvard.edu/hafner-mills-etal-2019/index.html lists time-dependent GR and increased fraction dead cells for MCF7/other lines (Synapse syn18488097), dose-response dataset HMS LINCS 20343 (syn18488094), fitted metrics 20344. Candidate for drug-response/GR validation, not absolute counts equivalence; verify license, time, controls, concentration and sample lineage before use. No downloaded outcomes used in v13.
- Frontiers in Oncology DOI 10.3389/fonc.2022.966441, Figure 1A and later growth assays: MCF7 palbociclib/fulvestrant, viable cell count with drug withdrawal. Numerical raw data and basal estrogen conditions not verified; candidate only.
- eLife 104545: distinct resistance experiments, CDK2/CDK4/6 single-cell activities and growth curves; resistant-cell state differs from drug-naive He2020. Numerical growth data and protocol equivalence must be verified before a quantitative transfer.

No external performance claim from v13. Freeze a successor only after inspecting calibration profiles and then use a new genuinely independent dataset with compatible endpoints; if media or assay do not match, treat as transfer limitation and report separate endpoint. Do not optimize on final test data.
