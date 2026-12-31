# He2023 frozen transfer v12
Source: He et al. 2023, DOI 10.1016/j.isci.2023.106714; Zenodo 10.5281/zenodo.7792216 (CC BY 3.0 US).
Experimental observations are deposited normalized cell replicate values, not absolute raw cell counts. Missing values remain missing. Protein summaries lack replicate-level values. Time grid from deposited MATLAB source.
Primary: four alternating protocols, strictly after day 7; eight timepoint means (24 replicate entries). Day 0 baseline and day 7 shared/duplicated values excluded. Ten-week replating series and synergy endpoints excluded. Cross-study mean overlap is descriptive, not proof of independent experimental samples. Same laboratory, no sample IDs: candidate external temporal/protocol validation, not certified independent biological replication. No He2023 outcomes used in simulation or parameter fitting.
Published equation baseline uses logistic growth and resistance extension; deposited baseline has no resistance extension. Reconstructed model uses exponential growth and frozen v11 effective E2 inferred from He2020 figure outputs, not independently measured. E2 deprivation step clock restarts per phase for published transfer, using original equations; the reconstructed E2 level is constant. He2023 media renewal dynamics are not present in He2020; transfer is therefore an approximation. Overlap follows deposited 6+1+7 day code. All models use the same 59-vector and untreated steady state; no re-fitting, no selection of parameters.
Scores are descriptive (correlated repeated observations, small n). No clinical claims.

model,regimen,n_means,n_replicates,rmse,mae,rmsle
deposited_logistic_nores,pooled,8,24,21.945813640953332,16.452164392288115,0.8331031493126169
exponential_original_e2_resistance,pooled,8,24,17866.382787947266,6969.699891193479,3.1589734869915826
published_logistic_resistance,pooled,8,24,21.94887785180158,16.461776087678196,0.8336424720474445
reconstructed_exponential_resistance,pooled,8,24,2304.6267139035353,1031.2124090036011,2.387833411524339
