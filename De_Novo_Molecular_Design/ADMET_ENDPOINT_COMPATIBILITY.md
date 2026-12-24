# External endpoint compatibility — Stage 14C.3B.5D.2

Status: PARTIAL. No labels transformed. Schema audit run 51534527201.

| Endpoint | External definition | Gate |
|---|---|---|
| HIA_Hou | FA >30% positive per published TDC benchmark table | Confirm boundary and polarity against original Hou labels; reconcile repeated FA measurements |
| Solubility_AqSolDB | SC2 intrinsic logS0, log10 mol/L | Units compatible; intrinsic versus heterogeneous AqSolDB measurements remains a domain difference |
| Caco2_Wang | external logPapp | Confirm external direction and units independently; Wang units already audited |
| hERG | CardioTox IC50 threshold 10 micromolar | Confirm original TDC hERG assay and boundary |
| DILI | DILIrank/DILIst vMost and vLess positive, vNo negative | Confirm equivalence with original training definition |
| AMES | workbook binary 0/1 | Confirm polarity, source and domain before use |
| CYP2C9, CYP2D6, CYP3A4 | OpenADMET direct inhibition pIC50 | Veith activity class equivalence unresolved; do not impose pIC50 >=5 as equivalent |

## Evidence
- https://pmc.ncbi.nlm.nih.gov/articles/PMC12281724/ (TDC HIA threshold)
- https://tdcommons.ai/single_pred_tasks/adme/ (Hou and Veith original references)
- https://tdcommons.ai/benchmark/admet_group/overview/ (task types and units)
- https://github.com/sagaraqgrawal/admet-bench (external SC2, CardioTox, DILI definitions)
- https://vnnadmet.bhsai.org/vnnadmet/availablemodels.xhtml (10 micromolar CYP threshold in a different model, not evidence of Veith equivalence)

## Rules
Retain original values. Do not infer label polarity from class frequencies. Do not treat direct inhibition and time-dependent inhibition as interchangeable. A prospective threshold sensitivity analysis may be reported as a distinct endpoint, not as exact training-label replication. Exclude overlap against reconstructed multitask universe before external evaluation; exact historical membership is unknown.
