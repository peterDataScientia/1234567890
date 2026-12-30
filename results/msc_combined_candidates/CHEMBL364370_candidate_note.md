# CHEMBL364370 — candidate assessment and MSc prioritisation

## Compound identity

- ChEMBL: CHEMBL364370
- PubChem CID: 6539370
- CAS: 681432-47-3 (reported in PubChem)
- Name: N-(3,4-difluorophenyl)-4-pyrazolo[1,5-b]pyridazin-3-ylpyrimidin-2-amine
- Literature designation: pyrazolo[1,5-b]pyridazine derivative 28
- Origin: synthetic medicinal chemistry; not a natural product.
- Formula: C16H10F2N6
- Molecular weight: 324.294 g/mol
- InChIKey: BLZGDFUGFILBJG-UHFFFAOYSA-N
- SMILES: `Fc1ccc(Nc2nccc(-c3cnn4ncccc34)n2)cc1F`

## Existing MSc SVR screening results

| Target | Predicted pIC50 | Predicted IC50 (nM) | Experimental IC50 (nM) |
|---|---:|---:|---:|
| CDK2 | 8.545761736 | 2.846 | 1.995 |
| CDK4 | 7.751344019 | 17.727 | Not determined |
| CDK6 | 6.677936513 | 209.925 | Not available |

- Predicted joint selectivity fold: 11.84152145.
- CDK2 prediction absolute error: 0.154238 log units (relative to experimental pIC50 = 8.70); approximately 1.43-fold error.
- Minimum applicability-domain similarity reported in screening file: 0.30.
- A separate CDK2 Ki record reports 2 nM; Ki is not treated as IC50.
- Experimental dual CDK2/CDK4 inhibition and CDK6 sparing are not established. Agreement for one CDK2 observation does not establish model generalisation or independence of this observation from training.

## Procurement status

No exact-compound supplier stock has been verified. CAS and full molecular identity should be used for any procurement inquiry. Custom sourcing is not evidence of existing stock.

## Decision

Retain this compound as a candidate for the broader CDK discovery project, not as a natural-product hit. Prioritise natural products for final MSc candidate selection within the approved screening scope (FDA-approved drugs and named natural-product libraries). Apply the prespecified potency, selectivity, applicability-domain and uncertainty criteria, together with practical commercial availability, without retroactively changing model thresholds. This prioritisation does not modify existing models, screening results, locked datasets or holdouts, nor does it establish a formal amendment to the proposal.

## Provenance

- [Existing screening predictions](tenfold_candidates.csv)
- [Experimental activity records](../msc_candidate_metadata/CDK_experimental_activities.csv)
- [PubChem identity](https://pubchem.ncbi.nlm.nih.gov/compound/6539370)
- Original GSK-3 medicinal chemistry publication: [doi:10.1021/jm040063i](https://doi.org/10.1021/jm040063i)
- CDK2 experimental IC50 source: [doi:10.1021/acs.jmedchem.9b01741](https://doi.org/10.1021/acs.jmedchem.9b01741)
