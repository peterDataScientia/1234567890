# C10 — ANPDB chemical-space audit

Original MSc commit: `a11a8b842f813eff9989c5a009e25bb6f810ee42`.
ANPDB valid unique isomeric molecules: 11,444 from 11,444 SDF records; nonempty Murcko scaffolds: 3,740.

Reference | Unique molecules | Exact shared | Shared scaffolds | Median maximum Tanimoto | N ≥ 0.5
---|---:|---:|---:|---:|---:
CDK2 | 2101 | 6 | 9 | 0.1915 | 252
CDK4 | 1325 | 1 | 4 | 0.1707 | 17
CDK6 | 818 | 5 | 2 | 0.1571 | 240
CDK_union | 3166 | 9 | 11 | 0.1923 | 338

Dataset SHA-256 checks and locked holdout membership and label checks passed. Historical holdout hash discrepancies are recorded in locked_input_integrity.csv. No model training or data changes.

Overlap measures chemical coverage of the pinned datasets, not geographic sampling bias, kinase inhibition or clinical efficacy. Full-set comparisons are descriptive; training-only comparisons are provided separately.

ANPDB source: University of Freiburg, CC BY-NC 4.0. Betow et al. (2026), doi:10.1093/nar/gkaf1186. Derived data: canonicalization, scaffold extraction and similarity calculations; raw SDF not redistributed.
