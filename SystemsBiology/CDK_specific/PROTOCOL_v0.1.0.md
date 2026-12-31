# CDK-specific mechanistic model v0.1.0
Status: design protocol, not calibrated or validated.
Frozen reference: He2020 portable v0.1.0, ZIP blob 7a41684c3de9141faeeb5420b2c0793f80d328f2. Do not modify original model.
## Stage 1
Inspect deposited RHS and map Cyclin D and Cyclin E mediated RB phosphorylation fluxes. Partition Cyclin D flux into CDK4 and CDK6 using an explicit unknown fraction w in [0,1]. Preserve original total flux at zero inhibition. Apply independent residual activity factors 1-I2, 1-I4, 1-I6 to corresponding kinase-dependent fluxes. Preserve RB mass balance and avoid double-counting original palbociclib binding. Treat direct activity inhibition and native binding as separate modes.
## Stage 2
Use dimensionless inhibition fractions initially. Optional biochemical IC50 mapping I=C/(IC50+C) is a scenario assumption, not cellular target engagement. Explore w sensitivity and identifiability; do not assign unique CDK4/CDK6 weights without independent evidence.
## Stage 3
Compare untreated, CDK4/6, CDK2/4/6 and CDK2/4 scenarios with matched inhibition strengths. Test zero-inhibition equivalence, conservation, finite trajectories, and solver convergence. No toxicity prediction or clinical superiority claim. CDK6 sparing is a biochemical selectivity objective only.
## Deliverables
Python importable package, parameter JSON, MATLAB implementation and SBML after independent numerical parity checks. Preserve original datasets and locked QSAR holdouts. Use bounded public GitHub Actions CPU runs.
