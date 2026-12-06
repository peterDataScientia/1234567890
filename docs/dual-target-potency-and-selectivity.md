# Derivation of Dual-Target Potency and Selectivity

## 1. Dual-target potency

The IC₅₀ is the concentration of an inhibitor required to reduce enzyme activity by 50% under defined assay conditions.

Suppose a compound has IC₅₀ values of 20 nM against CDK2 and 80 nM against CDK4.

![Illustrative concentration–response curves](dual-target-response.svg)

At 20 nM, the compound achieves 50% inhibition of CDK2, but CDK4 inhibition remains below 50%. At 80 nM, both CDK2 and CDK4 achieve at least 50% inhibition, assuming monotonic concentration–response curves and IC₅₀ defined relative to uninhibited activity.

Therefore, the minimum concentration required to achieve at least 50% inhibition of both kinases is 80 nM. Mathematically, this is the larger of the two IC₅₀ values:

$$P_{\mathrm{dual}}=\max(IC_{50}^{\mathrm{CDK2}},IC_{50}^{\mathrm{CDK4}})$$

The word *max* simply means selecting the larger value.

## 2. Dual-target selectivity

The selectivity index is expressed as the ratio of the IC₅₀ against an undesired target to that against a desired target.

$$SI=\frac{IC_{50}^{\mathrm{undesired}}}{IC_{50}^{\mathrm{desired}}}$$

CDK6 is the undesired target, whereas CDK2 and CDK4 are the desired targets. Their individual selectivity ratios are:

$$S_2=\frac{IC_{50}^{\mathrm{CDK6}}}{IC_{50}^{\mathrm{CDK2}}},\qquad S_4=\frac{IC_{50}^{\mathrm{CDK6}}}{IC_{50}^{\mathrm{CDK4}}}$$

Both targets must meet the selectivity requirement. Consequently, the smaller ratio determines the limiting selectivity. Because the numerator is identical and positive, the larger denominator produces the smaller ratio.

$$S_{\mathrm{dual}}=\min(S_2,S_4)=\frac{IC_{50}^{\mathrm{CDK6}}}{\max(IC_{50}^{\mathrm{CDK2}},IC_{50}^{\mathrm{CDK4}})}$$

Substituting the dual-target potency expression:

$$S_{\mathrm{dual}}=\frac{IC_{50}^{\mathrm{CDK6}}}{P_{\mathrm{dual}}}$$

## 3. Physical interpretation

| Target | Hypothetical IC₅₀ (nM) |
|---|---:|
| CDK2 | 20 |
| CDK4 | 80 |
| CDK6 | 4,000 |

$$P_{\mathrm{dual}}=\max(20,80)=80\;\mathrm{nM}$$

$$S_{\mathrm{dual}}=\frac{4000}{80}=50$$

The CDK6 IC₅₀ is 50 times higher than the concentration required to achieve at least 50% inhibition of both CDK2 and CDK4 in the assumed concentration–response model.

These are proposed operational IC₅₀-based metrics, not universal pharmacological standards. IC₅₀ values must be obtained under appropriately comparable assay conditions. A 50-fold ratio does not establish complete CDK6 sparing or clinical safety.
