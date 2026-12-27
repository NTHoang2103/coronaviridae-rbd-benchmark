# Table 4. Summary of Benchmark Design Sensitivity and Methodological Ablations A1–A4 (v1.1)

_Computed directly from results/ablation/ablation_statistical_tests_v1.1.csv (two-sided paired Wilcoxon signed-rank with family-wise BH-FDR)._

| Ablation_Block | Target | Metric | Comparison_Summary | Mean_Ref | Mean_Cand | Delta | Improved_Ratio | BH_FDR_Family | Sig_005 |
| --- | --- | --- | --- | --- | --- | --- | --- | --- | --- |
| A1: Identity/Linkage | hACE2 | pr_auc | Single-Linkage 80% → 70% (clade reversal) | 0.5895 | 0.2870 | -0.3024 | 1/10 | 0.03348 | TRUE |
| A1: Identity/Linkage | hACE2 | pr_auc | Single-Linkage 70% vs Complete-Linkage 70% (55.3% test ≥70% ID) | 0.2870 | 0.3541 | +0.0671 | 8/10 | 0.21484 | FALSE |
| A1: Identity/Linkage | hDPP4 | pr_auc | Single-Linkage 80% → 70% (HKU4 vs MERS) | 0.8130 | 0.2712 | -0.5418 | 0/10 | 0.01953 | TRUE |
| A2: DEC-07 QC/Labels | hACE2 | pr_auc | Strict (n=47) vs Multi-Measurement n≥2 (n=38) | 0.5895 | 0.5679 | -0.0216 | 4/10 | 0.66797 | FALSE |
| A2: DEC-07 QC/Labels | hACE2 | pr_auc | Strict (n=47) vs Trypsin-Resolved Diagnostic (n=83) | 0.5895 | 0.4866 | -0.1028 | 0/10 | 0.01172 | TRUE |
| A2: DEC-07 QC/Labels | hDPP4 | brier_score | Strict (n=76) vs Train-Only NA→0 Violation Audit (eval on verified 76) | 0.0648 | 0.0541 | -0.0108 | 10/10 | 0.01172 | TRUE |
| A3: DEC-09 Duplicates | hACE2 | pr_auc | Deduplicated (n=47, 0% leak) vs Naive Raw (n=100, 72.2% exact leak) | 0.9155 | 0.9929 | +0.0774 | 10/10 | 0.00313 | TRUE |
| A3: DEC-09 Duplicates | hACE2 | mcc | Deduplicated vs Naive Raw MCC inflation | 0.7762 | 0.9507 | +0.1745 | 10/10 | 0.00313 | TRUE |
| A3: DEC-09 Duplicates | hDPP4 | pr_auc | Deduplicated (n=76, 0% leak) vs Naive Raw (n=140, 63.6% exact leak) | 0.9326 | 0.9955 | +0.0629 | 7/10 | 0.01562 | TRUE |
| A3: DEC-09 Duplicates | hDPP4 | mcc | Deduplicated vs Naive Raw MCC inflation | 0.8359 | 0.9684 | +0.1325 | 9/10 | 0.00446 | TRUE |
| A4a: Class Imbalance | hDPP4 | brier_score | Balanced vs Unweighted (hDPP4 Temp ≤2020, 7 models) | 0.2243 | 0.1104 | -0.1139 | 6/7 | 0.21094 | FALSE |
| A4a: Class Imbalance | hDPP4 | ece | Balanced vs Unweighted (hDPP4 Non-Merbeco ECE, 7 models) | 0.3320 | 0.2460 | -0.0860 | 7/7 | 0.14062 | FALSE |
