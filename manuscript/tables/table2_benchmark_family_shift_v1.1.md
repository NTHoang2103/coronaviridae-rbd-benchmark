# Table 2. Pooled Out-of-Fold Benchmark Performance (PR-AUC and Non-Merbecovirus Specificity) by Model Family (v1.1)

_Computed directly from results/benchmark_oof_summary_v1.1.csv across all 22 models and 79 locked folds._

| Model_Family | hACE2_Random | hACE2_Temp2020 | hACE2_Sim80 | hACE2_Sim70 | hACE2_Sim50 | hACE2_LOCO | hDPP4_Random | hDPP4_Temp2020 | hDPP4_Sim80 | hDPP4_Sim70 | hDPP4_Subclade | hDPP4_NonMerbeco_Spec |
| --- | --- | --- | --- | --- | --- | --- | --- | --- | --- | --- | --- | --- |
| Alignment Homology (2) | 0.8549 | 0.7741 | 0.4319 | 0.2694 | 0.3112 | 0.5394 | 1.0000 | 1.0000 | 1.0000 | 0.7153 | 0.2285 | 0.9394 |
| Classical Tabular PhysChem (4) | 0.8942 | 0.7920 | 0.2775 | 0.2347 | 0.3319 | 0.3338 | 0.9931 | 0.9940 | 0.9113 | 0.3830 | 0.3710 | 0.7652 |
| 3-mer TF-IDF LogReg (1) | 0.8966 | 0.7922 | 0.2914 | 0.2086 | 0.7190 | 0.6272 | 1.0000 | 1.0000 | 0.9889 | 0.5766 | 0.1872 | 1.0000 |
| ESM-1b 650M Probes (3; 2018-03) | 0.9414 | 0.8733 | 0.7808 | 0.2706 | 0.3422 | 0.6523 | 0.8692 | 0.9276 | 0.8051 | 0.0978 | 0.2247 | 0.9899 |
| ProtT5-XL-U50 Probes (3; 2019-07) | 0.8206 | 0.7655 | 0.4231 | 0.2436 | 0.3679 | 0.4278 | 0.9040 | 0.8961 | 0.7891 | 0.1517 | 0.1586 | 0.9798 |
| ESM-2 8M/150M/650M Probes (9; 2021-04) | 0.9373 | 0.8660 | 0.8908 | 0.3349 | 0.4818 | 0.7822 | 0.9100 | 0.7705 | 0.7267 | 0.0991 | 0.2363 | 0.8451 |
| All 22 Models (Mean) | 0.9048 | 0.8281 | 0.6315 | 0.2838 | 0.4152 | 0.6055 | 0.9310 | 0.8810 | 0.8162 | 0.2354 | 0.2456 | 0.8843 |
