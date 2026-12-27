# Table 3. In-Fold Probability Calibration and Selective Prediction (AURC) Across Key OOD & Temporal Protocols (n = 22 Models, v1.1)

_Computed directly from results/ablation/{calibration_results,abstention_risk_coverage,ablation_statistical_tests}_v1.1.csv._

| Target | Protocol_Variant | Uncal_ECE_Brier_NLL | Platt_ECE_Brier_NLL | Platt_Brier_BH_FDR | Isotonic_NLL | Uncal_to_Platt_MCC | Uncal_Ent_AURC | Comb_Platt_Hom_AURC | Comb_AURC_BH_FDR |
| --- | --- | --- | --- | --- | --- | --- | --- | --- | --- |
| hACE2 | sim_80 | 0.192 / 0.205 / 0.777 | 0.177 / 0.187 / 0.564 | 0.00995 | 0.913 | 0.310 → 0.316 | 0.205 | 0.183 | 0.00511 |
| hACE2 | clade_anchor_loco | 0.248 / 0.249 / 0.963 | 0.181 / 0.209 / 0.627 | 0.00318 | 1.034 | 0.308 → 0.399 | 0.302 | 0.262 | 0.33435 |
| hACE2 | temporal_cutoff_2020 | 0.181 / 0.158 / 0.555 | 0.128 / 0.124 / 0.397 | 0.00034 | 0.954 | 0.537 → 0.582 | 0.082 | 0.058 | 0.00256 |
| hDPP4 | sim_80 | 0.105 / 0.072 / 0.268 | 0.073 / 0.061 / 0.232 | 0.03775 | 0.433 | 0.666 → 0.685 | 0.026 | 0.021 | 0.27646 |
| hDPP4 | temporal_cutoff_2020 | 0.303 / 0.187 / 0.586 | 0.232 / 0.120 / 0.377 | 0.00034 | 0.509 | 0.507 → 0.657 | 0.134 | 0.081 | 0.00443 |
| hDPP4 | hdpp4_merbeco_subclade | 0.340 / 0.323 / 1.712 | 0.349 / 0.332 / 1.565 | 0.98968 | 2.786 | -0.215 → -0.208 | 0.354 | 0.426 | 0.00058 |
| hDPP4 | hdpp4_non_merbeco_specificity | 0.219 / 0.105 / 0.383 | 0.183 / 0.076 / 0.298 | 0.22323 | 0.402 | N/A (neg-only) | 0.123 | 0.090 | 0.12616 |
