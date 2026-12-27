# Table 1. Summary of Locked Retrospective Split Protocols and Train–Test Homology Audit (v1.1)

_Computed directly from data/splits/split_leakage_audit_v1.1.json across 79 locked folds (hACE2 n=47 [15 pos/32 neg]; hDPP4 n=76 [9 pos/67 neg])._

| Protocol | Variant | Target | Folds | Exact_Dup_Leaks | Max_Train_Test_ID | Mean_Test_NN_ID | Pct_Test_NN_ge80 | Pct_Test_NN_ge90 |
| --- | --- | --- | --- | --- | --- | --- | --- | --- |
| random_stratified | random_5fold | hACE2 | 25 | 0 | 0.9955 | 0.8607 | 68.7% | 60.3% |
| random_stratified | random_5fold | hDPP4 | 25 | 0 | 0.9958 | 0.9142 | 85.7% | 76.8% |
| temporal | temporal_cutoff_2020 | hACE2 | 1 | 0 | 0.9913 | 0.7252 | 41.7% | 25.0% |
| temporal | temporal_cutoff_2020 | hDPP4 | 1 | 0 | 0.9913 | 0.7095 | 40.9% | 22.7% |
| temporal | temporal_cutoff_2022 | hACE2 | 1 | 0 | 0.9913 | 0.6650 | 16.7% | 16.7% |
| temporal | temporal_cutoff_2022 | hDPP4 | 1 | 0 | 0.9913 | 0.8057 | 52.8% | 30.6% |
| sequence_similarity | sim_80 | hACE2 | 5 | 0 | 0.7848 | 0.6895 | 0.0% | 0.0% |
| sequence_similarity | sim_80 | hDPP4 | 4 | 0 | 0.7917 | 0.6744 | 0.0% | 0.0% |
| sequence_similarity | sim_70 | hACE2 | 4 | 0 | 0.6833 | 0.5787 | 0.0% | 0.0% |
| sequence_similarity | sim_70 | hDPP4 | 2 | 0 | 0.6333 | 0.4051 | 0.0% | 0.0% |
| sequence_similarity | sim_50 | hACE2 | 3 | 0 | 0.4310 | 0.3414 | 0.0% | 0.0% |
| clade_held_out | clade_anchor_loco | hACE2 | 4 | 0 | 0.7848 | 0.4823 | 0.0% | 0.0% |
| clade_held_out | hdpp4_merbeco_subclade | hDPP4 | 2 | 0 | 0.6333 | 0.5493 | 0.0% | 0.0% |
| clade_held_out | hdpp4_non_merbeco_specificity | hDPP4 | 1 | 0 | 0.3087 | 0.2709 | 0.0% | 0.0% |
