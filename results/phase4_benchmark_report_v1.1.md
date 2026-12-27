# Báo cáo Đánh giá & Kiểm toán Benchmark Mô hình — Giai đoạn 4 (Gate GĐ 4)

- **Phiên bản bộ dữ liệu & split khóa cứng:** `v1.1` (Gate 2 & Gate 3 Approved ngày `2026-12-26`)
- **Phiên bản cấu hình benchmark:** `v1.1` ([config_v1.1.yaml](../src/benchmark/config_v1.1.yaml))
- **Ngày hoàn thiện:** `2026-12-26`
- **Trạng thái Gate GĐ 4:** `ĐÃ PHÊ DUYỆT GATE GĐ 4 (2026-12-26)` — Khóa chính thức kết quả benchmark Giai đoạn 4 (`v1.1`), sẵn sàng chuyển sang Giai đoạn 5 (Phân tích lỗi & độ tin cậy).
- **Quyết định chi phối:** `DEC-02` (hồi cứu trên nhãn thực nghiệm đã công bố, không sàng lọc/xếp hạng chuỗi chưa biết, không thiết kế đột biến), `DEC-07` (`consensus_strict` + phân tầng phụ `biochemical_supported` vs `functional_entry_supported`), `DEC-09`, `DEC-11`, `DEC-12` (thuật ngữ trung tính `reference-database similarity` / `potential exposure proxy`).

---

## 1. Bảng đối chiếu tiêu chí nghiệm thu Gate Giai đoạn 4

| STT | Tiêu chí Gate GĐ 4 (`research_timeline_revised.md` Mục 4 — GĐ 4) | Bằng chứng định lượng kiểm chứng | Trạng thái |
|---:|---|---|---|
| 1 | Dùng cùng định nghĩa nhãn (`DEC-07`) và cùng `79` fold test khóa cứng cho mọi mô hình | Bộ đánh giá thống nhất [evaluator.py](../src/benchmark/evaluator.py) xác minh SHA-256 của `coronaviridae_rbd_benchmark_v1.1.csv` và cả 4 tệp `splits_*_v1.1.csv` trước khi chạy; toàn bộ `22/22` mô hình dùng chung `79` fold (`2.844` lượt fold, `41.292` dự đoán). | **PASS** |
| 2 | Không có rò rỉ từ tiền xử lý (preprocessing fit thuần trên `train_fold`) | Mọi `StandardScaler`, `TfidfVectorizer` (3-mer), `scale_pos_weight` và `SafeRBFSVMClassifier` đều khởi tạo mới và fit thuần trên `train_fold`. Được chứng minh bằng kiểm thử nhiễu hóa tập test (`+1e6`) bất biến tuyệt đối trong [test_evaluator_leakage.py](../tests/benchmark/test_evaluator_leakage.py). | **PASS** |
| 3 | Không che giấu lần chạy thất bại hoặc chọn seed có lợi | Toàn bộ `22/22` mô hình tiền đăng ký trong `config_v1.1.yaml` đều chạy đủ toàn bộ seed cố định (`[42]` cho mô hình xác định; `[42, 43, 44]` cho mô hình ngẫu nhiên `RF`, `XGB`, `MLP`); `failed_or_omitted_runs_count = 0`, báo cáo cả điểm tốt lẫn điểm thất bại (`MCC < 0`, `Specificity = 0,061`, `0,273`). | **PASS** |
| 4 | Báo cáo đầy đủ chỉ số, xử lý rõ nhãn thiếu / lớp đơn lẻ và khoảng tin cậy | Báo cáo đủ `PR-AUC`, `ROC-AUC`, `MCC`, `Macro-F1`, `Balanced Accuracy`, `Brier`, `Specificity/FPR` kèm **Stratified Bootstrap 95% CI (`n=2.000`)** và `mean ± SD` theo fold; giữ trống `PR-AUC`/`ROC-AUC` trên fold đơn lớp `negative_only_specificity` (`n=33` âm tính). | **PASS** |
| 5 | Ghi đầy đủ phiên bản model, HF revision/commit, tokenizer, dtype, seed, gói và log | Khóa đầy đủ trong [embeddings_manifest_v1.1.json](../data/embeddings/embeddings_manifest_v1.1.json) (100% `safetensors`, ghi từng `hf_commit_hash`), [baselines_run_manifest_v1.1.json](baselines_run_manifest_v1.1.json), [plms_run_manifest_v1.1.json](plms_run_manifest_v1.1.json), [benchmark_run_manifest_v1.1.json](benchmark_run_manifest_v1.1.json) và 4 tệp log `logs/checkpoint4_*.log`. | **PASS** |
| 6 | Kết quả tái lập hoàn toàn & tuân thủ phân tầng phụ `DEC-07` + bất biến `data/raw/` | Chạy lại độc lập `homology_blosum62_simkernel` và `plm_esm2_8m_logreg` khớp từng dòng 100%; có bảng phân tầng phụ `682` dòng ([benchmark_assay_stratified_v1.1.csv](benchmark_assay_stratified_v1.1.csv)); `data/raw/` bất biến `284/284` tệp. | **PASS** |

---

## 2. Tổng quan ma trận mô hình & độ nhạy theo họ mô hình (`22` mô hình)

Toàn bộ `22` mô hình gồm **7 baseline không tải trọng số** (Checkpoint 4.2: `2` `alignment_homology`, `4` `classical_tabular` trên 430 đặc trưng lý-hóa, `1` `sequence_ngram` 3-mer TF-IDF) và **15 mô hình pLM đóng băng** (Checkpoint 4.3: `5` backbone × `3` probe [`LogReg`, `SafeRBFSVM`, `MLP`]).

### 2.1. Độ sụt giảm hiệu năng trung bình theo họ mô hình (Pooled OOF `PR-AUC` & `Specificity`)

*(Trích trực tiếp từ `highlights.family_shift_summary` trong [benchmark_run_manifest_v1.1.json](benchmark_run_manifest_v1.1.json))*

| Họ mô hình (số mô hình) | `hACE2` Random | `hACE2` Sim-80 (`Δ vs Random`) | `hACE2` Sim-50 | `hACE2` Clade LOCO | `hDPP4` Random | `hDPP4` Sim-80 | `hDPP4` Sim-70 | `hDPP4` Subclade | `hDPP4` Non-Merbeco Spec. |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| `alignment_homology` (`2`) | 0,8549 | 0,4319 (`-0,4230`) | 0,3112 | 0,5394 | **1,0000** | **1,0000** | **0,7153** | 0,2285 | 0,9394 |
| `classical_tabular` (`4`) | 0,8942 | 0,2775 (`-0,6167`) | 0,3319 | 0,3338 | 0,9931 | 0,9113 | 0,3830 | **0,3710** | 0,7652 |
| `sequence_ngram` (`1`) | 0,8966 | 0,2914 (`-0,6052`) | **0,7190** | 0,6272 | **1,0000** | 0,9889 | 0,5766 | 0,1872 | **1,0000** |
| `plm_esm1b` (`3`, cutoff `2018-03`) | **0,9414** | 0,7808 (`-0,1606`) | 0,3422 | 0,6523 | 0,8692 | 0,8051 | 0,0978 | 0,2247 | 0,9899 |
| `plm_prott5` (`3`, cutoff `2019-07`) | 0,8206 | 0,4231 (`-0,3976`) | 0,3679 | 0,4278 | 0,9040 | 0,7891 | 0,1517 | 0,1586 | 0,9798 |
| `plm_esm2` (`9`, cutoff `2021-04`) | 0,9373 | **0,8908 (`-0,0465`)** | 0,4818 | **0,7822** | 0,9100 | 0,7267 | 0,0991 | 0,2363 | 0,8451 |

### 2.2. Mô hình tốt nhất / yếu nhất và trung vị trên cả 14 kịch bản đánh giá

*(Trích trực tiếp từ `highlights.best_by_protocol` trong [benchmark_run_manifest_v1.1.json](benchmark_run_manifest_v1.1.json))*

| Kịch bản (`variant / target`) | Chỉ số chính | Mô hình tốt nhất (Giá trị; ROC-AUC; MCC) | Mô hình yếu nhất (Giá trị) | Trung vị 22 mô hình |
|---|---|---|---|---:|
| `random_5fold / hACE2` | `PR-AUC` | `plm_esm2_650m_mlp` (`0,9692`; ROC `0,9812`; MCC `0,8042`) | `plm_prott5_xl_u50_logreg` (`0,7399`) | `0,9161` |
| `temporal_cutoff_2020 / hACE2` | `PR-AUC` | `plm_esm2_150m_logreg` (`0,8929`; ROC `0,9328`; MCC `0,5966`) | `homology_blosum62_knn3` (`0,6893`) | `0,8417` |
| `temporal_cutoff_2022 / hACE2` *(1 pos)* | `PR-AUC` | `plm_esm2_650m_mlp` (`1,0000`; ROC `1,0000`; MCC `0,0000`) | `homology_blosum62_knn3` (`0,0833`) | `0,2917` |
| `sim_80 / hACE2` | `PR-AUC` | `plm_esm2_150m_logreg` (`0,9255`; ROC `0,9313`; MCC `0,8042`) | `seq_physchem_xgb` (`0,2291`) | `0,7497` |
| `sim_70 / hACE2` | `PR-AUC` | `plm_esm2_650m_logreg` (`0,4594`; ROC `0,7271`; MCC `-0,0300`) | `seq_kmer3_tfidf_logreg` (`0,2086`) | `0,2560` |
| `sim_50 / hACE2` | `PR-AUC` | `plm_esm2_650m_mlp` (`0,7480`; ROC `0,8729`; MCC `0,5873`) | `plm_esm2_150m_rbfsvm` (`0,2461`) | `0,3258` |
| `clade_anchor_loco / hACE2` | `PR-AUC` | `plm_esm2_150m_logreg` (`0,9571`; ROC `0,9750`; MCC `0,7032`) | `seq_physchem_xgb` (`0,2595`) | `0,6153` |
| `random_5fold / hDPP4` | `PR-AUC` | `homology_blosum62_simkernel` (`1,0000`; ROC `1,0000`; MCC `1,0000`) | `plm_esm1b_650m_rbfsvm` (`0,8487`) | `0,9159` |
| `temporal_cutoff_2020 / hDPP4` | `PR-AUC` | `seq_physchem_rbfsvm` (`1,0000`; ROC `1,0000`; MCC `1,0000`) | `plm_esm2_650m_logreg` (`0,4228`) | `0,9673` |
| `temporal_cutoff_2022 / hDPP4` | `PR-AUC` | `seq_physchem_logreg` (`1,0000`; ROC `1,0000`; MCC `1,0000`) | `plm_esm2_650m_mlp` (`0,7167`) | `0,9389` |
| `sim_80 / hDPP4` | `PR-AUC` | `homology_blosum62_simkernel` (`1,0000`; ROC `1,0000`; MCC `1,0000`) | `plm_esm2_650m_logreg` (`0,5103`) | `0,8123` |
| `sim_70 / hDPP4` | `PR-AUC` | `homology_blosum62_simkernel` (`0,9283`; ROC `0,9917`; MCC `0,5598`) | `plm_esm2_150m_logreg` (`0,0702`) | `0,1321` |
| `hdpp4_merbeco_subclade / hDPP4` | `PR-AUC` | `seq_physchem_rbfsvm` (`0,9343`; ROC `0,9575`; MCC `0,0000`) | `plm_esm2_8m_logreg` (`0,1286`) | `0,1756` |
| `hdpp4_non_merbeco_specificity / hDPP4` | `Specificity` | `14/22` mô hình đạt `1,0000` (FPR `0,0000`) | `seq_physchem_xgb` (`0,0606`, FPR `0,9394`) | — |

---

## 3. Kiểm tra độ vững theo phân tầng loại Assay (`DEC-07`)

*(Trích từ [benchmark_assay_stratified_v1.1.csv](benchmark_assay_stratified_v1.1.csv) — `682` dòng trên các phân tầng có đủ cả hai lớp)*

| Mô hình đại diện | `hACE2 Sim-80`: Toàn bộ (`47`) / Bio (`33`) / Func (`43`) / Dual (`29`) | `hACE2 Clade LOCO`: Toàn bộ (`47`) / Bio (`33`) / Func (`43`) / Dual (`29`) | `hDPP4 Sim-80`: Toàn bộ (`76`) / Bio (`12`) / Func (`72`) / Dual (`8`) |
|---|---|---|---|
| `homology_blosum62_simkernel` | `0,342` / `0,346` / `0,315` / `0,306` | `0,660` / `0,686` / `0,701` / `0,728` | **`1,000` / `1,000` / `1,000` / `1,000`** |
| `seq_physchem_logreg` | `0,270` / `0,302` / `0,263` / `0,296` | `0,406` / `0,489` / `0,496` / `0,625` | **`1,000` / `1,000` / `1,000` / `1,000`** |
| `plm_esm1b_650m_mlp` | `0,843` / `0,894` / `0,809` / `0,871` | `0,645` / `0,686` / `0,748` / `0,807` | `0,802` / `0,792` / `0,803` / `0,810` |
| `plm_prott5_xl_u50_mlp` | `0,418` / `0,580` / `0,417` / `0,632` | `0,413` / `0,612` / `0,398` / `0,615` | `0,806` / `0,792` / `0,807` / `0,833` |
| `plm_esm2_150m_logreg` | **`0,926` / `0,965` / `0,910` / `0,957`** | **`0,957` / `0,970` / `0,965` / `0,972`** | `0,891` / `0,758` / `0,892` / `0,810` |
| `plm_esm2_650m_logreg` | `0,905` / `0,940` / `0,885` / `0,923` | `0,853` / `0,864` / `0,809` / `0,812` | `0,510` / `0,917` / `0,510` / `0,917` |

- **Kết luận phân tầng assay:** Thứ hạng giữa các họ mô hình được **bảo toàn nhất quán** trên cả ba phân tầng `biochemical_supported`, `functional_entry_supported` và `dual_evidenced`. Trên `hACE2`, phân tầng `biochemical_supported` và `dual_evidenced` thường cho `PR-AUC` cao hơn `0,02–0,16` so với `functional_entry_supported` (phản ánh yếu tố ngữ cảnh tế bào/protease ngoài ái lực gắn trực tiếp RBD–thụ thể; sẽ phân tích thống kê sâu hơn ở GĐ 5).

---

## 4. Tóm tắt các chế độ thất bại, giới hạn & phạm vi tuân thủ (`DEC-02`, `DEC-12`)

1. **Bất đối xứng giữa hai thụ thể (`hACE2` vs `hDPP4`):** Trên `hACE2` (tồn tại gắn hội tụ xuyên phân chi *Sarbecovirus*, *Merbecovirus*, *Alphacoronavirus*), `ESM-2 150M/650M` vượt xa baseline cổ điển dưới `Sim-80`, `Sim-50` và `Clade LOCO`. Ngược lại, trên `hDPP4` (chỉ có `9` mẫu dương tính tập trung trong *Merbecovirus*), biểu diễn `1280-D` của `ESM-2 650M` bị quá khớp nghiêm trọng ở đầu tuyến tính/MLP (`Sim-80 PR-AUC = 0,510`, `Non-Merbeco Specificity = 0,273–0,364`), trong khi `BLOSUM62-SimKernel` và `RBF-SVM` ổn định hơn nhiều.
2. **Đứt gãy xếp hạng vs ngưỡng quyết định (`t=0,5`):** Trên nhiều kịch bản OOD (`hdpp4_merbeco_subclade`, `temporal_cutoff_2022 / hACE2`, `temporal_cutoff_2020 / hDPP4`), các mô hình đạt `PR-AUC` cao (`0,93–1,00`) nhưng `MCC = 0,00–0,44` do xác suất chưa được hiệu chỉnh — cơ sở định lượng trực tiếp cho hướng hiệu chỉnh xác suất và abstention ở **Giai đoạn 6**.
3. **Liên hệ `DEC-12` (quan sát, chưa quy kết nhân quả):** Sự chênh lệch hiệu năng giữa `ESM-2 650M` (`2021-04`, `72/87` RBD công khai trước mốc cutoff) và `ESM-1b 650M` (`2018-03`, `55/87` công khai trước mốc cutoff) trên `hACE2 Sim-50` và `Clade LOCO` phản ánh đồng thời khác biệt kiến trúc/quy mô tiền huấn luyện lẫn mức `reference-database similarity / potential exposure proxy`; sẽ kiểm định tương quan có kiểm soát ở **Giai đoạn 5** mà không khẳng định `confirmed pretraining leakage`.
4. **Ranh giới an toàn sinh học (`DEC-02`):** Mọi dự đoán trong [benchmark_predictions_v1.1.csv](benchmark_predictions_v1.1.csv) chỉ phục vụ đánh giá hồi cứu trên `87` bản ghi có nhãn wet-lab đã công bố; không mở rộng sang sàng lọc chuỗi chưa biết hay đề xuất đột biến.

---

## 5. Danh mục sản phẩm Giai đoạn 4, SHA-256 & Lệnh tái tạo

| Tệp sản phẩm chính thức (`results/`) | Vai trò | SHA-256 |
|---|---|---|
| [benchmark_raw_metrics.csv](benchmark_raw_metrics.csv) | **Sản phẩm chính GĐ 4** (`2.844` dòng, đủ 22 mô hình × mọi seed × 79 fold) | `ba6de755d80c5ebff6886f63bec231f278f87d98d64ce919cc0ab671a81e2f2b` |
| [benchmark_predictions_v1.1.csv](benchmark_predictions_v1.1.csv) | Dự đoán từng mẫu test (`41.292` dòng, đầu vào GĐ 5–6) | `5494dc3f6dfe855e65db20238286a51cfa571c79d90da48bfc7558a0b06f6886` |
| [benchmark_oof_summary_v1.1.csv](benchmark_oof_summary_v1.1.csv) | Bảng tổng hợp Pooled OOF + 95% CI (`308` dòng) | `27a21007812363ebaa2cde0a80231304e8abe57bb8b872b58aceb11654d1c4c4` |
| [benchmark_assay_stratified_v1.1.csv](benchmark_assay_stratified_v1.1.csv) | Phân tầng phụ theo loại assay `DEC-07` (`682` dòng) | `85ef796d0962261351ffb011256b17ffb89bfaccae8362cb78b79028e4f35d9d` |
| [benchmark_run_manifest_v1.1.json](benchmark_run_manifest_v1.1.json) | Master manifest SHA-256, môi trường & highlights | Khóa toàn bộ thành phần GĐ 4 |
| [embeddings_manifest_v1.1.json](../data/embeddings/embeddings_manifest_v1.1.json) | Manifest 5 backbone `safetensors` (`hf_commit_hash` + SHA-256) | `78fef0670eac327b7d597c6090f269211502d435d3a320f9424ca44272a77929` |

### Lệnh tái tạo toàn bộ Giai đoạn 4 (Windows PowerShell)

```powershell
$env:HF_HUB_DISABLE_PROGRESS_BARS="1"; $env:PYTHONIOENCODING="utf-8"
python -m src.benchmark.run_baselines --allow-overwrite
python -m src.benchmark.extract_plm_embeddings --skip-existing
python -m src.benchmark.run_plm_benchmark --allow-overwrite
python -m src.benchmark.consolidate_results --allow-overwrite
python -m unittest discover -s tests -v
```
