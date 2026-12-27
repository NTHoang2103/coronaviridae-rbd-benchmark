# Báo cáo Kiểm toán Thiết kế Split, Chống Rò rỉ & Exposure Proxy — Giai đoạn 3 (Gate 3)

- **Phiên bản bộ dữ liệu:** `v1.1` (khóa sau phê duyệt Gate 2 ngày `2026-12-26`)
- **Phiên bản cấu hình split:** `v1.1` ([split_config_v1.1.yaml](split_config_v1.1.yaml))
- **Ngày hoàn thiện kiểm toán:** `2026-12-26`
- **Trạng thái Gate 3:** `ĐÃ PHÊ DUYỆT GATE 3 (2026-12-26)` — Khóa chính thức bộ split Giai đoạn 3 (`v1.1`), sẵn sàng chuyển sang Giai đoạn 4 (Baselines & Benchmark mô hình).
- **Quyết định chi phối (Gate 1 & Gate 2):** `DEC-02` (hồi cứu trên nhãn wet-lab đã công bố), `DEC-07` (tách nhãn đồng thuận chặt `1`/`0`, không ép `NA`/`CONFLICT`), `DEC-08` (4 mốc cấu trúc theo nhánh), `DEC-09` (khử trùng lặp theo `unique_rbd_sequence_id`), `DEC-11` (phiên bản hóa bất biến), `DEC-12` (thuật ngữ trung tính `reference-database similarity` / `potential exposure proxy`).

---

## 1. Bảng đối chiếu tiêu chí nghiệm thu Gate 3

| STT | Tiêu chí Gate 3 (`research_timeline_revised.md` Mục 4 — GĐ 3) | Bằng chứng định lượng kiểm chứng | Trạng thái |
|---:|---|---|---|
| 1 | Không có cùng sequence hoặc nhóm `duplicate_mapping` bị chia giữa train và test trái giao thức | Kiểm toán độc lập toàn bộ `79/79` fold trong [split_leakage_audit_v1.1.json](split_leakage_audit_v1.1.json): `0` trùng lặp `unique_rbd_sequence_id`, `0` trùng `rbd_sequence` thô, `0` rò rỉ `record_id`/`sha256` từ `duplicate_mapping.csv`. | **PASS** |
| 2 | Mọi giao thức chống rò rỉ tuân thủ đúng ràng buộc cứng | `sequence_similarity` (`sim_80`, `sim_70`, `sim_50`): `0` vi phạm ngưỡng `max_train_test_id < T`; `temporal`: `0` rò rỉ năm xuất bản (`max(train_year) <= cutoff < min(test_year)`); `clade_held_out`: `0` trùng lặp `reference_anchor_id` / `subgenus_or_clade` / `cluster_80`. | **PASS** |
| 3 | Mọi split cố định và tái lập tuyệt đối 100% | `audit_splits.py` tái tạo độc lập trong bộ nhớ và đối khớp từng dòng với 4 tệp CSV trên đĩa: `reproducibility_verified = true`, toàn bộ SHA-256 khớp [split_index_manifest_v1.1.json](split_index_manifest_v1.1.json). | **PASS** |
| 4 | Công cụ, tham số tính tương đồng và phiên bản môi trường được ghim rõ | `Bio.Align.PairwiseAligner` (`Biopython 1.88`, `Python 3.11.4`, `scikit-learn 1.7.2`), căn chỉnh toàn cục `BLOSUM62` (`open=-10.0`, `extend=-0.5`), độ đồng nhất `exact_matches / max(len_a, len_b)`, gom cụm single-linkage connected components trên `3.741` cặp (`0` vi phạm trên cả 7 ngưỡng `30%–90%`). | **PASS** |
| 5 | Báo cáo đầy đủ số mẫu, phân bố lớp, trường hợp bất khả thi và hạn chế của từng split | Báo cáo chi tiết tại Mục 3 & Mục 4; ghi nhận minh bạch 2 cấu hình bất khả thi (`sim_50/hDPP4` và `clade_anchor_loco/hDPP4`) cùng gắn nhãn `evaluation_mode` (`high_variance_single_positive`, `high_variance_single_negative`, `negative_only_specificity`). | **PASS** |
| 6 | Kiểm tra cơ sở dữ liệu tham chiếu tuân thủ nghiêm thuật ngữ trung tính `DEC-12` | `87/87` (`100%`) chuỗi có ngày công bố công khai xác minh qua NCBI/UniProt/UniParc/UniRef/NGDC GWH ([exposure_proxy_v1.1.csv](exposure_proxy_v1.1.csv)); `confirmed_pretraining_leakage_claimed = false`, chỉ dùng `reference-database similarity` và `potential exposure proxy`. | **PASS** |
| 7 | Dữ liệu gốc `data/raw/` bất biến tuyệt đối | Kiểm toán manifest `284/284` tệp gốc khớp SHA-256 (`audit_against_manifest.is_clean = True`). | **PASS** |

---

## 2. Cấu trúc tương đồng nội tại của tập benchmark `v1.1` (Checkpoint 3.1)

Trên `87` chuỗi RBD tự nhiên `ACCEPTED` (`3.741` cặp duy nhất trong [pairwise_identity_v1.1.csv](pairwise_identity_v1.1.csv) và [similarity_clusters_v1.1.csv](similarity_clusters_v1.1.csv)):

- **Độ đồng nhất láng giềng gần nhất (nearest-neighbor global BLOSUM62 identity):**
  - `min = 46,38%` | **`median = 97,31%`** | `max = 99,58%`
  - **`68/87` (`78,2%`)** chuỗi có ít nhất một láng giềng đạt `≥90%` identity; **`75/87` (`86,2%`)** đạt `≥80%`; **`83/87` (`95,4%`)** đạt `≥70%`.
- **Hàm ý trực tiếp cho thiết kế benchmark:** Khử trùng lặp 100% trình tự (`unique_rbd_sequence_id`) là cần thiết nhưng **hoàn toàn chưa đủ** để chống rò rỉ tương đồng; chia ngẫu nhiên trên không gian có trung vị láng giềng `97,31%` sẽ tạo ước lượng hiệu năng lạc quan giả tạo.
- **Tính khả thi gom cụm single-linkage theo từng ngưỡng (`DEC-07` strict consensus: `hACE2` `n=47` [`15` pos / `32` neg]; `hDPP4` `n=76` [`9` pos / `67` neg]):**

| Ngưỡng cụm `T` | Max inter-cluster ID | Tổng số cụm (`n=87`) | `hACE2`: số cụm / cụm có dương tính | `hDPP4`: số cụm / cụm có dương tính | Quyết định sử dụng ở GĐ 3 |
|---:|---:|---:|---:|---:|---|
| `80%` (`cluster_80`) | `79,17%` | 26 | 20 / 6 | 20 / 4 | **Chính (Primary):** `hACE2` 5-fold, `hDPP4` 4-fold |
| `70%` (`cluster_70`) | `68,33%` | 12 | 11 / 4 | 10 / 2 | **Phụ chặt hơn:** `hACE2` 4-fold, `hDPP4` 2-fold |
| `50%` (`cluster_50`) | `46,38%` | 6 | 6 / 4 | 6 / **1** | **Phụ rất chặt:** `hACE2` 3-fold; **`hDPP4` bất khả thi** (cả 9 mẫu dương tính gộp thành 1 cụm ở `≤60%`) |

---

## 3. Tổng hợp 4 giao thức phân chia hồi cứu, cỡ mẫu & hạn chế (Checkpoint 3.2)

Tổng số fold đã khóa: **`79` fold** trên 4 tệp CSV chuẩn hóa 11 cột (`SPLIT_ASSIGNMENT_COLUMNS`), trong đó mọi nhãn `NA` và `CONFLICT` được loại nghiêm ngặt theo từng thụ thể mục tiêu (`DEC-07`).

### 3.1. Bảng so sánh mức phơi nhiễm tương đồng train–test giữa các giao thức

*(Trích trực tiếp từ [split_leakage_audit_v1.1.json](split_leakage_audit_v1.1.json) và [split_audit_summary_v1.1.json](split_audit_summary_v1.1.json))*

| Giao thức / Biến thể | Thụ thể | Số fold | Cỡ tập Test (pos / neg) | Max ID train–test | Mean NN ID | % Test có NN ≥80% | % Test có NN ≥90% |
|---|---|---:|---|---:|---:|---:|---:|
| `random_stratified / random_5fold` (5 seeds) | `hACE2` | 25 | 9–10 (`3` / `6–7`) | 0,9955 | 0,8607 | **68,7%** | **60,3%** |
| `random_stratified / random_5fold` (5 seeds) | `hDPP4` | 25 | 15–16 (`1–2` / `13–14`) | 0,9958 | 0,9142 | **85,7%** | **76,8%** |
| `sequence_similarity / sim_80` (Primary) | `hACE2` | 5 | 7–12 (`1–6` / `5–11`) | 0,7848 | 0,6895 | **0,0%** | **0,0%** |
| `sequence_similarity / sim_80` (Primary) | `hDPP4` | 4 | 17–21 (`1–5` / `16–19`) | 0,7917 | 0,6744 | **0,0%** | **0,0%** |
| `sequence_similarity / sim_70` | `hACE2` | 4 | 8–18 (`1–12` / `6–11`) | 0,6833 | 0,5787 | **0,0%** | **0,0%** |
| `sequence_similarity / sim_70` | `hDPP4` | 2 | 35–41 (`1` hoặc `8` / `33–34`) | 0,6333 | 0,4051 | **0,0%** | **0,0%** |
| `sequence_similarity / sim_50` | `hACE2` | 3 | 6–29 (`1–12` / `4–17`) | 0,4310 | 0,3414 | **0,0%** | **0,0%** |
| `temporal / cutoff_2020 (≤2020 vs ≥2021)` | `hACE2` | 1 | 24 (`7` / `17`) | 0,9913 | 0,7252 | 41,7% | 25,0% |
| `temporal / cutoff_2020 (≤2020 vs ≥2021)` | `hDPP4` | 1 | 44 (`6` / `38`) | 0,9913 | 0,7095 | 40,9% | 22,7% |
| `temporal / cutoff_2022 (≤2022 vs ≥2025)` | `hACE2` | 1 | 12 (`1` / `11`) | 0,9913 | 0,6650 | 16,7% | 16,7% |
| `temporal / cutoff_2022 (≤2022 vs ≥2025)` | `hDPP4` | 1 | 36 (`6` / `30`) | 0,9913 | 0,8057 | 52,8% | 30,6% |
| `clade_held_out / clade_anchor_loco` | `hACE2` | 4 | 2–23 (`1–7` / `1–16`) | 0,7848 | 0,4823 | **0,0%** | **0,0%** |
| `clade_held_out / hdpp4_merbeco_subclade` | `hDPP4` | 2 | 19–24 (`1` hoặc `8` / `11–23`) | 0,6333 | 0,5493 | **0,0%** | **0,0%** |
| `clade_held_out / hdpp4_non_merbeco_specificity` | `hDPP4` | 1 | 33 (`0` / `33`) | 0,3087 | 0,2709 | **0,0%** | **0,0%** |

### 3.2. Chi tiết các fold Clade-Held-Out & Temporal

- **`hACE2` — `clade_anchor_loco` (4 fold LOCO theo 4 mốc `DEC-08`):**
  1. `clade_ALPHA_NL63`: Train `45` (`14`/`31`) | Test `2` (`1` HCoV-NL63 / `1` HCoV-229E) — `max_id = 19,37%`, gắn cờ `high_variance_single_positive`.
  2. `clade_MERBECO_MERS`: Train `31` (`13`/`18`) | Test `16` (`2` NeoCoV, BtHKU5-CoV-2-441 / `14` neg) — `max_id = 29,57%`, `standard_binary` (kiểm tra tổng quát hóa xuyên phân chi *Sarbecovirus/Alpha* → *Merbecovirus* dùng ACE2 hội tụ).
  3. `clade_SARBECO_CLADE1A_SARS1`: Train `24` (`8`/`16`) | Test `23` (`7`/`16`) — `max_id = 78,48%`, `standard_binary`.
  4. `clade_SARBECO_CLADE1B_SARS2`: Train `41` (`10`/`31`) | Test `6` (`5`/`1` RaTG15) — `max_id = 78,48%`, gắn cờ `high_variance_single_negative`.
- **`hDPP4` — phân hoạch đầy đủ `24 + 19 + 33 = 76` mẫu (thay thế minh bạch cho anchor LOCO bất khả thi):**
  1. `hdpp4_merbeco_MERS_lineage`: Train `52` (`8`/`44`) | Test `24` (`1` MERS-CoV / `23` Clade 2, HKU5, HKU25, NeoCoV) — `max_id = 63,33%`, gắn cờ `high_variance_single_positive`.
  2. `hdpp4_merbeco_HKU4_lineage`: Train `57` (`1`/`56`) | Test `19` (`8` HKU4/Clade 1 / `11` ErinCoV/Clade 4, MOW15-22) — `max_id = 63,33%`, `standard_binary`.
  3. `hdpp4_non_merbeco_specificity`: Train `43` (`9`/`34`, toàn bộ *Merbecovirus*) | Test `33` (`0`/`33`, toàn bộ *Sarbecovirus* + *Alphacoronavirus*) — `max_id = 30,87%`, gắn cờ **`negative_only_specificity`** (chỉ đánh giá specificity / false-positive rate; không tính ROC-AUC/PR-AUC).

### 3.3. Hạn chế đặc thù của từng giao thức (yêu cầu bắt buộc Gate 3)

1. **`Random Stratified` (`random_5fold`, 5 seeds `[42..46]`):**
   - *Hạn chế chính:* Dù đã khử trùng 100% trình tự, `68,7%` (`hACE2`) và `85,7%` (`hDPP4`) mẫu test vẫn có láng giềng `≥80%` trong train (`60,3%` và `76,8%` ở `≥90%`). Đây là **cận trên lạc quan có rò rỉ tương đồng (optimistic reference)**, không phản ánh năng lực tổng quát hóa sang nhánh mới.
   - *Cỡ mẫu lớp hiếm:* Với `hDPP4` (`9` dương tính / 5 fold), luôn có 1 fold/seed chỉ chứa `1` mẫu dương tính trong test (`high_variance_single_positive`) → ở GĐ 4 cần ưu tiên tổng hợp out-of-fold (OOF) toàn tập song song với trung bình theo fold.
2. **`Sequence-Similarity` (`sim_80`, `sim_70`, `sim_50`):**
   - *Hạn chế chính:* Do phân bố cụm tự nhiên không đều (ví dụ 8 mẫu dương tính HKU4 gộp cùng cụm ở `70%`), kích thước và số lượng dương tính giữa các fold bị lệch; một số fold chỉ có `1` mẫu dương tính (`fold_0`, `fold_4` của `hACE2 sim_80`; `fold_0`, `fold_3` của `hDPP4 sim_80`; `fold_1` của `hDPP4 sim_70`), và `hDPP4 sim_50` **bất khả thi**. Ở GĐ 4 bắt buộc báo cáo đồng thời **pooled out-of-fold metrics (PR-AUC, ROC-AUC, MCC, F1 kèm bootstrap CI)** và bảng chi tiết theo fold kèm cờ `evaluation_mode`.
3. **`Temporal` (`cutoff_2020`, `cutoff_2022`):**
   - *Hạn chế kép:*
     - (a) **Phơi nhiễm tương đồng tồn dư:** Tập test hậu-2020/hậu-2022 vẫn có `16,7%–52,8%` mẫu đạt `≥80%` identity với tập train (tối đa `99,13%`) vì các biến thể gần gũi của dòng virus đã biết tiếp tục được đo thực nghiệm sau năm cắt.
     - (b) **Độ trễ giữa năm công bố trình tự và năm đo wet-lab (xem Mục 4):** Nhiều chủng đo wet-lab năm 2025 đã có trình tự công khai từ 2013–2021. Ngoài ra `temporal_cutoff_2022 / hACE2` chỉ có `1` mẫu dương tính (`BtHKU5-CoV-2-441`) trên `12` mẫu test → phương sai cao (`high_variance_single_positive`).
4. **`Clade-Held-Out`:**
   - *Hạn chế chính:* Phân bố dương tính theo clade rất lệch: `ALPHA_NL63` chỉ có `n=2` (`1`/`1`), `SARBECO_CLADE1B_SARS2` chỉ có `1` âm tính (`RaTG15`), và `hDPP4` không có bất kỳ mẫu dương tính nào ngoài *Merbecovirus*. Do đó ở GĐ 4 không thể gộp điểm `negative_only_specificity` vào trung bình ROC-AUC/PR-AUC mà phải báo cáo riêng chỉ số **Specificity / FPR** cho các clade âm tính thuần túy.

---

## 4. Kiểm toán Reference-Database Similarity & Potential Exposure Proxy (`DEC-12`, Checkpoint 3.3)

> **Tuyên bố tuân thủ `DEC-12`:** Không có tệp danh sách chuỗi snapshot chính thức công khai của từng checkpoint mô hình ngôn ngữ protein (pLM). Do đó, việc đối chiếu ngày tạo bản ghi công khai trên NCBI GenBank/RefSeq, NGDC GWH, UniProtKB/UniParc và cụm UniRef50/UniRef90 chỉ đo **`reference-database similarity`** và **`potential exposure proxy`** so với các mốc thời gian cơ sở dữ liệu đã công bố của mô hình — **tuyệt đối không khẳng định đây là bằng chứng xác nhận `pretraining leakage`**.

### 4.1. Độ bao phủ truy vấn API công khai (`87/87` RBD)

Truy vấn nhẹ qua REST API công khai (không tải bulk dump) trong [audit_exposure_proxy.py](../../src/splits/audit_exposure_proxy.py) → [exposure_proxy_v1.1.csv](exposure_proxy_v1.1.csv):
- **Ngày công bố công khai xác minh được:** **`87/87` (`100,0%`)** (`85` từ NCBI GenBank/RefSeq `esummary` + `uniprot:P15423`, `1` từ NGDC GWH REST API cho `RaTG15` `GWHBAUP01000000` [`releaseTime = 2021-05-21`], và `1` từ ngày công bố bài báo sơ cấp `SRC-W15` cho CNCB GenBase `C_AA085194.1` `BtHKU5-CoV-2-441` [`2025-02-18`]).
- **Ánh xạ UniProt / UniParc / UniRef:** **`50/87`** khớp trực tiếp UniProtKB & UniRef50 (`UniRef50_P0DTC2` [236 thành viên], `UniRef50_K9N5Q8` [211 thành viên], `UniRef50_Q6Q1S2` [139 thành viên]); **`33/87`** khớp kho lưu trữ UniParc (`UPI*`); `4/87` chưa có bản ghi UniProt/UniParc (`RaTG15`, `BtHKU5-CoV-2-441`, `HeB-MO1`, `PaGB01` — đều phát hành từ `2021-05` đến `2025-02`).

### 4.2. Phân tầng Potential Exposure Proxy theo 3 mốc pLM công bố

| Mốc pLM tham chiếu (cơ sở công bố) | Tập dữ liệu | Trình tự đã công khai `≤ cutoff` (`exact_pre_cutoff_public`) | Hậu-cutoff, tương đồng cao `≥80%` | Hậu-cutoff, tương đồng TB `50–80%` | Hậu-cutoff, tương đồng thấp `<50%` |
|---|---|---:|---:|---:|---:|
| **ESM-1b** (`≤2018-03-31`, UniRef50 `2018_03`) | Toàn bộ (`n=87`) | **55 (`63,2%`)** | 6 | 16 | 10 |
| **ESM-1b** (`≤2018-03-31`) | `hACE2` (`n=47`) / `hDPP4` (`n=76`) | **27 (`57,5%`)** / **53 (`69,7%`)** | 4 / 5 | 13 / 8 | 3 / 10 |
| **ProtT5-XL-U50** (`≤2019-07-31`, BFD+UniRef50 2019) | Toàn bộ (`n=87`) | **58 (`66,7%`)** | 5 | 14 | 10 |
| **ProtT5-XL-U50** (`≤2019-07-31`) | `hACE2` (`n=47`) / `hDPP4` (`n=76`) | **29 (`61,7%`)** / **55 (`72,4%`)** | 3 / 5 | 12 / 6 | 3 / 10 |
| **ESM-2** (`≤2021-04-30`, UniRef50/90 `2021_04`) | Toàn bộ (`n=87`) | **72 (`82,8%`)** | 7 | 6 | 2 |
| **ESM-2** (`≤2021-04-30`) | `hACE2` (`n=47`) / `hDPP4` (`n=76`) | **34 (`72,3%`)** / **67 (`88,2%`)** | 5 / 4 | 6 / 3 | 2 / 2 |

### 4.3. Phát hiện phương pháp luận then chốt: Độ trễ giữa công bố trình tự và công bố nhãn wet-lab

Phân tích chéo [exposure_proxy_v1.1.csv](exposure_proxy_v1.1.csv) với tập test của giao thức `temporal` làm lộ rõ một yếu tố gây nhiễu quan trọng mà hầu hết các benchmark chỉ cắt theo năm xuất bản bài báo wet-lab dễ bỏ sót:

- Toàn bộ benchmark có **`37/87` (`42,5%`)** chuỗi RBD được đo nhãn thụ thể người vào giai đoạn **2021–2025** nhưng trình tự protein/genome gốc đã được công khai trên GenBank/UniProt **trước ngày `2021-04-30`** (mốc tham chiếu ESM-2).
- Riêng trong các tập test của `temporal`:
  - `temporal_cutoff_2020` (`test ≥2021`): **`11/24` (`45,8%`)** mẫu test `hACE2` và **`35/44` (`79,5%`)** mẫu test `hDPP4` đã công khai trình tự trước mốc ESM-2 (`22/44` mẫu `hDPP4` thậm chí đã công khai trước cả mốc ESM-1b `2018-03-31`, chủ yếu là các chủng `HKU4-*` và `HKU5-*` nộp GenBank ngày `2013-07-08` cùng nhóm `ErinCoV-*` nộp ngày `2021-02-16` / UniParc `2021-04-10`).
  - `temporal_cutoff_2022` (`test ≥2025`): **`5/12` (`41,7%`)** mẫu test `hACE2` và **`29/36` (`80,6%`)** mẫu test `hDPP4` đã công khai trình tự trước mốc ESM-2.
- Chỉ có **`15/87`** chuỗi thực sự công bố trình tự sau mốc ESM-2 (`>2021-04-30`), gồm:
  - *Tương đồng tham chiếu cao (`≥80%` với chuỗi tiền-ESM-2, `n=7`):* `BANAL-52`, `BANAL-103`, `BANAL-236` (`97,3%–98,2%`), `HeB-MO1` (`95,4%`), `Khosta-1` (`90,5%`), `EjCoV-3` (`86,6%`), `Khosta-2` (`80,1%`).
  - *Tương đồng tham chiếu trung bình (`50%–80%`, `n=6`):* `MjHKU4r-CoV-1` (`79,2%`), `VsCoV-a7` (`78,4%`), `VmSL2020` (`73,3%`), `RaTG15` (`73,1%`), `PaGB01` (`72,4%`), `BtHKU5-CoV-2-441` (`62,3%`, phát hành `2025-02-18`).
  - *Tương đồng tham chiếu thấp (`<50%`, `n=2`):* `PnNL2018B` (`41,3%`, phát hành `2023-02-21`) và `MOW15-22` (`40,9%`, phát hành `2022-06-27`).
- Đáng chú ý trên trục `clade_held_out`: toàn bộ `6/6` mẫu *Sarbecovirus Clade 1b* (`SARBECO_CLADE1B_SARS2`) đều công bố sau mốc **ESM-1b (`0/6`)** và **ProtT5 (`0/6`)**, tạo một phép so sánh đối chiếu rất sạch giữa các thế hệ pLM tiền-2020 (`ESM-1b`, `ProtT5`) và hậu-2020 (`ESM-2`) ở GĐ 4–GĐ 5.

---

## 5. Danh mục sản phẩm Giai đoạn 3, SHA-256 & Lệnh tái tạo

Mọi giá trị băm SHA-256 dưới đây khớp trực tiếp với [split_audit_summary_v1.1.json](split_audit_summary_v1.1.json):

| Tệp sản phẩm (`data/splits/`) | Checkpoint | SHA-256 |
|---|---|---|
| [split_config_v1.1.yaml](split_config_v1.1.yaml) | 3.1 / 3.2 | `42bcc368cdc4e3e755a8600274d335a5961886b57187c055764e28ae596c54c3` |
| [pairwise_identity_v1.1.csv](pairwise_identity_v1.1.csv) | 3.1 | `edb1be9b01bfe78f4e3f066f4518ed700125da0d1f86ef3fbabfa97af29f88ff` |
| [similarity_clusters_v1.1.csv](similarity_clusters_v1.1.csv) | 3.1 | `06c2ffd012a227d3356f5c5ba2f821e8f19c8c428b5e75e5f6a026d80830a90b` |
| [similarity_summary_v1.1.json](similarity_summary_v1.1.json) | 3.1 | `12bb83aeb0ebaa72bb552638ac7ee0e7ed518985911b80751f474bbf5b34110e` |
| [splits_random_stratified_v1.1.csv](splits_random_stratified_v1.1.csv) | 3.2 | `245a850f8646c1922093db03a28697fac103f339bb6443f4f2f9c030bccffe31` |
| [splits_sequence_similarity_v1.1.csv](splits_sequence_similarity_v1.1.csv) | 3.2 | `f1dce393e02cacebb801550b955b976fb1bc9048ff1e1d3e53a625151737188d` |
| [splits_temporal_v1.1.csv](splits_temporal_v1.1.csv) | 3.2 | `4e048cc057c1fcafed239fde23c9f827234d241fc67ee2d8b39287e4cc583327` |
| [splits_clade_held_out_v1.1.csv](splits_clade_held_out_v1.1.csv) | 3.2 | `1acd84abcfee051fb7f83fb1df894cb2c5099a4848b102f0e8daf8da31e5f124` |
| [split_index_manifest_v1.1.json](split_index_manifest_v1.1.json) | 3.2 | `ad133b694c6b55eb8293d519d5ba8a4af9f015bca149256dc1d1c677ff074d34` |
| [split_leakage_audit_v1.1.json](split_leakage_audit_v1.1.json) | 3.2 | `79c0279c501fc55d030155202c64220938f6863cf464db032219cfaaf4b23513` |
| [exposure_proxy_v1.1.csv](exposure_proxy_v1.1.csv) | 3.3 | `2bd7a76a5a96ecd0293286332018c41ad189828b7ffb60a23b928b196194e653` |
| [split_audit_summary_v1.1.json](split_audit_summary_v1.1.json) | 3.3 | Tổng hợp toàn bộ Gate 3 |

### Lệnh tái tạo toàn bộ Giai đoạn 3 (Windows PowerShell)

```powershell
python -m src.splits.sequence_similarity --allow-overwrite
python -m src.splits.build_splits --allow-overwrite
python -m src.splits.audit_splits --allow-overwrite
python -m src.splits.audit_exposure_proxy --allow-overwrite
python -m unittest discover -s tests -v
```
