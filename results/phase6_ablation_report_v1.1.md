# Báo cáo Cải tiến Phương pháp Đánh giá, Kiểm định Thống kê & Ablation — Giai đoạn 6 (Gate 4)

- **Phiên bản bộ dữ liệu & cấu hình khóa cứng:** `v1.1` ([config_phase6_v1.1.yaml](../src/ablation/config_phase6_v1.1.yaml), tiền đăng ký tại Checkpoint 6.1 trước khi chạy thực nghiệm)
- **Ngày hoàn thiện:** `2026-12-26`
- **Trạng thái Gate 4:** `ĐÃ PHÊ DUYỆT GATE 4 (2026-12-27)` — Khóa chính thức kết quả Giai đoạn 6 (`v1.1`, [decisions_log.md](../docs/decisions_log.md) `v1.8`), sẵn sàng chuyển sang Giai đoạn 7 (Đóng gói tái lập & Viết bản thảo IMRaD).
- **Quyết định chi phối (`DEC-01`–`DEC-12`):** [decisions_log.md](../docs/decisions_log.md) (`v1.7`), [research_timeline_revised.md](../research_timeline_revised.md) (Mục 4 — GĐ 6), [key_findings.md](../docs/key_findings.md) (`v1.1`).

> **Tuyên bố Giới hạn Khoa học & An toàn Sinh học (`DEC-02`, `DEC-07`, `DEC-09`, `DEC-12`):**
> 1. Toàn bộ thực nghiệm trong Giai đoạn 6 thuần túy tập trung vào **phương pháp luận đánh giá hồi cứu** (hiệu chỉnh xác suất trong fold, dự đoán chọn lọc / abstention, kiểm tra độ nhạy thiết kế split/QC/nhãn và chính quy hóa mô hình) trên các bản ghi có nhãn thực nghiệm wet-lab đã công bố. Pipeline **không** tối ưu hóa trình tự, **không** biến đổi protein, **không** docking nhằm tăng cường tương tác, và **không** sàng lọc hay xếp hạng các virus chưa được đặc trưng thực nghiệm (`DEC-02`).
> 2. Trong nhánh kiểm toán vi phạm `NA → 0` trên `hDPP4` (Ablation A2), các bản ghi `NA` chưa đo chỉ được bơm vào tập huấn luyện mô phỏng lỗi và **tuyệt đối không đánh giá hay công bố dự đoán cá thể cho bất kỳ trình tự chưa đo nào**; toàn bộ chỉ số vẫn đo chặt trên `76` (hoặc `43` ở Subclade) bản ghi wet-lab đã kiểm chứng.
> 3. Mọi thuật ngữ về cơ sở dữ liệu công khai tiếp tục tuân thủ nghiêm `DEC-12` (`reference-database similarity` / `potential exposure proxy`, tương quan quan sát, không khẳng định nhân quả).

---

## 1. Bảng Đối chiếu Tiêu chí Nghiệm thu Gate 4

| STT | Tiêu chí Gate 4 (`research_timeline_revised.md` Mục 4 — GĐ 6) | Bằng chứng định lượng kiểm chứng | Trạng thái |
|---:|---|---|---|
| 1 | Cấu hình, mã nguồn và kết quả được khóa phiên bản (`v1.1`) và đối khớp SHA-256 | Tiền đăng ký [config_phase6_v1.1.yaml](../src/ablation/config_phase6_v1.1.yaml) xác minh `14` đầu vào GĐ 2–GĐ 5; khóa `6` tệp mã nguồn `src/ablation/` và `11` tệp sản phẩm trong [phase6_ablation_manifest_v1.1.json](ablation/phase6_ablation_manifest_v1.1.json). | **PASS** |
| 2 | Sản phẩm chuẩn `results/ablation_results.csv` đầy đủ, tái lập và liên tục bit-for-bit với GĐ 4 | [ablation_results.csv](ablation_results.csv) gồm **`9.581` dòng** phủ đủ `8` nhóm thực nghiệm (`calibration`, `abstention`, `A1`–`A4c`). Nhánh `uncalibrated` khớp tuyệt đối [benchmark_predictions_v1.1.csv](benchmark_predictions_v1.1.csv) trên toàn bộ **`41.292` dòng** (`max |Δp| = 0,000e+00`). | **PASS** |
| 3 | Chống rò rỉ tuyệt đối (zero-leakage) trong hiệu chỉnh, chọn ngưỡng, PCA, oversampling và OOD | Mọi bộ hiệu chỉnh (Temperature, Platt, Isotonic), chọn ngưỡng inner-OOF, `TrainFoldEmbeddingOODScorer` (Woodbury SPD), PCA và oversampling đều fit **100% trong `train_fold`**; xác minh bằng kiểm thử nhiễu đối kháng (`+1e6` trên tập test) trong `tests/ablation/`. Các fold `min_class < 2` fallback sang `identity` có ghi log minh bạch. | **PASS** |
| 4 | Kiểm định thống kê đầy đủ & báo cáo trung thực cả cải thiện lẫn giả thuyết bị bác bỏ | **`763` kiểm định ghép cặp Wilcoxon signed-rank** hiệu chỉnh đa kiểm định **Benjamini–Hochberg FDR** (`189` đạt `BH-FDR < 0,05` theo họ) trong [ablation_statistical_tests_v1.1.csv](ablation/ablation_statistical_tests_v1.1.csv) + Bootstrap 95% CI (`2.000` mẫu); báo cáo thẳng thắn các trường hợp thất bại (Isotonic quá khớp `NLL`, inner-OOF threshold xấu đi dưới shift, `L2`/`PCA` không sửa được `FPR` ngoài nhánh của `ESM-2 650M LogReg`). | **PASS** |
| 5 | Tuân thủ `DEC-02`, `DEC-07`, `DEC-09`, `DEC-12` và bảo toàn nguyên trạng `data/raw/` | Kiểm thử tự động xác nhận `data/raw/` bất biến `284/284` tệp, không chứa cụm từ vi phạm `DEC-02`/`DEC-12`, giữ nguyên `consensus_strict` và `unique_rbd_sequence_id` làm chuẩn chính. | **PASS** |

---

## 2. Kết quả Thực nghiệm 1 — Hiệu chỉnh Xác suất trong Fold & Chọn Ngưỡng (Checkpoint 6.2A)

Đánh giá `6` chiến lược hiệu chỉnh / ngưỡng fit thuần trong `train_fold` (dùng inner Stratified CV `k = min(3, min_class)`, fallback sang `identity` khi `min_class = 1`) trên toàn bộ **`22` mô hình × `79` fold khóa cứng** (`1.848` dòng tổng hợp OOF trong [calibration_results_v1.1.csv](ablation/calibration_results_v1.1.csv), minh họa tại [Hình 5A–B](figures/fig5_calibration_and_abstention_v1.1.png)).

### 2.1. Hiệu quả của 4 phương pháp hiệu chỉnh xác suất (Trung bình trên `22` mô hình, kiểm định Wilcoxon + BH-FDR vs `Uncalibrated`)

| Giao thức OOD / Temporal (`n = 22` mô hình) | Chỉ số | `Uncalibrated` (GĐ 4) | `Temperature` (1-param) | `Platt Sigmoid` (2-param, $a \ge 0,05$) | `Isotonic` (nonparam) | Nhận định thống kê (`BH-FDR` họ) |
|---|---|---:|---:|---:|---:|---|
| **`hACE2 / Sim-80`** | `ECE` / `Brier` / `NLL` | `0,192` / `0,205` / `0,777` | `0,194` / `0,200` / `0,596` | `0,177` / **`0,187`** / **`0,564`** | **`0,147`** / **`0,179`** / `0,913` | **Platt** cải thiện có ý nghĩa `Brier` (`17/22`, `q=0,010`) & `NLL` (`16/22`, `q=0,023`); **Isotonic** hạ `Brier` (`q=0,045`) nhưng **làm xấu `NLL` (`+0,136`)** do ép xác suất về `0/1`. |
| **`hACE2 / Clade LOCO`** | `ECE` / `Brier` / `NLL` / `MCC` | `0,248` / `0,249` / `0,963` / `0,308` | `0,224` / `0,227` / `0,666` / `0,306` | **`0,181`** / **`0,209`** / **`0,627`** / **`0,399`** | **`0,169`** / `0,217` / `1,034` / `0,292` | **Platt** cải thiện đồng thời **cả 4 chỉ số** có ý nghĩa: `ECE` (`q=0,031`), `Brier` (`18/22`, `q=0,003`), `NLL` (`17/22`, `q=0,026`) và **`MCC +0,090` (`16/22`, `q=0,018`)**; Isotonic làm xấu `NLL` & `MCC`. |
| **`hACE2 / Temp ≤2020`** | `ECE` / `Brier` / `NLL` | `0,181` / `0,158` / `0,555` | `0,152` / **`0,136`** / **`0,425`** | **`0,128`** / **`0,124`** / **`0,397`** | **`0,127`** / `0,134` / `0,954` | **Platt** cải thiện mạnh `ECE` (`q=0,011`), `Brier` (`20/22`, `q=0,00034`), `NLL` (`21/22`, `q=0,00027`); **Temperature** cũng đạt `q=0,0013` (`Brier`) và `q=0,00034` (`NLL`). |
| **`hDPP4 / Sim-80`** | `ECE` / `Brier` / `NLL` / `MCC` | `0,105` / `0,072` / `0,268` / `0,666` | **`0,071`** / `0,065` / `0,271` / `0,668` | **`0,074`** / **`0,061`** / **`0,232`** / **`0,685`** | `0,080` / `0,067` / `0,433` / `0,645` | **Platt** giảm có ý nghĩa `ECE` (`18/22`, `q=0,004`) và `Brier` (`16/22`, `q=0,038`); **Isotonic** làm xấu `NLL` có ý nghĩa (`0,268 → 0,433`, `q=0,041`). |
| **`hDPP4 / Temp ≤2020`** | `ECE` / `Brier` / `NLL` / `MCC` | `0,303` / `0,187` / `0,586` / `0,507` | `0,300` / `0,180` / `0,530` / `0,507` | **`0,232`** / **`0,120`** / **`0,377`** / **`0,657`** | `0,280` / `0,177` / `0,509` / `0,510` | **Khắc phục trực tiếp lỗi KF-2 của GĐ 5:** **Platt** giảm mạnh `Brier` (`-35,8%`, `20/22`, `q=0,00034`), `ECE` (`-0,071`, `q=0,00027`), `NLL` (`-0,209`, `q=0,00027`), đồng thời tăng **`MCC +0,149` (`q=0,015`)** và giảm `FPR` từ `0,319 → 0,181`. |
| **`hDPP4 / Subclade`** | `ECE` / `Brier` / `NLL` / `MCC` | `0,340` / `0,324` / `1,712` / `-0,215` | `0,361` / `0,356` / `2,200` / `-0,215` | `0,349` / `0,332` / `1,565` / `-0,208` | `0,377` / `0,360` / `2,786` / `-0,244` | **Giới hạn thực nghiệm minh bạch:** Fold `HKU4_lineage` chỉ có `train_pos = 1` (fallback bắt buộc) và dịch chuyển phân phối quá nặng nên không phương pháp hậu hiệu chỉnh nào cứu được; **Isotonic** làm `NLL` xấu thêm nghiêm trọng (`+1,075`, `q=0,021`). |
| **`hDPP4 / Non-Merbeco`** | `ECE` / `Brier` / `FPR` | `0,219` / `0,105` / `0,116` | `0,179` / `0,088` / `0,116` | `0,183` / `0,076` / `0,103` | **`0,140`** / **`0,065`** / `0,077` | Trên `plm_esm2_650m_mlp`, **Platt** hạ `FPR` từ `0,727 → 0,455` và `Brier` từ `0,483 → 0,230`, nhưng trên `plm_esm2_650m_logreg` (`FPR = 0,636`) và `seq_physchem_xgb` (`FPR = 0,939`), hiệu chỉnh hậu kỳ vẫn không triệt tiêu được sai lệch ngoài miền. |

### 2.2. Hai kết luận quan trọng về cơ chế hiệu chỉnh và chọn ngưỡng

1. **Platt Sigmoid đơn điệu có chính quy hóa ($a \ge 0,05, \lambda = 0,01$) là phương pháp vượt trội và ổn định nhất trên cỡ mẫu nhỏ (`n = 24–57`):** Khác với Temperature Scaling (chỉ co giãn độ dốc quanh `0,5`, không chỉnh được độ lệch hệ số chặn do `class_weight="balanced"` gây ra), Platt Sigmoid đồng thời hiệu chỉnh cả độ sắc nét lẫn tỷ lệ nền (*prior intercept*), đem lại cải thiện có ý nghĩa thống kê trên `hACE2 Clade LOCO`, `hACE2 Temp ≤2020`, `hACE2 Sim-80`, `hDPP4 Sim-80` và `hDPP4 Temp ≤2020`. Ngược lại, **Isotonic Regression quá khớp trên `n` nhỏ**, liên tục đẩy xác suất ra biên `0/1` khiến `NLL` tăng vọt (`+0,136` tới `+1,075`, `q < 0,05` trên `hDPP4 Sim-80` & `Subclade`).
2. **Chọn ngưỡng quyết định cứng trên inner-OOF (`inner_oof_tuned_thresh`) thất bại dưới dịch chuyển phân phối (kết quả âm tính đáng giá):** Dù trên `hACE2 Sim-80`, `platt_sigmoid_tuned_thresh` tăng trung bình `MCC` (`0,316 → 0,401`), nhưng trên `hACE2 Clade LOCO` (`0,399 → 0,312`), `hDPP4 Sim-80` (`0,685 → 0,645`) và đặc biệt `hDPP4 Temp ≤2020` (`0,657 → 0,356`, `FPR` tăng vọt `0,181 → 0,547`), việc chọn ngưỡng tối ưu MCC theo inner-OOF bị **quá khớp với phân phối train**. Trường hợp điển hình `seq_physchem_rbfsvm` trên `hDPP4 Subclade` (`PR-AUC = 0,934`, `MCC = 0,000`) hạ ngưỡng xuống `0,325` nhưng bị đảo thành `MCC = -0,235` vì dịch chuyển ngưỡng giữa hai tiểu nhánh `MERS` và `HKU4` là bất đối xứng. Do đó, khuyến nghị phương pháp luận cho GĐ 7 là dùng **Platt Sigmoid với ngưỡng chuẩn `0,5` kết hợp báo cáo `PR-AUC`/`Brier`/`ECE`**, **không** khuyến nghị dò ngưỡng inner-OOF trên cỡ mẫu nhỏ OOD.

---

## 3. Kết quả Thực nghiệm 2 — Độ bất định & Dự đoán Chọn lọc / Abstention (Checkpoint 6.2B)

Đánh giá `6` thước đo độ bất định fit thuần trong `train_fold` trên lưới coverage `[100%, 90%, 80%, 70%, 60%, 50%]` (`10.584` dòng trong [abstention_risk_coverage_v1.1.csv](ablation/abstention_risk_coverage_v1.1.csv), minh họa tại [Hình 5C–D](figures/fig5_calibration_and_abstention_v1.1.png)).

| Giao thức OOD / Temporal (`n = 22` mô hình) | `Uncal. Entropy` (`AURC` / Err@70%) | `Homology Dist` (`AURC` / Err@70%) | `Emb. Cosine OOD` (`n=19`, `AURC` / Err@70%) | `Platt Entropy` (`AURC` / Err@70%) | `Combined Platt + Homology` (`AURC` / Err@70%) | Kết quả kiểm định (`BH-FDR` họ) |
|---|---:|---:|---:|---:|---:|---|
| **`hACE2 / Sim-80`** | `0,205` / `0,244` | `0,309` / `0,267` | **`0,176`** / `0,247` | `0,187` / `0,233` | **`0,183`** / **`0,234`** | **Combined Platt + Homology** thắng có ý nghĩa `Uncal. Entropy` về `AURC` (`17/22`, `q=0,0051`) và giảm sai số ở `70%` coverage (`0,287 → 0,234`, `18/22`, `q=0,0048`; tại `50%` giảm còn `0,197`, `-31,6%`). Ngược lại, **thuần `Homology Dist` làm xấu `AURC` có ý nghĩa (`+0,104`, `q=0,013`)**! |
| **`hACE2 / Clade LOCO`** | `0,302` / `0,309` | `0,318` / `0,319` | `0,292` / `0,291` | **`0,253`** / **`0,253`** | `0,262` / `0,265` | **Platt Entropy** giảm `AURC` có ý nghĩa (`0,302 → 0,253`, `14/22`, `q=0,049`). |
| **`hACE2 / Temp ≤2020`** | `0,082` / `0,097` | `0,139` / `0,176` | `0,104` / `0,145` | `0,071` / `0,092` | **`0,058`** / **`0,088`** | **Combined Platt + Homology** giảm `AURC` (`20/22`, `q=0,0026`) và giảm sai số ở `70%` coverage cho **`22/22` mô hình (`0,178 → 0,088`, `q=0,00030`)**. |
| **`hDPP4 / Sim-80`** | `0,026` / `0,021` | `0,082` / `0,051` | `0,073` / `0,069` | `0,024` / `0,020` | **`0,021`** / **`0,021`** | Abstention ở `70%` coverage bằng `Combined Platt + Homology` giảm sai số từ `0,084 → 0,021` (`20/22`, `q=0,00034`). |
| **`hDPP4 / Temp ≤2020`** | `0,134` / `0,188` | `0,164` / `0,185` | `0,146` / `0,186` | **`0,077`** / `0,127` | **`0,081`** / **`0,130`** | **Platt Entropy** giảm cả `AURC` (`0,134 → 0,077`, `q=0,0044`) lẫn `E-AURC` (`0,047 → 0,026`, `q=0,041`); **Combined Platt + Homology** đạt `q=0,0044`. |
| **`hDPP4 / Non-Merbeco`** (`FPR`) | `0,123` / `0,143` | `0,115` / **`0,105`** | `0,121` / `0,138` | `0,096` / `0,107` | **`0,090`** / **`0,105`** | **Phát hiện đối chiếu quan trọng:** Trên ca lỗi cực đoan `plm_esm2_650m_logreg`, `Uncal. Entropy` có `FPR` tăng ngược `0,636 → 1,000` ở `50%` coverage (vì mô hình tự tin sai trên OOD!), còn **`Homology Dist`** hạ `FPR` xuống `0,500` (`AURC: 0,914 → 0,636`; toàn `22` mô hình `q=0,028`). Trên `plm_esm2_650m_mlp`, **`Combined Platt + Homology`** hạ `FPR` từ **`0,727 → 0,313`** và **`AURC` từ `0,817 → 0,280`** (`-65,7%`)! |

**Giải thích cơ chế (phát hiện phương pháp luận then chốt):** Thước đo thuần khoảng cách trình tự (`BLOSUM62 Train-NN Dist`) hoạt động kém trên `hACE2 Sim-80` (sai số tăng ngược ở `50%` coverage trên [Hình 5C](figures/fig5_calibration_and_abstention_v1.1.png)) vì nhóm sai số khó nhất trên `hACE2` chính là các *Sarbecovirus* Clade 1a/3 âm tính có độ tương đồng **cao** (`75%–78%`) với chủng dương tính (`BtKY72`, `Rwanda PRD-0038`, `BM48-31`) — do đó lọc thuần theo khoảng cách chuỗi giữ lại nhóm dương tính giả gần họ và loại bỏ nhóm *Merbecovirus* âm tính đúng ở xa. Ngược lại, **kết hợp độ bất định hậu hiệu chỉnh Platt + khoảng cách trình tự (`Combined Platt + Homology`)** phát huy tính bổ trợ: vừa nhận diện được vùng ranh giới mơ hồ ở gần họ (nhờ `Platt Entropy`), vừa cảnh báo các mẫu cực xa ngoài chi (nhờ `Homology Dist`).

---

## 4. Kết quả Thực nghiệm 3 — Độ nhạy Thiết kế Benchmark & Ablations A1–A4 (Checkpoint 6.3)

Tất cả `4` thực nghiệm độ nhạy và ablation (`677` dòng trong [sensitivity_ablations_v1.1.csv](ablation/sensitivity_ablations_v1.1.csv), chẩn đoán cấu trúc tại [ablation_structural_diagnostics_v1.1.json](ablation/ablation_structural_diagnostics_v1.1.json), minh họa tại [Hình 6](figures/fig6_sensitivity_and_ablations_v1.1.png)) chạy trên nhóm `10` mô hình đại diện phủ đủ `6` họ mô hình.

### 4.1. Ablation A1 — Độ nhạy Ngưỡng Identity (`90%–50%`) & Single-Linkage vs Complete-Linkage

| Thụ thể | Biến thể gom cụm | `k` fold | Cụm (pos / max) | `Max ID` train–test | Tỷ lệ test `≥ T` | Đảo nhãn clade (`reversal`) | `PR-AUC` TB (`10` mô hình) | `MCC` TB | `Brier` TB |
|---|---|---:|---|---:|---:|---|---:|---:|---:|
| `hACE2` | `single_linkage_90` | `5` | `24` (`7` / `11`) | `0,8918` | `0,0%` | `False` | `0,6850` | `0,4898` | `0,1753` |
| `hACE2` | `single_linkage_80` *(GĐ 3 chính)* | `5` | `20` (`6` / `11`) | `0,7848` | `0,0%` | `True` (`fold_1`: `6/7` pos) | `0,5895` | `0,3506` | `0,2207` |
| `hACE2` | `single_linkage_70` | `4` | `11` (`4` / `18`) | `0,6833` | `0,0%` | **`True` (`fold_2`: `7/7` pos vs `11` neg train)** | **`0,2870`** (`q=0,033`) | `-0,1676` | `0,3270` (`q=0,031`) |
| `hACE2` | `single_linkage_60` | `3` | `8` (`4` / `29`) | `0,5958` | `0,0%` | `False` | `0,5130` | `0,1627` | `0,2471` |
| `hACE2` | `single_linkage_50` | `3` | `6` (`4` / `29`) | `0,4310` | `0,0%` | `False` | `0,4629` | `0,1212` | `0,2476` |
| `hACE2` | `complete_linkage_80` | `5` | `21` (`6` / `11`) | `0,7848` | `0,0%` | `True` | `0,5797` | `0,3272` | `0,2249` |
| `hACE2` | `complete_linkage_70` | `4` | `15` (`5` / `11`) | **`0,7793`** | **`55,3%`** | `True` (`6/7` pos) | `0,3541` (`q=0,215` NS) | `-0,1359` | `0,3253` |
| `hDPP4` | `single_linkage_90` / `80` / `70` | `4`/`4`/`2` | `28`/`20`/`10` | `0,898`/`0,792`/`0,633` | `0,0%` | `False` | `0,8549` / `0,8130` / **`0,2712`** (`q=0,020`) | `0,750` / `0,677` / `0,037` | `0,054` / `0,065` / `0,194` |
| `hDPP4` | `single_linkage_60` & `50` | `0` | `7`/`5` (**`1` pos**) | — | — | — | *Bất khả thi (logged `FALSE`)* | — | — |
| `hDPP4` | `complete_linkage_80` / `70` | `4` / `2` | `22` / `13` | **`0,8201`** / `0,6333` | **`10,5%`** / `0,0%` | `False` | `0,7710` / `0,2712` | `0,661` / `0,037` | `0,069` / `0,194` |

- **Giải mã định lượng đánh đổi Single-Linkage vs Complete-Linkage:** Single-linkage bảo đảm **rò rỉ `0,0%`** (`max_id < T`), nhưng tại ngưỡng `70%` trên `hACE2` tạo ra hiện tượng **đảo chiều nhãn theo cụm** (`fold_2` giữ toàn bộ `7/7` mẫu dương `SARBECO_CLADE1A_SARS1` [+ `5` mẫu Clade 1b], để lại `0` dương / `11` âm cùng nhánh trong tập train), làm `PR-AUC` sụt xuống `0,287` (`q=0,033`) — thấp hơn cả `60%` (`0,513`) và `50%` (`0,463`) nơi cả `29` *Sarbecovirus* gom chung một cụm nên không bị đảo nhãn. Ngược lại, **Complete-Linkage** phá vỡ hiệu ứng xâu chuỗi nhưng **vi phạm cứng ngưỡng tương đồng**: `55,3%` mẫu test ở `hACE2 Complete-70` có láng giềng train $\ge 70\%$ (`max_id = 77,9%`) và `10,5%` ở `hDPP4 Complete-80` đạt $\ge 80\%$ (`max_id = 82,0%`). Vì vậy, lựa chọn **Single-Linkage `80%` làm giao thức chính kèm kiểm toán đảo nhãn nội nhánh** là có căn cứ phương pháp luận vững chắc.

### 4.2. Ablation A2 — Độ nhạy Tiêu chí QC & Chính sách Nhãn `DEC-07`

| Chế độ nhãn / QC (`n = 10` mô hình) | `hACE2 Sim-80` (`n`; `PR-AUC` / `Brier`) | `hACE2 LOCO` (`PR-AUC` / `Brier`) | `hDPP4 Sim-80` (`n`; `PR-AUC` / `Brier`) | `hDPP4 Subclade` (`n`; `PR-AUC` / `Brier`) | Kiểm định & hàm ý `DEC-07` |
|---|---|---|---|---|---|
| `consensus_strict_reference` *(Chuẩn GĐ 2–5)* | `47`: `0,590` / `0,221` | `0,634` / `0,231` | `76`: `0,813` / `0,065` | `43`: `0,215` / `0,317` | Mốc tham chiếu chuẩn không ép nhãn. |
| `multi_measurement_n_ge2` *(QC lặp $\ge 2$)* | `38`: `0,570` / `0,192` | `0,686` / `0,203` | `66`: `0,761` / `0,071` | `38`: `0,255` / `0,308` | **Bền vững hoàn toàn (`0/24` khác biệt đạt `q<0,05`):** loại bỏ các bản ghi đơn phép đo không làm đổi kết luận chính, đồng thời cải thiện nhẹ `hACE2 LOCO` (`+0,052`). |
| `untreated_diagnostic_trypsin_resolved` *(Chẩn đoán `36` ca trypsin `hACE2`)* | `83`: **`0,487`** (`q=0,012`) / **`0,164`** (`q=0,012`) | `0,559` / `0,279` | `76` *(đổi `As6526` ↔ `BtHKU5-2-441`)*: `0,805` / `0,068` | `42`: `0,232` (`q=0,012`) / `0,301` | Khi giải quyết `36` ca `trypsin_dependent_discrepancy` thành `0`, tỷ lệ lớp dương `hACE2` giảm từ `31,9% → 18,1%`, làm **`PR-AUC` OOD giảm `-0,103` (`10/10` mô hình, `q=0,012`)** trong khi `Brier` giảm cơ học theo độ hiếm lớp (`-0,057`, `q=0,012`). Khẳng định sự cần thiết của việc tách riêng phân tích độ nhạy theo `DEC-07` thay vì gộp ngầm. |
| `hdpp4_na_imputed_zero_violation_audit` *(Bơm `9` `NA` thành `0` vào train; đánh giá chặt trên `76`/`43` mẫu wet-lab)* | — | — | `76`: `0,833` / **`0,054`** (`q=0,012`) | `43`: **`0,250`** (`q=0,012`) / **`0,235`** (`q=0,012`) | **Bằng chứng định lượng chống gán `NA → 0`:** Ngay cả khi không đánh giá trên `9` chuỗi chưa đo, việc bơm `9` chuỗi `NA` (đa số là *Sarbecovirus*/*Merbecovirus* chưa thử `hDPP4`) làm nhãn âm tính giả vào tập train đã làm dịch chuyển có ý nghĩa `Brier` trên `Sim-80` (`10/10`, `q=0,012`), `Random` (`q=0,021`) và `Subclade` (`10/10`, `q=0,012`) bằng cách bơm thêm mẫu âm chưa kiểm chứng — xác thực quy định cấm gán `NA → 0` của `DEC-07`. |

### 4.3. Ablation A3 — Tác động của Khử Trùng lặp `DEC-09` (Deduplicated vs Naive Non-Deduplicated Split)

Đây là kết quả có độ nhất quán thống kê cao nhất toàn GĐ 6 (**`8/8` (`100%`) kiểm định đạt `BH-FDR < 0,05`**, [Hình 6C](figures/fig6_sensitivity_and_ablations_v1.1.png)):

| Thụ thể (`Random 5-fold`, 5 seeds, `10` mô hình) | Số mẫu (`unique` → `raw`) | Tỷ lệ test trùng **100%** chuỗi train | `PR-AUC` (`Dedup → Naive`, $\Delta$) | `MCC` (`Dedup → Naive`, $\Delta$) | `Brier` (`Dedup → Naive`, $\Delta$) | `ECE` (`Dedup → Naive`, $\Delta$) | `BH-FDR` |
|---|---:|---:|---:|---:|---:|---:|---:|
| **`hACE2`** | `47` → `100` (`25` RBD lặp) | `0,0%` → **`72,2%`** | `0,9155 → 0,9929` (**`+0,0774`**, `10/10`) | `0,7762 → 0,9507` (**`+0,1745`**, `10/10`) | `0,0868 → 0,0242` (**`-0,0626`**, `10/10`) | `0,0977 → 0,0496` (**`-0,0481`**, `9/10`) | **`0,0031–0,0045`** |
| **`hDPP4`** | `76` → `140` (`38` RBD lặp) | `0,0%` → **`63,6%`** | `0,9326 → 0,9955` (**`+0,0629`**, `7/10`) | `0,8359 → 0,9684` (**`+0,1325`**, `9/10`) | `0,0287 → 0,0097` (**`-0,0191`**, `10/10`) | `0,0537 → 0,0316` (**`-0,0220`**, `10/10`) | **`0,0031–0,0156`** |

Bỏ qua bước khử trùng lặp `DEC-09` khiến `63,6%–72,2%` bản ghi test trùng hệt chuỗi RBD đã có trong tập train, thổi phồng giả tạo `PR-AUC` lên gần `0,995`, tăng ảo `MCC` tới `+0,175` và làm `Brier` giảm ảo tới `3,6` lần — chứng minh định lượng sự bắt buộc của quy trình khử trùng lặp GĐ 2.

### 4.4. Ablation A4 — Xử lý Mất cân bằng Lớp (`A4a`) & Chính quy hóa Chiều cao `1280-D` (`A4b`, `A4c`)

Kết hợp [Hình 6D](figures/fig6_sensitivity_and_ablations_v1.1.png) và [sensitivity_ablations_v1.1.csv](ablation/sensitivity_ablations_v1.1.csv) cho thấy ba phát hiện trực tiếp kiểm chứng giả thuyết từ GĐ 5 (`KF-3`):

1. **`A4a` — `class_weight="balanced"` là tác nhân chính gây phồng `FPR` & sai lệch hiệu chỉnh trên OOD (`unweighted` cải thiện nhất quán `7/7` mô hình trên `hDPP4`):**
   - Bỏ trọng số lớp (`unweighted`) giữ nguyên `PR-AUC` (`hACE2 Sim-80: 0,611 → 0,608`; `hDPP4 Sim-80: 0,817 → 0,810`; `hDPP4 Temp ≤2020: 0,821 → 0,821`), đồng thời giảm mạnh `FPR` và `Brier` trên mọi kịch bản dịch chuyển:
     - `hDPP4 Temp ≤2020`: `FPR 0,402 → 0,098` (`-75,7%`), `Brier 0,224 → 0,110`, `ECE 0,330 → 0,174` (`6/7` cải thiện).
     - `hDPP4 Subclade`: `FPR 0,298 → 0,084` (`-71,8%`), `Brier 0,289 → 0,245`, `ECE 0,340 → 0,263` (`7/7` cải thiện).
     - `hDPP4 Non-Merbeco`: `ECE 0,332 → 0,246`, `Brier 0,189 → 0,115` (`7/7` cải thiện); riêng `seq_physchem_xgb` giảm `FPR` từ **`0,939 → 0,364`** (`Specificity 0,061 → 0,636`).
   - *Lưu ý thống kê minh bạch:* Do cỡ nhóm `n = 7` mô hình sau hiệu chỉnh `54` phép thử đa kiểm định, các cặp `A4a` có `q_family = 0,14–0,21` dù hướng cải thiện đồng thuận `6/7–7/7`; kết quả được trình bày đúng mức như bằng chứng nhất quán theo hướng chứ không khẳng định vượt ngưỡng `FDR < 0,05`.
   - `infold_random_oversample` cho hành vi gần tương đương `balanced_default` và **không** giải quyết được sai lệch OOD.
2. **`A4b` — In-fold PCA cải thiện mạnh `MLP` trên `hACE2` nhưng KHÔNG sửa được lỗi ngoài nhánh trên `hDPP4 Non-Merbeco`:**
   - Trên `plm_esm2_650m_mlp`, nén chiều `pca_var95` fit trong fold đẩy `hACE2 Clade LOCO` từ `PR-AUC = 0,760 / MCC = 0,488 / Brier = 0,195` lên **`PR-AUC = 0,955 / MCC = 0,857 / Brier = 0,085`**, và đẩy `hDPP4 Sim-80` từ `0,635 → 0,822`. Tương tự trên `plm_esm1b_650m_logreg`, `pca_16` nâng `hACE2 Clade LOCO` (`0,561 → 0,737`) và `hACE2 Sim-80` (`MCC: 0,452 → 0,597`).
   - **Tuy nhiên (bác bỏ một phần giả thuyết GĐ 5):** trên `hDPP4 Non-Merbeco Specificity`, `pca_16` và `pca_var95` thậm chí làm `FPR` của `plm_esm2_650m_logreg` **tăng từ `0,636 → 0,848`**, và chỉ giảm nhẹ trên `plm_esm2_650m_mlp` (`0,727 → 0,636`).
3. **`A4c` — Tăng cường chính quy hóa L2 (`C = 0,01`) làm lỗi ngoài nhánh xấu hơn trên `ESM-2 650M LogReg`:**
   - Hạ `C` từ `0,5 → 0,01` đẩy `FPR` trên `hDPP4 Non-Merbeco` của `plm_esm2_650m_logreg` từ `0,636` lên **`0,970`** (`Specificity = 0,030`) và của `plm_esm1b_650m_logreg` từ `0,030 → 0,242`. Nguyên nhân hình học: dưới `class_weight="balanced"`, việc co nhỏ chuẩn trọng số $\|\mathbf{w}\|_2$ đẩy ranh giới siêu phẳng tuyến tính về gốc, khiến các mẫu OOD ngoài *Merbecovirus* rơi vào nửa không gian dương tính. Điều này củng cố kết luận sâu sắc: **vấn đề báo động giả OOD của đầu tuyến tính/MLP trên embedding chiều cao là bệnh lý ngoại suy hình học của siêu phẳng không biên giới — chỉ có thể kiểm soát thực chất bằng bộ phân loại cục bộ hóa khoảng cách (`RBF-SVM` đạt `Specificity = 1,000`) hoặc cơ chế từ chối OOD (`Combined Platt + Homology`)**.

---

## 5. Khuyến nghị Quy trình Đánh giá Chuẩn hóa (Tổng hợp từ GĐ 4–GĐ 6 cho GĐ 7)

Dựa trên toàn bộ chứng cứ định lượng khóa cứng `v1.1`, quy trình đánh giá benchmark hồi cứu đáng tin cậy nhất cho bài báo (GĐ 7) gồm `5` trụ cột:
1. **Chống rò rỉ dữ liệu 2 tầng (`DEC-09` + Single-Linkage `80%`):** Bắt buộc khử trùng lặp tuyệt đối theo `unique_rbd_sequence_id` (tránh `63,6%–72,2%` rò rỉ trùng lặp) và dùng `Single-Linkage 80%` kèm kiểm toán đảo nhãn nội nhánh thay cho `Random` hoặc `Complete-Linkage` (vốn vi phạm ngưỡng tương đồng tới `55,3%`).
2. **Bảo toàn ngữ nghĩa nhãn chặt (`DEC-07`):** Duy trì `consensus_strict` làm tập chính, không gộp ngầm trypsin-conflict và cấm tuyệt đối gán `NA → 0`; trình bày phân tầng `multi_measurement (n≥2)` và `untreated_diagnostic` như kiểm định độ nhạy minh bạch.
3. **Hiệu chỉnh xác suất trong fold bằng Platt Sigmoid đơn điệu ($a \ge 0,05, \lambda = 0,01$):** Áp dụng mặc định trên các mô hình huấn luyện với trọng số cân bằng lớp (hoặc dùng huấn luyện `unweighted` + Platt) để giảm có ý nghĩa `ECE`, `Brier`, `NLL` và cải thiện `MCC` dưới dịch chuyển OOD; tránh `Isotonic` và tránh dò ngưỡng inner-OOF trên cỡ mẫu nhỏ.
4. **Cơ chế dự đoán chọn lọc kết hợp (`Combined Platt + Homology`):** Báo cáo đường cong Risk–Coverage & `AURC/E-AURC` bên cạnh `PR-AUC`, `MCC`, `Brier`, `ECE` — kết hợp độ bất định hậu hiệu chỉnh và khoảng cách trình tự để vừa lọc ranh giới gần họ vừa cảnh báo ngoại suy ngoài chi.
5. **Báo cáo tách biệt hai chế độ thụ thể (`hACE2` vs `hDPP4`) và bài kiểm tra đặc hiệu ngoài nhánh (`Non-Merbeco Specificity`):** Phản ánh trung thực giới hạn dữ liệu và tránh khái quát hóa sai lệch từ một thụ thể sang toàn họ *Coronaviridae*.

---

## 6. Danh mục Hiện vật Giai đoạn 6, SHA-256 & Lệnh Tái tạo

| Thành phần | Đường dẫn tệp chuẩn | Tiền tố SHA-256 (16 ký tự) | Vai trò |
|---|---|---|---|
| Cấu hình tiền đăng ký 6.1 | [config_phase6_v1.1.yaml](../src/ablation/config_phase6_v1.1.yaml) | `0947e6727e59f1d9` | Khóa toàn bộ tham số, lưới ablation và SHA-256 đầu vào GĐ 2–5 |
| Lõi chống rò rỉ 6.1 | [common.py](../src/ablation/common.py) | `6a9473b5d9fb4bbe` | Platt/Temp/Isotonic trong fold, Woodbury OOD scorer, tie-safe AURC |
| Script hiệu chỉnh 6.2A | [calibration.py](../src/ablation/calibration.py) | `943a0c4074c48877` | Hiệu chỉnh xác suất & chọn ngưỡng cho `22` mô hình × `79` fold |
| Script abstention 6.2B | [uncertainty_abstention.py](../src/ablation/uncertainty_abstention.py) | `3383bcccec180883` | `6` thước đo độ bất định, đường cong Risk–Coverage & AURC/E-AURC |
| Script độ nhạy & ablation 6.3 | [sensitivity_and_ablations.py](../src/ablation/sensitivity_and_ablations.py) | `f786b9e4c476afa9` | `4` cụm thực nghiệm A1–A4 (identity/linkage, QC/DEC-07, dup, imbalance/PCA/L2) |
| Script tổng hợp & hình 6.4 | [consolidate_and_plot.py](../src/ablation/consolidate_and_plot.py) | `78d9df8f550bee44` | Hợp nhất `ablation_results.csv`, kiểm định Wilcoxon/BH-FDR, Hình 5–6 |
| **Sản phẩm chính Timeline** | [ablation_results.csv](ablation_results.csv) | `7c34463dfa1caccc` | Bảng chuẩn hợp nhất **`9.581` dòng** toàn bộ GĐ 6 |
| Dự đoán hiệu chỉnh 6.2A | [calibration_predictions_v1.1.csv](ablation/calibration_predictions_v1.1.csv) | `fafc159e5fe2612e` | `41.292` dòng dự đoán hiệu chỉnh (khớp GĐ 4 `max |Δp| = 0,000e+00`) |
| Bảng kết quả hiệu chỉnh 6.2A | [calibration_results_v1.1.csv](ablation/calibration_results_v1.1.csv) | `9d0a72603267324b` | `1.848` dòng OOF calibration + Bootstrap 95% CI |
| Bảng Risk–Coverage 6.2B | [abstention_risk_coverage_v1.1.csv](ablation/abstention_risk_coverage_v1.1.csv) | `fb87f044c2199f60` | `10.584` dòng đường cong chọn lọc & AURC/E-AURC |
| Bảng độ nhạy A1–A4 (6.3) | [sensitivity_ablations_v1.1.csv](ablation/sensitivity_ablations_v1.1.csv) | `0db8b31e181e4999` | `677` dòng thực nghiệm A1–A4 (kèm ghi nhận `FALSE` cho cấu hình bất khả thi) |
| Chẩn đoán cấu trúc 6.3 | [ablation_structural_diagnostics_v1.1.json](ablation/ablation_structural_diagnostics_v1.1.json) | `0078a355f18ebbef` | Thống kê cụm, đảo nhãn clade, tỷ lệ rò rỉ duplicate & `NA` |
| Bảng kiểm định thống kê 6.4 | [ablation_statistical_tests_v1.1.csv](ablation/ablation_statistical_tests_v1.1.csv) | `202c8e126ab380c5` | **`763` kiểm định Wilcoxon + BH-FDR** (`189` đạt `q < 0,05` theo họ) |
| Hình 5 (PNG / PDF) | [fig5_calibration_and_abstention_v1.1.png](figures/fig5_calibration_and_abstention_v1.1.png) / [PDF](figures/fig5_calibration_and_abstention_v1.1.pdf) | `e1179f6dd92d0919` / `d6aa299848507b9c` | Hiệu chỉnh xác suất trong fold & đường cong Risk–Coverage / AURC |
| Hình 6 (PNG / PDF) | [fig6_sensitivity_and_ablations_v1.1.png](figures/fig6_sensitivity_and_ablations_v1.1.png) / [PDF](figures/fig6_sensitivity_and_ablations_v1.1.pdf) | `5a4539b407307c09` / `313d82760ce7a409` | Độ nhạy ngưỡng/linkage, `DEC-07`, rò rỉ duplicate `DEC-09` & imbalance/PCA/L2 |
| Master manifest Gate 4 | [phase6_ablation_manifest_v1.1.json](ablation/phase6_ablation_manifest_v1.1.json) | Khóa toàn bộ GĐ 6 | Môi trường, cờ tuân thủ & toàn bộ SHA-256 đầu vào/mã nguồn/đầu ra |

### Lệnh tái tạo toàn bộ Giai đoạn 6 (Windows PowerShell)

```powershell
$env:OMP_NUM_THREADS="1"; $env:OPENBLAS_NUM_THREADS="1"; $env:MKL_NUM_THREADS="1"; $env:NUMEXPR_NUM_THREADS="1"; $env:PYTHONIOENCODING="utf-8"
python -m src.ablation.calibration --workers 3 --allow-overwrite
python -m src.ablation.uncertainty_abstention --allow-overwrite
python -m src.ablation.sensitivity_and_ablations --allow-overwrite
python -m src.ablation.consolidate_and_plot --allow-overwrite
python -m unittest discover -s tests -v
```
