# Hồ sơ Bàn giao Giai đoạn 1 & Nghiệm thu Gate 1 (Phase 1 Handover)

- **Phiên bản:** `v1.1` (Gate 1 Approved)
- **Ngày bàn giao:** `2026-12-25` (Phê duyệt Gate 1: `2026-12-25`)
- **Thư mục chuẩn dự án:** `d:\26_27\virus_coV`
- **Trạng thái Gate 1:** `APPROVED (2026-12-25)` *(Toàn bộ 12/12 quyết định `DEC-01`–`DEC-12` đã khóa; sẵn sàng bước vào Read-only Audit đầu GĐ 2)*

---

## 1. Tóm tắt Câu hỏi Nghiên cứu & Phạm vi Đã Khóa

- **Đề tài:** *Đánh giá hồi cứu độ tổng quát hóa và rò rỉ dữ liệu của các mô hình AI trên bộ dữ liệu RBD thuộc họ Coronaviridae có nhãn tương tác thụ thể người (`hACE2`, `hDPP4`) được công bố trong tài liệu thực nghiệm.*
- **Câu hỏi nghiên cứu trọng tâm (căn cứ từ 4 Research Gaps trong [literature_matrix.md](literature_matrix.md)):**
  1. Khi tổng hợp một bộ benchmark hồi cứu có truy xuất nguồn chặt chẽ cho các trình tự RBD tự nhiên trên toàn họ *Coronaviridae* (bao gồm cả các nhánh *Merbecovirus* tiến hóa hội tụ sử dụng `hACE2` được công bố giai đoạn 2022–2025 và *Alphacoronavirus* HCoV-NL63), hiệu năng của các mô hình cơ sở (classical ML & pLM embeddings) thay đổi như thế nào giữa 4 giao thức chia tập (**Random**, **Sequence-similarity**, **Temporal**, **Clade-held-out**)?
  2. Mức độ trùng lặp/tương đồng với cơ sở dữ liệu tham chiếu (*reference-database similarity / potential exposure proxy*), sự không đồng nhất giữa các nhóm assay (*biochemical binding* vs *functional entry*), và khác biệt cấu trúc RBD xuyên chi ảnh hưởng ra sao đến độ tin cậy, calibration và sai số phân tầng của mô hình?
- **Giới hạn an toàn & diễn giải bắt buộc (`DEC-02`):** Nghiên cứu chỉ thực hiện đánh giá hồi cứu trên các bản ghi có bằng chứng thực nghiệm đã công bố; **không** dùng pipeline để sàng lọc/xếp hạng trình tự chưa đặc trưng, không đề xuất đột biến/tối ưu trình tự, và không suy diễn kết quả benchmark thành kết luận nguy cơ dịch tễ hay khả năng lây truyền.

---

## 2. Danh mục Sản phẩm Bàn giao GĐ 1

| Tệp bàn giao | Phiên bản | Nội dung chính | Đường dẫn |
|---|---|---|---|
| Ma trận tài liệu | `v1.0` | 42 công trình đã kiểm chứng DOI/PMID (26 wet-lab/cấu trúc tự nhiên, 3 DMS tách riêng, 6 AI/ML liên quan, 7 phương pháp luận split/leakage/pLM) và 4 Research Gaps. | [docs/literature_matrix.md](literature_matrix.md) |
| Kiểm kê nguồn dữ liệu | `v1.0` | 16 nhóm nguồn wet-lab (`SRC-W01`–`SRC-W16`, ánh xạ 26/26 bài wet-lab + 1 ứng viên đối chứng âm tính `LIT-N01`), 6 kho dữ liệu chuẩn (`DB-01`–`DB-06`), mốc tham chiếu tọa độ RBD, chính sách bản quyền (GISAID / CC BY-NC-ND 4.0) và bản đồ rủi ro. | [docs/data_sources_inventory.md](data_sources_inventory.md) |
| Nhật ký quyết định | `v1.1` | 12 quyết định khoa học và kỹ thuật (`DEC-01`–`DEC-12`), toàn bộ `12/12` đã khóa (`6 LOCKED (User Confirmed)` + `6 LOCKED (Gate 1 Approved)`). | [docs/decisions_log.md](decisions_log.md) |
| Hồ sơ bàn giao Gate 1 | `v1.1` | Bản tổng hợp chuẩn (đã duyệt Gate 1) để GĐ 2 đọc và kế thừa trực tiếp trong lượt Read-only Audit. | [docs/phase1_handover.md](phase1_handover.md) |

> **Xác nhận không ước đoán số lượng mẫu:** Không có số liệu ước đoán nào được sử dụng làm số mẫu xác nhận. Toàn bộ 16 nguồn trong `data_sources_inventory.md` mang trạng thái `PENDING_EXTRACTION` và sẽ được kiểm đếm từ tệp gốc thực tế tại GĐ 2.

---

## 3. Đặc tả Kỹ thuật Bàn giao cho GĐ 2 (Kế thừa Bắt buộc)

### 3.1. Tiêu chí Đưa vào / Loại ra (Inclusion & Exclusion Criteria)

| Tiêu chí | Đưa vào tập chính (`ACCEPTED` khi đạt QC) | Loại ra / Tách riêng (`QUARANTINED` hoặc `REVIEW`) |
|---|---|---|
| **Phân loại virus** | Trình tự tự nhiên thuộc họ *Coronaviridae* (*Sarbecovirus*, *Merbecovirus*, *Alphacoronavirus*, hoặc nhánh khác có phép đo trực tiếp) (`DEC-03`). | Trình tự không thuộc *Coronaviridae* hoặc không xác định được danh tính/nguồn trình tự. |
| **Nguồn gốc trình tự** | Trình tự tự nhiên / wild-type isolate có accession công khai (GenBank/RefSeq/UniProt/PDB) hoặc trình tự construct tự nhiên công bố rõ ràng trong phụ lục bài báo. | **Loại khỏi tập chính (`DEC-04`):** Thư viện DMS (`LIT-D01`–`LIT-D03`), trình tự tổ tiên tái tạo (*ancestral reconstructions*, vd. trong `LIT-S09`), đột biến điểm nhân tạo (vd. NeoCoV `T510F` trong `LIT-M06`), construct chimeric nhân tạo không phản ánh chuỗi RBD tự nhiên. |
| **Thụ thể mục tiêu** | Phép đo thực nghiệm trực tiếp với **`hACE2` (`Q9BYF1`)** hoặc **`hDPP4` (`P27487`)** (*Homo sapiens*). | Phép đo **chỉ** thực hiện trên thụ thể loài động vật khác (bat ACE2, civet ACE2, mouse ACE2, camel DPP4...) → **không dùng** để gán nhãn `binds_hACE2`/`binds_hDPP4` (giữ `NA` nếu không có phép đo trên thụ thể người). |
| **Bằng chứng thực nghiệm** | Có kết quả dương tính (`1`) hoặc âm tính (`0`) từ bài báo bình duyệt đã kiểm chứng theo nhóm **biochemical binding** hoặc **functional entry** (`DEC-06`, `DEC-07`). | Chỉ có dự đoán tính toán/docking, chỉ có trình tự giám sát không thử nghiệm (`LIT-A04` nếu thiếu phép đo), hoặc chỉ suy đoán từ quan hệ phân loại → gán `NA` / loại khỏi tập có nhãn. |
| **Chất lượng trình tự & tọa độ RBD** | Ký tự amino acid hợp lệ 100%, không chứa ký tự stop `*` hoặc `X` trong vùng RBD, khớp hệ mốc cấu trúc của nhánh (`DEC-08`, `DEC-09`). | Chuỗi rỗng, cắt cụt mất lõi RBD, chứa ký tự mơ hồ/không hợp lệ, hoặc xung đột tọa độ/annotation → gắn cờ `REVIEW` hoặc `QUARANTINED`, **không tự cắt đoán**. |
| **Xung đột nhãn** | Các phép đo nhất quán theo `DEC-07`. | Mâu thuẫn nhãn giữa các assay hoặc bài báo → gắn trạng thái `CONFLICT`/`REVIEW`, lưu nguyên trong `wetlab_measurements.csv` và `review_records.csv`, không ép gán `1` hoặc `0`. |
| **Bản quyền tái phân phối** | Trình tự có nguồn mở (GenBank/RefSeq/UniProt/PDB/phụ lục mở). | Trình tự độc quyền chỉ có trên **GISAID** (`DEC-10`) không đưa vào gói phân phối mở; nguồn `CC BY-NC-ND 4.0` (`SRC-W11`) chỉ trích xuất số liệu sự kiện kèm DOI, không phân phối lại tệp phụ lục chỉnh sửa. |

### 3.2. Tóm tắt Hệ mốc Tọa độ RBD (`DEC-08`)

| Nhóm phân loại | Reference Anchor | Accession / PDB | Biên RBD tham chiếu (Spike gốc) | Chữ ký miền kiểm tra chéo |
|---|---|---|---|---|
| *Sarbecovirus* (Clade 1b) | SARS-CoV-2 Wuhan-Hu-1 | `YP_009724390.1` / `P0DTC2` / `6M0J` | `319–541` (223 aa; RBM `438–506`) | `PF09408` / `IPR018548` |
| *Sarbecovirus* (Clade 1a & 2/3) | SARS-CoV-1 Tor2 | `NP_828851.1` / `P59594` / `2AJF` | `306–527` (222 aa; chấp nhận deletion tự nhiên RBM) | `PF09408` / `IPR018548` |
| *Merbecovirus* | MERS-CoV EMC/2012 (+ mốc nội nhánh) | `YP_009047204.1` / `K9N5Q8` / `4KR0` (`4QZV`, `7WPO`, `9C6O`, `9D32`, `9JJ6`) | `367–606` (lõi tinh thể `377–588`; đối chiếu thêm mốc nội nhánh) | `PF09408` / `IPR018548` |
| *Alphacoronavirus* | HCoV-NL63 (+ đối chứng HCoV-229E) | `YP_003767.1` / `Q6Q1S2` / `3KBH` (`NP_073551.1` / `P15423`) | `481–616` (nếp gấp β-sandwich, ~136 aa) | `PF01600` (`IPR002551`), `PF19209` (`IPR043607`) — **không có `PF09408`** |

### 3.3. Ngữ nghĩa Nhãn & Quy ước Phân tầng Assay (`DEC-06`, `DEC-07`)

- **Bảng dữ liệu đo thô (`data/processed/wetlab_measurements.csv`):** 1 dòng = 1 phép đo thực nghiệm cụ thể `(record_id, source_id, target_receptor, assay_category, assay_method, construct_type, experimental_conditions, quantitative_value, unit, reported_call, threshold_as_reported)`.
- **Bảng chuẩn hóa phục vụ benchmark (`data/processed/coronaviridae_rbd_benchmark_v1.0.csv`):** 1 dòng = 1 chuỗi RBD duy nhất (`unique_rbd_sequence_id`), ánh xạ tới toàn bộ nguồn/bản sao qua `duplicate_mapping.csv`. Hai cột nhãn đích `binds_hACE2` và `binds_hDPP4` nhận giá trị thuộc tập `{1, 0, NA, CONFLICT}`:
  - Tập đánh giá chính (`ACCEPTED`) chỉ lấy bản ghi có ít nhất 1 nhãn đích thuộc `{1, 0}` (và không rơi vào `CONFLICT` ở nhãn đang đánh giá).
  - Trong trường hợp một bản ghi chỉ được đo trên `hACE2` mà chưa đo trên `hDPP4`, giữ `binds_hDPP4 = NA` (tuyệt đối không điền `0`), và ngược lại.

### 3.4. Quy ước Phiên bản (`DEC-11`)

- Dữ liệu thô: `data/raw/<source_id>_<YYYYMMDD>/` (chỉ đọc, bất biến, lưu `sha256` trong `source_manifest.csv`).
- Dữ liệu xử lý & split: hậu tố `_v<major>.<minor>` (bắt đầu từ `v1.0`, vd. `coronaviridae_rbd_benchmark_v1.0.csv`).
- Tài liệu và quyết định: cập nhật tăng phiên bản và ghi lịch sử vào [decisions_log.md](decisions_log.md).

---

## 4. Checklist Nghiệm thu Gate 1 (Dành cho Người nghiên cứu)

Trước khi bắt đầu lượt **Read-only Audit đầu GĐ 2** (Mục 7 của [research_timeline_revised.md](../research_timeline_revised.md)), vui lòng kiểm tra và xác nhận:

- [x] **Phạm vi & nguồn gốc (`DEC-01`–`DEC-04`):** Đồng ý với thư mục `d:\26_27\virus_coV`, phạm vi toàn họ *Coronaviridae*, loại trừ DMS/ancestral/engineered mutants khỏi tập chính và giới hạn an toàn sinh học hồi cứu.
- [x] **Danh sách nguồn (`DEC-05`):** Đồng ý với 15 nhóm nguồn chính `SRC-W01`–`SRC-W15` và giữ `SRC-W16` (`LIT-N01`, Jiang 2024) ở trạng thái kiểm chứng bảng gốc tại GĐ 2.
- [x] **Quy tắc nhãn & đối soát đa assay (`DEC-06`, `DEC-07`):** Đồng ý giữ tách biệt `wetlab_measurements.csv`, dùng quy tắc đồng thuận chặt cho nhãn chính (`1` / `0` / `NA` / `CONFLICT`), và đưa các trường hợp bất đồng vào `review_records.csv` thay vì tự gộp.
- [x] **Hệ mốc tọa độ RBD & tiêu chí QC (`DEC-08`, `DEC-09`):** Đồng ý dùng 4 hệ mốc cấu trúc riêng theo nhánh (*Sarbecovirus* 1b, *Sarbecovirus* 1a/2/3, *Merbecovirus*, *Alphacoronavirus*), ngưỡng QC chặt cho tập `ACCEPTED`, và gắn cờ `is_sars2_variant` để kiểm soát rò rỉ nội loài.
- [x] **Quản trị bản quyền & phiên bản (`DEC-10`–`DEC-12`):** Đồng ý chính sách cấm tái phân phối dữ liệu GISAID/nguồn ND, quy ước phiên bản `v1.0`, và thuật ngữ trung tính `potential exposure proxy` ở GĐ 3.

---

## 5. Khuyến nghị Bước Tiếp theo (Khi Gate 1 Được Phê duyệt)

1. Cập nhật trạng thái các quyết định `PROPOSED_FOR_GATE1` trong [decisions_log.md](decisions_log.md) thành `LOCKED (Gate 1 Approved)` và ghi ngày phê duyệt (hoặc điều chỉnh nếu bạn có yêu cầu sửa đổi).
2. Khởi chạy lượt **READ-ONLY Audit đầu GĐ 2** (theo Mục 7 của [research_timeline_revised.md](../research_timeline_revised.md)) để lập kế hoạch checkpoint chi tiết cho GĐ 2 (thiết lập cấu trúc `data/` + `src/curation/` + `tests/curation/`, kiểm tra môi trường Python/gói cần dùng trước khi xin phép cài đặt hoặc tải tệp gốc từ `SRC-W01`–`SRC-W16`).
