# MASTER TIMELINE 12 TUẦN — BẢN CHUẨN HÓA ĐỂ TRIỂN KHAI VỚI AI AGENT

**Phiên bản:** 2.0  
**Đề tài:** *Đánh giá hồi cứu độ tổng quát hóa và rò rỉ dữ liệu của các mô hình AI trên bộ dữ liệu RBD thuộc họ Coronaviridae có nhãn tương tác thụ thể người được công bố trong tài liệu thực nghiệm.*  
**Phạm vi nhãn nghiên cứu:** `hACE2` và `hDPP4`, chỉ khi có kết quả thực nghiệm đã công bố và có thể truy xuất nguồn.  
**Thời lượng dự kiến:** 12 tuần, khoảng 240 giờ nghiên cứu tập trung.  
**Môi trường:** Local là nguồn dữ liệu và mã nguồn chuẩn; Kaggle chỉ là môi trường tính toán phụ khi cần.

> **Lưu ý về phạm vi:** Đây là nghiên cứu tin sinh học hồi cứu, tập trung vào chất lượng dữ liệu, tính hợp lệ của nhãn, đánh giá thống kê và kiểm tra rò rỉ trên các bản ghi đã được mô tả trong tài liệu khoa học. Không sử dụng pipeline để sàng lọc, xếp hạng hoặc dự đoán khả năng sử dụng thụ thể của các trình tự virus chưa được đặc trưng thực nghiệm; không thiết kế, tối ưu, tạo mới hoặc đề xuất biến đổi trình tự virus; không đưa ra hướng dẫn làm tăng khả năng gắn thụ thể, mở rộng vật chủ hay khả năng lây nhiễm.

---

## 0. Quy tắc vận hành với AI Agent

Phần này là quy tắc bắt buộc khi dùng Antigravity hoặc AI coding agent khác. Mục tiêu là giảm lỗi do yêu cầu quá rộng, tránh thay đổi ngoài ý muốn và giúp truy vết lỗi thực thi.

### 0.1. Nguyên tắc thực thi

1. **Một yêu cầu — một phạm vi:** Chỉ thực hiện giai đoạn hoặc checkpoint được yêu cầu trong lượt hiện tại. Không tự động triển khai toàn bộ roadmap.
2. **Audit trước, sửa sau:** Lượt đầu tiên chỉ đọc repository và tài liệu liên quan; không sửa, xóa, di chuyển hoặc ghi đè tệp.
3. **Kế thừa GĐ 1:** Không tự đổi đối tượng nghiên cứu, nguồn nhãn, định nghĩa RBD, tiêu chí đưa vào/loại ra hoặc quy ước tọa độ đã được người nghiên cứu chốt ở GĐ 1.
4. **Không tự suy diễn dữ liệu:** Thiếu nguồn, thiếu tọa độ, thiếu đơn vị, thiếu điều kiện assay hoặc thiếu bằng chứng thì đánh dấu `REVIEW`/`UNKNOWN`; không tự điền.
5. **Bảo toàn dữ liệu gốc:** Không chỉnh sửa trực tiếp `data/raw/`. Mọi sản phẩm xử lý phải ghi sang thư mục đầu ra mới có version.
6. **Không thực hiện thao tác phá hủy:** Không xóa dữ liệu, reset repository, ghi đè file hiện có, thay đổi hàng loạt hoặc chạy lệnh dọn dẹp rủi ro nếu chưa có chấp thuận rõ ràng.
7. **Không cài đặt tự động:** Trước khi cài package, tải database lớn hoặc thay đổi môi trường, báo tên gói, dung lượng/ảnh hưởng dự kiến và chờ người dùng đồng ý.
8. **Xử lý dữ liệu theo script:** Không đưa toàn bộ FASTA/CSV lớn vào ngữ cảnh hội thoại. Viết script có log, chạy trên file local và chỉ hiển thị thống kê cần thiết.
9. **Bằng chứng trước kết luận:** Mọi con số trong báo cáo phải được tính từ dữ liệu thực tế và kèm đường dẫn/log tạo ra nó.
10. **Dừng khi thiếu điều kiện:** Nếu thiếu quyết định khoa học hoặc dữ liệu cần thiết, báo rõ blocker và dừng tại checkpoint đó.

### 0.2. Quy trình cho mỗi checkpoint

- **Bước A — Inspect:** Xác định file đầu vào, cấu trúc dữ liệu và trạng thái hiện tại.
- **Bước B — Plan:** Liệt kê file dự kiến tạo/sửa, lệnh dự kiến chạy và tiêu chí nghiệm thu.
- **Bước C — Implement:** Chỉ thay đổi các file đã nêu trong kế hoạch.
- **Bước D — Validate:** Chạy kiểm thử phù hợp; kiểm tra đầu ra và log thực tế.
- **Bước E — Report:** Tóm tắt việc hoàn thành, file đã thay đổi, lệnh đã chạy, kết quả kiểm thử và việc còn tồn đọng.
- **Bước F — Stop:** Kết thúc lượt sau báo cáo. Không tự chuyển sang checkpoint tiếp theo nếu chưa được yêu cầu.

### 0.3. Khi Agent gặp lỗi

Nếu hiển thị `Agent execution terminated due to error`, `Unknown error` hoặc mã lỗi tương tự:

- Không lặp lại cùng một tác vụ lớn nhiều lần.
- Ghi lại Error ID, thời điểm, model đang dùng và bước cuối cùng đã hoàn thành.
- Thử lại bằng một yêu cầu nhỏ chỉ đọc, chẳng hạn: “Chỉ kiểm tra file X và báo các cột hiện có; không sửa file, không chạy lệnh ngoài.”
- Nếu tác vụ nhỏ vẫn lỗi, dừng chỉnh sửa nội dung và kiểm tra log/phiên bản ứng dụng/kết nối hoặc báo lỗi cho nhà cung cấp.
- Không xóa cache, repository hay dữ liệu nghiên cứu chỉ dựa trên thông báo lỗi chung.

> **Không có prompt nào bảo đảm Agent sẽ không gặp lỗi runtime hoặc lỗi dịch vụ.** Các quy tắc trên giúp giới hạn phạm vi lỗi, tăng khả năng chẩn đoán và giảm rủi ro Agent thực hiện quá nhiều việc trong một lượt.

---

## 1. Mục tiêu và nguyên tắc khoa học

### 1.1. Mục tiêu tổng thể

Xây dựng một benchmark hồi cứu có nguồn gốc rõ ràng từ các chuỗi RBD và các kết quả thực nghiệm đã công bố, sau đó đánh giá mức độ tổng quát hóa và ảnh hưởng của rò rỉ dữ liệu trong các giao thức chia tập khác nhau.

### 1.2. Nguyên tắc về nhãn

- `binds_hACE2` và `binds_hDPP4` chỉ được gán khi có bằng chứng thực nghiệm phù hợp với định nghĩa endpoint đã khóa ở GĐ 1.
- `1` = có kết quả dương tính theo tiêu chí assay đã công bố.
- `0` = có kết quả âm tính theo tiêu chí assay đã công bố; không được suy ra `0` chỉ vì không tìm thấy báo cáo dương tính.
- `NA`/`UNKNOWN` = chưa được đo, không đủ thông tin hoặc không thể ánh xạ chắc chắn.
- Không gộp các assay, endpoint, đơn vị hoặc điều kiện thí nghiệm khác nhau nếu chưa có quy tắc chuẩn hóa được biện minh.
- Một trình tự có thể liên quan đến nhiều phép đo thực nghiệm. Không mặc định gộp các phép đo thành một nhãn duy nhất.

### 1.3. Nguyên tắc diễn giải mô hình

- Chỉ đánh giá hồi cứu trên các bản ghi có nhãn thực nghiệm đã công bố.
- Không chạy pipeline trên trình tự chưa được đặc trưng nhằm sàng lọc hoặc xếp hạng ứng viên virus.
- Không công bố đầu ra theo kiểu dự báo nguy cơ cho từng trình tự chưa biết.
- Không diễn giải điểm mô hình thành bằng chứng thực nghiệm hoặc kết luận về khả năng lây truyền, mở rộng vật chủ hay nguy cơ dịch tễ.
- Kết quả phải được trình bày như kết quả benchmark có giới hạn, không phải công cụ đánh giá nguy cơ sinh học.

---

## 2. Sơ đồ quy trình tổng thể

```mermaid
flowchart TD
    G1["GĐ 1 - Tuần 1: Rà soát tài liệu và kiểm kê nguồn"] --> Q1{"Gate 1: Phạm vi, nguồn và endpoint đã được xác nhận?"}
    Q1 -- "Đạt" --> G2["GĐ 2 - Tuần 2-3: Curate dữ liệu và kiểm định chất lượng"]
    Q1 -- "Chưa đạt" --> G1
    G2 --> Q2{"Gate 2: Provenance, annotation và QC đạt yêu cầu?"}
    Q2 -- "Đạt" --> G3["GĐ 3 - Tuần 4: Thiết kế split và audit leakage"]
    Q2 -- "Chưa đạt" --> G2
    G3 --> Q3{"Gate 3: Split được kiểm tra độc lập?"}
    Q3 -- "Đạt" --> G4["GĐ 4 - Tuần 5-6: Benchmark hồi cứu"]
    Q3 -- "Chưa đạt" --> G3
    G4 --> G5["GĐ 5 - Tuần 7: Error analysis và phân tích độ tin cậy"]
    G5 --> G6["GĐ 6 - Tuần 8: Cải tiến phương pháp đánh giá và ablation"]
    G6 --> Q4{"Gate 4: Kết quả tái lập và thống kê đủ tin cậy?"}
    Q4 -- "Đạt" --> G7["GĐ 7 - Tuần 9-10: Đóng gói và viết bản thảo"]
    G7 --> G8["GĐ 8 - Tuần 11-12: Phản biện và chuẩn bị nộp"]
```

---

## 3. Phân bổ thời gian và môi trường

**Quỹ thời gian:** khoảng 20 giờ/tuần, tổng khoảng 240 giờ trong 12 tuần. Đây là kế hoạch tham chiếu, không phải cam kết hoàn thành bất kể chất lượng dữ liệu.

| Chặng | Giai đoạn | Thời lượng | Nơi chạy chính | Trọng tâm nghiệm thu |
|---|---|---:|---|---|
| A — Nền móng & dữ liệu | GĐ 1: Rà soát tài liệu, kiểm kê dữ liệu | Tuần 1 (~20h) | Local | Chốt research gap, nguồn và endpoint wet-lab |
| A — Nền móng & dữ liệu | GĐ 2: Thu thập, chuẩn hóa RBD và làm sạch | Tuần 2–3 (~40h) | Local | Curated Dataset có provenance và QC |
| A — Nền móng & dữ liệu | GĐ 3: Thiết kế split và audit leakage | Tuần 4 (~20h) | Local + Kaggle nếu cần | Split có thể tái lập, kiểm tra độc lập |
| B — Thực nghiệm & khám phá | GĐ 4: Baselines và benchmark mô hình | Tuần 5–6 (~40h) | Local + Kaggle GPU nếu cần | Metrics công bằng, seed và log rõ ràng |
| B — Thực nghiệm & khám phá | GĐ 5: Phân tích lỗi và độ tin cậy | Tuần 7 (~20h) | Local | Giải thích giới hạn dữ liệu/mô hình |
| B — Thực nghiệm & khám phá | GĐ 6: Cải tiến phương pháp và ablation | Tuần 8 (~20h) | Local + Kaggle GPU nếu cần | Cải thiện quy trình đánh giá, kiểm định thống kê |
| C — Xuất bản | GĐ 7: Đóng gói và viết bản thảo | Tuần 9–10 (~40h) | Local + GitHub/Zenodo | Reproducibility và IMRaD |
| C — Xuất bản | GĐ 8: Phản biện và chuẩn bị nộp | Tuần 11–12 (~40h) | Local | Tính hợp lệ, tuân thủ và lựa chọn nơi nộp |

### 3.1. Local là nguồn chuẩn

Thư mục dự án dự kiến: `D:\26_27\paper_virus`.

Local giữ bản chuẩn của mã nguồn, dữ liệu gốc, dữ liệu đã xử lý, split, kết quả và bản thảo. Agent phải xác nhận đường dẫn thực tế tồn tại trước khi thao tác; không tự tạo một project mới ở vị trí khác.

### 3.2. Kaggle là môi trường tính toán phụ

- Chỉ tải lên bản dữ liệu đã được kiểm tra và phiên bản hóa.
- Không tự chia lại train/validation/test trên Kaggle nếu split đã được khóa tại Local.
- Ghi lại phiên bản dataset, notebook, package và cấu hình chạy.
- GPU, thời lượng sử dụng, dung lượng ổ đĩa và quota phải được kiểm tra tại thời điểm chạy; không giả định quota cố định hoặc chắc chắn có T4×2/P100.
- Chỉ tải kết quả và log cần thiết về Local; không để Kaggle trở thành nguồn dữ liệu chuẩn thứ hai.

---

## 4. Chi tiết 8 giai đoạn

### GĐ 1 — Tuần 1: Rà soát tài liệu và kiểm kê nguồn dữ liệu

**Trạng thái:** Đã hoàn thành theo xác nhận của người nghiên cứu. Agent chỉ đọc lại các tài liệu bàn giao khi cần, không tự viết lại quyết định đã khóa.

**Mục tiêu:** Lập căn cứ tài liệu cho câu hỏi nghiên cứu, kiểm kê nguồn dữ liệu và xác nhận endpoint thực nghiệm.

**Sản phẩm cần có:**

- `docs/literature_matrix.md` hoặc `.xlsx`
- `docs/data_sources_inventory.md`
- Bản ghi quyết định phạm vi, định nghĩa nhãn, tiêu chí đưa vào/loại ra và quy ước phiên bản.

**Gate 1:** Nguồn dữ liệu và endpoint phải được xác định bằng tài liệu có thể truy xuất. Không dùng số lượng mẫu dự kiến như số lượng đã xác nhận.

---

### GĐ 2 — Tuần 2–3: Thu thập, chuẩn hóa RBD và làm sạch dữ liệu

**Mục tiêu:** Tạo Curated Dataset hồi cứu, trong đó mỗi bản ghi có nguồn gốc, annotation, thông tin tọa độ và trạng thái QC có thể kiểm tra.

#### Tuần 2 — Thu thập và ánh xạ bản ghi gốc

- Kế thừa danh sách nguồn và phạm vi đã chốt ở GĐ 1.
- Thu thập các bản ghi trình tự và dữ liệu bổ sung đã được công bố từ nguồn phù hợp, ví dụ NCBI, UniProt, PDB và supplementary files của bài báo.
- Lưu riêng dữ liệu gốc; không sửa nội dung file tải về.
- Lưu các trường phù hợp với nguồn: `virus_name`, `accession_id`, `subgenus_or_clade`, `host_source_as_reported`, `collection_year`, `assay_type`, `source_doi`, `source_url`, `retrieval_date`, `record_version`.
- Ghi rõ trường nào không có trong nguồn. Không suy đoán host, clade, năm thu thập hoặc DOI.

#### Tuần 2 — Chuẩn hóa và kiểm tra annotation RBD

- Sử dụng định nghĩa domain, reference record và quy ước tọa độ đã được xác nhận ở GĐ 1.
- Dùng annotation đáng tin cậy và đối chiếu trình tự để ghi nhận vùng được chú giải; công cụ alignment/domain annotation chỉ là phương tiện kiểm tra, không thay thế bằng chứng nguồn.
- Không giả định mọi coronavirus có cùng ranh giới RBD hoặc cùng độ dài RBD.
- Không dùng một khoảng residue cố định cho toàn bộ họ virus.
- Với mỗi bản ghi, giữ sequence gốc, reference ID, residue start/end, numbering convention, annotation source và trạng thái mapping.
- Nếu có insertion/deletion, construct không đầy đủ hoặc annotation xung đột, gắn cờ `REVIEW`; không tự cắt đoán.

#### Tuần 3 — QC trình tự và đối soát nhãn

- Kiểm tra chuỗi rỗng, ký tự amino acid không hợp lệ, ký tự mơ hồ, ký tự stop, gap và dấu hiệu trình tự bị cắt cụt.
- Dùng ngưỡng độ dài và tỷ lệ ký tự mơ hồ như quy tắc QC được khai báo trước; không áp dụng một ngưỡng duy nhất cho mọi clade khi chưa có căn cứ.
- Phân biệt bản ghi trùng nguồn, chuỗi giống hệt và phép đo thực nghiệm lặp lại.
- Với chuỗi trùng tuyệt đối, giữ mapping tới tất cả nguồn và phép đo; tạo bảng đại diện riêng cho mục đích split/modeling để tránh cùng sequence xuất hiện ở nhiều tập.
- Đối soát các phép đo wet-lab: endpoint, assay, đơn vị, construct, điều kiện và nguồn công bố.
- Nhãn âm tính chỉ được gán khi có phép đo âm tính theo tiêu chí assay; không được biến “chưa đo” thành `0`.
- Xung đột nhãn được giữ trong bảng raw measurements và gắn cờ để xem xét; không tự động lấy trung bình hoặc bỏ mẫu.

#### Cấu trúc đầu ra gợi ý

```text
data/
  raw/                         # Bản gốc, không chỉnh sửa
  intermediate/                # Bản trung gian có version
  processed/
    coronaviridae_rbd_benchmark_v1.csv
    coronaviridae_rbd_benchmark_v1.fasta
    sequence_metadata.csv
    wetlab_measurements.csv
    source_manifest.csv
    duplicate_mapping.csv
    review_records.csv
    excluded_records.csv
    curation_log.csv
    dataset_card.md
    data_dictionary.md
    quality_report.md

src/curation/
  inspect_sources.py
  validate_records.py
  validate_coordinates.py
  reconcile_measurements.py
  build_curated_dataset.py

tests/curation/
  test_sequence_integrity.py
  test_coordinate_mapping.py
  test_source_traceability.py
  test_label_semantics.py
  test_duplicate_mapping.py
```

**Trạng thái bản ghi:**

- `ACCEPTED`: đủ thông tin và vượt qua các kiểm tra đã định nghĩa.
- `REVIEW`: cần người nghiên cứu kiểm tra nguồn/annotation/assay.
- `QUARANTINED`: không đủ căn cứ sử dụng trong phân tích chính.

**Gate 2 — Điều kiện nghiệm thu:**

1. 100% nhãn dùng trong phân tích chính có nguồn wet-lab truy xuất được.
2. 100% sequence dùng trong phân tích chính có accession/source hoặc nguồn tương đương rõ ràng.
3. Mỗi sequence trích xuất có thông tin mapping và quy ước tọa độ; các trường hợp chưa xác minh bị loại khỏi tập `ACCEPTED`.
4. Không còn duplicate sequence bị phân tán giữa các split; mapping nguồn và phép đo lặp vẫn được bảo toàn.
5. Các bản ghi mâu thuẫn/chưa rõ không bị ép thành nhãn dương hoặc âm.
6. Báo cáo nêu rõ số mẫu thực tế, số mẫu bị loại và lý do; không đặt trước số lượng mong muốn.

---

### GĐ 3 — Tuần 4: Thiết kế split và kiểm tra leakage

**Mục tiêu:** Kiểm tra mức độ nhạy của kết quả benchmark với cách chia dữ liệu và quan hệ tương đồng giữa các sequence.

**Bốn kịch bản phân tích hồi cứu:**

1. **Random split:** baseline phân tầng khi số mẫu cho phép; nhóm theo sequence/construct trước khi chia để tránh bản sao hoặc phép đo lặp đi vào nhiều tập.
2. **Sequence-similarity split:** gom nhóm các chuỗi tương đồng bằng công cụ đã chọn; ngưỡng identity/coverage phải được định nghĩa rõ và báo cáo cùng phiên bản công cụ/tham số.
3. **Temporal split:** chỉ áp dụng khi có ngày công bố/thu thập đáng tin cậy và định nghĩa mốc thời gian được đăng ký trước.
4. **Clade-held-out split:** giữ lại một nhóm phân loại cho kiểm thử hồi cứu, nhưng chỉ sử dụng những bản ghi có nhãn thực nghiệm đã công bố. Không dùng kết quả để dự đoán hoặc xếp hạng các trình tự chưa được đặc trưng.

**Kiểm tra dữ liệu tiền huấn luyện:**

- Có thể đối chiếu sequence với các cơ sở dữ liệu tham chiếu công khai để đo mức tương đồng hoặc khả năng trùng lặp.
- Chỉ gọi là `pretraining leakage` khi có bằng chứng nguồn về tập dữ liệu tiền huấn luyện tương ứng. Nếu không, đặt tên trung tính như `reference-database similarity` hoặc `potential exposure proxy`.
- Không khẳng định UniRef50/UniRef90 là tập tiền huấn luyện chính xác của một model nếu tài liệu chính thức không xác nhận.

**Sản phẩm:** `src/splits/`, chỉ mục cố định trong `data/splits/`, báo cáo audit và file cấu hình split có version.

**Gate 3:** Không có cùng sequence/nhóm duplicate bị chia giữa train và test trái với giao thức; mọi split tái lập được; báo cáo số mẫu và hạn chế của từng split.

---

### GĐ 4 — Tuần 5–6: Baselines và benchmark mô hình

**Mục tiêu:** Đánh giá hồi cứu công bằng trên các bản ghi có nhãn thực nghiệm đã công bố.

- Xây dựng evaluator dùng cùng định nghĩa nhãn và cùng bộ test cho các mô hình so sánh.
- Chỉ số tham khảo: PR-AUC, Macro-F1, MCC, ROC-AUC; nêu rõ cách xử lý nhãn thiếu và lớp không đủ mẫu.
- Chạy lặp nhiều random seeds khi kích thước dữ liệu cho phép; báo cáo mean, standard deviation và khoảng tin cậy phù hợp.
- Baselines có thể gồm Logistic Regression, Random Forest, XGBoost và các mô hình sequence/embedding được lựa chọn phù hợp với nguồn lực.
- Mọi biến đổi dữ liệu/chuẩn hóa phải fit trên training fold, không fit trên toàn bộ dataset.
- Chỉ đánh giá các đầu ra trên tập kiểm thử có nhãn thực nghiệm đã công bố. Không dùng pipeline để sàng lọc sequence chưa biết hoặc tạo danh sách ứng viên virus.
- Ghi phiên bản model, checkpoint, tokenizer, prompt/configuration, seed, package và log.

**Sản phẩm:** `results/benchmark_raw_metrics.csv`, log chạy, cấu hình và báo cáo đánh giá.

**Gate:** Kết quả có thể tái lập; không có leakage từ preprocessing; không che giấu lần chạy thất bại hoặc chọn seed có lợi.

---

### GĐ 5 — Tuần 7: Phân tích lỗi và độ tin cậy

**Mục tiêu:** Giải thích giới hạn của benchmark bằng phân tích thống kê và phân tầng dữ liệu, không đưa ra kết luận sinh học vượt quá bằng chứng.

- Phân tích thay đổi metric qua các giao thức split.
- Kiểm tra mối liên hệ giữa độ tương đồng sequence với reference database và hiệu năng; gọi đúng đây là tương quan/quan sát, không tự kết luận nhân quả.
- Trực quan hóa embedding bằng UMAP/t-SNE cho mục đích mô tả; nêu rõ đây không phải bằng chứng trực tiếp về cơ chế sinh học.
- Phân tầng lỗi theo clade, nguồn dữ liệu, assay, chất lượng annotation và độ chắc chắn của nhãn khi số lượng mẫu đủ.
- Phân tích các trường hợp đã được mô tả trong tài liệu khoa học, ở mức tổng hợp và hồi cứu.
- Không suy luận residue hotspot, không đề xuất mutation, không lập bản đồ mục tiêu tương tác nhằm cải thiện khả năng gắn thụ thể.

**Sản phẩm:** `docs/key_findings.md`, biểu đồ và bảng phân tầng lỗi.

---

### GĐ 6 — Tuần 8: Cải tiến phương pháp đánh giá và ablation

**Mục tiêu:** Kiểm tra một cải tiến phương pháp có thể làm kết quả benchmark đáng tin cậy hơn.

Các hướng ưu tiên:

- Hiệu chỉnh xác suất và đánh giá calibration.
- Đánh giá độ bất định và abstention khi dữ liệu/nhãn không đủ chắc chắn.
- Kiểm tra độ nhạy với lựa chọn split, ngưỡng identity hoặc tiêu chí QC.
- So sánh chiến lược xử lý duplicate, missing labels và class imbalance.
- Ablation các thành phần của quy trình đánh giá, với kiểm định thống kê phù hợp.

Không triển khai tối ưu hóa trình tự, biến đổi protein, docking hướng cải thiện tương tác hoặc cải tiến nhằm nâng khả năng dự đoán trên các virus chưa được đặc trưng.

**Sản phẩm:** `results/ablation_results.csv`, cấu hình và báo cáo kiểm định.

**Gate 4:** Phương pháp, code và kết quả được khóa phiên bản; mọi kết luận có giới hạn và có thể tái lập.

---

### GĐ 7 — Tuần 9–10: Đóng gói và viết bản thảo

**Tuần 9 — Reproducibility:**

- Hoàn thiện môi trường (`conda`, `uv` hoặc công cụ phù hợp), README và lệnh chạy lại.
- Viết hướng dẫn tái tạo bảng/biểu đồ từ dữ liệu có quyền chia sẻ.
- Công bố metadata và mã nguồn theo giấy phép phù hợp; kiểm tra quyền phân phối dữ liệu trước khi tải lên GitHub/Zenodo.
- Hình vẽ dự kiến: workflow, tổng quan dataset, chất lượng nhãn, thiết kế split, hiệu năng theo split, phân tích leakage/uncertainty và ablation.

**Tuần 10 — Bản thảo IMRaD:**

- Introduction: vấn đề benchmark, generalization và leakage.
- Methods: nguồn dữ liệu, tiêu chí inclusion/exclusion, curation, label semantics, split, metrics và statistical analysis.
- Results: chỉ dùng số liệu thực tế từ pipeline.
- Discussion: giải thích kết quả, giới hạn dữ liệu, bias, external validity và không suy diễn sang nguy cơ dịch tễ.
- Data/Code Availability: ghi chính xác dữ liệu nào có thể chia sẻ và điều kiện truy cập.

**Sản phẩm:** bản thảo v1, repo có hướng dẫn chạy và danh mục dữ liệu/phụ lục.

---

### GĐ 8 — Tuần 11–12: Phản biện nội bộ và chuẩn bị nộp

- Tự phản biện từ ba góc nhìn: sinh học/annotation, ML/benchmark và thống kê/reproducibility.
- Kiểm tra các bảng, hình, DOI, accession, citation và mô tả phương pháp.
- Chuẩn bị preprint nếu phù hợp với chính sách của nguồn dữ liệu, đồng tác giả và tạp chí dự kiến.
- Kiểm tra trực tiếp chính sách hiện hành của bioRxiv và tạp chí trước khi nộp; không giả định thời gian cấp DOI, chỉ mục PubMed/SCIE/Scopus, quartile hoặc phí APC là cố định.
- Phân biệt rõ mô hình subscription/no-APC với lựa chọn open access có APC. Xác minh các loại phí phụ thu nếu có.
- Q1/Q2 là mục tiêu lựa chọn nơi gửi, không phải kết quả có thể bảo đảm.

**Sản phẩm:** bản thảo hoàn thiện, cover letter, declarations, data/code availability statement và checklist nộp bài.

---

## 5. Cấu trúc thư mục dự kiến

Agent phải kiểm tra cấu trúc đang có trước khi tạo mới. Không di chuyển hoặc ghi đè dữ liệu hiện hữu chỉ để khớp cây thư mục này.

```text
paper_virus/
├── docs/
│   ├── literature_matrix.md
│   ├── data_sources_inventory.md
│   ├── phase1_handover.md
│   ├── key_findings.md
│   └── decisions_log.md
├── data/
│   ├── raw/                    # Bản gốc, chỉ đọc
│   ├── intermediate/            # File trung gian có version
│   ├── processed/               # Curated dataset và metadata
│   └── splits/                  # Chỉ mục split đã khóa
├── src/
│   ├── curation/
│   ├── splits/
│   ├── models/
│   └── evaluation/
├── tests/
│   ├── curation/
│   ├── splits/
│   └── evaluation/
├── notebooks/
├── kaggle/
├── results/
├── manuscript/
├── environment/
└── ROADMAP_TIMELINE.md
```

---

## 6. Quản trị rủi ro và điều kiện dừng

| Rủi ro | Cách xử lý |
|---|---|
| Thiếu wet-lab labels | Ghi nhận khoảng trống; không tự gán nhãn từ taxonomy hoặc suy đoán. |
| RBD annotation không thống nhất | Giữ reference/coordinate riêng; chuyển trường hợp xung đột sang `REVIEW`. |
| Các assay không tương đương | Giữ phép đo riêng; chỉ chuẩn hóa khi có căn cứ và đơn vị rõ ràng. |
| Duplicate sequence/construct | Lưu mapping đầy đủ; kiểm soát nhóm duplicate khi chia tập. |
| Split quá nhỏ hoặc mất cân bằng | Báo cáo giới hạn; không ép tạo metric không có ý nghĩa. |
| Database/model version không rõ | Ghi ngày truy xuất, version và checksum; không gọi là leakage đã xác nhận khi chỉ có proxy. |
| Agent lỗi runtime | Thu nhỏ tác vụ, ghi Error ID, không xóa dữ liệu hoặc lặp lại thao tác lớn. |
| GPU/quota không sẵn có | Chạy phần phù hợp trên Local hoặc giảm quy mô có giải thích; không giả định quota. |
| Không đủ điều kiện công bố dữ liệu | Công bố metadata/code trong phạm vi được phép, mô tả cách truy cập dữ liệu gốc. |

---

## 7. Prompt khởi động riêng cho GĐ 2

Dùng prompt này trong một hội thoại Agent mới. Không yêu cầu Agent thực hiện toàn bộ 40 giờ trong một lượt.

```text
We are starting Phase 2 of the existing research project.

First, perform a READ-ONLY audit. Do not modify files, install packages,
fetch large datasets, or execute destructive commands.

Read this roadmap and the completed Phase 1 artifacts in the existing
repository. Identify the locked research scope, approved data sources,
RBD annotation/reference convention, wet-lab endpoints, label definitions,
and inclusion/exclusion criteria.

Return only:
1. The exact Phase 1 decisions you found, with file paths.
2. The existing data files and their formats.
3. Missing or contradictory scientific decisions.
4. A proposed Phase 2 checkpoint plan.
5. The exact files you would create or modify in the first checkpoint.

Do not infer missing biological facts. Do not replace missing labels with
negative labels. Do not assume a universal RBD length or residue boundary.
Do not make predictions for uncharacterized viral sequences, rank candidate
viruses, or propose sequence changes or protein optimization.

The dataset and all analyses are retrospective and limited to records with
published experimental evidence. Preserve all raw source files.

Stop after the audit and wait for review before implementing anything.
```

### Prompt thực hiện từng checkpoint sau khi audit được duyệt

```text
Implement only the approved Phase 2 checkpoint described in the reviewed plan.

Before editing, list the files to be changed and the validation tests to run.
Preserve raw data and existing Phase 1 artifacts. Do not overwrite files.
Use actual source records only. Record provenance and all exclusions.
Do not infer missing labels, coordinates, assay conditions, or annotations.

After implementation, run only the relevant tests and report:
- files created/modified;
- commands executed;
- actual record counts and QC statistics;
- test results and warnings;
- unresolved records and decisions requiring human review.

Stop at the end of this checkpoint. Do not proceed to the next phase.
```

---

## 8. Checklist bàn giao cuối GĐ 2

- [ ] Bản gốc được bảo toàn và có manifest.
- [ ] Sequence ID có thể truy về accession/nguồn gốc.
- [ ] RBD coordinate và numbering convention được ghi rõ.
- [ ] Annotation chưa chắc chắn được gắn cờ, không tự suy đoán.
- [ ] Wet-lab measurements giữ riêng theo assay/endpoint/đơn vị.
- [ ] `NA` không bị biến thành nhãn âm tính.
- [ ] Duplicate mapping được bảo toàn và không gây leakage qua split.
- [ ] Các record `ACCEPTED`, `REVIEW`, `QUARANTINED` được phân biệt.
- [ ] Chạy kiểm thử và lưu kết quả thực tế.
- [ ] `quality_report.md`, `dataset_card.md` và `data_dictionary.md` hoàn chỉnh.
- [ ] Người nghiên cứu duyệt Gate 2 trước khi bắt đầu GĐ 3.

**Nguyên tắc kết thúc:** Chỉ chuyển sang giai đoạn tiếp theo khi tiêu chí nghiệm thu được đáp ứng bằng bằng chứng và kết quả chạy thực tế. Không đánh đổi tính đúng đắn khoa học để đạt tiến độ hoặc chỉ số đẹp.
