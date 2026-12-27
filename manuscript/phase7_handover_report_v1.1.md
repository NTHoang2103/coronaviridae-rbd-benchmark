# Báo cáo Bàn giao Giai đoạn 7 — Đóng gói Tái lập & Bản thảo IMRaD v1 (`v1.1`)

- **Phiên bản dữ liệu & pipeline khóa cứng:** `v1.1` (Gate 1–Gate 4 Approved, [decisions_log.md](../docs/decisions_log.md) `v1.8`)
- **Ngày hoàn thiện:** `2026-12-27`
- **Trạng thái GĐ 7:** `HOÀN THIỆN BẢN THẢO v1 & GÓI TÁI LẬP (Chờ người nghiên cứu rà soát trước khi chuyển sang GĐ 8 — Phản biện nội bộ & Chuẩn bị nộp)`

---

## 1. Đối chiếu Yêu cầu Giai đoạn 7 (`research_timeline_revised.md`)

| Hạng mục GĐ 7 (Tuần 9–10) | Sản phẩm thực tế đã hoàn thiện | Trạng thái |
|---|---|---|
| Môi trường khóa phiên bản (`conda` / `pip`) | `environment/requirements-core.txt` (chạy CPU không cần GPU từ `data/embeddings/*_v1.1.npz`), `environment/requirements-plm.txt` (tùy chọn trích xuất pLM), `environment/environment.yml` (`Python 3.11.4`). | **DONE** |
| README & Hướng dẫn tái tạo bảng/biểu đồ từ dữ liệu có quyền chia sẻ | [README.md](../README.md) & [REPRODUCIBILITY.md](../REPRODUCIBILITY.md) ánh xạ từng Bảng (`Table 1–4`) và từng Hình (`Fig 0–6`) tới đúng lệnh CLI và manifest SHA-256. | **DONE** |
| Quản trị giấy phép & kiểm tra quyền phân phối (`DEC-10`) trước GitHub/Zenodo | [LICENSE](../LICENSE) (`MIT` cho mã nguồn), [DATA_LICENSE.md](../DATA_LICENSE.md) (`CC BY 4.0` cho metadata/kết quả mở), [.gitignore](../.gitignore) chặn tuyệt đối `data/raw/` (`160/284` tệp `redistribution_allowed=FALSE`, `0` chuỗi GISAID), kiểm toán tự động bằng [verify_release_package.py](../src/packaging/verify_release_package.py) → [release_package_manifest_v1.1.json](../results/release_package_manifest_v1.1.json). | **DONE** |
| Đủ bộ hình vẽ (workflow, dataset, nhãn, split, hiệu năng, leakage/uncertainty, ablation) | Đủ `7` hình công bố (300 DPI PNG + vector PDF): mới bổ sung `Figure 1` ([fig0_workflow_dataset_and_splits_v1.1.png](../results/figures/fig0_workflow_dataset_and_splits_v1.1.png)) ghép cùng `Figure 2–7` (`fig1`–`fig6`). | **DONE** |
| Bảng bản thảo trích xuất tự động (0 lỗi chép tay) | `manuscript/tables/table{1..4}_*_v1.1.{csv,md}` sinh tự động bằng [build_manuscript_tables.py](../src/packaging/build_manuscript_tables.py). | **DONE** |
| Bản thảo IMRaD v1, Phụ lục DOME & BibTeX đã xác minh | [manuscript_v1.md](manuscript_v1.md) (tiếng Anh học thuật quốc tế chuẩn IMRaD, `5.586` từ, 100% bám số liệu `v1.1`), [supplementary_information_v1.md](supplementary_information_v1.md) (Phụ lục `S1–S8` + bảng kiểm DOME 4 trụ cột + `DEC-10`), [references.bib](references.bib) (`49` tài liệu đã xác minh DOI/PMID, `49/49` khớp 1-1 khóa trích dẫn, `0` trích dẫn thừa/thiếu). | **DONE** |

---

## 2. Lưu ý bàn giao sang Giai đoạn 8 (Phản biện nội bộ & Chuẩn bị nộp)

Khi bạn chuyển sang **Giai đoạn 8**, các đầu việc trọng tâm cần bổ sung/hoàn thiện gồm:
1. Tự phản biện nghiêm ngặt bản thảo [manuscript_v1.md](manuscript_v1.md) từ `3` góc nhìn độc lập: (a) Sinh học/virology & RBD annotation, (b) ML/benchmark & calibration/abstention, (c) Thống kê & reproducibility.
2. Điền thông tin tác giả, đơn vị công tác, đóng góp tác giả (CRediT), nguồn tài trợ và xung đột lợi ích vào Mục 7 (`Declarations`) và `LICENSE`.
3. Kiểm tra chính sách hiện hành của bioRxiv và tạp chí mục tiêu (chọn rõ mô hình subscription/no-APC vs OA có APC; xác minh yêu cầu định dạng, giới hạn từ, và nộp mã nguồn/dữ liệu mở lên GitHub + cấp DOI Zenodo từ danh mục [release_package_manifest_v1.1.json](../results/release_package_manifest_v1.1.json)).
