# Ma trận Tài liệu Nghiên cứu (Literature Matrix) — Giai đoạn 1

- **Phiên bản:** `v1.0` (Checkpoint 1.1 — Chờ nghiệm thu)
- **Ngày lập:** `2026-12-25`
- **Đề tài:** *Đánh giá hồi cứu độ tổng quát hóa và rò rỉ dữ liệu của các mô hình AI trên bộ dữ liệu RBD thuộc họ Coronaviridae có nhãn tương tác thụ thể người (`hACE2`, `hDPP4`) được công bố trong tài liệu thực nghiệm.*
- **Phạm vi đã xác nhận trước Checkpoint 1.1:**
  - **Thư mục chuẩn:** `d:\26_27\virus_coV`
  - **Phạm vi phân loại:** Toàn họ *Coronaviridae* có bằng chứng thực nghiệm trực tiếp với `hACE2` hoặc `hDPP4` (*Sarbecovirus*, *Merbecovirus*, *Alphacoronavirus* như HCoV-NL63, và các đối chứng âm tính có phép đo trực tiếp).
  - **Chính sách DMS:** Tập benchmark chính chỉ gồm trình tự tự nhiên / đại diện clade đã công bố; dữ liệu Deep Mutational Scanning (DMS) được tách riêng hoặc loại khỏi tập chính để tránh thiên lệch khi chia split.
  - **Chính sách wet-lab endpoint:** Thu thập cả hai nhóm bằng chứng chính (**biochemical RBD–receptor binding** và **functional entry/pseudovirus assay**), lưu tách biệt theo từng assay/đơn vị/điều kiện thí nghiệm trước khi khóa quy tắc đối soát tại Gate 1.

> **Nguyên tắc kiểm chứng (Gate 1):** 100% bài báo dưới đây đã được tra cứu xác minh DOI/PMID từ nguồn công bố. **Không ghi số lượng mẫu dự kiến như số liệu đã xác nhận** — số bản ghi chính xác của từng bài sẽ được kiểm đếm trực tiếp từ bảng gốc / tệp phụ lục (supplementary files) trong GĐ 2 và ghi vào `source_manifest.csv`.
>
> **Giới hạn phạm vi an toàn sinh học:** Mọi tài liệu trong ma trận này chỉ phục vụ xây dựng benchmark hồi cứu, chuẩn hóa nhãn/tọa độ và kiểm tra rò rỉ dữ liệu. Không sử dụng cho sàng lọc/xếp hạng trình tự chưa đặc trưng, thiết kế/tối ưu đột biến hoặc đánh giá nguy cơ dịch tễ.

---

## 1. Tài liệu thực nghiệm gốc (Wet-lab) cho tập benchmark chính (Natural / Wild-type)

### 1.1. Nhóm *Sarbecovirus* (*Betacoronavirus* — trọng tâm `hACE2`)

| Mã | Tác giả & Năm | Tên bài báo | Tạp chí | DOI / PMID | Nhóm assay / Endpoint | Giá trị cho benchmark & lưu ý curation (GĐ 2) |
|---|---|---|---|---|---|---|
| `LIT-S01` | Li et al. (2003) | Angiotensin-converting enzyme 2 is a functional receptor for the SARS coronavirus | *Nature* | DOI: `10.1038/nature02145`<br>PMID: `14647384` | Biochemical (IP / binding) & Functional entry | Bài nền xác định `hACE2` là thụ thể của SARS-CoV; mốc tham chiếu dương tính chuẩn. |
| `LIT-S02` | Li et al. (2005) | Structure of SARS coronavirus spike receptor-binding domain complexed with receptor | *Science* | DOI: `10.1126/science.1116480`<br>PMID: `16166518` | Structural (X-ray crystallography) | Mốc tham chiếu ranh giới cấu trúc RBD và hệ đánh số cho nhánh SARS-CoV-1. |
| `LIT-S03` | Ge et al. (2013) | Isolation and characterization of a bat SARS-like coronavirus that uses the ACE2 receptor | *Nature* | DOI: `10.1038/nature12711`<br>PMID: `24270812` | Functional (live-virus entry trên tế bào biểu hiện `hACE2`) | Chứng minh bat sarbecovirus WIV1 sử dụng `hACE2`; tách rõ điều kiện live-virus vs pseudovirus. |
| `LIT-S04` | Hu et al. (2017) | Discovery of a rich gene pool of bat SARS-related coronaviruses provides new insights into the origin of SARS coronavirus | *PLoS Pathogens* | DOI: `10.1371/journal.ppat.1006698`<br>PMID: `29190287` | Functional entry (chimeric/pseudotyped assays trên `hACE2`) | Cung cấp dữ liệu đa dạng về bat SARSr-CoVs gồm cả nhánh có và không có deletion ở RBM; cần kiểm tra kỹ chủng nào có phép đo âm tính trực tiếp với `hACE2`. |
| `LIT-S05` | Letko, Marzi & Munster (2020) | Functional assessment of cell entry and receptor usage for SARS-CoV-2 and other lineage B betacoronaviruses | *Nature Microbiology* | DOI: `10.1038/s41564-020-0688-y`<br>PMID: `32094589` | Functional (VSV-pseudotype chimeric Spike/RBD trên `hACE2`, có/không trypsin) | Panel hệ thống xuyên Clade 1/2/3 *Sarbecovirus* với cả kết quả dương tính và âm tính rõ ràng. **Lưu ý:** Cần ghi nhận điều kiện trypsin và construct chimeric trong bảng `wetlab_measurements.csv`. |
| `LIT-S06` | Lan et al. (2020) | Structure of the SARS-CoV-2 spike receptor-binding domain bound to the ACE2 receptor | *Nature* | DOI: `10.1038/s41586-020-2180-5`<br>PMID: `32225176` | Structural & Biochemical (SPR) | Mốc tham chiếu tọa độ RBD chuẩn cho nhánh SARS-CoV-2 và tham chiếu hằng số ái lực `hACE2`. |
| `LIT-S07` | Guo et al. (2021) | Identification of a novel lineage bat SARS-related coronaviruses that use bat ACE2 receptor | *Emerging Microbes & Infections* | DOI: `10.1080/22221751.2021.1956373`<br>PMID: `34263709` | Functional entry & Biochemical binding (so sánh bat ACE2 và `hACE2`) | Nguồn quan trọng chứa các sarbecovirus gắn ACE2 dơi nhưng âm tính/không hiệu quả trên `hACE2` — tránh nhầm lẫn ortholog ACE2 loài chủ khác với `hACE2`. |
| `LIT-S08` | Yan et al. (2021) | ACE2 receptor usage reveals variation in susceptibility to SARS-CoV and SARS-CoV-2 infection among bat species | *Nature Ecology & Evolution* | DOI: `10.1038/s41559-021-01407-1`<br>PMID: `33649547` | Functional entry (pseudovirus trên panel ACE2 đa loài, gồm `hACE2`) | Đối chiếu phép đo lặp lại trên `hACE2` cho các chuẩn sarbecovirus; cần kiểm tra trùng lặp construct khi ánh xạ nguồn. |
| `LIT-S09` | Starr et al. (2022) | ACE2 binding is an ancestral and evolvable trait of sarbecoviruses | *Nature* | DOI: `10.1038/s41586-022-04464-z`<br>PMID: `35114688` | Biochemical (yeast-display RBD–ACE2 titration, $-log_{10} K_D$) | Panel định lượng đa clade có dữ liệu bổ sung công khai rất rõ. **Cảnh báo bắt buộc GĐ 2:** Bài gồm cả trình tự tự nhiên lẫn tổ tiên tái tạo (ancestral reconstructions) và biến thể tạo đột biến; **chỉ đưa trình tự tự nhiên vào tập chính**, loại/tách toàn bộ construct nhân tạo hoặc tái tạo tổ tiên. |
| `LIT-S10` | Temmam et al. (2022) *(kèm Author Correction 2022)* | Bat coronaviruses related to SARS-CoV-2 and infectious for human cells | *Nature* | DOI: `10.1038/s41586-022-04532-4`<br>PMID: `35172317`<br>*(Correction: DOI `10.1038/s41586-022-05048-7`, PMID `35798954`)* | Biochemical (BLI) & Functional entry (pseudovirus/live-virus trên `hACE2`) | Cung cấp dữ liệu cho các bat sarbecovirus tại Lào (nhóm BANAL); cần đối chiếu cả bản hiệu đính khi kiểm kê số liệu gốc. |
| `LIT-S11` | Seifert et al. (2022) | An ACE2-dependent Sarbecovirus in Russian bats is resistant to SARS-CoV-2 vaccines | *PLOS Pathogens* | DOI: `10.1371/journal.ppat.1010828`<br>PMID: `36136995` | Functional (VSV-pseudotype RBD chimera trên `hACE2`) | Đánh giá sarbecovirus Clade 3 ngoài châu Á (như Khosta-1 âm tính vs Khosta-2 dương tính trên `hACE2`), có giá trị cao cho đánh giá clade-held-out. |

---

### 1.2. Nhóm *Merbecovirus* (*Betacoronavirus* — `hDPP4` và các nhánh hội tụ sử dụng `hACE2`)

| Mã | Tác giả & Năm | Tên bài báo | Tạp chí | DOI / PMID | Nhóm assay / Endpoint | Giá trị cho benchmark & lưu ý curation (GĐ 2) |
|---|---|---|---|---|---|---|
| `LIT-M01` | Raj et al. (2013) | Dipeptidyl peptidase 4 is a functional receptor for the emerging human coronavirus-EMC | *Nature* | DOI: `10.1038/nature12005`<br>PMID: `23486063` | Biochemical (co-IP / binding) & Functional entry | Bài nền xác định `hDPP4` là thụ thể của MERS-CoV; mốc tham chiếu dương tính chuẩn cho `hDPP4`. |
| `LIT-M02` | Lu et al. (2013) | Molecular basis of binding between novel human coronavirus MERS-CoV and its receptor CD26 | *Nature* | DOI: `10.1038/nature12328`<br>PMID: `23831647` | Structural (X-ray) & Biochemical (SPR) | Mốc tham chiếu ranh giới cấu trúc RBD và hệ đánh số tọa độ cho *Merbecovirus*. |
| `LIT-M03` | Yang et al. (2014) | Receptor usage and cell entry of bat coronavirus HKU4 provide insight into bat-to-human transmission of MERS coronavirus | *PNAS* | DOI: `10.1073/pnas.1405889111`<br>PMID: `25114245` | Biochemical (AlphaScreen / pull-down / SPR) & Functional (pseudovirus trên `hDPP4`) | Chứng minh bat CoV HKU4 gắn `hDPP4`, đồng thời có đối chứng âm tính với HKU5 trên `hDPP4`. |
| `LIT-M04` | Wang et al. (2014) | Bat origins of MERS-CoV supported by bat coronavirus HKU4 usage of human receptor CD26 | *Cell Host & Microbe* | DOI: `10.1016/j.chom.2014.08.009`<br>PMID: `25211075` | Structural & Biochemical (SPR, flow cytometry trên `hDPP4`) | Xác nhận độc lập tương tác RBD HKU4–`hDPP4` và đo đối chứng âm tính/yếu giữa các chủng *Merbecovirus*. |
| `LIT-M05` | Luo et al. (2018) | Discovery of Novel Bat Coronaviruses in South China That Use the Same Receptor as Middle East Respiratory Syndrome Coronavirus | *Journal of Virology* | DOI: `10.1128/JVI.00116-18`<br>PMID: `29669833` | Biochemical (RBD binding) & Functional (pseudovirus trên `hDPP4`) | Bổ sung các chủng MERS-related bat CoV mới có phép đo trực tiếp trên `hDPP4`. |
| `LIT-M06` | Xiong et al. (2022) | Close relatives of MERS-CoV in bats use ACE2 as their functional receptors | *Nature* | DOI: `10.1038/s41586-022-05513-3`<br>PMID: `36477529` | Functional (pseudovirus) & Biochemical (BLI / flow cytometry) trên `hACE2`, bat ACE2 và `hDPP4` | Bước ngoặt khoa học: NeoCoV và PDF-2180 thuộc *Merbecovirus* dùng ACE2 chứ không dùng `hDPP4`. **Lưu ý GĐ 2:** Tách tuyệt đối kết quả của trình tự wild-type trên `hACE2` (yếu/hạn chế tùy construct) khỏi kết quả trên bat ACE2 và loại bỏ các construct đột biến nhân tạo (vd. T510F) khỏi tập natural chính. |
| `LIT-M07` | Ma et al. (2025) | Multiple independent acquisitions of ACE2 usage in MERS-related coronaviruses | *Cell* | DOI: `10.1016/j.cell.2024.12.031`<br>PMID: `39922191` | Functional (pseudovirus) & Biochemical/Structural trên panel đa nhánh *Merbecovirus* (`hACE2`, bat ACE2, `hDPP4`) | Panel lớn xuyên nhiều nhánh *Merbecovirus* (gồm MOW15-22 và các clade khác), cung cấp đồng thời bằng chứng dương/âm cho cả `hACE2` và `hDPP4`; rất giá trị cho clade-held-out và temporal split. |
| `LIT-M08` | Park et al. (2025) | Molecular basis of convergent evolution of ACE2 receptor utilization among HKU5 coronaviruses | *Cell* | DOI: `10.1016/j.cell.2024.12.032`<br>PMID: `39922192` | Structural, Biochemical (BLI) & Functional entry trên nhánh HKU5 | Phân tích cơ chế hội tụ sử dụng ACE2 trong nhánh HKU5; cần lọc chặt chỉ gán nhãn `binds_hACE2` theo dữ liệu trực tiếp trên **human** ACE2, không suy từ *Pipistrellus* ACE2. |
| `LIT-M09` | Chen et al. (2025) | Bat-infecting merbecovirus HKU5-CoV lineage 2 can use human ACE2 as a cell entry receptor | *Cell* | DOI: `10.1016/j.cell.2025.01.042`<br>PMID: `39970913` | Biochemical (BLI / binding) & Functional entry (pseudovirus & live-virus trên `hACE2` và `hDPP4`) | Cung cấp bằng chứng trực tiếp HKU5-CoV-2 gắn/xâm nhập qua `hACE2` kèm đối chứng âm tính với `hDPP4` và các dòng HKU5 khác. |
| `LIT-M10` | Catanzaro et al. (2025) | ACE2 from *Pipistrellus abramus* bats is a receptor for HKU5 coronaviruses | *Nature Communications* | DOI: `10.1038/s41467-025-60286-3`<br>PMID: `40436893` | Functional (VSV-pseudotype / entry panel trên bat ACE2 vs `hACE2`) | Đối chứng chéo độc lập cho nhóm HKU5; đặc biệt hữu ích để đối soát các chủng HKU5 âm tính hoặc chỉ dùng bat ACE2 chứ không dùng `hACE2`. |
| `LIT-M11` | Liu et al. (2025) | HKU25 clade MERS-related coronaviruses use ACE2 as a functional receptor | *Nature Microbiology* | DOI: `10.1038/s41564-025-02152-y`<br>PMID: `41168429` | Biochemical & Functional entry trên nhánh HKU25 (`hACE2`, bat ACE2, `hDPP4`) | Mở rộng bằng chứng hội tụ ACE2 sang nhánh HKU25; cần ghi rõ nhánh clade và ngày công bố (2025) để phục vụ temporal split và clade-held-out. |

---

### 1.3. Nhóm *Alphacoronavirus* (trọng tâm HCoV-NL63 & đối chứng âm tính được đo trực tiếp)

| Mã | Tác giả & Năm | Tên bài báo | Tạp chí | DOI / PMID | Nhóm assay / Endpoint | Giá trị cho benchmark & lưu ý curation (GĐ 2) |
|---|---|---|---|---|---|---|
| `LIT-A01` | Hofmann et al. (2005) | Human coronavirus NL63 employs the severe acute respiratory syndrome coronavirus receptor for cellular entry | *PNAS* | DOI: `10.1073/pnas.0409465102`<br>PMID: `15899971` | Functional (pseudovirus entry trên tế bào biểu hiện `hACE2`) | Xác định HCoV-NL63 (*Alphacoronavirus*) sử dụng `hACE2`, đồng thời có đối chứng âm tính trực tiếp của HCoV-229E trên `hACE2`. |
| `LIT-A02` | Wu et al. (2009) | Crystal structure of NL63 respiratory coronavirus receptor-binding domain complexed with its human receptor | *PNAS* | DOI: `10.1073/pnas.0908837106`<br>PMID: `19901337` | Structural (X-ray) & Biochemical (binding) | **Bằng chứng cấu trúc then chốt:** RBD của HCoV-NL63 có cấu trúc β-sandwich hoàn toàn khác với lõi β + RBM của *Betacoronavirus* dù cùng gắn `hACE2`. Khẳng định không được dùng một quy ước tọa độ hay độ dài RBD cố định cho toàn họ *Coronaviridae*. |
| `LIT-A03` | Huynh et al. (2012) | Evidence Supporting a Zoonotic Origin of Human Coronavirus Strain NL63 | *Journal of Virology* | DOI: `10.1128/JVI.00906-12`<br>PMID: `22993147` | Functional / virological characterization | Tài liệu đối chiếu nguồn gốc tiến hóa và tính đặc hiệu thụ thể của NL63; kiểm tra tại GĐ 2 các chủng có phép đo `hACE2` thực nghiệm trực tiếp. |
| `LIT-A04` | Tao et al. (2017) | Surveillance of Bat Coronaviruses in Kenya Identifies Relatives of Human Coronaviruses NL63 and 229E and Their Recombination History | *Journal of Virology* | DOI: `10.1128/JVI.01953-16`<br>PMID: `28077633` | Genomic surveillance (phát hiện trình tự bat NL63-like / 229E-like) | **Cảnh báo ranh giới nhãn:** Bài chủ yếu là giám sát trình tự; chỉ giữ lại bản ghi nếu có phép đo thực nghiệm `hACE2`/`hDPP4` xác nhận ở bài này hoặc bài thực nghiệm theo sau. Nếu không có phép đo trực tiếp, tuyệt đối gán `NA` (không suy luận từ quan hệ gần với NL63). |

---

## 2. Tài liệu Deep Mutational Scanning (DMS) — Ghi nhận để tách khỏi tập chính

Theo quyết định phạm vi đã chốt trước Checkpoint 1.1, các bộ DMS được ghi nhận để làm căn cứ phương pháp luận và **không trộn vào tập benchmark chính** nhằm tránh rò rỉ dữ liệu do hàng nghìn đột biến điểm có độ tương đồng trình tự >99% trên cùng một virus gốc:

| Mã | Tác giả & Năm | Tên bài báo | Tạp chí | DOI / PMID | Bản chất dữ liệu | Quy tắc xử lý trong dự án |
|---|---|---|---|---|---|---|
| `LIT-D01` | Starr et al. (2020) | Deep Mutational Scanning of SARS-CoV-2 Receptor Binding Domain Reveals Constraints on Folding and ACE2 Binding | *Cell* | DOI: `10.1016/j.cell.2020.08.012`<br>PMID: `32837645` | Yeast-display DMS hàng nghìn single-mutant của SARS-CoV-2 Wuhan-Hu-1 RBD trên `hACE2` | Loại khỏi tập natural chính; chỉ tham chiếu định nghĩa định lượng $-log_{10} K_D$ và làm nguồn giải thích vì sao các benchmark ML trước tập trung vào DMS nội loài. |
| `LIT-D02` | Starr et al. (2022) | Shifting mutational constraints in the SARS-CoV-2 receptor-binding domain during viral evolution | *Science* | DOI: `10.1126/science.abo7896`<br>PMID: `35762884` | DMS lặp lại trên nhiều nền biến thể SARS-CoV-2 (VOCs) | Loại khỏi tập natural chính; chỉ trích xuất trình tự nền tự nhiên nếu cần đối chiếu biến thể VOC đã định nghĩa trong tiêu chí inclusion ở Checkpoint 1.3. |
| `LIT-D03` | Dadonaite et al. (2024) | Spike deep mutational scanning helps predict success of SARS-CoV-2 clades | *Nature* | DOI: `10.1038/s41586-024-07636-1`<br>PMID: `38961358` | Pseudovirus DMS toàn protein Spike trên các biến thể SARS-CoV-2 | Loại khỏi tập natural chính; minh họa sự khác biệt giữa tín hiệu functional pseudovirus (toàn Spike) và biochemical binding (RBD tách rời). |

---

## 3. Tài liệu AI / ML / pLM, Generalization và Data Leakage

### 3.1. Các công trình AI/ML liên quan đến dự đoán tương tác Coronavirus–Thụ thể / Vật chủ

| Mã | Tác giả & Năm | Tên bài báo | Tạp chí | DOI / PMID | Loại dữ liệu & Nhãn | Hạn chế trực tiếp dẫn tới Research Gap |
|---|---|---|---|---|---|---|
| `LIT-AI01` | Brierley & Fowler (2021) | Predicting the animal hosts of coronaviruses from compositional biases of spike protein and whole genome sequences through machine learning | *PLOS Pathogens* | DOI: `10.1371/journal.ppat.1009149`<br>PMID: `33878118` | Random Forest trên đặc trưng thành phần Spike/genome; nhãn là loài vật chủ (host taxonomy) | Nhãn vật chủ thu mẫu không tương đương bằng chứng wet-lab gắn thụ thể `hACE2`/`hDPP4`; dễ bị chi phối bởi cấu trúc phát sinh chủng loại (phylogenetic confounding). |
| `LIT-AI02` | Wardeh et al. (2021) | Predicting mammalian hosts in which novel coronaviruses can be generated | *Nature Communications* | DOI: `10.1038/s41467-021-21034-5`<br>PMID: `33594041` | Học máy tích hợp đặc trưng vật chủ và mạng lưới virus–vật chủ | Hoạt động ở mức mạng lưới sinh thái/phân loại, không đánh giá trực tiếp trình tự RBD và cơ chế gắn thụ thể thực nghiệm. |
| `LIT-AI03` | Mollentze et al. (2021) | Identifying and prioritizing potential human-infecting viruses from their genome sequences | *PLoS Biology* | DOI: `10.1371/journal.pbio.3001390`<br>PMID: `34582436` | Mô hình ML trên thành phần bộ gen cho nhiều họ virus | Đánh giá cấp bộ gen rộng; không có chuẩn hóa nhãn wet-lab theo từng thụ thể cụ thể (`hACE2`/`hDPP4`) hay audit rò rỉ mức miền RBD. |
| `LIT-AI04` | Taft et al. (2022) | Deep mutational learning predicts ACE2 binding and antibody escape to combinatorial mutations in the SARS-CoV-2 receptor-binding domain | *Cell* | DOI: `10.1016/j.cell.2022.08.024`<br>PMID: `36150393` | Deep Mutational Learning trên thư viện đột biến tổ hợp vùng RBM của SARS-CoV-2 | Chỉ áp dụng trong không gian đột biến cục bộ quanh 1 trình tự SARS-CoV-2; không kiểm tra tổng quát hóa xuyên clade hay xuyên chi. |
| `LIT-AI05` | Wang et al. (2023) | Deep-learning-enabled protein–protein interaction analysis for prediction of SARS-CoV-2 infectivity and variant evolution | *Nature Medicine* | DOI: `10.1038/s41591-023-02483-5`<br>PMID: `37524952` | UniBind (deep learning trên cấu trúc/trình tự) dự đoán ái lực RBD–`hACE2` của biến thể SARS-CoV-2 | Tập trung vào các biến thể nội loài SARS-CoV-2 và dữ liệu DMS; thiếu đánh giá hệ thống về data leakage xuyên giao thức chia tập trên toàn họ *Coronaviridae*. |
| `LIT-AI06` | Xia et al. (2025) | Machine Learning on the Impacts of Mutations in the SARS-CoV-2 Spike RBD on Binding Affinity to Human ACE2 Based on Deep Mutational Scanning Data | *Biochemistry* | DOI: `10.1021/acs.biochem.4c00587`<br>PMID: `40811092` | So sánh CNN, Rosetta energy và pLM trên dữ liệu DMS SARS-CoV-2 RBD–`hACE2` | Cho thấy ngay đến năm 2025, các benchmark pLM/ML cho RBD–`hACE2` vẫn xoay quanh đột biến đơn/tổ hợp từ DMS nội loài SARS-CoV-2 thay vì đa dạng tự nhiên toàn họ có cả `hACE2` và `hDPP4`. |

---

### 3.2. Nền tảng phương pháp luận về Đánh giá, Homology Split, Data Leakage & pLM Provenance

| Mã | Tác giả & Năm | Tên bài báo | Tạp chí | DOI / PMID | Đóng góp phương pháp luận cốt lõi | Cách áp dụng trực tiếp vào dự án |
|---|---|---|---|---|---|---|
| `LIT-ML01` | Park & Marcotte (2012) | Flaws in evaluation schemes for pair-input computational predictions | *Nature Methods* | DOI: `10.1038/nmeth.2259`<br>PMID: `23223166` | Định nghĩa 3 mức kiểm thử C1/C2/C3 cho dự đoán tương tác cặp protein; chứng minh random split tạo lạc quan giả tạo | Nền tảng biện luận tại sao cần tách nhóm duplicate/construct và so sánh Random vs Sequence-similarity vs Clade-held-out split (GĐ 3). |
| `LIT-ML02` | Walsh et al. (2021) | DOME: recommendations for supervised machine learning validation in biology | *Nature Methods* | DOI: `10.1038/s41592-021-01205-4`<br>PMID: `34316068` | Khung chuẩn báo cáo 4 trụ cột (Data, Optimization, Model, Evaluation) tránh rò rỉ và đảm bảo tái lập | Chuẩn báo cáo cho `dataset_card.md` (GĐ 2), benchmark (GĐ 4) và phần Methods/Checklist bản thảo (GĐ 7–8). |
| `LIT-ML03` | Teufel et al. (2023) | GraphPart: homology partitioning for biological sequence analysis | *NAR Genomics and Bioinformatics* | DOI: `10.1093/nargab/lqad088`<br>PMID: `37850036` | Thuật toán phân hoạch dựa trên đồ thị tương đồng trình tự giúp hạn chế tối đa cạnh tương đồng cắt ngang train/test | Tài liệu tham chiếu cho thiết kế và kiểm định Sequence-similarity split độc lập ở GĐ 3. |
| `LIT-ML04` | Bernett, Blumenthal & List (2024) | Cracking the black box of deep sequence-based protein–protein interaction prediction | *Briefings in Bioinformatics* | DOI: `10.1093/bib/bbae076`<br>PMID: `38446741` | Chứng minh hiệu năng của các mô hình DL dự đoán PPI sụp đổ đáng kể khi kiểm soát triệt để data leakage và sequence overlap | Căn cứ trực tiếp cho thiết kế thí nghiệm đánh giá độ nhạy hiệu năng theo giao thức split và kiểm tra rò rỉ (GĐ 3–GĐ 5). |
| `LIT-ML05` | Rives et al. (2021) | Biological structure and function emerge from scaling unsupervised learning to 250 million protein sequences | *PNAS* | DOI: `10.1073/pnas.2016239118`<br>PMID: `33876751` | ESM-1b (mô tả tiền huấn luyện trên UniRef50) | Căn cứ nguồn gốc tập tiền huấn luyện; giúp phân biệt bằng chứng tiền huấn luyện chính thức với chỉ số proxy. |
| `LIT-ML06` | Elnaggar et al. (2022) | ProtTrans: Toward Understanding the Language of Life Through Self-Supervised Learning | *IEEE TPAMI* | DOI: `10.1109/TPAMI.2021.3095381`<br>PMID: `N/A (IEEE Xplore)` | Họ mô hình ProtTrans (huấn luyện trên UniRef50/UniRef100/BFD theo từng checkpoint) | Tham chiếu lựa chọn baseline pLM và yêu cầu ghi nhận chính xác tên checkpoint + nguồn dữ liệu tiền huấn luyện đã công bố. |
| `LIT-ML07` | Lin et al. (2023) | Evolutionary-scale prediction of atomic-level protein structure with a language model | *Science* | DOI: `10.1126/science.ade2574`<br>PMID: `36927031` | ESM-2 (mô tả tiền huấn luyện theo họ UniRef50/UniRef90) | Khẳng định nguyên tắc ở GĐ 3: không gọi tương đồng với UniRef50/90 là `pretraining leakage` đã xác nhận nếu không kiểm chứng đúng snapshot huấn luyện của checkpoint; gọi trung tính là `reference-database similarity` / `potential exposure proxy`. |

---

## 4. Tổng hợp Khoảng trống Nghiên cứu (Research Gap)

Từ 42 công trình đã xác minh trên (gồm 26 nghiên cứu wet-lab/cấu trúc cho tập tự nhiên, 3 bộ DMS tách riêng, 6 công trình AI/ML liên quan và 7 bài nền tảng về phương pháp luận đánh giá/rò rỉ/pLM), bốn khoảng trống cốt lõi làm căn cứ trực tiếp cho câu hỏi nghiên cứu của dự án là:

1. **Đứt gãy giữa tiến bộ thực nghiệm đa clade (2020–2025) và chuẩn hóa dữ liệu benchmark hồi cứu:**
   - Loạt nghiên cứu giai đoạn 2022–2025 (`LIT-M06` đến `LIT-M11`) chứng minh các nhánh độc lập trong *Merbecovirus* (NeoCoV/PDF-2180, MOW15-22, HKU5, HKU5-CoV-2, HKU25) có hiện tượng tiến hóa hội tụ sử dụng ACE2 thay vì `hDPP4`, song khả năng gắn **human** ACE2 khác biệt mạnh với bat ACE2. Tương tự, trong *Sarbecovirus* (`LIT-S05`, `LIT-S07`, `LIT-S09`, `LIT-S11`) và *Alphacoronavirus* (`LIT-A01`, `LIT-A02`), các kết quả dương tính/âm tính nằm rải rác trên nhiều kiểu assay (yeast-display, BLI/SPR, VSV-pseudotype có/không trypsin, live-virus). Hiện thiếu một bộ benchmark hồi cứu toàn họ chuẩn hóa provenance, bảo toàn độ chi tiết theo assay và phân biệt chặt `0` (âm tính thực nghiệm) với `NA` (chưa đo).

2. **Các benchmark AI/pLM hiện hữu tập trung quá mức vào DMS nội loài SARS-CoV-2 hoặc nhãn cấp host taxonomy:**
   - Nhóm mô hình RBD–`hACE2` (`LIT-AI04`, `LIT-AI05`, `LIT-AI06`) chủ yếu đánh giá trên dữ liệu DMS nội loài SARS-CoV-2 (`LIT-D01`–`LIT-D03`), nơi mọi trình tự đều có độ tương đồng rất cao với một nền duy nhất. Trong khi đó, nhóm dự đoán diện rộng hơn (`LIT-AI01`–`LIT-AI03`) lại dùng nhãn cấp vật chủ (host) thay vì bằng chứng gắn thụ thể người thực nghiệm (`hACE2`/`hDPP4`).

3. **Thiếu kiểm định hệ thống về Data Leakage và khả năng tổng quát hóa xuyên giao thức chia tập trên RBD *Coronaviridae*:**
   - Các nghiên cứu phương pháp luận (`LIT-ML01`, `LIT-ML03`, `LIT-ML04`) đã chứng minh random split và trùng lặp trình tự gây đánh giá lạc quan quá mức trong dự đoán tương tác protein. Tuy nhiên, mức độ suy giảm hiệu năng giữa **Random split**, **Sequence-similarity split**, **Temporal split** (đặc biệt khi đưa các phát hiện mới 2024–2025 vào kiểm thử hồi cứu) và **Clade-held-out split** (ví dụ kiểm thử khả năng tổng quát hóa trước các nhánh hội tụ sử dụng `hACE2`), cùng mối liên hệ với **potential exposure proxy** của các pLM (`LIT-ML05`–`LIT-ML07`), chưa được định lượng bài bản trên dữ liệu RBD có nguồn gốc thực nghiệm chuẩn hóa.

4. **Nguy cơ sai lệch âm thầm từ quy ước biên RBD không đồng nhất và gộp nhãn chưa biện minh:**
   - Bằng chứng cấu trúc (`LIT-S02`, `LIT-S06`, `LIT-M02`, `LIT-A02`) khẳng định RBD của *Alphacoronavirus* (HCoV-NL63, nếp gấp β-sandwich) và *Betacoronavirus* (*Sarbecovirus* vs *Merbecovirus*, lõi β + RBM có nhiều điểm insertion/deletion đặc thù theo clade) không chia sẻ cùng ranh giới tọa độ hay độ dài cố định. Mọi pipeline trích xuất RBD đồng nhất bằng một khoảng residue cố định hoặc gộp nhãn từ nhiều assay/ortholog mà không kiểm soát đều có nguy cơ đưa nhiễu hệ thống vào benchmark.

---

## 5. Danh sách hạng mục cần xác minh tiếp ở Checkpoint 1.2 & GĐ 2

- **Kiểm kê nguồn phụ lục thực tế (Checkpoint 1.2):** Xác minh chính xác URL/GitHub/Zenodo/Supplementary file format và điều kiện giấy phép (license) của từng bài trong Mục 1 trước khi phê duyệt tải về ở GĐ 2.
- **Đối chứng âm tính bổ sung (Checkpoint 1.2 / GĐ 2):** Rà soát bổ sung các bài có phép đo âm tính trực tiếp với `hACE2` và `hDPP4` (ví dụ HCoV-OC43, HCoV-HKU1, HCoV-229E hoặc các chủng *Embecovirus*/*Nobecovirus*/*Hibecovirus* chỉ khi bài báo có thử nghiệm trực tiếp đối chứng âm tính với `hACE2`/`hDPP4`, tuyệt đối không suy từ kiến thức chung).
- **Quy ước tham chiếu tọa độ RBD & ranh giới biến thể (Checkpoint 1.3):** Chốt cụ thể accession chuẩn (RefSeq/UniProt/PDB) cho từng nhóm (*Sarbecovirus*, *Merbecovirus*, *Alphacoronavirus*), quy tắc xử lý các biến thể VOC của SARS-CoV-2 (có giữ tối đa các đại diện lineage hay loại tránh trùng lặp), và quy tắc đối soát khi một trình tự có cả phép đo biochemical lẫn pseudovirus.
