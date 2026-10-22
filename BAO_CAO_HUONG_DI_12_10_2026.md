# BÁO CÁO KHOA HỌC: TỔNG HỢP VÀ ĐỀ XUẤT HƯỚNG ĐI MỚI CHO BÀI TOÁN SUY LUẬN NGUỒN GỐC TỔ TIÊN (BGA)

**Dự án:** Suy Luận Nguồn Gốc Tổ Tiên Bằng AISNP (Kenneth K. Kidd Panel) Trên 1000 Genomes Project  
**Ngày lập báo cáo:** 12/10/2026  
**Đơn vị thực hiện:** Nhóm nghiên cứu Project 1 - HUST  
**Cơ sở tham chiếu:** Dữ liệu chuẩn quốc tế 1000 Genomes Project Phase 3, 04 bài báo khoa học chuyên ngành (*FSIG, Investigative Genetics*), và đối chuẩn với repository [ag48665/forensic-ancestry-benchmark](https://github.com/ag48665/forensic-ancestry-benchmark).

---

## I. TỔNG QUAN HIỆN TRẠNG VÀ CÁC NỀN TẢNG ĐÃ HOÀN THÀNH

Trước ngày 12/10/2026, dự án đã trải qua quá trình rà soát nghiêm ngặt và xử lý dứt điểm các nút thắt kỹ thuật cốt lõi:

1. **Khắc phục toàn diện nguồn nhãn mục tiêu ($y$):**
   * Sửa lỗi đường dẫn 404 từ máy chủ IGSR/EBI FTP, tải thành công file panel chuẩn Phase 3.
   * Khớp hoàn hảo **2,504 / 2,504 cá thể (100.0%)** với 5 nhãn Siêu quần thể lục địa (`Super_Population`: AFR, EUR, EAS, SAS, AMR) và 26 quần thể con (`Population`).
2. **Trích xuất thành công trọn bộ 55 AISNPs (Kidd Panel):**
   * Khắc phục lệch hệ tọa độ GRCh37 cho 2 biến thể `rs4918664` (Chr 10: 94921065) và `rs917115` (Chr 7: 28172586).
   * Trích xuất trực tiếp từ VCF qua luồng công nghiệp đa luồng: `tabix -> bcftools concat -> PLINK --recode A`.
   * Ma trận liều lượng alen [data/aims_dosage.raw](file:///D:/HUST/Project%201/Project1_HUST_2026/data/aims_dosage.raw) đạt quy mô **2,504 cá thể $\times$ 55 locus**, tỷ lệ khuyết thiếu (missing rate) = **0.00%**.
3. **Pipeline tiền xử lý chuẩn mực & phòng chống Data Leakage:**
   * Ánh xạ tự động 55 cột đặc trưng sang mã chuẩn `rsID`.
   * Phân chia tập dữ liệu phân tầng **Stratified Split (80/20)** cố định `random_state=42`.
   * Chuẩn hóa `StandardScaler` độc lập trên tập Train và transform sang Test, xuất bản đầy đủ các artifact sạch tại [data/processed/](file:///D:/HUST/Project%201/Project1_HUST_2026/data/processed/).
   * Khám phá dữ liệu (EDA): Phân tích tần số alen 5 siêu quần thể và giảm chiều PCA (PC1+PC2 chiếm 47.95% phương sai).

---

## II. ĐỐI CHUẨN KHOA HỌC: BENCHMARK REPO & CÁC BÀI BÁO CHUYÊN NGÀNH

### 1. Cơ sở từ các công trình khoa học (Thư mục `pdf/`)

* **Kenneth K. Kidd et al. (2014, *Forensic Science International: Genetics* - `PIIS1872497314000039.pdf`):**
  * *"Progress toward an efficient panel of SNPs for ancestry inference"*: Công trình xác lập **bộ 55 AISNPs chuẩn toàn cầu**.
  * **Luận điểm cốt lõi:** Các quần thể như Nam Á (SAS) và Mỹ La Tinh (AMR) là những quần thể có cấu trúc pha trộn phức tạp. Nếu chỉ dùng một vài marker ngoại hình (như da, mắt, tóc), mô hình sẽ hoàn toàn nhầm lẫn AMR sang EUR hoặc AFR. Việc phân bổ 55 marker trên khắp 21 nhiễm sắc thể thường là điều kiện tiên quyết để đạt độ phân giải tổ tiên đáng tin cậy.
* **Santos et al. (2014, *FSIG* - `PIIS1872497314000404.pdf`):**
  * *"Building a forensic ancestry panel from the ground up: The EUROFORGEN Global AIM-SNP set"*: Đề xuất panel 128 AISNP và giới thiệu hướng tiếp cận **suy luận tổ tiên đa tầng (Hierarchical Ancestry Inference)** và ước lượng tỷ lệ lai tạp (Admixture Proportions).
* **Kenneth K. Kidd et al. (2011, *Investigative Genetics* - `2041-2223-2-1.pdf`):**
  * Phân tích chỉ số phân hóa di truyền ($F_{ST}$) và cơ sở toán học để tính xác suất hợp lý (Likelihood) trên các cơ sở dữ liệu lớn như ALFRED và FROG-kb.

### 2. Đối chuẩn với GitHub Repo `ag48665/forensic-ancestry-benchmark`

| Khía cạnh | Repo tham chiếu (`ag48665`) | Repo của chúng ta (`Project1_HUST_2026`) | Đánh giá & Rút ra bài học |
| :--- | :--- | :--- | :--- |
| **Quy mô Panel** | **5 SNPs** tối thiểu (mở rộng thử nghiệm 15 SNPs) | **55 SNPs** (Trọn vẹn Kenneth K. Kidd Panel) | **Lợi thế của chúng ta:** Đại diện toàn diện cho toàn hệ gen, phân giải tốt hơn ở các quần thể khó (AMR, SAS). |
| **Quy trình ETL** | Script bash tải VCF dung lượng lớn, trích xuất chuỗi text genotype rồi parse thủ công bằng Python. | Script stream `tabix` từ xa, gộp tự động và dùng `PLINK` chuyển đổi ma trận số chuẩn. | **Lợi thế của chúng ta:** Pipeline chuẩn công nghiệp sinh tin học, tốc độ cao, cấu trúc sạch sẽ. |
| **Thực nghiệm Pháp y** | **Rất xuất sắc ở bài toán SNP Dropout Benchmark:** Mô phỏng tình trạng DNA hiện trường bị thoái hóa và mất marker. | Mới dừng ở mức trích xuất dữ liệu, EDA và phân tích thành phần chính PCA. | **Điểm mấu chốt cần kế thừa:** Cần bổ sung ngay bài toán SNP Dropout để gia tăng giá trị ứng dụng thực tiễn trong pháp y. |
| **Mô hình học máy** | Đã cài đặt 4 thuật toán: SVM, Random Forest, Logistic Regression, Decision Tree kèm Cross-Validation. | Chưa huấn luyện các mô hình phân loại đa lớp có giám sát. | **Hướng đi cấp thiết:** Cần xây dựng benchmark so sánh toàn diện các mô hình học máy trên dữ liệu 55 SNPs. |

---

## III. ĐỀ XUẤT HƯỚNG ĐI MỚI CHO BÀI TOÁN (RESEARCH ROADMAP)

Dựa trên việc kết hợp thế mạnh về **dữ liệu toàn diện 55 AISNPs** của nhóm cùng **ý tưởng thực nghiệm pháp y sâu sắc** từ repo benchmark và các bài báo khoa học, nhóm đề xuất lộ trình 5 giai đoạn phát triển mới như sau:

```
+-----------------------------------------------------------------------------------+
|               LỘ TRÌNH NGHIÊN CỨU & PHÁT TRIỂN MỚI (ROADMAP 2026)                |
+-----------------------------------------------------------------------------------+
        |
        v
[Giai đoạn 1] BENCHMARK ĐA THUẬT TOÁN HỌC MÁY (MULTI-MODEL BENCHMARKING)
  * Logistic Regression (L1/L2), SVM (Linear/RBF), Random Forest, XGBoost, LightGBM, MLP
  * Đánh giá qua Stratified 10-Fold CV (Accuracy, Macro-F1, Balanced Accuracy)
        |
        v
[Giai đoạn 2] THỰC NGHIỆM ĐẶC TRÙNG PHÁP Y: BÀI TOÁN SNP DROPOUT (DEGRADED DNA)
  * Mô phỏng suy thoái DNA hiện trường: Drop ngẫu nhiên từ 10% đến 90% số lượng SNP
  * Đối đầu thực nghiệm: So sánh độ bền bỉ (Robustness) của 55 SNPs vs 5 Minimal SNPs
        |
        v
[Giai đoạn 3] GIẢI THÍCH MÔ HÌNH VÀ ĐỐI CHỨNG SINH HỌC (XAI & BIOLOGICAL VALIDATION)
  * Random Forest Feature Importance vs XGBoost Gain vs SHAP Values
  * Đối chiếu cơ sở dữ liệu xác suất FROG-kb (Kenneth K. Kidd Lab - Yale University)
        |
        v
[Giai đoạn 4] ƯỚC TÍNH TỶ LỆ PHA TRỘN TỔ TIÊN (ADMIXTURE ESTIMATION) - ĐIỂM ĐỘT PHÁ
  * Chuyển từ Hard Classification (1 nhãn) sang Soft Probability Distribution
  * Phân tích cấu trúc pha trộn di truyền (Tri-hybrid Admixture) của nhóm AMR và SAS
        |
        v
[Giai đoạn 5] ĐÓNG GÓI CÔNG CỤ SUY LUẬN & GIAO DIỆN PHÁP Y TRỰC QUAN (DEPLOYMENT)
  * Module CLI `infer_ancestry.py` nhận file biến thể VCF/TSV
  * Dashboard Streamlit hiển thị tọa độ PCA tương tác và biểu đồ tổ tiên tròn/cột
```

---

### CHI TIẾT CÁC NỘI DUNG THỰC HIỆN TRỌNG TÂM

### Giai đoạn 1: Benchmark Đa Mô Hình Học Máy (Multi-Model Benchmarking)
1. **Danh mục các thuật toán được thử nghiệm:**
   * **Nhóm tuyến tính & Biên cực đại:** 
     * *Logistic Regression:* Phù hợp với ma trận dosage chuẩn hóa, có khả năng diễn giải trọng số trực tiếp.
     * *Support Vector Machine (Linear & RBF kernel):* Thuật toán đạt kết quả cao nhất trong repo benchmark của tác giả `ag48665`.
   * **Nhóm Cây quyết định & Ensemble:**
     * *Random Forest:* Bền vững với dữ liệu rời rạc $\{0, 1, 2\}$, không bị ảnh hưởng bởi tỷ lệ scale, cung cấp điểm Feature Importance tự nhiên.
     * *XGBoost / LightGBM:* Các thuật toán Gradient Boosting hiện đại giúp tối ưu hóa ranh giới quyết định phi tuyến tính phức tạp.
   * **Nhóm Mạng nơ-ron:**
     * *Multi-Layer Perceptron (MLP):* Mạng nơ-ron truyền thẳng 2-3 tầng ẩn để kiểm tra khả năng biểu diễn đặc trưng ẩn.
2. **Quy chuẩn đánh giá thực nghiệm:**
   * Sử dụng **Stratified 5-Fold / 10-Fold Cross-Validation**.
   * Chỉ số đánh giá: **Accuracy**, **Macro F1-Score** (tránh thiên lệch do nhóm AFR có 661 mẫu trong khi AMR chỉ có 347 mẫu), **Balanced Accuracy**.
   * Vẽ **Confusion Matrix** chi tiết cho từng mô hình: Đặc biệt quan sát ma trận nhầm lẫn giữa 2 nhóm khó nhất là **AMR** (Mỹ La Tinh) và **SAS** (Nam Á).

---

### Giai đoạn 2: Bài Toán SNP Dropout Benchmark (Mô Phỏng DNA Hiện Trường Bị Suy Thoái)
*Đây là điểm sáng học thuật lớn nhất có thể kế thừa và nâng cấp vượt bậc so với repo `ag48665`.*
1. **Ý nghĩa pháp y:** Trong các vụ án thực tế hoặc thảm họa hàng loạt, mẫu sinh học (xương mục, vết máu khô lâu ngày, tóc) thường bị phân hủy, dẫn đến kỹ thuật giải trình tự/PCR bị mất dấu vết (allelic dropout / locus dropout).
2. **Kịch bản thực nghiệm:**
   * **Kịch bản A (Random Dropout):** Giả lập mất ngẫu nhiên $k$ marker ($k \in [5, 10, 15, ..., 50]$) trên bộ 55 SNPs. Với mỗi mức dropout, lặp lại thực nghiệm Monte Carlo 50 lần để tính Accuracy trung bình và khoảng tin cậy 95%.
   * **Kịch bản B (Informativeness-based Dropout):** Loại bỏ lần lượt các marker có độ phân hóa cao nhất ($F_{ST}$ cao nhất như `rs1426654`, `rs2814778`) để kiểm tra xem khi các marker "ngôi sao" bị mất, mô hình có thể dựa vào các marker thứ cấp để cứu vãn kết quả hay không.
3. **Thực nghiệm đối đầu then chốt (Head-to-head Comparison):**
   * So sánh đồ thị suy giảm độ chính xác giữa **55 Kidd AISNPs** và **5 Minimal SNPs của repo tham chiếu**.
   * **Luận điểm khoa học dự kiến chứng minh:** Khi bị mất 2-3 marker, bộ 5 SNPs của repo `ag48665` sẽ sụp đổ hoàn toàn về độ chính xác (giảm xuống dưới 50%), trong khi bộ 55 SNPs của Kidd Panel vẫn duy trì được độ chính xác trên 85-90% nhờ tính dư thừa thông tin sinh học (genetic redundancy).

---

### Giai đoạn 3: Khả Năng Diễn Giải Mô Hình (Explainable AI - XAI) & Kiểm Chứng Sinh Học
1. **Phân tích tầm quan trọng của đặc trưng:**
   * Trích xuất Feature Importance từ Random Forest và XGBoost.
   * Áp dụng **SHAP (SHapley Additive exPlanations)** để phân tích:
     * Alen nào đẩy quyết định dự đoán về phía người gốc Phi AFR (vd: alen C của `rs2814778` thuộc gen Duffy).
     * Alen nào đẩy quyết định về phía người Đông Á EAS (vd: alen G của `rs3827760` thuộc gen *EDAR*).
     * Alen nào phân biệt người Châu Âu EUR (vd: `rs1426654` thuộc gen *SLC24A5*).
2. **Đối chuẩn với cơ sở dữ liệu FROG-kb của Đại học Yale:**
   * So sánh tần số alen tính được trên 2,504 mẫu 1000 Genomes với bảng tần số alen chuẩn của Kenneth K. Kidd trong thư mục [data/reference/FROGAncestryCalc/](file:///D:/HUST/Project%201/Project1_HUST_2026/data/reference/FROGAncestryCalc/) để khẳng định tính tương thích sinh học và độ tin cậy của bộ dữ liệu trích xuất.

---

### Giai đoạn 4: Ước Tính Tỷ Lệ Pha Trộn Tổ Tiên (Admixture Estimation)
1. **Chuyển đổi từ Hard Classification sang Soft Estimation:**
   * Trong thực tế nhân chủng học, con người không phải lúc nào cũng thuộc 100% về một chủng tộc thuần nhất (đặc biệt là người Mỹ La Tinh AMR gồm dòng máu người bản địa da đỏ Native American, người da trắng Tây Ban Nha và người da đen Châu Phi).
   * Thay vì chỉ đưa ra 1 nhãn duy nhất (Argmax), trích xuất **vector phân bố xác suất hậu nghiệm (Posterior Probability Vector)**:
     $$\mathbf{P} = [P(\text{AFR}), P(\text{AMR}), P(\text{EAS}), P(\text{EUR}), P(\text{SAS})]$$
2. **Đánh giá mức độ pha trộn:**
   * Sử dụng biểu đồ Admixture Barplot (tương tự phần mềm ADMIXTURE chuẩn quốc tế) hiển thị tỷ lệ % tổ tiên của từng cá thể.

---

### Giai đoạn 5: Đóng Gói Module Thực Thi & Ứng Dụng Thực Tế
1. **Xây dựng module suy luận độc lập (`scripts/predict_ancestry.py`):**
   * Nhận đầu vào là file chứa kiểu gen của một cá thể ẩn danh (file VCF hoặc file text 55 SNP).
   * Tự động mã hóa liều lượng, chuẩn hóa z-score và xuất ra báo cáo tổ tiên (nhãn dự đoán, xác suất từng lục địa, vị trí trên bản đồ PCA toàn cầu).
2. **Giao diện Web tương tác (Streamlit Demo):**
   * Cho phép người dùng chọn mẫu từ tập kiểm thử hoặc nhập thủ công kiểu gen.
   * Hiển thị biểu đồ radar xác suất tổ tiên và chấm tọa độ cá thể trực quan trên không gian PCA 2D/3D cùng với 2,504 mẫu đối chứng của thế giới.

---

## IV. BẢNG KẾ HOẠCH HÀNH ĐỘNG CHI TIẾT (ACTION PLAN)

| Thứ tự | Nhiệm vụ cụ thể | Thời gian dự kiến | Đầu ra kỳ vọng (Artifacts) |
| :---: | :--- | :---: | :--- |
| **Task 1** | Xây dựng pipeline benchmark 5 mô hình ML (LR, SVM, RF, XGBoost, MLP) kèm 10-fold CV | Tuần 1 | `scripts/train_models.py`, bảng kết quả `results/model_benchmark.csv`, Confusion Matrices |
| **Task 2** | Triển khai thực nghiệm SNP Dropout mô phỏng DNA thoái hóa | Tuần 2 | `scripts/snp_dropout_benchmark.py`, biểu đồ `results/figures/dropout_curve.png` |
| **Task 3** | Phân tích SHAP values và giải thích đóng góp của 55 SNPs | Tuần 3 | `notebooks/explainability_shap.ipynb`, biểu đồ SHAP summary plot |
| **Task 4** | Xây dựng module ước tính tỷ lệ pha trộn tổ tiên (Admixture Barplot) | Tuần 4 | `scripts/admixture_estimation.py`, biểu đồ `results/figures/admixture_55snps.png` |
| **Task 5** | Đóng gói công cụ CLI và viết báo cáo nghiệm thu hoàn chỉnh | Tuần 5 | CLI tool `infer_ancestry.py`, Báo cáo tổng kết / Khóa luận tốt nghiệp |

---

## V. KẾT LUẬN

Nhờ việc trích xuất thành công trọn vẹn **55 AISNPs của Kenneth K. Kidd Panel** và giải quyết triệt để vấn đề nhãn $y$ từ 1000 Genomes, đề tài hiện đang sở hữu **nền tảng dữ liệu mạnh hơn và có giá trị sinh học vượt trội so với repo tham chiếu `ag48665`** (vốn chỉ dừng lại ở 5 marker ngoại hình).

Bằng cách kế thừa ý tưởng thực nghiệm **SNP Dropout** và **so sánh đa mô hình học máy** từ repo tham chiếu, kết hợp với phân tích giải thích **SHAP** và **ước lượng tỷ lệ pha trộn Admixture**, đề tài của bạn sẽ trở thành một **công trình nghiên cứu hoàn chỉnh, có tính ứng dụng pháp y sâu sắc và hoàn toàn đủ tầm để viết thành bài báo khoa học hoặc khóa luận tốt nghiệp xuất sắc**.
