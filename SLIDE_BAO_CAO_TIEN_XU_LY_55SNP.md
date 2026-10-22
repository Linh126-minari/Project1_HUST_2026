---
marp: true
theme: default
paginate: true
header: "Project 1 - ĐHBK Hà Nội (HUST) | Suy luận nguồn gốc tổ tiên bằng AISNP"
footer: "Báo cáo tiền xử lý & phân tích dữ liệu 55 Kidd AISNPs | 2026"
style: |
  section {
    font-family: 'Segoe UI', Tahoma, Geneva, Verdana, sans-serif;
    font-size: 22px;
    padding: 40px 50px;
  }
  h1 {
    color: #0d47a1;
  }
  h2 {
    color: #1565c0;
    border-bottom: 2px solid #1976d2;
  }
  table {
    font-size: 18px;
  }
  th {
    background-color: #e3f2fd;
    color: #0d47a1;
  }
  .highlight {
    color: #d32f2f;
    font-weight: bold;
  }
  .tag {
    background: #e8f5e9;
    color: #2e7d32;
    padding: 2px 8px;
    border-radius: 4px;
    font-weight: bold;
  }
---

<!-- Slide 1: Tiêu đề -->
# BÁO CÁO TIỀN XỬ LÝ & PHÂN TÍCH DỮ LIỆU ĐẶC TRƯNG DI TRUYỀN HỌC
### Suy Luận Nguồn Gốc Tổ Tiên Bằng Kenneth K. Kidd 55 AISNPs Panel
**Bộ dữ liệu:** 1000 Genomes Project Phase 3 (Phiên bản 55 Loci cốt lõi)

---
* **Đơn vị:** Nhóm 1 - BGA
* **Chuyên ngành:** Công nghệ thông tin / Khoa học Dữ liệu / Sinh tin học
* **Quy mô tập dữ liệu:** 2,504 cá thể $\times$ 55 AISNPs trên 21 nhiễm sắc thể thường

---

<!-- Slide 2: Mục tiêu & Bối cảnh -->
## 1. Đặt Vấn Đề & Mục Tiêu Bài Toán

* **Biogeographical Ancestry Inference (BGA) trong Pháp y:**
  * Xác định nguồn gốc lục địa và phả hệ di truyền từ mẫu vết sinh học tại hiện trường.
  * Hỗ trợ định hướng điều tra phá án khi không có hồ sơ ADN đối sánh trong cơ sở dữ liệu tội phạm.

* **Tại sao chọn Kenneth K. Kidd 55 AISNPs Panel?**
  * **Chuẩn quốc tế pháp y:** Panel của GS. Kenneth K. Kidd (ĐH Yale) công bố trên tạp chí *FSIG (2014)*.
  * **Tối ưu hóa phòng thí nghiệm:** Thiết kế chuẩn cho phản ứng khuếch đại đồng thời (**single multiplex PCR assay**), chi phí thấp, khả thi với mẫu ADN thoái hóa.
  * **Bao phủ toàn hệ gen:** Phân bố đều trên 21 nhiễm sắc thể thường, tránh thiên lệch chọn lọc tự nhiên cục bộ.

* **Mục tiêu của giai đoạn tiền xử lý:**
  * Xây dựng ma trận đặc trưng chuẩn hóa $(X, y)$ sạch **100%**, không missing, **loại bỏ triệt để rủi ro rò rỉ dữ liệu (Anti-Data Leakage)**, sẵn sàng cho Machine Learning.

---

<!-- Slide 3: Hiện trạng & Thách thức ban đầu -->
## 2. Các Nút Thắt Dữ Liệu Ban Đầu & Biện Pháp Khắc Phục

Trong khảo sát ban đầu, nhóm đã phát hiện và xử lý dứt điểm **3 nút thắt nghiêm trọng**:

| Thách thức dữ liệu ban đầu | Hậu quả kỹ thuật | Giải pháp khắc phục dứt điểm |
| :--- | :--- | :--- |
| **1. Mất trắng nhãn $y$**<br>`metadata.ped` rỗng (0 bytes) do lỗi link 404 EBI FTP. | Không có Ground Truth, Inner Join cho kết quả rỗng 0 dòng. | Tải file `.panel` chính thức từ IGSR, đồng bộ đủ **2,504/2,504 mẫu** với 5 siêu quần thể & 26 phân quần thể. |
| **2. Lệch tọa độ di truyền**<br>2 SNP (`rs4918664`, `rs917115`) mang tọa độ NCBI Build 36 cũ. | Trích xuất VCF bị 0 dòng (mất 2/55 đặc trưng). | Thực hiện **Liftover sang GRCh37 chuẩn**: `rs4918664` $\rightarrow$ Chr 10: 94921065, `rs917115` $\rightarrow$ Chr 7: 28172586. |
| **3. Nguy cơ Data Leakage**<br>Kế hoạch cũ đề xuất mode impute theo nhãn & scale trước split. | Rò rỉ thông tin nhãn và độ lệch chuẩn sang tập kiểm thử. | Bỏ hoàn toàn impute (dữ liệu sạch 0% missing), thực hiện **Stratified Split trước**, `StandardScaler` **fit riêng trên Train**. |

---

<!-- Slide 4: Kiến trúc Pipeline ETL -->
## 3. Kiến Trúc Pipeline Trích Xuất & Xử Lý Dữ Liệu

Quy trình ETL đạt chuẩn công nghiệp sinh tin học (Bioinformatics Industry Standard):

```
[Máy chủ 1000 Genomes EBI FTP] (21 Chromosome VCFs)
           │
           ▼  (Truy vấn Tabix đa luồng theo tọa độ GRCh37)
[55 Single VCFs] ──► [bcftools concat] ──► [bcftools annotate ID: CHROM:POS]
                                                            │
                                                            ▼
[Metadata IGSR] (2,504 mẫu) ──► [Inner Join IID] ◄── [PLINK 1.9 --recode A]
           │                                                │
           ▼                                                ▼
[Phân tầng 80/20] ──► [StandardScaler (Fit Train Only)] ──► [Ma trận (X, y) Chuẩn Hóa]
```

* **Ưu điểm vượt trội:**
  * Trực tiếp stream dữ liệu từ xa, không cần tải hàng trăm GB VCF về ổ cứng.
  * Sử dụng **PLINK 1.9** tính toán chính xác liều lượng alen A1 (Dosage Matrix).
  * Toàn bộ pipeline được tự động hóa qua script `extract_55_snps.py` và `preprocess_pipeline.py`.

---

<!-- Slide 5: Tổng quan bộ dữ liệu sạch -->
## 4. Tổng Quan Bộ Dữ Liệu Sau Tiền Xử Lý

* **Quy mô ma trận:** $2,504$ cá thể $\times$ $55$ đặc trưng di truyền.
* **Tỷ lệ khuyết thiếu (Missing call rate):** <span class="tag">0.00% (0 giá trị thiếu)</span>
* **Miền giá trị đặc trưng:** $\{0, 1, 2\}$ biểu thị số bản sao alen A1 (0: Homoz Ref, 1: Heteroz, 2: Homoz Alt).

### Phân bố 5 Siêu Quần Thể Lục Địa (Super_Population):
| Mã nhãn | Siêu quần thể (Super_Population) | Số cá thể | Tỷ lệ (%) | Quần thể con đại diện tiêu biểu |
| :---: | :--- | :---: | :---: | :--- |
| **0** | **AFR** (African - Châu Phi) | **661** | 26.40% | YRI (Yoruba), LWK (Luhya), GWD, MSL, ESN |
| **1** | **AMR** (Admixed American - Mỹ La Tinh) | **347** | 13.86% | PEL (Peru), MXL (Mexico), PUR, CLM |
| **2** | **EAS** (East Asian - Đông Á) | **504** | 20.13% | CHB/CHS (Hán), JPT (Nhật), KHV (Kinh VN), CDX |
| **3** | **EUR** (European - Châu Âu) | **503** | 20.09% | CEU (Utah), GBR (Anh), FIN (Phần Lan), IBS, TSI |
| **4** | **SAS** (South Asian - Nam Á) | **489** | 19.53% | GIH (Gujarat), PJL (Punjab), BEB, STU, ITU |
| **Tổng** | **Toàn cầu (Global 1000G Phase 3)** | **2,504** | **100.0%** | **Đầy đủ 26 phân quần thể chi tiết** |

---

<!-- Slide 6: Phân chia tập & Chiến lược Anti-Data Leakage -->
## 5. Chiến Lược Phân Chia & Chuẩn Hóa Chống Data Leakage

Để đảm bảo kết quả huấn luyện mô hình có tính khách quan và tổng quát hóa cao nhất:

1. **Phân chia Stratified Train/Test Split (Tỷ lệ 80/20):**
   * Thiết lập cố định `random_state=42` để đảm bảo tính tái lập (reproducibility).
   * Cơ chế **Stratified Sampling** bảo toàn chính xác tỷ lệ phân bố của cả 5 siêu quần thể:
     * **Tập Train (2,003 mẫu):** AFR: 529, EAS: 403, EUR: 402, SAS: 391, AMR: 278.
     * **Tập Test (501 mẫu):** AFR: 132, EUR: 101, EAS: 101, SAS: 98, AMR: 69.

2. **Hai nhánh dữ liệu đầu ra riêng biệt:**
   * **Nhánh 1 - Dosage thô (`X_train.csv`, `X_test.csv`):** Giữ nguyên số nguyên $\{0, 1, 2\}$, tối ưu cho các thuật toán dạng cây (Random Forest, XGBoost, Decision Tree).
   * **Nhánh 2 - Chuẩn hóa Z-Score (`X_train_scaled.csv`, `X_test_scaled.csv`):** 
     * Fit `StandardScaler` ($\mu, \sigma$) **độc lập trên tập Train**.
     * Dùng scaler đã fit để `transform` tập Test.
     * Tối ưu cho các mô hình nhạy cảm khoảng cách: Logistic Regression, SVM, KNN, MLP.

---

<!-- Slide 7: Thống kê tần số alen & Top SNPs -->
## 6. Kết Quả Nổi Bật: Tần Số Alen & Độ Phân Hóa Lục Địa

Phân tích tần số alen ($p$) trên 2,504 mẫu đã làm nổi bật các **marker phân hóa chủng tộc mạnh nhất thế giới** ($\Delta = p_{\max} - p_{\min}$):

| RSID | Gen liên kết | $\Delta_{\max-\min}$ | Freq_AFR | Freq_EUR | Freq_EAS | Freq_SAS | Freq_AMR | Ý nghĩa sinh học di truyền |
| :--- | :--- | :---: | :---: | :---: | :---: | :---: | :---: | :--- |
| **rs1426654** | *SLC24A5* | **0.985** | 0.074 | **0.997** | 0.012 | 0.685 | 0.589 | Đột biến da sáng màu đặc trưng Châu Âu. |
| **rs2814778** | *ACKR1* (Duffy) | **0.964** | **0.964** | 0.006 | 0.000 | 0.000 | 0.078 | Kháng sốt rét, gần như cố định 100% ở Châu Phi. |
| **rs16891982** | *SLC45A2* | **0.932** | 0.036 | **0.938** | 0.006 | 0.059 | 0.464 | Sắc tố da/tóc/mắt sáng màu Châu Âu. |
| **rs1871534** | *ALFRED* | **0.915** | **0.915** | 0.007 | 0.000 | 0.001 | 0.074 | Marker phân tách người gốc Phi cổ đại. |
| **rs3827760** | *EDAR* | **0.865** | 0.002 | 0.001 | **0.866** | 0.004 | 0.380 | Đột biến răng cào, sợi tóc dày đặc trưng Đông Á. |

> [!TIP]
> Tần số alen tính toán được trên bộ dữ liệu của chúng ta **khớp hoàn toàn với bảng tham chiếu FROG-kb của Đại học Yale**, khẳng định tính chính xác tuyệt đối của quá trình trích xuất.

---

<!-- Slide 8: Phân tích PCA 55 chiều -->
## 7. Kết Quả Nổi Bật: Phân Tích Thành Phần Chính (PCA)

Giảm chiều từ **không gian 55 chiều** xuống các trục thành phần chính giúp giải mã lịch sử di cư nhân loại:

* **Tỷ lệ phương sai giải thích:** PC1 (**29.19%**) + PC2 (**18.76%**) = **47.95%** tổng phương sai hệ gen.

```
                  ▲ PC2 (18.76% - Trục Á - Âu)
                  │
                  │        ● EAS (Đông Á: mean = +5.39) (Gen EDAR)
                  │
                  │                 ● AMR (Mỹ La Tinh)
───┼────────────────────────────────────► PC1 (29.19% - Trục Out-of-Africa)
   ● EUR (Châu Âu: mean = -4.06)        │                ● AFR (Châu Phi: mean = +6.49)
   (Gen SLC24A5, SLC45A2)               │                (Gen Duffy rs2814778)
                                        │   ● SAS (Nam Á: phân tách ở PC4)
                                        ▼
```

* **Ý nghĩa cụ thể của từng trục thành phần chính:**
  * **PC1 (+6.49 ở AFR vs âm ở phần còn lại):** Trục di cư "Out-of-Africa", phân tách người gốc Phi và ngoài Châu Phi.
  * **PC2 (+5.39 ở EAS vs -4.06 ở EUR):** Trục Á - Âu, phân cực đối lập giữa người Đông Á và Tây Á - Âu.
  * **PC3 (+2.65 ở AMR, cá thể cao nhất đạt +10.5):** Bóc tách **dòng máu bản địa da đỏ Châu Mỹ** (Native American).
  * **PC4 (-2.12 ở SAS):** Nắm bắt thành phần đặc thù Nam Á, giúp phân biệt người Nam Á với người Châu Âu.

---

<!-- Slide 9: Danh mục Artifacts đã bàn giao -->
## 8. Danh Mục Dữ Liệu Sạch Đã Xuất Bản (`data/processed/`)

Dữ liệu đã được đóng gói hoàn chỉnh, chuẩn hóa tên cột `rsID` và đẩy lên GitHub:

```
data/processed/
├── clean_ancestry_matrix.csv            # Ma trận sạch tổng hợp (2,504 mẫu x 55 SNPs + Metadata + Label)
├── X_train.csv, X_test.csv              # Ma trận liều lượng dosage thô {0, 1, 2} (Train: 2003, Test: 501)
├── X_train_scaled.csv, X_test_scaled.csv# Ma trận z-score (StandardScaler fit riêng trên Train)
├── y_train.csv, y_test.csv              # Nhãn mục tiêu 5 lớp phân tầng {0, 1, 2, 3, 4}
├── label_mapping.json                   # Bảng giải mã nhãn: AFR:0, AMR:1, EAS:2, EUR:3, SAS:4
├── snp_mapping.json                     # Từ điển 55 SNPs (tọa độ, alen đếm A1)
├── pca_projection.csv                   # Tọa độ chiếu 5 thành phần chính (PC1 -> PC5) của 2,504 cá thể
└── allele_frequencies_by_population.csv  # Bảng tần số alen chi tiết trên 5 siêu quần thể
```

* **Trạng thái lưu trữ:** Mã nguồn và dữ liệu đã được commit & push lên GitHub repository [Project1_HUST_2026](https://github.com/Linh126-minari/Project1_HUST_2026).

---

<!-- Slide 10: Đánh giá & Kế hoạch tiếp theo -->
## 9. Đánh Giá Khách Quan & Định Hướng Giai Đoạn Tiếp Theo

### Đánh giá chất lượng giai đoạn 1:
*  Giải quyết triệt để lỗi mất nhãn và lỗi lệch tọa độ di truyền.
*  Dữ liệu đạt độ sạch lý tưởng: 100% mẫu khớp, 0% missing, 100% đúng chuẩn GRCh37.
*  Phân tầng chuẩn xác, bảo vệ mô hình tuyệt đối khỏi Data Leakage.

### Kế hoạch hành động giai đoạn 2 (Huấn luyện & Đánh giá mô hình):
1. **Benchmark Đa Thuật Toán Học Máy:**
   * Huấn luyện & tối ưu siêu tham số trên 5 mô hình: **Random Forest, XGBoost, SVM (Linear/RBF), Logistic Regression, MLP**.
   * Đánh giá qua Stratified 10-Fold Cross-Validation (Accuracy, Balanced Accuracy, Macro-F1).
2. **Thực Nghiệm Đặc Thù Pháp Y (SNP Dropout Benchmark):**
   * Mô phỏng ADN hiện trường bị đứt gãy: Thử nghiệm giảm ngẫu nhiên từ 10% đến 90% số lượng marker để đánh giá độ bền bỉ (robustness) của 55 Kidd AISNPs.
3. **Phân Tích Giải Thích Mô Hình (SHAP Values):**
   * Đo lường mức độ đóng góp của từng alen vào quyết định dự đoán nguồn gốc của từng cá thể.

---

<!-- Slide 11: Lời cảm ơn -->
# XIN CHÂN THÀNH CẢM ƠN!
### Note

* **Repository dự án:** [https://github.com/Linh126-minari/Project1_HUST_2026](https://github.com/Linh126-minari/Project1_HUST_2026)
* **File tài liệu tiền xử lý:** [data_process/instruction.md](file:///D:/HUST/Project%201/Project1_HUST_2026/data_process/instruction.md)

