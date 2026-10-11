# Kế Hoạch Tiền Xử Lý Dữ Liệu (Data Preprocessing Plan)

**Dự án:** Suy Luận Nguồn Gốc Tổ Tiên Bằng AISNP (Kidd 55 AISNPs Panel) Trên 1000 Genomes Project  
**Mục tiêu:** Xây dựng ma trận đặc trưng di truyền chuẩn hóa $(X, y)$ từ dữ liệu kiểu gen (dosage 55 AISNP) và nhãn 5 siêu quần thể nhằm phục vụ việc huấn luyện các mô hình học máy (PCA, Random Forest, SVM, XGBoost).

---

## 1. Hiện Trạng Dữ Liệu Đầu Vào

| Tên File | Nguồn Gốc | Quy Mô | Định Dạng | Vai Trò Trong Dự Án |
| :--- | :--- | :--- | :--- | :--- |
| `data/aims_dosage.raw` | 1000 Genomes Phase 3 (PLINK) | 2,504 mẫu, 61 cột (55 SNP) | Space-separated text | Ma trận liều lượng alen (Dosage: 0, 1, 2) |
| `data/metadata.ped` | 1000 Genomes IGSR (EBI FTP) | 2,504 cá thể | Tab-separated text | Nhãn quần thể mục tiêu (`Population`, `Super_Population`, `Gender`) |
| `data/targets.tsv` | Tọa độ chuẩn hóa GRCh37 | 55 locus | TSV (Chr, Start, End) | Định vị 55 vùng hệ gen cần trích xuất |
| `data/targets_annotated.tsv` | dbSNP / FROG-kb | 55 locus | TSV (RSID, Chr, Pos, Alleles) | Bảng tra cứu chú giải đặc trưng di truyền |
| `data/reference/FROGAncestryCalc/` | FROG-kb / Yale University | Bảng tần số alen gốc | TSV / Text files | Dữ liệu tham chiếu và kiểm chứng sinh học (Kenneth K. Kidd et al.) |

---

## 2. Quy Trình Xử Lý Dữ Liệu Chi Tiết (Pipeline)

Sơ đồ luồng dữ liệu tổng quát:
* **Đầu vào:** `aims_dosage.raw` (2,504 cá thể $\times$ 55 SNP) kết hợp với `metadata.ped`
* **Bước 1:** Ghép nối dữ liệu qua mã định danh cá thể `IID` (Inner Join)
* **Bước 2:** Làm sạch dữ liệu, kiểm tra miền giá trị và ánh xạ động tên cột sang `rsID`
* **Bước 3:** Tách ma trận đặc trưng $X$ và vector nhãn mục tiêu $y$, mã hóa nhãn (`LabelEncoder`)
* **Bước 4:** Phân chia tập huấn luyện và kiểm thử (**Stratified Train/Test Split 80/20**) & Chuẩn hóa (**StandardScaler fit riêng trên Train**)
* **Bước 5:** Phân tích khám phá cấu trúc dữ liệu (EDA), tính tần số alen ($p, q$) và giảm chiều PCA
* **Đầu ra:** Các tập dữ liệu chuẩn hóa trong thư mục `data/processed/`

---

### Chi Tiết Từng Bước Thực Hiện

#### Bước 1: Tích Hợp và Ghép Nối Dữ Liệu (Data Integration)
* **Khóa liên kết (Primary Key):** Sử dụng mã định danh cá thể `IID` (trong `aims_dosage.raw`) tương ứng với `Individual ID` (trong `metadata.ped`).
* **Phương thức thực hiện:** Ghép nối bằng `INNER JOIN` trên `IID` đảm bảo 100% mẫu (2,504/2,504) có đầy đủ kiểu gen và nhãn tổ tiên.
* **Lọc bỏ siêu dữ liệu thừa:** Loại bỏ các cột không dùng cho đặc trưng học máy (`FID`, `PAT`, `MAT`, `SEX`, `PHENOTYPE`, `Individual ID`).

#### Bước 2: Kiểm Định và Làm Sạch Dữ Liệu (Data Cleaning & Validation)
* **Kiểm tra giá trị thiếu (Missing Values):**
  * Tỷ lệ khuyết dữ liệu trên bộ gen 1000G Phase 3 đạt mức lý tưởng: **0.00% (0 giá trị thiếu)**.
* **Kiểm tra miền giá trị (Domain Check):**
  * Toàn bộ giá trị trong ma trận dosage thuộc tập số nguyên hợp lệ: $\{0, 1, 2\}$.
* **Chuẩn hóa tên cột đặc trưng (Feature Renaming):**
  * Ánh xạ tự động từ tọa độ `CHROM:POS_ALLELE` sang mã chuẩn `rsID` thông qua từ điển sinh học [data/targets_annotated.tsv](file:///D:/HUST/Project%201/Project1_HUST_2026/data/targets_annotated.tsv).
  * Lưu siêu dữ liệu alen đếm (counted allele) vào [data/processed/snp_mapping.json](file:///D:/HUST/Project%201/Project1_HUST_2026/data/processed/snp_mapping.json).

#### Bước 3: Định Dạng Ma Trận Đặc Trưng & Nhãn Mục Tiêu (Encoding)
* **Ma trận đặc trưng ($X$):**
  * Kích thước: $(2504, 55)$ tương ứng 55 AISNP của Kenneth K. Kidd Panel.
  * Định dạng: Số nguyên $\{0, 1, 2\}$ biểu thị số bản sao alen A1.
* **Vector nhãn phân loại ($y$):**
  * Nhãn chính: `Super_Population` gồm 5 nhóm lục địa lớn:
    * **AFR** (African): 661 mẫu (26.40%) $\rightarrow$ `0`
    * **AMR** (Admixed American): 347 mẫu (13.86%) $\rightarrow$ `1`
    * **EAS** (East Asian): 504 mẫu (20.13%) $\rightarrow$ `2`
    * **EUR** (European): 503 mẫu (20.09%) $\rightarrow$ `3`
    * **SAS** (South Asian): 489 mẫu (19.53%) $\rightarrow$ `4`
  * Lưu ánh xạ nhãn vào [data/processed/label_mapping.json](file:///D:/HUST/Project%201/Project1_HUST_2026/data/processed/label_mapping.json).
  * Xuất ma trận sạch tổng hợp vào [data/processed/clean_ancestry_matrix.csv](file:///D:/HUST/Project%201/Project1_HUST_2026/data/processed/clean_ancestry_matrix.csv).

#### Bước 4: Phân Chia Tập Dữ Liệu & Chuẩn Hóa (Anti-Data Leakage)
* **Stratified Train/Test Split (80/20):**
  * Cố định `random_state=42`, `stratify=y` để bảo toàn chính xác tỷ lệ phân bố 5 nhóm quần thể ở cả 2 tập.
  * Tập Train: 2,003 mẫu $\times$ 55 đặc trưng.
  * Tập Test: 501 mẫu $\times$ 55 đặc trưng.
* **Chuẩn hóa (Feature Scaling):**
  * Lưu dữ liệu dosage thô (`X_train.csv`, `X_test.csv`) tối ưu cho các mô hình dạng cây (Random Forest, XGBoost).
  * Fit `StandardScaler` **độc lập trên tập Train** và áp dụng `transform` cho tập Test (`X_train_scaled.csv`, `X_test_scaled.csv`), triệt tiêu hoàn toàn rủi ro rò rỉ dữ liệu (Data Leakage).

#### Bước 5: Khám Phá Dữ Liệu (EDA) & Phân Tích Thành Phần Chính (PCA)
* **Thống kê tần số alen ($p, q$):**
  * Tính toán tần số alen đếm trên từng siêu quần thể, xác định các locus có hệ số phân hóa cao nhất ($F_{ST}$ / $\Delta_{\max-\min}$) như `rs1426654` ($\Delta = 0.985$), `rs2814778` ($\Delta = 0.964$), `rs16891982` ($\Delta = 0.932$).
  * Lưu bảng thống kê tại [data/processed/allele_frequencies_by_population.csv](file:///D:/HUST/Project%201/Project1_HUST_2026/data/processed/allele_frequencies_by_population.csv).
* **Phân tích PCA (Principal Component Analysis):**
  * Thực hiện giảm chiều trên toàn bộ 55 chiều đặc trưng:
    * **PC1:** giải thích **29.19%** phương sai (phân tách trục Châu Phi AFR vs Ngoài Châu Phi).
    * **PC2:** giải thích **18.76%** phương sai (phân tách trục Đông Á EAS vs Châu Âu EUR).
    * **Tổng PC1 + PC2:** giải thích **47.95%** tổng phương sai dữ liệu.
  * Lưu tọa độ không gian ẩn tại [data/processed/pca_projection.csv](file:///D:/HUST/Project%201/Project1_HUST_2026/data/processed/pca_projection.csv).

---

## 3. Cấu Trúc Thư Mục Dữ Liệu Thực Tế

* **`Project1_HUST_2026/`**
  * **`data/`**
    * `aims_dosage.raw` (2,504 cá thể, 55 SNP dosage)
    * `metadata.ped` (2,504 cá thể, nhãn chuẩn IGSR)
    * `targets.tsv` (55 locus GRCh37 chuẩn)
    * `targets_annotated.tsv` (Bảng chú giải 55 AISNP)
    * **`processed/`**
      * `clean_ancestry_matrix.csv` (Ma trận tổng hợp sạch 2504 mẫu)
      * `X_train.csv`, `X_test.csv` (Đặc trưng liều lượng thô 80/20)
      * `X_train_scaled.csv`, `X_test_scaled.csv` (Đặc trưng chuẩn hóa z-score)
      * `y_train.csv`, `y_test.csv` (Nhãn mục tiêu 80/20)
      * `label_mapping.json` (Ánh xạ nhãn chuỗi $\leftrightarrow$ số)
      * `snp_mapping.json` (Ánh xạ alen đếm)
      * `allele_frequencies_by_population.csv` (Bảng tần số alen 5 siêu quần thể)
      * `pca_projection.csv` (Tọa độ chiếu PCA 5 thành phần)
    * **`reference/`**
      * `FROGAncestryCalc/` (Dữ liệu tham chiếu Yale FROG-kb)
  * **`crawl/`**
    * `crawl_data_project1.ipynb`
    * `extract_55_snps.py` (Script trích xuất tự động 55 SNP từ 1000G VCF)
  * **`data_process/`**
    * `preprocess_pipeline.py` (Pipeline tiền xử lý dữ liệu chuẩn hóa)
    * `fetch_metadata.py` (Script tải và kiểm tra metadata)
    * `instruction.md` (Tài liệu kế hoạch & mô tả pipeline)
  * **`pdf/`** (Tài liệu bài báo khoa học Kidd 2011, 2014 & EUROFORGEN)