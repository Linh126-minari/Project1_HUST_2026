# Kế Hoạch Tiền Xử Lý Dữ Liệu (Data Preprocessing Plan)

**Dự án:** Suy Luận Nguồn Gốc Tổ Tiên Bằng AISNP (Kidd Panel) Trên 1000 Genomes Project  
**Mục tiêu:** Xây dựng ma trận đặc trưng di truyền chuẩn hóa $(X, y)$ từ dữ liệu kiểu gen (dosage) và nhãn quần thể nhằm phục vụ việc huấn luyện các mô hình học máy (PCA, Random Forest, SVM, XGBoost).

---

## 1. Hiện Trạng Dữ Liệu Đầu Vào

| Tên File | Nguồn Gốc | Quy Mô | Định Dạng | Vai Trò Trong Dự Án |
| :--- | :--- | :--- | :--- | :--- |
| `data/aims_dosage.raw` | 1000 Genomes Phase 3 (PLINK) | 2,504 mẫu, 13 cột | Space-separated text | Ma trận liều lượng alen (Dosage: 0, 1, 2) |
| `data/metadata.ped` | 1000 Genomes Project | 2,504 cá thể | Tab-separated text | Nhãn quần thể mục tiêu (`Population`, `Super_Population`) |
| `data/targets.tsv` | Tọa độ chuẩn hóa GRCh37 | 7 locus | TSV (Chr, Start, End) | Định vị các vùng hệ gen cần trích xuất |
| `data/reference/FROGAncestryCalc/` | FROG-kb / Yale University | Bảng tần số alen gốc | TSV / Text files | Dữ liệu tham chiếu và kiểm chứng sinh học |

---

## 2. Quy Trình Xử Lý Dữ Liệu Chi Tiết (Pipeline)

Sơ đồ luồng dữ liệu tổng quát:
* **Đầu vào:** `aims_dosage.raw` kết hợp với `metadata.ped`
* **Bước 1:** Ghép nối dữ liệu qua mã định danh cá thể `IID` (Inner Join)
* **Bước 2:** Làm sạch dữ liệu, kiểm tra miền giá trị và đổi tên cột sang `rsID`
* **Bước 3:** Tách ma trận đặc trưng $X$ và vector nhãn mục tiêu $y$, thực hiện mã hóa nhãn
* **Bước 4:** Phân tích khám phá cấu trúc dữ liệu (EDA) và kiểm chứng sinh học với FROG-kb
* **Bước 5:** Phân chia tập huấn luyện và kiểm thử (Stratified Train/Test Split)
* **Đầu ra:** File dữ liệu sạch `data/processed/clean_ancestry_matrix.csv` sẵn sàng huấn luyện mô hình

---

### Chi Tiết Từng Bước Thực Hiện

#### Bước 1: Tích Hợp và Ghép Nối Dữ Liệu (Data Integration)
* **Khóa liên kết (Primary Key):** Sử dụng mã định danh cá thể `IID` (trong `aims_dosage.raw`) tương ứng với `Individual ID` (trong `metadata.ped`).
* **Phương thức thực hiện:** Ghép nối bằng `INNER JOIN` trên `IID` để đảm bảo mỗi mẫu đều có đồng thời kiểu gen và nhãn tổ tiên.
* **Lọc bỏ siêu dữ liệu thừa:** Loại bỏ các cột không dùng cho mô hình học máy (`FID`, `PAT`, `MAT`, `SEX` từ file raw, `PHENOTYPE`).

#### Bước 2: Kiểm Định và Làm Sạch Dữ Liệu (Data Cleaning & Validation)
* **Kiểm tra giá trị thiếu (Missing Values):**
  * Đánh giá tỷ lệ khuyết dữ liệu (missing call rate) trên từng cá thể và từng biến thể.
  * Nếu xuất hiện giá trị thiếu, tiến hành điền khuyết bằng mode (giá trị phổ biến nhất trong từng quần thể).
* **Kiểm tra miền giá trị (Domain Check):**
  * Toàn bộ giá trị trong ma trận dosage phải thuộc tập số nguyên $\{0, 1, 2\}$.
* **Chuẩn hóa tên cột đặc trưng (Feature Renaming):**
  * Ánh xạ các cột tọa độ `CHROM:POS_ALLELE` sang mã định danh chuẩn `rsID`:
    * `1:159174683_C` $\rightarrow$ `rs2814778`
    * `2:109513601_G` $\rightarrow$ `rs3827760`
    * `5:33951693_G` $\rightarrow$ `rs16891982`
    * `11:88911696_A` $\rightarrow$ `rs1042602`
    * `15:28365618_G` $\rightarrow$ `rs12913832`
    * `15:48426484_A` $\rightarrow$ `rs1426654`
    * `16:48258198_T` $\rightarrow$ `rs17822931`

#### Bước 3: Định Dạng Ma Trận Đặc Trưng & Nhãn Mục Tiêu (Encoding)
* **Ma trận đặc trưng ($X$):**
  * Kích thước: $(2504, 7)$ (mở rộng khi bổ sung thêm các locus tiếp theo).
  * Định dạng: Giữ nguyên số nguyên $\{0, 1, 2\}$ cho mô hình dạng cây (Random Forest, XGBoost); áp dụng `StandardScaler` khi huấn luyện mô hình tuyến tính, khoảng cách hoặc PCA.
* **Vector nhãn phân loại ($y$):**
  * Nhãn chính: `Super_Population` gồm 5 nhóm lớn:
    * **AFR** (African)
    * **EUR** (European)
    * **EAS** (East Asian)
    * **SAS** (South Asian)
    * **AMR** (Admixed American)
  * Áp dụng `LabelEncoder` chuyển đổi nhãn chuỗi thành số nguyên $\{0, 1, 2, 3, 4\}$.

#### Bước 4: Khám Phá và Đánh Giá Sơ Bộ (EDA)
* Tính tần số alen thực tế ($p, q$) của từng locus trên 5 siêu quần thể và đối chiếu với dữ liệu chuẩn của FROG-kb.
* Thực hiện giảm chiều bằng Principal Component Analysis (PCA) trên 2 trục PC1 và PC2 để quan sát mức độ phân cụm tự nhiên giữa các quần thể.

#### Bước 5: Phân Chia Tập Dữ Liệu (Train/Test Split)
* Áp dụng **Stratified Split** với tỷ lệ $80/20$ (hoặc $70/30$):
  * Giữ nguyên tỷ lệ phân bố của cả 5 nhóm siêu quần thể ở cả tập huấn luyện và tập kiểm thử.
  * Thiết lập cố định `random_state=42` để đảm bảo tính tái lập của thực nghiệm.

---

## 3. Cấu Trúc Thư Mục Sau Khi Xử Lý

* **`Project1_HUST_2026/`**
  * **`data/`**
    * `aims_dosage.raw`
    * `metadata.ped`
    * `targets.tsv`
    * **`processed/`**
      * `clean_ancestry_matrix.csv`
    * **`reference/`**
      * `FROGAncestryCalc/`
  * **`notebooks/`**
    * `01_data_acquisition.ipynb`
    * `02_eda_and_preprocessing.ipynb`
  * **`scripts/`**
    * `preprocess.py`
  * `DATA_PROCESSING_PLAN.md`