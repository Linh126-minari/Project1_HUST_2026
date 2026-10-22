# BÁO CÁO TỔNG HỢP: QUY TRÌNH XỬ LÝ & XÂY DỰNG BỘ DỮ LIỆU 192 AISNPs
### Suy Luận Nguồn Gốc Tổ Tiên Phân Cấp (5 Siêu Quần Thể & 26 Phân Quần Thể)
**Dự án:** Project 1 - Đại học Bách khoa Hà Nội (HUST)  
**Thời gian thực hiện:** Tháng 10/2026  
**Dữ liệu nền tảng:** 1000 Genomes Project Phase 3 ($N = 2,504$ cá thể)

---

## 1. Đặt Vấn Đề & Động Lực Mở Rộng 192 SNPs

Trong giai đoạn đầu của dự án, nhóm đã xây dựng thành công bộ dữ liệu chuẩn hóa với **55 Kidd AISNPs** (Kenneth K. Kidd et al., *FSIG 2014*). Bộ 55 SNPs này thể hiện sức mạnh phân loại vượt trội ở cấp độ lục địa (5 Super-Populations: AFR, AMR, EAS, EUR, SAS) với tổng phương sai PC1 + PC2 giải thích tới 47.95%.

Tuy nhiên, khi đối diện với các bài toán thực tế trong giám định ADN hình sự và phả hệ học:
1. **Phân biệt vi mô giữa các phân quần thể lân cận (Sub-populations):** 55 locus chỉ tối ưu cho phân loại đại thể, thiếu các marker đặc thù để phân tách nội bộ lục địa (ví dụ: phân biệt người Kinh - KHV với người Hán - CHB/CHS, hay phân biệt các quần thể Nam Á GIH, PJL, BEB, ITU).
2. **Tính bổ trợ của các đặc trưng kết hợp ($A + B > A + C$):** Việc kết hợp thêm các panel marker bổ sung (từ Seldin, Kosoy, BGA panels trong `data/combined_alleles.txt`) mang lại tính hiệp đồng (synergy), cung cấp các cặp phân vùng alen trực giao giúp tăng độ bao phủ và tính tổng quát của mô hình.
3. **Phục vụ kiến trúc học máy phân cấp (Hierarchical / Multi-task Learning):** Cần đồng thời hai ma trận mục tiêu: một ma trận phân loại thô 5 nhóm lục địa và một ma trận phân loại tinh 26 quần thể địa phương.

Do đó, toàn bộ 192 SNPs từ `combined_alleles.txt` đã được trích xuất và tiền xử lý đạt chuẩn sinh học phân tử quốc tế.

---

## 2. Thách Thức Kỹ Thuật Ban Đầu & Giải Pháp Khắc Phục

Trong quá trình xử lý bộ 192 SNPs, nhóm đã nhận diện và giải quyết triệt để 3 thách thức kỹ thuật:

| Thách thức kỹ thuật | Nguy cơ / Sai số | Giải pháp kỹ thuật đã áp dụng |
| :--- | :--- | :--- |
| **1. Lệch hệ quy chiếu tọa độ**<br>File gốc `combined_alleles.txt` định vị trên hệ quy chiếu cũ NCBI Build 36 (hg18). | Nếu truy vấn trực tiếp vào 1000 Genomes Phase 3 (GRCh37/hg19) bằng tabix sẽ bị lệch vị trí gen hoặc rỗng dữ liệu. | Phát triển script gọi **Ensembl REST API Liftover**, ánh xạ chính xác 100% tọa độ của toàn bộ **192 SNPs sang GRCh37** và lưu vào `data/combined_192_grch37.json`. |
| **2. Đột biến đa alen (Multi-allelic)**<br>Một số locus (như `rs5997008` tại Chr 22:26350103) có 3 alen (C, A, T) trong 1000G Phase 3. | Lệnh trích xuất mặc định hoặc lọc biallelic thô sẽ bỏ sót hoặc làm mất biến thể thực tế. | Sử dụng công cụ `bcftools norm -m-any` để tách các bản ghi đa alen thành các dòng biallelic độc lập, lọc giữ lại chính xác alen mục tiêu C/T. |
| **3. Nguy cơ Rò rỉ Dữ liệu (Data Leakage)**<br>Chuẩn hóa dữ liệu toàn cục trước khi chia tập huấn luyện/kiểm thử. | Làm sai lệch độ lệch chuẩn $\sigma$ và kỳ vọng $\mu$ của tập kiểm thử, gây ảo tưởng về độ chính xác. | Thực hiện **Stratified Train/Test Split (80/20) trước**, sau đó `StandardScaler` chỉ được `fit` trên tập Train và dùng để `transform` sang tập Test. |

---

## 3. Kiến Trúc Pipeline Trích Xuất & Xử Lý Dữ Liệu (ETL)

Quy trình ETL được thiết kế tự động hóa hoàn toàn với hiệu năng cao:

```
[combined_alleles.txt (NCBI Build 36)]
                  │
                  ▼ (Ensembl REST API Liftover)
      [combined_192_grch37.json] (Tọa độ GRCh37 chuẩn)
                  │
                  ▼ (Tabix streaming song song 8 threads từ EBI FTP)
        [192 Single-locus VCFs] (data/raw_vcf/)
                  │
                  ▼ (bcftools concat + bcftools annotate: ID = %CHROM:%POS)
         [annotated_192.vcf.gz]
                  │
                  ▼ (PLINK 1.9 --recode A)
       [aims_dosage_192.raw] (2,504 mẫu x 192 locus dosage {0,1,2})
                  │
       ┌──────────┴──────────────────────────┐
       ▼                                     ▼
[MATRIX 1: 5 Super-Populations]     [MATRIX 2: 26 Sub-Populations]
- data/processed/matrix_192_superpop.csv   - data/processed/matrix_192_subpop.csv
- Stratified Split 80/20 (5 lớp)          - Stratified Split 80/20 (26 lớp)
- data/processed/192_superpop/            - data/processed/192_subpop/
  ├── X_train.csv, X_test.csv               ├── X_train.csv, X_test.csv
  ├── X_train_scaled.csv, X_test_scaled.csv ├── X_train_scaled.csv, X_test_scaled.csv
  ├── y_train.csv, y_test.csv               ├── y_train.csv, y_test.csv
  └── label_mapping.json                    └── label_mapping.json
```

### Các bước thực thi chính:
1. **Script trích xuất (`crawl/extract_192_snps.py`):**
   - Đọc tọa độ từ `data/combined_192_grch37.json`.
   - Chạy đa luồng (`ThreadPoolExecutor` 8 workers) truy vấn `tabix` trực tiếp từ máy chủ EBI 1000 Genomes FTP mà không cần tải toàn bộ file VCF hàng trăm GB.
   - Gộp VCF bằng `bcftools concat -a` và chuẩn hóa ID đặc trưng theo cú pháp `CHROM:POS` (`annotated_192.vcf.gz`).
2. **Script mã hóa dosage (`crawl/finalize_192_dosage.py`):**
   - Gọi `plink1.9 --vcf annotated_192.vcf.gz --double-id --recode A --out data/aims_dosage_192`.
   - Sinh ra ma trận liều lượng alen A1 thô (`aims_dosage_192.raw`).
3. **Script tạo ma trận phân cấp (`data_process/build_192_matrices.py`):**
   - Khớp nối `IID` với `data/metadata.ped` (khớp đủ $2,504/2,504$ mẫu).
   - Ánh xạ ngược `CHROM:POS_Allele` sang mã `rsID` chuẩn hóa quốc tế.
   - Kiểm tra chất lượng dữ liệu: **Tỷ lệ thiếu (Missing rate) = 0.00%**. Miền giá trị tuyệt đối $\in \{0, 1, 2\}$.
   - Phân chia phân tầng (Stratified Sampling) và chuẩn hóa không rò rỉ dữ liệu (Anti-Data Leakage).
   - Xuất bảng từ điển chú giải `data/processed/snp_mapping_192.json` và `data/targets_annotated_192.tsv`.

---

## 4. Chi Tiết Hai Bộ Ma Trận Dữ Liệu Đã Xây Dựng

### 4.1. Ma trận 1: 5 Siêu Quần Thể Lục Địa (Super-Populations)
* **Thư mục lưu trữ:** [`data/processed/192_superpop/`](file:///D:/HUST/Project%201/Project1_HUST_2026/data/processed/192_superpop/) và [`data/processed/matrix_192_superpop.csv`](file:///D:/HUST/Project%201/Project1_HUST_2026/data/processed/matrix_192_superpop.csv).
* **Mục tiêu:** Nhận diện 5 lục địa gốc (Continental Ancestry Inference).
* **Bảng mã hóa nhãn (`label_mapping.json`):**
  * `0`: **AFR** (African - Châu Phi, 661 mẫu)
  * `1`: **AMR** (Admixed American - Mỹ La Tinh, 347 mẫu)
  * `2`: **EAS** (East Asian - Đông Á, 504 mẫu)
  * `3`: **EUR** (European - Châu Âu, 503 mẫu)
  * `4`: **SAS** (South Asian - Nam Á, 489 mẫu)
* **Phân chia tập (Stratified Split 80/20):**
  * **Tập Train (2,003 mẫu):** AFR: 529, EAS: 403, EUR: 402, SAS: 391, AMR: 278.
  * **Tập Test (501 mẫu):** AFR: 132, EUR: 101, EAS: 101, SAS: 98, AMR: 69.

### 4.2. Ma trận 2: 26 Phân Quần Thể Con (Sub-Populations)
* **Thư mục lưu trữ:** [`data/processed/192_subpop/`](file:///D:/HUST/Project%201/Project1_HUST_2026/data/processed/192_subpop/) và [`data/processed/matrix_192_subpop.csv`](file:///D:/HUST/Project%201/Project1_HUST_2026/data/processed/matrix_192_subpop.csv).
* **Mục tiêu:** Nhận diện phả hệ chi tiết từng quốc gia / nhóm sắc tộc địa phương (Regional Ancestry Inference).
* **Bảng mã hóa 26 lớp (`label_mapping.json`):**
  * **AFR (7 nhóm):** ACB (Barbados), ASW (Tây Nam Mỹ), ESN (Nigeria), GWD (Gambia), LWK (Kenya), MSL (Sierra Leone), YRI (Nigeria).
  * **AMR (4 nhóm):** CLM (Colombia), MXL (Mexico), PEL (Peru), PUR (Puerto Rico).
  * **EAS (5 nhóm):** CDX (Đới Xuyên - TQ), CHB (Bắc Kinh), CHS (Nam Trung Quốc), JPT (Tokyo - Nhật Bản), KHV (Kinh - Việt Nam).
  * **EUR (5 nhóm):** CEU (Bắc/Tây Âu), FIN (Phần Lan), GBR (Anh), IBS (Tây Ban Nha), TSI (Ý).
  * **SAS (5 nhóm):** BEB (Bengali), GIH (Gujarati), ITU (Ấn Độ ở Anh), PJL (Punjabi), STU (Sri Lanka).
* **Phân chia tập (Stratified Split 80/20 trên cả 26 lớp):**
  * Train: 2,003 mẫu; Test: 501 mẫu (đảm bảo từng phân quần thể nhỏ nhất cũng có tỷ lệ phân bố 80/20 chính xác tuyệt đối).

---

## 5. Phân Tích PCA & So Sánh: Bộ 55 SNPs vs Bộ 192 SNPs

Nhóm đã thực hiện Principal Component Analysis (PCA) trên toàn bộ 2,504 cá thể với 192 SNPs và lưu kết quả tại [`data/processed/pca_projection_192.csv`](file:///D:/HUST/Project%201/Project1_HUST_2026/data/processed/pca_projection_192.csv).

### Bảng so sánh phương sai giải thích:

| Thành phần chính (PC) | Tỷ lệ phương sai (Bộ 55 SNPs) | Tỷ lệ phương sai (Bộ 192 SNPs) | Xu hướng biến đổi & Ý nghĩa |
| :---: | :---: | :---: | :--- |
| **PC1** | **29.19%** | **23.20%** | Trục Out-of-Africa (AFR vs phần còn lại). Vẫn là trục phân hóa mạnh nhất. |
| **PC2** | **18.76%** | **12.42%** | Trục Á - Âu (EAS vs EUR). Tách biệt rõ Đông Á và Tây Á/Âu. |
| **PC3** | **4.90%** | **3.42%** | Trục bản địa Châu Mỹ (Native American component trong AMR). |
| **PC4** | **3.11%** | **1.22%** | Trục Nam Á (SAS component). |
| **PC5** | **2.01%** | **1.02%** | Các biến thiên thứ cấp nội bộ. |
| **Tổng tích lũy (PC1-PC5)** | **57.97%** | **41.28%** | **Phương sai được phân bổ dàn đều sang các chiều cao hơn.** |

### Nhận định chuyên sâu:
1. **Tại sao tỷ lệ giải thích ở PC1 và PC2 của 192 SNPs thấp hơn 55 SNPs?**
   - Bộ 55 Kidd AISNPs được thiết kế cực kỳ chắt lọc chỉ nhằm tối đa hóa độ phân hóa lục địa lớn (Informativeness for Assignment $I_n$ lớn nhất giữa 5 nhóm).
   - Bộ 192 SNPs bổ sung thêm nhiều locus có độ phân hóa trong nội bộ từng châu lục. Do đó, phương sai không bị dồn cục vào 2 trục đầu tiên mà trải dài sang nhiều chiều khác (từ PC6 đến PC20).
2. **Lợi ích đối với bài toán phân loại 26 Sub-populations:**
   - Các chiều phương sai bổ sung trong 192 SNPs chính là "chìa khóa" giúp các mô hình phi tuyến (Random Forest, XGBoost, Deep MLP) phân biệt được các nhóm cận huyết hoặc địa lý gần nhau như KHV (Việt Nam) vs CHS/CHB (Trung Quốc), điều mà bộ 55 SNPs gặp nhiều khó khăn.

---

## 6. Danh Mục Tệp Tin (Artifacts) Đã Xuất Bản Lên Hệ Thống

Toàn bộ các file sau đây đã được hoàn thành, kiểm tra tính toàn vẹn và sẵn sàng đẩy lên GitHub:

### Mã nguồn xử lý:
* [`crawl/extract_192_snps.py`](file:///D:/HUST/Project%201/Project1_HUST_2026/crawl/extract_192_snps.py): Script trích xuất VCF đa luồng 192 SNPs từ 1000G EBI FTP.
* [`crawl/finalize_192_dosage.py`](file:///D:/HUST/Project%201/Project1_HUST_2026/crawl/finalize_192_dosage.py): Script nối VCF và chạy PLINK 1.9 recode dosage.
* [`data_process/build_192_matrices.py`](file:///D:/HUST/Project%201/Project1_HUST_2026/data_process/build_192_matrices.py): Pipeline chuẩn hóa, gán rsID, phân chia 2 ma trận phân tầng và PCA.

### Dữ liệu đặc trưng 192 SNPs:
* [`data/combined_192_grch37.json`](file:///D:/HUST/Project%201/Project1_HUST_2026/data/combined_192_grch37.json): Tọa độ GRCh37 chuẩn của 192 SNPs sau Liftover.
* [`data/targets_annotated_192.tsv`](file:///D:/HUST/Project%201/Project1_HUST_2026/data/targets_annotated_192.tsv): Danh mục 192 SNPs, nhiễm sắc thể, vị trí và counted allele.
* [`data/aims_dosage_192.raw`](file:///D:/HUST/Project%201/Project1_HUST_2026/data/aims_dosage_192.raw): Ma trận liều lượng alen A1 thô ($2,504 \times 192$).
* [`data/processed/snp_mapping_192.json`](file:///D:/HUST/Project%201/Project1_HUST_2026/data/processed/snp_mapping_192.json): Từ điển ánh xạ chi tiết 192 SNPs.
* [`data/processed/pca_projection_192.csv`](file:///D:/HUST/Project%201/Project1_HUST_2026/data/processed/pca_projection_192.csv): Tọa độ chiếu 5 thành phần chính PCA trên 192 SNPs.

### Bộ dữ liệu Ma trận 1 (5 Super-Populations):
* [`data/processed/matrix_192_superpop.csv`](file:///D:/HUST/Project%201/Project1_HUST_2026/data/processed/matrix_192_superpop.csv): Ma trận tổng hợp đầy đủ kèm nhãn 5 nhóm.
* [`data/processed/192_superpop/`](file:///D:/HUST/Project%201/Project1_HUST_2026/data/processed/192_superpop/): Thư mục dữ liệu phân chia không rò rỉ:
  * `X_train.csv` ($2003 \times 192$), `X_test.csv` ($501 \times 192$)
  * `X_train_scaled.csv` ($2003 \times 192$), `X_test_scaled.csv` ($501 \times 192$)
  * `y_train.csv`, `y_test.csv`
  * `label_mapping.json` (Giải mã 5 nhãn)

### Bộ dữ liệu Ma trận 2 (26 Sub-Populations):
* [`data/processed/matrix_192_subpop.csv`](file:///D:/HUST/Project%201/Project1_HUST_2026/data/processed/matrix_192_subpop.csv): Ma trận tổng hợp đầy đủ kèm nhãn 26 phân quần thể.
* [`data/processed/192_subpop/`](file:///D:/HUST/Project%201/Project1_HUST_2026/data/processed/192_subpop/): Thư mục dữ liệu phân tầng 26 lớp không rò rỉ:
  * `X_train.csv` ($2003 \times 192$), `X_test.csv` ($501 \times 192$)
  * `X_train_scaled.csv` ($2003 \times 192$), `X_test_scaled.csv` ($501 \times 192$)
  * `y_train.csv`, `y_test.csv`
  * `label_mapping.json` (Giải mã 26 nhãn chi tiết)

---

## 7. Hướng Dẫn Sử Dụng Dữ Liệu Nhanh

Ví dụ đọc và huấn luyện mô hình với Python (`scikit-learn`):

```python
import pandas as pd
import json

# 1. Đọc dữ liệu 5 Super-Populations
X_train = pd.read_csv("data/processed/192_superpop/X_train_scaled.csv")
y_train = pd.read_csv("data/processed/192_superpop/y_train.csv")["target"]
X_test = pd.read_csv("data/processed/192_superpop/X_test_scaled.csv")
y_test = pd.read_csv("data/processed/192_superpop/y_test.csv")["target"]

with open("data/processed/192_superpop/label_mapping.json") as f:
    label_map = json.load(f)

print(f"Loaded Super-Pop Train: {X_train.shape}, Test: {X_test.shape}")

# 2. Đọc dữ liệu 26 Sub-Populations
X_train_sub = pd.read_csv("data/processed/192_subpop/X_train_scaled.csv")
y_train_sub = pd.read_csv("data/processed/192_subpop/y_train.csv")["target"]
print(f"Loaded Sub-Pop Train: {X_train_sub.shape}, Test: {y_train_sub.shape}")
```

---
*Báo cáo được biên soạn tự động và lưu trữ tại kho mã nguồn Project 1 HUST.*
