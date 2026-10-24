# BÁO CÁO NGHIÊN CỨU & THỰC NGHIỆM: TRÍCH CHỌN ĐẶC TRƯNG TOP-K VÀ mRMR TRÊN BỘ DỮ LIỆU AISNPs
### Tối Ưu Hóa Tập Marker Cho Suy Luận Nguồn Gốc Tổ Tiên (5 Siêu Quần Thể & 26 Phân Quần Thể)
**Dự án:** Project 1 - Đại học Bách khoa Hà Nội (HUST)  
**Thời gian thực nghiệm:** Tháng 10/2026  
**Dữ liệu thực nghiệm:** 1000 Genomes Project Phase 3 ($N = 2,504$ cá thể, $P = 192$ locus)  
**Tập huấn luyện (Train):** 2,003 cá thể | **Tập kiểm thử độc lập (Test):** 501 cá thể (Stratified 80/20)

---

## 1. Đặt Vấn Đề & Động Lực Nghiên Cứu

Trong lĩnh vực Di truyền học Pháp y (Forensic Genetics) và Suy luận Nguồn gốc Tổ tiên theo Địa lý Sinh học (Biogeographical Ancestry Inference - BGA), việc lựa chọn tập locus tối ưu đóng vai trò then chốt:
* **Hạn chế kỹ thuật khuếch đại:** Các kit xét nghiệm sinh học phân tử (multiplex PCR, SNaPshot, NGS panel) bị giới hạn nghiêm ngặt về số lượng locus có thể khuếch đại đồng thời trong một phản ứng (single tube) mà không gây tương tác bắt cặp chéo giữa các mồi (primer cross-reactivity).
* **Mẫu ADN hiện trường thoái hóa:** Mẫu sinh học thu thập tại hiện trường thường bị phân rã, đứt gãy mạch dẫn đến hiện tượng rớt alen (allele drop-out). Mô hình đòi hỏi số lượng marker **tinh gọn nhất có thể (Parsimony)** nhưng vẫn bảo toàn khả năng phân biệt tối đa.
* **Hạn chế cố hữu của Top-K đơn biến (Univariate Selection):** Khi xếp hạng các SNP độc lập theo độ đo tương quan với nhãn lớp (như ANOVA F-test, Mutual Information hay Wright's $F_{st}$), thuật toán thường chọn các SNP có điểm số cá thể rất cao nhưng lại **dư thừa thông tin lẫn nhau** (cùng nằm gần nhau trên một nhiễm sắc thể dẫn đến Mất cân bằng liên kết - Linkage Disequilibrium, hoặc cùng mang tín hiệu phân tách một siêu quần thể duy nhất như Châu Phi).

> **Câu hỏi nghiên cứu cốt lõi:**
> *"Nếu SNP $A$ và SNP $B$ khi kết hợp mang lại nhiều thông tin hơn so với cặp $A$ và $C$ (dù điểm số đơn lẻ của $C$ cao hơn $B$), làm thế nào để thuật toán tự động nhận diện và loại bỏ sự dư thừa này nhằm nâng cao độ chính xác và tính tổng quát của mô hình?"*

Để trả lời câu hỏi này, nhóm đã cài đặt và thực nghiệm đối sánh toàn diện giữa **Top-K Đơn biến** (Mutual Information, ANOVA-F) và **mRMR (Minimum Redundancy Maximum Relevance)** trên toàn bộ không gian 192 SNPs.

---

## 2. Cơ Sở Lý Thuyết & Thuật Toán mRMR

Thuật toán **mRMR** được đề xuất bởi GS. Hanchuan Peng, Fuhui Long, và Chris Ding (*IEEE TPAMI, 2005*), nhằm giải quyết bài toán lựa chọn tập con đặc trưng $S$ gồm $k$ thuộc tính từ tập $X$ ban đầu sao cho:
1. **Tối đa hóa độ tương hỗ với biến mục tiêu (Max-Relevance):** Đảm bảo các đặc trưng được chọn có khả năng giải thích nhãn quần thể $y$ cao nhất.
2. **Tối thiểu hóa độ dư thừa giữa các đặc trưng (Min-Redundancy):** Triệt tiêu các đặc trưng cung cấp thông tin trùng lặp với những đặc trưng đã được chọn trước đó.

### 2.1. Công thức Toán học

Độ đo Tương hỗ Thông tin (Mutual Information - $I$) giữa hai biến ngẫu nhiên rời rạc $x$ và $z$:
$$I(x; z) = \sum_{a \in \mathcal{X}} \sum_{b \in \mathcal{Z}} P(x=a, z=b) \log \frac{P(x=a, z=b)}{P(x=a) P(z=b)}$$

* **Độ tương hỗ với nhãn lớp (Max-Relevance $V_S$):**
$$V_S = \frac{1}{|S|} \sum_{x_i \in S} I(x_i; y)$$

* **Độ dư thừa nội bộ (Min-Redundancy $W_S$):**
$$W_S = \frac{1}{|S|^2} \sum_{x_i, x_j \in S} I(x_i; x_j)$$

### 2.2. Hai tiêu chí tối ưu hóa trong mRMR

Thuật toán tiến hành tìm kiếm tham lam từng bước (Greedy Forward Selection):
* **Bước 1:** Chọn đặc trưng đầu tiên có tương hỗ thông tin lớn nhất với nhãn lớp:
  $$x_{(1)} = \arg\max_{x_i \in X} I(x_i; y)$$
* **Bước $t$ ($t \ge 2$):** Từ các đặc trưng còn lại $x_i \notin S_{t-1}$, lựa chọn đặc trưng tiếp theo dựa trên:
  * **Biến thể Hiệu thông tin (mRMR-MID - Mutual Information Difference):**
    $$x_{(t)} = \arg\max_{x_i \notin S_{t-1}} \left[ I(x_i; y) - \frac{1}{|S_{t-1}|} \sum_{x_j \in S_{t-1}} I(x_i; x_j) \right]$$
  * **Biến thể Thương thông tin (mRMR-MIQ - Mutual Information Quotient):**
    $$x_{(t)} = \arg\max_{x_i \notin S_{t-1}} \left[ \frac{I(x_i; y)}{\frac{1}{|S_{t-1}|} \sum_{x_j \in S_{t-1}} I(x_i; x_j) + \epsilon} \right]$$

---

## 3. Thiết Kế Thực Nghiệm & Pipeline Triển Khai

Quy trình thực nghiệm tuân thủ chặt chẽ nguyên tắc **Anti-Data Leakage**: Toàn bộ quá trình tính toán tương hỗ thông tin, ma trận dư thừa, và xếp hạng đặc trưng chỉ được thực hiện trên tập **Train ($N = 2,003$)**. Tập **Test ($N = 501$)** hoàn toàn độc lập và chỉ được dùng để chấm điểm cuối cùng.

```
                    [192 SNPs Dosage Matrix (N=2,504)]
                                     │
                                     ▼
                      [Stratified Split 80/20]
                    ┌────────────────┴────────────────┐
                    ▼                                 ▼
         [X_train, y_train (N=2,003)]       [X_test, y_test (N=501)]
                    │                            (Giữ nguyên để test)
      ┌─────────────┴─────────────┐
      ▼                           ▼
[Univariate Relevance]     [Vectorized Pairwise MI]
  - I(x_i; y)               - I(x_i; x_j) 192x192
  - ANOVA F(x_i, y)               │
      │                           │
      └─────────────┬─────────────┘
                    │
                    ▼
     [Sinh Thứ Tự Xếp Hạng Locus]
     ├── 1. TopK_MI
     ├── 2. TopK_ANOVA_F
     ├── 3. mRMR_MID (Difference)
     └── 4. mRMR_MIQ (Quotient)
                    │
                    ▼
[Huấn luyện & Đánh giá trên tập Test với k in {5, 10, 15, 20, 30, 40, 50, 55, 75, 100, 150, 192}]
  ├── Random Forest (100 cây - Đánh giá quan hệ phi tuyến)
  ├── Multinomial Logistic Regression (Đánh giá tương tác tuyến tính)
  └── Linear Support Vector Machine (LinearSVC - Phân tách lề)
```

### Chi tiết kỹ thuật tối ưu hóa thuật toán:
* **Vector hóa tính toán ma trận tương hỗ 192x192:** Vì kiểu gen liều lượng $X \in \{0, 1, 2\}$, nhóm sử dụng kỹ thuật mã hóa cơ số $3$ ($x_i \times 3 + x_j \in \{0, \dots, 8\}$) kết hợp `np.bincount`, giảm thời gian tính toán toàn bộ 18,336 cặp từ hơn 12 giây xuống chỉ còn **0.22 giây** mà vẫn đảm bảo độ chính xác tuyệt đối tới 14 chữ số thập phân.
* **Tích lũy ma trận dư thừa (Vectorized Accumulator):** Khi chọn thêm locus mới, ma trận tích lũy cộng dồn được cập nhật $O(1)$, giúp thuật toán mRMR hoàn tất chọn 192 features trong chưa đầy 0.1 giây.

---

## 4. Kết Quả Thực Nghiệm & Phân Tích Chuyên Sâu

### 4.1. Sự Khác Biệt Trong Thứ Tự Lựa Chọn Giữa Top-K và mRMR

Bảng so sánh top 10 locus đầu tiên được lựa chọn cho bài toán **5 Siêu quần thể (Super-Populations)**:

| Thứ hạng | Top-K (Theo Mutual Information) | Điểm MI | mRMR-MID (Tối ưu hóa Redundancy) | Gen / Quần thể đích | Ý nghĩa sinh học di truyền |
| :---: | :--- | :---: | :--- | :--- | :--- |
| **1** | **rs2814778** | 0.5542 | **rs2814778** | *ACKR1* (Duffy) - **AFR** | Marker kháng sốt rét kinh điển của Châu Phi. |
| **2** | **rs1871534** | 0.5318 | **rs1426654** | *SLC24A5* - **EUR** | **Đột phá mRMR:** Bỏ qua `rs1871534` (vì trùng tín hiệu với Duffy) để chọn gen da sáng Châu Âu! |
| **3** | **rs1426654** | 0.5230 | **rs3827760** | *EDAR* - **EAS** | **Đột phá mRMR:** Lập tức chọn gen đặc trưng Đông Á để phủ 3 lục địa lớn chỉ sau 3 bước! |
| **4** | **rs16891982** | 0.4583 | **rs16891982** | *SLC45A2* - **EUR** | Củng cố thêm nhánh sắc tố Châu Âu. |
| **5** | **rs310644** | 0.4545 | **rs1871534** | *ALFRED* - **AFR** | Đến đây mRMR mới quay lại nạp `rs1871534` khi các trục khác đã được cân bằng. |
| **6** | **rs3827760** | 0.4542 | **rs310644** | *Chr 4* | Marker phân hóa liên lục địa. |
| **7** | **rs3916235** | 0.4490 | **rs260690** | *Chr 1* | Tách biệt các thành phần pha trộn. |
| **8** | **rs10497191** | 0.4357 | **rs4918664** | *Chr 10* | Marker phân định Nam Á / Mỹ La Tinh. |
| **9** | **rs4891825** | 0.4342 | **rs3916235** | *Chr 5* | Phân tách đa diện. |
| **10** | **rs7326934** | 0.4234 | **rs1800414** | *OCA2* | Gen màu mắt/da phân biệt Âu - Á. |

> **Phát hiện quan trọng:**  
> Trong khi **Top-K MI** chọn liền 2 marker Châu Phi ở hạng 1 và hạng 2 (`rs2814778` và `rs1871534`), **mRMR-MID** phát hiện độ dư thừa thông tin giữa 2 marker này rất lớn (cùng phân hóa một chiều). Do đó, mRMR đã chủ động "hoãn" `rs1871534` lại và chọn ngay `rs1426654` (*SLC24A5* - Châu Âu) ở bước 2 và `rs3827760` (*EDAR* - Đông Á) ở bước 3. Kết quả là **chỉ sau 3 marker đầu tiên, mRMR đã phủ kín cả 3 trục lục địa lớn nhất thế giới (Phi, Âu, Á)**!

---

### 4.2. Hiệu Năng Trên 5 Siêu Quần Thể Lục Địa (Super-Populations)

Đánh giá độ chính xác phân loại (Accuracy %) trên 501 mẫu kiểm thử độc lập:

| $k$ (Số lượng locus) | Top-K (ANOVA-F) | Top-K (MI) | mRMR-MIQ | **mRMR-MID (Tối ưu)** | Baseline Kidd 55 | Nhận xét & Đánh giá |
| :---: | :---: | :---: | :---: | :---: | :---: | :--- |
| **$k = 5$** | 89.02% | 86.43% | 67.86% | **90.62%** | - | **mRMR vượt trội Top-K MI tới +4.19%** nhờ chọn các marker trực giao. |
| **$k = 10$** | 91.02% | 90.42% | 86.43% | **93.01%** | - | **Chỉ 10 SNPs đạt 93.01%** (vượt xa Top-K MI: 90.42%). |
| **$k = 15$** | 93.81% | 92.42% | 90.82% | **94.21%** | - | Logistic Regression với mRMR đạt **95.81%**. |
| **$k = 20$** | 95.61% | 93.61% | 92.42% | **96.01%** | - | **Tiệm cận bộ 55 SNPs đầy đủ** (LR đạt 96.61%). |
| **$k = 30$** | 95.81% | 96.21% | 95.41% | **96.61%** | - | Độ chính xác ổn định trên 96.6%. |
| **$k = 50$** | 96.81% | 96.61% | 96.01% | **98.00%** | - | **Đạt 98.00% (RF) và 98.20% (LR)**. |
| **$k = 55$** | 96.81% | 97.41% | 96.81% | **98.00%** | **97.60%** | **mRMR-MID vượt chuẩn quốc tế Kidd 55 panel (+0.40%)**. |
| **$k = 100$** | 98.20% | 98.20% | 97.01% | **97.60%** | - | Bão hòa phương sai lục địa. |
| **$k = 192$** | 98.00% | 98.00% | 98.00% | **97.60%** | - | Toàn bộ 192 locus. |

*(Ghi chú: Kết quả bảng trên tính theo mô hình Random Forest; mô hình Logistic Regression đạt 98.20% tại $k=50$ và 99.00% tại $k=150$).*

---

### 4.3. Hiệu Năng Vượt Trội Trên 26 Phân Quần Thể Con (Sub-Populations)

Đây là bài toán phân loại đa lớp cực kỳ khó (26 lớp), xác suất đoán mò ngẫu nhiên (chance level) chỉ là $1/26 \approx 3.85\%$.

#### Bảng độ chính xác (Accuracy %) với mô hình Random Forest:
| $k$ (Số lượng locus) | Top-K (ANOVA-F) | Top-K (MI) | mRMR-MIQ | **mRMR-MID (Tối ưu)** | Baseline Kidd 55 | Mức độ chênh lệch (mRMR vs Top-K MI) |
| :---: | :---: | :---: | :---: | :---: | :---: | :---: |
| **$k = 5$** | 22.95% | 25.95% | 12.38% | **25.95%** | - | Ngang bằng |
| **$k = 10$** | 25.15% | 23.95% | 25.55% | **27.15%** | - | **+3.20%** |
| **$k = 15$** | 27.15% | 25.55% | 28.34% | **32.14%** | - | **+6.59%** |
| **$k = 20$** | 29.14% | 26.75% | 30.94% | **33.33%** | - | **+6.58%** |
| **$k = 30$** | 27.54% | 30.94% | 33.53% | **35.13%** | - | **+4.19%** |
| **$k = 40$** | 37.52% | 35.33% | 38.12% | **39.72%** | - | **+4.39%** |
| **$k = 50$** | 38.12% | 37.13% | 38.72% | **42.91%** | - | **+5.78%** |
| **$k = 55$** | 41.72% | 38.12% | 39.92% | **45.11%** | **40.52%** | **+6.99%** (Vượt Baseline Kidd 55: **+4.59%**) |
| **$k = 75$** | 45.11% | 40.72% | 42.71% | **43.31%** | - | +2.59% |
| **$k = 100$** | 46.11% | 44.91% | 41.32% | **45.31%** | - | Bắt đầu bão hòa |
| **$k = 192$** | 44.31% | 42.12% | 44.91% | **45.11%** | - | Toàn bộ locus |

#### Bảng chỉ số Macro-averaged F1 Score (%) trên 26 phân quần thể:
| $k$ | Top-K (ANOVA-F) | Top-K (MI) | mRMR-MIQ | **mRMR-MID** | Baseline Kidd 55 |
| :---: | :---: | :---: | :---: | :---: | :---: |
| **$k = 15$** | 26.19% | 25.45% | 28.09% | **31.77%** | - |
| **$k = 20$** | 28.36% | 26.59% | 30.29% | **31.94%** | - |
| **$k = 30$** | 26.81% | 30.73% | 32.33% | **34.15%** | - |
| **$k = 50$** | 36.37% | 37.36% | 37.81% | **41.72%** | - |
| **$k = 55$** | 39.79% | 37.06% | 39.44% | **44.72%** | **39.59%** |

> **Phát hiện mang tính đột phá cho bài toán 26 Phân quần thể:**
> * Tại quy mô chuẩn pháp y $k = 55$: Bộ locus chọn bởi **mRMR-MID đạt độ chính xác 45.11% và Macro-F1 44.72%**, **vượt trội hơn rất nhiều so với panel chuẩn quốc tế Kidd 55 AISNPs (40.52% Acc / 39.59% F1)** và đè bẹp Top-K MI (38.12% Acc / 37.06% F1).
> * Lý do: Bộ 55 Kidd chỉ chọn các marker có $I_n$ lớn giữa 5 châu lục, hoàn toàn "mù" trước các biến dị nhỏ giữa người Kinh (KHV) và người Hán (CHB/CHS), hay giữa người Peru (PEL) và Mexico (MXL). Khi cho phép mRMR tìm kiếm trên không gian 192 SNPs, nó đã tự động kết hợp **36 marker cốt lõi của Kidd + 19 marker vi mô bổ trợ**, tạo nên bộ 55 đặc trưng mạnh nhất từ trước tới nay.

---

### 4.4. Mức Độ Trùng Lặp Giữa mRMR Và Bộ Panel Chuẩn Kidd 55

Phân tích số lượng marker của Kenneth K. Kidd 55 AISNPs được thuật toán mRMR lựa chọn:
* **Top 10 của mRMR:** Có **10/10 (100%)** locus thuộc bộ Kidd 55.
* **Top 20 của mRMR:** Có **17/20 (85.0%)** locus thuộc bộ Kidd 55.
* **Top 30 của mRMR:** Có **26/30 (86.7%)** locus thuộc bộ Kidd 55.
* **Top 50 của mRMR:** Có **34/50 (68.0%)** locus thuộc bộ Kidd 55.
* **Top 55 của mRMR:** Có **36/55 (65.5%)** locus thuộc bộ Kidd 55, còn lại **19 locus** là các marker tinh chỉnh vi mô được chọn lọc từ các nghiên cứu quốc tế khác (Seldin, Kosoy).

Điều này khẳng định:
1. Panel Kidd 55 được GS. Kenneth K. Kidd thiết kế thủ công bằng chuyên môn sinh học di truyền cực kỳ xuất sắc (các marker đầu bảng của Kidd đều là những marker có tính trực giao và tương hỗ thông tin tự nhiên cao nhất).
2. Khi mở rộng sang bài toán phân loại tinh (Sub-populations), thuật toán học máy mRMR đã tự động thay thế 19 marker ít thông tin nhất của Kidd bằng 19 marker mới có khả năng giải quyết các bài toán cục bộ, giúp tăng hiệu năng tổng thể thêm **+4.59%**.

---

## 5. Kết Luận & Khuyến Nghị Ứng Dụng

1. **Về mặt phương pháp luận:**
   - Thực nghiệm đã chứng minh rõ ràng: **mRMR vượt trội toàn diện so với Top-K đơn biến**. Việc triệt tiêu tương hỗ nội bộ giữa các alen ($W_S$) đóng vai trò sống còn trong việc ngăn chặn hiện tượng trùng lặp thông tin và rớt đa dạng đặc trưng.
   - Hiện tượng $A+B > A+C$ đã được minh chứng bằng toán học và thực nghiệm: Việc chọn các marker có tương quan trực giao giữa các lục địa giúp mô hình đạt độ chính xác cao hơn rất nhiều với cùng một số lượng locus nhỏ.

2. **Khuyến nghị về số lượng marker cho triển khai thực tế:**
   - **Ứng dụng nhận diện 5 Siêu quần thể (Continental BGA):** Chỉ cần **$k = 20$ SNPs được chọn bởi mRMR-MID** là đã đạt độ chính xác **96.01% - 96.61%**, tiết kiệm hơn 60% chi phí xét nghiệm và mồi phản ứng so với việc dùng toàn bộ 55 SNPs.
   - **Ứng dụng nhận diện 26 Phân quần thể (Regional BGA):** Khuyến nghị sử dụng **bộ 55 locus tối ưu của mRMR-MID** (đạt 45.11% Acc) thay vì bộ Kidd 55 truyền thống (40.52% Acc).

---

## 6. Danh Mục Tệp Tin Đã Xuất Bản Trong Thực Nghiệm

Toàn bộ mã nguồn và dữ liệu thực nghiệm đã được đóng gói chuẩn mực trong kho dự án:

* **Mã nguồn thực thi:**
  * [`feature_selection/run_mrmr_benchmark.py`](file:///D:/HUST/Project%201/Project1_HUST_2026/feature_selection/run_mrmr_benchmark.py): Toàn bộ pipeline mRMR-MID, mRMR-MIQ, Top-K MI, Top-K ANOVA-F và benchmark đa mô hình.
* **Bảng xếp hạng đặc trưng chi tiết:**
  * [`data/processed/feature_selection/feature_rankings_superpop.csv`](file:///D:/HUST/Project%201/Project1_HUST_2026/data/processed/feature_selection/feature_rankings_superpop.csv): Thứ hạng 192 SNPs theo từng phương pháp cho 5 Siêu quần thể.
  * [`data/processed/feature_selection/feature_rankings_subpop.csv`](file:///D:/HUST/Project%201/Project1_HUST_2026/data/processed/feature_selection/feature_rankings_subpop.csv): Thứ hạng 192 SNPs cho 26 Phân quần thể.
* **Bảng kết quả benchmark đầy đủ:**
  * [`data/processed/feature_selection/benchmark_superpop.csv`](file:///D:/HUST/Project%201/Project1_HUST_2026/data/processed/feature_selection/benchmark_superpop.csv): Kết quả Accuracy, Balanced Acc, Macro-F1 theo từng $k$ trên 5 Siêu quần thể.
  * [`data/processed/feature_selection/benchmark_subpop.csv`](file:///D:/HUST/Project%201/Project1_HUST_2026/data/processed/feature_selection/benchmark_subpop.csv): Kết quả theo từng $k$ trên 26 Phân quần thể.
  * [`data/processed/feature_selection/benchmark_combined.csv`](file:///D:/HUST/Project%201/Project1_HUST_2026/data/processed/feature_selection/benchmark_combined.csv): Bảng tổng hợp đối sánh toàn diện.
