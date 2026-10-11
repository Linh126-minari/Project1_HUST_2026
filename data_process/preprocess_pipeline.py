import os
import json
import pandas as pd
import numpy as np
from sklearn.model_selection import train_test_split
from sklearn.preprocessing import StandardScaler, LabelEncoder
from sklearn.decomposition import PCA

BASE_DIR = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
DATA_DIR = os.path.join(BASE_DIR, "data")
PROCESSED_DIR = os.path.join(DATA_DIR, "processed")
os.makedirs(PROCESSED_DIR, exist_ok=True)

print("=" * 60)
print("1000 GENOMES - 55 KIDD AISNPs PREPROCESSING PIPELINE")
print("=" * 60)

# -------------------------------------------------------------
# Bước 1: Ghép nối dữ liệu (Data Integration)
# -------------------------------------------------------------
print("\n[Bước 1] Đọc và ghép nối dữ liệu...")
raw_dosage_path = os.path.join(DATA_DIR, "aims_dosage.raw")
metadata_path = os.path.join(DATA_DIR, "metadata.ped")
targets_annotated_path = os.path.join(DATA_DIR, "targets_annotated.tsv")

df_raw = pd.read_csv(raw_dosage_path, sep=r"\s+")
print(f"  - Dữ liệu dosage thô: {df_raw.shape[0]} mẫu, {df_raw.shape[1]} cột")

df_meta = pd.read_csv(metadata_path, sep="\t")
print(f"  - Dữ liệu metadata: {df_meta.shape[0]} mẫu, {df_meta.shape[1]} cột")

# Ghép nối bằng Inner Join theo mã định danh IID
df_merged = pd.merge(df_raw, df_meta, left_on="IID", right_on="Individual ID", how="inner")
print(f"  - Sau Inner Join: {df_merged.shape[0]} cá thể khớp hoàn toàn.")

# Lọc bỏ siêu dữ liệu thừa
meta_cols_to_drop = ["FID", "PAT", "MAT", "SEX", "PHENOTYPE", "Individual ID"]
df_merged = df_merged.drop(columns=[col for col in meta_cols_to_drop if col in df_merged.columns])

# -------------------------------------------------------------
# Bước 2: Kiểm định, làm sạch & Ánh xạ tên đặc trưng (Feature Renaming)
# -------------------------------------------------------------
print("\n[Bước 2] Kiểm định dữ liệu và ánh xạ cột sang rsID chuẩn...")

# Tạo từ điển ánh xạ từ CHROM:POS sang rsID
df_annot = pd.read_csv(targets_annotated_path, sep="\t")
coord_to_rsid = {f"{row['CHROM']}:{row['POS']}": row['RSID'] for _, row in df_annot.iterrows()}

rename_dict = {}
dosage_cols = []
counted_allele_dict = {}

for col in df_merged.columns:
    if col in ["IID", "Population", "Super_Population", "Gender"]:
        continue
    # col có định dạng CHROM:POS_ALLELE (vd: 1:159174683_C)
    if "_" in col:
        coord, counted_allele = col.rsplit("_", 1)
        if coord in coord_to_rsid:
            rsid = coord_to_rsid[coord]
            rename_dict[col] = rsid
            dosage_cols.append(rsid)
            counted_allele_dict[rsid] = {
                "coord": coord,
                "counted_allele": counted_allele
            }
        else:
            dosage_cols.append(col)
    else:
        dosage_cols.append(col)

df_merged = df_merged.rename(columns=rename_dict)
print(f"  - Đã ánh xạ thành công {len(rename_dict)} cột tọa độ sang mã chuẩn rsID.")

# Kiểm tra missing values
missing_counts = df_merged[dosage_cols].isna().sum().sum()
print(f"  - Tỷ lệ dữ liệu khuyết thiếu (Missing call rate): {missing_counts} ({missing_counts/df_merged[dosage_cols].size:.2%})")

# Kiểm tra miền giá trị
unique_values = np.unique(df_merged[dosage_cols].values)
print(f"  - Miền giá trị ma trận dosage: {unique_values} (Kỳ vọng: [0, 1, 2])")

# Lưu từ điển ánh xạ SNP
with open(os.path.join(PROCESSED_DIR, "snp_mapping.json"), "w", encoding="utf-8") as f:
    json.dump(counted_allele_dict, f, indent=2)

# -------------------------------------------------------------
# Bước 3: Định dạng Ma trận đặc trưng X và Vector nhãn y
# -------------------------------------------------------------
print("\n[Bước 3] Tách ma trận X, vector nhãn y và mã hóa nhãn...")
X_df = df_merged[dosage_cols].copy()
y_super = df_merged["Super_Population"].copy()
y_pop = df_merged["Population"].copy()

# Mã hóa nhãn Super_Population
label_encoder = LabelEncoder()
y_encoded = label_encoder.fit_transform(y_super)

label_mapping = {label: int(idx) for idx, label in enumerate(label_encoder.classes_)}
print(f"  - Bảng mã hóa Siêu quần thể: {label_mapping}")
with open(os.path.join(PROCESSED_DIR, "label_mapping.json"), "w", encoding="utf-8") as f:
    json.dump(label_mapping, f, indent=2)

# Xuất ma trận sạch tổng hợp
df_clean = df_merged[["IID", "Population", "Super_Population", "Gender"] + dosage_cols].copy()
df_clean["Super_Population_Label"] = y_encoded
clean_matrix_path = os.path.join(PROCESSED_DIR, "clean_ancestry_matrix.csv")
df_clean.to_csv(clean_matrix_path, index=False)
print(f"  - Đã lưu file ma trận dữ liệu sạch chuẩn: {clean_matrix_path}")

# -------------------------------------------------------------
# Bước 4: Phân chia tập Train/Test (Stratified Split) & Scaling
# -------------------------------------------------------------
print("\n[Bước 4] Phân chia Train/Test Split (80/20) chuẩn phân tầng (Stratified)...")
train_idx, test_idx = train_test_split(
    df_clean.index,
    test_size=0.20,
    random_state=42,
    stratify=y_encoded
)

X_train = X_df.loc[train_idx]
X_test = X_df.loc[test_idx]
y_train = pd.Series(y_encoded[train_idx], name="target", index=train_idx)
y_test = pd.Series(y_encoded[test_idx], name="target", index=test_idx)

print(f"  - Tập huấn luyện (Train): {X_train.shape[0]} mẫu x {X_train.shape[1]} đặc trưng")
print(f"  - Tập kiểm thử (Test): {X_test.shape[0]} mẫu x {X_test.shape[1]} đặc trưng")

# Phân bố trong Train và Test
print("  - Phân bố nhãn tập Train:", dict(pd.Series(y_super.loc[train_idx]).value_counts()))
print("  - Phân bố nhãn tập Test: ", dict(pd.Series(y_super.loc[test_idx]).value_counts()))

# Lưu phiên bản Dosage thô (0, 1, 2) cho mô hình Tree (RF, XGBoost)
X_train.to_csv(os.path.join(PROCESSED_DIR, "X_train.csv"), index=False)
X_test.to_csv(os.path.join(PROCESSED_DIR, "X_test.csv"), index=False)
y_train.to_csv(os.path.join(PROCESSED_DIR, "y_train.csv"), index=False)
y_test.to_csv(os.path.join(PROCESSED_DIR, "y_test.csv"), index=False)

# Chuẩn hóa StandardScaler: FIT CHỈ TRÊN TRAIN, transform trên TEST (Chống Data Leakage)
scaler = StandardScaler()
X_train_scaled = pd.DataFrame(scaler.fit_transform(X_train), columns=dosage_cols)
X_test_scaled = pd.DataFrame(scaler.transform(X_test), columns=dosage_cols)

X_train_scaled.to_csv(os.path.join(PROCESSED_DIR, "X_train_scaled.csv"), index=False)
X_test_scaled.to_csv(os.path.join(PROCESSED_DIR, "X_test_scaled.csv"), index=False)
print("  - Đã chuẩn hóa StandardScaler độc lập trên tập Train và lưu vào X_train_scaled.csv, X_test_scaled.csv.")

# -------------------------------------------------------------
# Bước 5: Khám phá Dữ liệu (EDA) & Phân tích Thành phần chính (PCA)
# -------------------------------------------------------------
print("\n[Bước 5] Phân tích thống kê tần số alen và giảm chiều dữ liệu (PCA)...")

# 1. Tính tần số alen theo từng Siêu quần thể
freq_records = []
for rsid in dosage_cols:
    record = {"RSID": rsid}
    for sp in label_encoder.classes_:
        sub_dosages = df_clean[df_clean["Super_Population"] == sp][rsid]
        # Dosage là số lượng alen A1: tần số alen p = sum(dosage) / (2 * n)
        allele_freq = sub_dosages.sum() / (2.0 * len(sub_dosages))
        record[f"Freq_{sp}"] = round(allele_freq, 4)
    # Tính F_ST xấp xỉ hoặc min/max
    freqs = [record[f"Freq_{sp}"] for sp in label_encoder.classes_]
    record["Freq_Min"] = min(freqs)
    record["Freq_Max"] = max(freqs)
    record["Delta_Max_Min"] = round(max(freqs) - min(freqs), 4)
    freq_records.append(record)

df_freq = pd.DataFrame(freq_records)
freq_path = os.path.join(PROCESSED_DIR, "allele_frequencies_by_population.csv")
df_freq.to_csv(freq_path, index=False)
print(f"  - Đã xuất bảng tần số alen 5 siêu quần thể: {freq_path}")
print("  - Top 5 SNP có mức độ phân hóa (Delta Max - Min) cao nhất:")
print(df_freq.sort_values(by="Delta_Max_Min", ascending=False)[["RSID", "Delta_Max_Min", "Freq_AFR", "Freq_EUR", "Freq_EAS", "Freq_SAS", "Freq_AMR"]].head().to_string(index=False))

# 2. PCA trên toàn bộ 2504 mẫu
pca = PCA(n_components=5)
X_all_scaled = scaler.fit_transform(X_df)
X_pca = pca.fit_transform(X_all_scaled)

df_pca = pd.DataFrame({
    "IID": df_clean["IID"],
    "Population": df_clean["Population"],
    "Super_Population": df_clean["Super_Population"],
    "PC1": X_pca[:, 0],
    "PC2": X_pca[:, 1],
    "PC3": X_pca[:, 2],
    "PC4": X_pca[:, 3],
    "PC5": X_pca[:, 4]
})
pca_path = os.path.join(PROCESSED_DIR, "pca_projection.csv")
df_pca.to_csv(pca_path, index=False)
print(f"  - Đã tính toán và lưu tọa độ PCA: {pca_path}")
print(f"  - Tỷ lệ phương sai giải thích (Explained Variance Ratio):")
for i, ratio in enumerate(pca.explained_variance_ratio_, 1):
    print(f"    PC{i}: {ratio*100:.2f}% (Tích lũy: {sum(pca.explained_variance_ratio_[:i])*100:.2f}%)")

print("\n" + "=" * 60)
print("PIPELINE HOÀN THÀNH XUẤT SẮC!")
print("=" * 60)
