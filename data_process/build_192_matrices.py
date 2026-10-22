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
SUPER_DIR = os.path.join(PROCESSED_DIR, "192_superpop")
SUB_DIR = os.path.join(PROCESSED_DIR, "192_subpop")

os.makedirs(SUPER_DIR, exist_ok=True)
os.makedirs(SUB_DIR, exist_ok=True)

print("=" * 70)
print("BUILDING 2 MATRICES FOR 192 AISNPs: 5 SUPER-POPS & 26 SUB-POPS")
print("=" * 70)

# -------------------------------------------------------------
# 1. Đọc dữ liệu raw 192 SNPs và Metadata
# -------------------------------------------------------------
raw_dosage_path = os.path.join(DATA_DIR, "aims_dosage_192.raw")
metadata_path = os.path.join(DATA_DIR, "metadata.ped")
coords_path = os.path.join(DATA_DIR, "combined_192_grch37.json")

print("\n[Bước 1] Đọc dữ liệu raw và metadata...")
df_raw = pd.read_csv(raw_dosage_path, sep=r"\s+")
print(f"  - aims_dosage_192.raw: {df_raw.shape[0]} mẫu, {df_raw.shape[1]} cột")

df_meta = pd.read_csv(metadata_path, sep="\t")
print(f"  - metadata.ped: {df_meta.shape[0]} mẫu, {df_meta.shape[1]} cột")

with open(coords_path, "r", encoding="utf-8") as f:
    coords_dict = json.load(f)

# Ghép nối Inner Join qua IID
df_merged = pd.merge(df_raw, df_meta, left_on="IID", right_on="Individual ID", how="inner")
print(f"  - Khớp thành công: {df_merged.shape[0]} / 2,504 cá thể")

# Lọc bỏ siêu dữ liệu thừa
drop_cols = ["FID", "PAT", "MAT", "SEX", "PHENOTYPE", "Individual ID"]
df_merged = df_merged.drop(columns=[c for c in drop_cols if c in df_merged.columns])

# -------------------------------------------------------------
# 2. Ánh xạ tên cột tọa độ sang rsID chuẩn
# -------------------------------------------------------------
print("\n[Bước 2] Ánh xạ cột CHROM:POS sang rsID chuẩn...")
coord_to_rsid = {f"{info['chrom']}:{info['pos']}": rsid for rsid, info in coords_dict.items()}

rename_dict = {}
dosage_cols = []
counted_allele_dict = {}

for col in df_merged.columns:
    if col in ["IID", "Population", "Super_Population", "Gender"]:
        continue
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
print(f"  - Đã ánh xạ {len(rename_dict)} đặc trưng sang mã chuẩn rsID.")
print(f"  - Số lượng đặc trưng SNP: {len(dosage_cols)}")

# Kiểm tra missing values và miền giá trị
missing_count = df_merged[dosage_cols].isna().sum().sum()
print(f"  - Missing values: {missing_count} (0.00%)")
unique_vals = np.unique(df_merged[dosage_cols].values)
print(f"  - Miền giá trị dosage: {unique_vals}")

# Lưu từ điển chú giải 192 SNPs
with open(os.path.join(PROCESSED_DIR, "snp_mapping_192.json"), "w", encoding="utf-8") as f:
    json.dump(counted_allele_dict, f, indent=2)

with open(os.path.join(DATA_DIR, "targets_annotated_192.tsv"), "w", encoding="utf-8") as f:
    f.write("RSID\tCHROM\tPOS\tCOUNTED_ALLELE\n")
    for rsid in dosage_cols:
        info = counted_allele_dict.get(rsid, {})
        coord = info.get("coord", ":").split(":")
        f.write(f"{rsid}\t{coord[0]}\t{coord[1]}\t{info.get('counted_allele', '')}\n")

# -------------------------------------------------------------
# 3. MATRIX 1: 5 Super-Populations
# -------------------------------------------------------------
print("\n" + "-" * 60)
print("[MATRIX 1] Xây dựng ma trận cho 5 Siêu quần thể (Super-Populations)...")
print("-" * 60)

le_super = LabelEncoder()
df_super = df_merged[["IID", "Population", "Super_Population", "Gender"] + dosage_cols].copy()
df_super["Super_Population_Label"] = le_super.fit_transform(df_super["Super_Population"])

# Lưu file toàn bộ sạch
matrix_super_path = os.path.join(PROCESSED_DIR, "matrix_192_superpop.csv")
df_super.to_csv(matrix_super_path, index=False)
print(f"  - Đã lưu file ma trận tổng: {matrix_super_path} (Kích thước: {df_super.shape})")

# Bảng nhãn
super_mapping = {cls: int(idx) for idx, cls in enumerate(le_super.classes_)}
print(f"  - Bảng mã hóa 5 siêu quần thể: {super_mapping}")
with open(os.path.join(SUPER_DIR, "label_mapping.json"), "w", encoding="utf-8") as f:
    json.dump(super_mapping, f, indent=2)

# Stratified Split 80/20 theo Super_Population
train_idx_sp, test_idx_sp = train_test_split(
    df_super.index,
    test_size=0.20,
    random_state=42,
    stratify=df_super["Super_Population_Label"]
)

X_train_sp = df_super.loc[train_idx_sp, dosage_cols]
X_test_sp = df_super.loc[test_idx_sp, dosage_cols]
y_train_sp = df_super.loc[train_idx_sp, "Super_Population_Label"]
y_test_sp = df_super.loc[test_idx_sp, "Super_Population_Label"]

X_train_sp.to_csv(os.path.join(SUPER_DIR, "X_train.csv"), index=False)
X_test_sp.to_csv(os.path.join(SUPER_DIR, "X_test.csv"), index=False)
y_train_sp.to_csv(os.path.join(SUPER_DIR, "y_train.csv"), index=False, header=["target"])
y_test_sp.to_csv(os.path.join(SUPER_DIR, "y_test.csv"), index=False, header=["target"])

# Chuẩn hóa StandardScaler fit độc lập trên Train
scaler_sp = StandardScaler()
X_train_sp_scaled = pd.DataFrame(scaler_sp.fit_transform(X_train_sp), columns=dosage_cols)
X_test_sp_scaled = pd.DataFrame(scaler_sp.transform(X_test_sp), columns=dosage_cols)

X_train_sp_scaled.to_csv(os.path.join(SUPER_DIR, "X_train_scaled.csv"), index=False)
X_test_sp_scaled.to_csv(os.path.join(SUPER_DIR, "X_test_scaled.csv"), index=False)
print(f"  - Tập Train: {X_train_sp.shape[0]} mẫu, Test: {X_test_sp.shape[0]} mẫu")
print(f"  - Đã xuất đầy đủ X_train, X_test, X_train_scaled, X_test_scaled, y_train, y_test vào {SUPER_DIR}")

# -------------------------------------------------------------
# 4. MATRIX 2: 26 Sub-Populations
# -------------------------------------------------------------
print("\n" + "-" * 60)
print("[MATRIX 2] Xây dựng ma trận cho 26 Phân quần thể con (Sub-Populations)...")
print("-" * 60)

le_sub = LabelEncoder()
df_sub = df_merged[["IID", "Population", "Super_Population", "Gender"] + dosage_cols].copy()
df_sub["Population_Label"] = le_sub.fit_transform(df_sub["Population"])

# Lưu file toàn bộ sạch
matrix_sub_path = os.path.join(PROCESSED_DIR, "matrix_192_subpop.csv")
df_sub.to_csv(matrix_sub_path, index=False)
print(f"  - Đã lưu file ma trận tổng: {matrix_sub_path} (Kích thước: {df_sub.shape})")

# Bảng nhãn 26 quần thể
sub_mapping = {cls: int(idx) for idx, cls in enumerate(le_sub.classes_)}
print(f"  - Đã mã hóa 26 phân quần thể: {list(sub_mapping.keys())[:10]}... (tổng 26 lớp)")
with open(os.path.join(SUB_DIR, "label_mapping.json"), "w", encoding="utf-8") as f:
    json.dump(sub_mapping, f, indent=2)

# Stratified Split 80/20 theo Population (26 lớp)
train_idx_sub, test_idx_sub = train_test_split(
    df_sub.index,
    test_size=0.20,
    random_state=42,
    stratify=df_sub["Population_Label"]
)

X_train_sub = df_sub.loc[train_idx_sub, dosage_cols]
X_test_sub = df_sub.loc[test_idx_sub, dosage_cols]
y_train_sub = df_sub.loc[train_idx_sub, "Population_Label"]
y_test_sub = df_sub.loc[test_idx_sub, "Population_Label"]

X_train_sub.to_csv(os.path.join(SUB_DIR, "X_train.csv"), index=False)
X_test_sub.to_csv(os.path.join(SUB_DIR, "X_test.csv"), index=False)
y_train_sub.to_csv(os.path.join(SUB_DIR, "y_train.csv"), index=False, header=["target"])
y_test_sub.to_csv(os.path.join(SUB_DIR, "y_test.csv"), index=False, header=["target"])

# Chuẩn hóa StandardScaler fit độc lập trên Train
scaler_sub = StandardScaler()
X_train_sub_scaled = pd.DataFrame(scaler_sub.fit_transform(X_train_sub), columns=dosage_cols)
X_test_sub_scaled = pd.DataFrame(scaler_sub.transform(X_test_sub), columns=dosage_cols)

X_train_sub_scaled.to_csv(os.path.join(SUB_DIR, "X_train_scaled.csv"), index=False)
X_test_sub_scaled.to_csv(os.path.join(SUB_DIR, "X_test_scaled.csv"), index=False)
print(f"  - Tập Train: {X_train_sub.shape[0]} mẫu, Test: {X_test_sub.shape[0]} mẫu")
print(f"  - Đã xuất đầy đủ X_train, X_test, X_train_scaled, X_test_scaled, y_train, y_test vào {SUB_DIR}")

# -------------------------------------------------------------
# 5. Phân tích PCA & So sánh trên 192 SNPs
# -------------------------------------------------------------
print("\n" + "-" * 60)
print("[BƯỚC 5] Phân tích PCA trên không gian 192 SNPs...")
print("-" * 60)

pca_192 = PCA(n_components=5)
X_all_scaled_192 = scaler_sp.fit_transform(df_merged[dosage_cols])
X_pca_192 = pca_192.fit_transform(X_all_scaled_192)

df_pca_192 = pd.DataFrame({
    "IID": df_merged["IID"],
    "Population": df_merged["Population"],
    "Super_Population": df_merged["Super_Population"],
    "PC1": X_pca_192[:, 0],
    "PC2": X_pca_192[:, 1],
    "PC3": X_pca_192[:, 2],
    "PC4": X_pca_192[:, 3],
    "PC5": X_pca_192[:, 4]
})
pca_192_path = os.path.join(PROCESSED_DIR, "pca_projection_192.csv")
df_pca_192.to_csv(pca_192_path, index=False)
print(f"  - Đã lưu tọa độ PCA 192 SNPs: {pca_192_path}")
print("  - Tỷ lệ phương sai giải thích của 192 SNPs:")
for i, ratio in enumerate(pca_192.explained_variance_ratio_, 1):
    print(f"    PC{i}: {ratio*100:.2f}% (Tích lũy: {sum(pca_192.explained_variance_ratio_[:i])*100:.2f}%)")

print("\n" + "=" * 70)
print("XÂY DỰNG THÀNH CÔNG TRỌN BỘ 2 MA TRẬN 192 AISNPs!")
print("=" * 70)
