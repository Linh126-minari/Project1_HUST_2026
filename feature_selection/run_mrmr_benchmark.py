"""
Feature Selection Benchmark: Top-K (MI & ANOVA-F) vs mRMR (MID & MIQ)
Project 1 - Ancestry Informative Markers (AISNPs)
Author: Antigravity Team
Date: October 2026
"""

import os
import json
import time
import numpy as np
import pandas as pd
from sklearn.feature_selection import mutual_info_classif, f_classif
from sklearn.ensemble import RandomForestClassifier
from sklearn.linear_model import LogisticRegression
from sklearn.svm import LinearSVC
from sklearn.metrics import accuracy_score, balanced_accuracy_score, f1_score

# -----------------------------------------------------------------------------
# Configuration and Paths
# -----------------------------------------------------------------------------
BASE_DIR = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
DATA_DIR = os.path.join(BASE_DIR, "data")
PROCESSED_DIR = os.path.join(DATA_DIR, "processed")
SUPER_DIR = os.path.join(PROCESSED_DIR, "192_superpop")
SUB_DIR = os.path.join(PROCESSED_DIR, "192_subpop")
OUTPUT_DIR = os.path.join(PROCESSED_DIR, "feature_selection")
os.makedirs(OUTPUT_DIR, exist_ok=True)

# -----------------------------------------------------------------------------
# 1. Fast Vectorized Mutual Information between Discrete Features
# -----------------------------------------------------------------------------
def compute_fast_pairwise_mi(X):
    """
    Computes pairwise mutual information matrix for discrete SNP genotypes {0, 1, 2}.
    X: numpy array of shape (N, P), dtype int
    Returns: P x P matrix of mutual information (in nats)
    """
    N, P = X.shape
    mi_matrix = np.zeros((P, P), dtype=np.float64)
    
    # Precompute marginal distributions P(x_i)
    p_single = np.zeros((P, 3))
    for i in range(P):
        p_single[i] = np.bincount(X[:, i], minlength=3) / N
        
    for i in range(P):
        for j in range(i + 1, P):
            # Pair count in {0, ..., 8} via x_i * 3 + x_j
            joint = np.bincount(X[:, i] * 3 + X[:, j], minlength=9).reshape(3, 3) / N
            px_py = np.outer(p_single[i], p_single[j])
            
            nz = joint > 0
            mi = np.sum(joint[nz] * np.log(joint[nz] / px_py[nz]))
            mi_matrix[i, j] = mi
            mi_matrix[j, i] = mi
            
    return mi_matrix

# -----------------------------------------------------------------------------
# 2. mRMR Implementations (MID & MIQ)
# -----------------------------------------------------------------------------
def mrmr_mid(relevance, redundancy_matrix, n_features_to_select=None):
    """
    mRMR Mutual Information Difference (MID)
    Score = I(x_i; y) - (1/|S|) * sum_{j in S} I(x_i; x_j)
    """
    P = len(relevance)
    if n_features_to_select is None:
        n_features_to_select = P
        
    selected = []
    candidates = list(range(P))
    
    # First feature: maximum relevance
    first = int(np.argmax(relevance))
    selected.append(first)
    candidates.remove(first)
    
    # Pre-accumulated sum of redundancy with selected features
    accum_redundancy = redundancy_matrix[:, first].copy()
    
    while len(selected) < n_features_to_select and candidates:
        cand_arr = np.array(candidates)
        mean_redundancy = accum_redundancy[cand_arr] / len(selected)
        scores = relevance[cand_arr] - mean_redundancy
        best_idx = np.argmax(scores)
        best_feature = candidates[best_idx]
        
        selected.append(best_feature)
        candidates.remove(best_feature)
        accum_redundancy += redundancy_matrix[:, best_feature]
        
    return selected

def mrmr_miq(relevance, redundancy_matrix, n_features_to_select=None, eps=1e-5):
    """
    mRMR Mutual Information Quotient (MIQ)
    Score = I(x_i; y) / ((1/|S|) * sum_{j in S} I(x_i; x_j) + eps)
    """
    P = len(relevance)
    if n_features_to_select is None:
        n_features_to_select = P
        
    selected = []
    candidates = list(range(P))
    
    # First feature: maximum relevance
    first = int(np.argmax(relevance))
    selected.append(first)
    candidates.remove(first)
    
    accum_redundancy = redundancy_matrix[:, first].copy()
    
    while len(selected) < n_features_to_select and candidates:
        cand_arr = np.array(candidates)
        mean_redundancy = accum_redundancy[cand_arr] / len(selected)
        scores = relevance[cand_arr] / (mean_redundancy + eps)
        best_idx = np.argmax(scores)
        best_feature = candidates[best_idx]
        
        selected.append(best_feature)
        candidates.remove(best_feature)
        accum_redundancy += redundancy_matrix[:, best_feature]
        
    return selected

# -----------------------------------------------------------------------------
# 3. Model Evaluation Function
# -----------------------------------------------------------------------------
def evaluate_feature_subset(X_train_raw, X_test_raw, X_train_scl, X_test_scl, y_train, y_test, features):
    """
    Evaluates a specific feature subset across multiple classifiers
    """
    results = {}
    
    # 1. Random Forest (on raw integer dosage)
    rf = RandomForestClassifier(n_estimators=100, random_state=42, n_jobs=-1)
    rf.fit(X_train_raw[features], y_train)
    y_pred_rf = rf.predict(X_test_raw[features])
    results["RandomForest"] = {
        "accuracy": accuracy_score(y_test, y_pred_rf),
        "balanced_acc": balanced_accuracy_score(y_test, y_pred_rf),
        "macro_f1": f1_score(y_test, y_pred_rf, average="macro")
    }
    
    # 2. Logistic Regression (on scaled z-score)
    lr = LogisticRegression(max_iter=1000, random_state=42)
    lr.fit(X_train_scl[features], y_train)
    y_pred_lr = lr.predict(X_test_scl[features])
    results["LogisticRegression"] = {
        "accuracy": accuracy_score(y_test, y_pred_lr),
        "balanced_acc": balanced_accuracy_score(y_test, y_pred_lr),
        "macro_f1": f1_score(y_test, y_pred_lr, average="macro")
    }
    
    # 3. Linear SVC (on scaled z-score)
    svc = LinearSVC(max_iter=2000, random_state=42, dual="auto")
    svc.fit(X_train_scl[features], y_train)
    y_pred_svc = svc.predict(X_test_scl[features])
    results["LinearSVC"] = {
        "accuracy": accuracy_score(y_test, y_pred_svc),
        "balanced_acc": balanced_accuracy_score(y_test, y_pred_svc),
        "macro_f1": f1_score(y_test, y_pred_svc, average="macro")
    }
    
    return results

# -----------------------------------------------------------------------------
# 4. Pipeline Execution for a Given Scenario
# -----------------------------------------------------------------------------
def run_scenario(scenario_name, data_dir, k_list, snp_annot_dict, kidd_55_set):
    print("\n" + "=" * 80)
    print(f"RUNNING SCENARIO: {scenario_name}")
    print("=" * 80)
    
    # Load dataset splits (strictly Train and Test)
    X_train_raw = pd.read_csv(os.path.join(data_dir, "X_train.csv"))
    X_test_raw = pd.read_csv(os.path.join(data_dir, "X_test.csv"))
    X_train_scl = pd.read_csv(os.path.join(data_dir, "X_train_scaled.csv"))
    X_test_scl = pd.read_csv(os.path.join(data_dir, "X_test_scaled.csv"))
    y_train = pd.read_csv(os.path.join(data_dir, "y_train.csv"))["target"].values
    y_test = pd.read_csv(os.path.join(data_dir, "y_test.csv"))["target"].values
    
    feature_names = list(X_train_raw.columns)
    P = len(feature_names)
    print(f"Loaded {X_train_raw.shape[0]} train samples, {X_test_raw.shape[0]} test samples, {P} SNPs.")
    
    # Step A: Compute Relevance Metrics on Train ONLY (Anti-Data Leakage)
    print("\n[Step 1] Computing Univariate Relevance on Train...")
    t0 = time.time()
    # Mutual information with discrete target
    mi_relevance = mutual_info_classif(X_train_raw.values, y_train, discrete_features=True, random_state=42)
    # ANOVA F-statistic
    f_stat, _ = f_classif(X_train_raw.values, y_train)
    print(f"  Relevance computed in {time.time()-t0:.2f}s.")
    print(f"  Max MI: {np.max(mi_relevance):.4f} ({feature_names[np.argmax(mi_relevance)]}), Min MI: {np.min(mi_relevance):.4f}")
    
    # Step B: Compute Redundancy Matrix on Train ONLY
    print("\n[Step 2] Computing Pairwise Mutual Information Matrix (Redundancy)...")
    t0 = time.time()
    redundancy_matrix = compute_fast_pairwise_mi(X_train_raw.values)
    print(f"  {P}x{P} Redundancy matrix computed in {time.time()-t0:.2f}s.")
    print(f"  Mean off-diagonal MI redundancy: {np.sum(redundancy_matrix)/(P*(P-1)):.4f}")
    
    # Step C: Generate Feature Rankings
    print("\n[Step 3] Ranking Features...")
    # 1. Top-K by MI
    topk_mi_indices = list(np.argsort(-mi_relevance))
    topk_mi_order = [feature_names[i] for i in topk_mi_indices]
    
    # 2. Top-K by ANOVA-F
    topk_f_indices = list(np.argsort(-f_stat))
    topk_f_order = [feature_names[i] for i in topk_f_indices]
    
    # 3. mRMR-MID
    mrmr_mid_indices = mrmr_mid(mi_relevance, redundancy_matrix, n_features_to_select=P)
    mrmr_mid_order = [feature_names[i] for i in mrmr_mid_indices]
    
    # 4. mRMR-MIQ
    mrmr_miq_indices = mrmr_miq(mi_relevance, redundancy_matrix, n_features_to_select=P)
    mrmr_miq_order = [feature_names[i] for i in mrmr_miq_indices]
    
    # Save Rankings Table
    ranking_records = []
    for rank in range(P):
        rsid_mid = mrmr_mid_order[rank]
        annot = snp_annot_dict.get(rsid_mid, {})
        ranking_records.append({
            "Rank": rank + 1,
            "mRMR_MID": rsid_mid,
            "mRMR_MID_MI": mi_relevance[feature_names.index(rsid_mid)],
            "mRMR_MIQ": mrmr_miq_order[rank],
            "TopK_MI": topk_mi_order[rank],
            "TopK_MI_Score": mi_relevance[topk_mi_indices[rank]],
            "TopK_ANOVA_F": topk_f_order[rank],
            "TopK_F_Score": f_stat[topk_f_indices[rank]],
            "Is_Kidd55_MID": rsid_mid in kidd_55_set
        })
    df_rankings = pd.DataFrame(ranking_records)
    rankings_path = os.path.join(OUTPUT_DIR, f"feature_rankings_{scenario_name}.csv")
    df_rankings.to_csv(rankings_path, index=False)
    print(f"  Saved rankings to {rankings_path}")
    
    # Step D: Benchmark Across Different k
    print("\n[Step 4] Benchmarking Classifiers across varying k...")
    benchmark_records = []
    
    methods = {
        "mRMR_MID": mrmr_mid_order,
        "mRMR_MIQ": mrmr_miq_order,
        "TopK_MI": topk_mi_order,
        "TopK_ANOVA_F": topk_f_order
    }
    
    # Also evaluate Baseline Kidd 55
    kidd_available = [rs for rs in feature_names if rs in kidd_55_set]
    print(f"  Found {len(kidd_available)} / 55 Kidd AISNPs in this 192 panel.")
    kidd_eval = evaluate_feature_subset(
        X_train_raw, X_test_raw, X_train_scl, X_test_scl, y_train, y_test, kidd_available
    )
    for clf, metrics in kidd_eval.items():
        benchmark_records.append({
            "Scenario": scenario_name,
            "Method": "Baseline_Kidd55",
            "k": len(kidd_available),
            "Classifier": clf,
            "Accuracy": metrics["accuracy"],
            "Balanced_Acc": metrics["balanced_acc"],
            "Macro_F1": metrics["macro_f1"]
        })
        
    for k in k_list:
        if k > P:
            continue
        print(f"  Evaluating k = {k}...")
        for method_name, ranked_feats in methods.items():
            selected_k = ranked_feats[:k]
            res = evaluate_feature_subset(
                X_train_raw, X_test_raw, X_train_scl, X_test_scl, y_train, y_test, selected_k
            )
            for clf, metrics in res.items():
                benchmark_records.append({
                    "Scenario": scenario_name,
                    "Method": method_name,
                    "k": k,
                    "Classifier": clf,
                    "Accuracy": metrics["accuracy"],
                    "Balanced_Acc": metrics["balanced_acc"],
                    "Macro_F1": metrics["macro_f1"]
                })
                
    df_benchmark = pd.DataFrame(benchmark_records)
    bench_path = os.path.join(OUTPUT_DIR, f"benchmark_{scenario_name}.csv")
    df_benchmark.to_csv(bench_path, index=False)
    print(f"  Saved benchmark results to {bench_path}")
    
    return df_rankings, df_benchmark

# -----------------------------------------------------------------------------
# 5. Main Execution Block
# -----------------------------------------------------------------------------
def main():
    print("=" * 80)
    print("STARTING MRMR & TOP-K FEATURE SELECTION PIPELINE")
    print("=" * 80)
    
    # Load 192 SNP mapping and coordinates
    annot_path = os.path.join(DATA_DIR, "targets_annotated_192.tsv")
    df_annot = pd.read_csv(annot_path, sep="\t")
    snp_annot_dict = df_annot.set_index("RSID").to_dict(orient="index")
    
    # Load original 55 Kidd SNPs set
    kidd_path = os.path.join(DATA_DIR, "targets_annotated.tsv")
    df_kidd = pd.read_csv(kidd_path, sep="\t")
    kidd_55_set = set(df_kidd["RSID"].values)
    print(f"Loaded {len(kidd_55_set)} Kidd 55 reference SNPs.")
    
    k_list = [5, 10, 15, 20, 30, 40, 50, 55, 75, 100, 150, 192]
    
    # Scenario 1: 5 Super-Populations
    rankings_sp, bench_sp = run_scenario("superpop", SUPER_DIR, k_list, snp_annot_dict, kidd_55_set)
    
    # Scenario 2: 26 Sub-Populations
    rankings_sub, bench_sub = run_scenario("subpop", SUB_DIR, k_list, snp_annot_dict, kidd_55_set)
    
    # Combine benchmarks for easy analysis
    df_all_bench = pd.concat([bench_sp, bench_sub], ignore_index=True)
    df_all_bench.to_csv(os.path.join(OUTPUT_DIR, "benchmark_combined.csv"), index=False)
    
    print("\n" + "=" * 80)
    print("FEATURE SELECTION & BENCHMARK COMPLETED SUCCESSFULLY!")
    print("=" * 80)

if __name__ == "__main__":
    main()
