#!/usr/bin/env python3

import pandas as pd
import numpy as np
import matplotlib.pyplot as plt
import sys

from sklearn.model_selection import StratifiedKFold
from sklearn.pipeline import Pipeline
from sklearn.impute import SimpleImputer
from sklearn.preprocessing import StandardScaler
from sklearn.linear_model import LogisticRegression
from sklearn.metrics import (
    accuracy_score,
    precision_score,
    recall_score,
    f1_score,
    roc_auc_score,
    average_precision_score,
    roc_curve,
    precision_recall_curve,
)

from xgboost import XGBClassifier


def main():
    df_tsv = sys.argv[1]
    out_prefix = sys.argv[2]

    df = pd.read_csv(df_tsv, sep="\t", index_col=0)

    target_col = "synergy_label"

    # Separate features and target
    X = df.drop(columns=[target_col])
    y = df[target_col]

    # Define folds, models use exactly the same splits
    cv = StratifiedKFold(n_splits=5, shuffle=True, random_state=42)
    fold_splits = list(cv.split(X, y))

    # Define models
    models = {
        "Logistic Regression": Pipeline(
            [
                ("imputer", SimpleImputer(strategy="median")),
                ("scaler", StandardScaler()),
                ("model", LogisticRegression(max_iter=1000, random_state=42)),
            ]
        ),
        "XGBoost": Pipeline(
            [
                ("imputer", SimpleImputer(strategy="median")),
                (
                    "model",
                    XGBClassifier(
                        n_estimators=200,
                        max_depth=4,
                        learning_rate=0.05,
                        subsample=0.8,
                        colsample_bytree=0.8,
                        eval_metric="logloss",
                        random_state=42,
                    ),
                ),
            ]
        ),
    }

    # Store everything here
    all_results = {}

    for model_name, pipeline in models.items():
        fold_results = []
        roc_curves = []
        pr_curves = []

        for fold, (train_idx, test_idx) in enumerate(fold_splits, start=1):
            X_train, X_test = X.iloc[train_idx], X.iloc[test_idx]
            y_train, y_test = y.iloc[train_idx], y.iloc[test_idx]

            # Fit model
            pipeline.fit(X_train, y_train)

            # Predict
            y_pred = pipeline.predict(X_test)
            y_proba = pipeline.predict_proba(X_test)[:, 1]

            # Metrics
            acc = accuracy_score(y_test, y_pred)
            prec = precision_score(y_test, y_pred, zero_division=0)
            rec = recall_score(y_test, y_pred, zero_division=0)
            f1 = f1_score(y_test, y_pred, zero_division=0)
            roc_auc = roc_auc_score(y_test, y_proba)
            pr_auc = average_precision_score(y_test, y_proba)

            fold_results.append(
                {
                    "model": model_name,
                    "fold": fold,
                    "accuracy": acc,
                    "precision": prec,
                    "recall": rec,
                    "f1": f1,
                    "roc_auc": roc_auc,
                    "pr_auc": pr_auc,
                }
            )

            # ROC curve
            fpr, tpr, _ = roc_curve(y_test, y_proba)
            roc_curves.append((fold, fpr, tpr, roc_auc))

            # PR curve
            precision_vals, recall_vals, _ = precision_recall_curve(y_test, y_proba)
            pr_curves.append((fold, recall_vals, precision_vals, pr_auc))

        results_df = pd.DataFrame(fold_results)

        all_results[model_name] = {
            "results_df": results_df,
            "roc_curves": roc_curves,
            "pr_curves": pr_curves,
        }

    # -------------------------------------------------------------------
    # Print results
    # -------------------------------------------------------------------
    for model_name, model_data in all_results.items():
        results_df = model_data["results_df"]

        print(f"\n{'=' * 70}")
        print(f"{model_name} - 5-Fold Cross-Validation Results")
        print(f"{'=' * 70}")
        print(results_df.to_string(index=False))

        print("\nSummary (mean ± std)")
        for metric in ["accuracy", "precision", "recall", "f1", "roc_auc", "pr_auc"]:
            print(
                f"{metric:>10}: {results_df[metric].mean():.4f} ± {results_df[metric].std():.4f}"
            )

    # Combined results table for all models
    combined_results_df = pd.concat(
        [all_results[m]["results_df"] for m in all_results], ignore_index=True
    )
    combined_results_df.to_csv(
        f"{out_prefix}combined_cv_results.tsv", sep="\t", index=False
    )

    # -------------------------------------------------------------------
    # Plot ROC curves for each model
    # -------------------------------------------------------------------
    for model_name, model_data in all_results.items():
        plt.figure(figsize=(7, 6))
        for fold, fpr, tpr, roc_auc in model_data["roc_curves"]:
            plt.plot(fpr, tpr, label=f"Fold {fold} (AUC = {roc_auc:.3f})")

        plt.plot([0, 1], [0, 1], linestyle="--", color="gray", label="Random")
        plt.xlabel("False Positive Rate")
        plt.ylabel("True Positive Rate")
        plt.title(f"ROC Curves Across 5 Folds: {model_name}")
        plt.legend()
        plt.tight_layout()
        plt.savefig(
            f"{out_prefix}{model_name.replace(' ', '_').lower()}_roc_curves.pdf"
        )

    # -------------------------------------------------------------------
    # Plot PR curves for each model
    # -------------------------------------------------------------------
    baseline = y.mean()

    for model_name, model_data in all_results.items():
        plt.figure(figsize=(7, 6))
        for fold, recall_vals, precision_vals, pr_auc in model_data["pr_curves"]:
            plt.plot(
                recall_vals, precision_vals, label=f"Fold {fold} (AP = {pr_auc:.3f})"
            )

        plt.axhline(
            y=baseline, linestyle="--", color="gray", label=f"Baseline = {baseline:.3f}"
        )
        plt.xlabel("Recall")
        plt.ylabel("Precision")
        plt.title(f"Precision-Recall Curves Across 5 Folds: {model_name}")
        plt.legend()
        plt.tight_layout()
        plt.savefig(f"{out_prefix}{model_name.replace(' ', '_').lower()}_pr_curves.pdf")
        plt.close()

    # -------------------------------------------------------------------
    # Plot fold-by-fold ROC AUC and PR AUC for each model
    # -------------------------------------------------------------------
    for model_name, model_data in all_results.items():
        results_df = model_data["results_df"]
        x = results_df["fold"]

        plt.figure(figsize=(7, 5))
        plt.plot(x, results_df["roc_auc"], marker="o", label="ROC AUC")
        plt.plot(x, results_df["pr_auc"], marker="o", label="PR AUC")
        plt.xticks(x)
        plt.xlabel("Fold")
        plt.ylabel("AUC")
        plt.title(f"ROC AUC and PR AUC Across Folds: {model_name}")
        plt.ylim(0, 1)
        plt.legend()
        plt.tight_layout()
        plt.savefig(
            f"{out_prefix}{model_name.replace(' ', '_').lower()}_auc_comparison.pdf"
        )
        plt.close()

    # -------------------------------------------------------------------
    # Direct comparison plot between models
    # -------------------------------------------------------------------
    plt.figure(figsize=(7, 5))
    for model_name, model_data in all_results.items():
        results_df = model_data["results_df"]
        plt.plot(
            results_df["fold"],
            results_df["roc_auc"],
            marker="o",
            label=f"{model_name} ROC AUC",
        )
    plt.xticks([1, 2, 3, 4, 5])
    plt.xlabel("Fold")
    plt.ylabel("ROC AUC")
    plt.title("ROC AUC Comparison Across Folds")
    plt.ylim(0, 1)
    plt.legend()
    plt.tight_layout()
    plt.show()

    plt.figure(figsize=(7, 5))
    for model_name, model_data in all_results.items():
        results_df = model_data["results_df"]
        plt.plot(
            results_df["fold"],
            results_df["pr_auc"],
            marker="o",
            label=f"{model_name} PR AUC",
        )
    plt.xticks([1, 2, 3, 4, 5])
    plt.xlabel("Fold")
    plt.ylabel("PR AUC")
    plt.title("PR AUC Comparison Across Folds")
    plt.ylim(0, 1)
    plt.legend()
    plt.tight_layout()
    plt.savefig(f"{out_prefix}pr_auc_comparison.pdf")


if __name__ == "__main__":
    main()
