#!/usr/bin/env python3

import sys
import pandas as pd
import numpy as np

from sklearn.pipeline import Pipeline
from sklearn.impute import SimpleImputer
from sklearn.preprocessing import StandardScaler
from sklearn.linear_model import LogisticRegression


def main():
    train_df_tsv = sys.argv[1]
    test_df_tsv = sys.argv[2]

    train_df = pd.read_csv(train_df_tsv, sep="\t", index_col=0)
    test_df = pd.read_csv(test_df_tsv, sep="\t", index_col=0)

    target_col = "synergy_label"

    # Split features and labels
    X_train = train_df.drop(columns=[target_col])
    y_train = train_df[target_col]

    # Test features
    X_test = test_df.copy()

    # Ensure same column order
    X_test = X_test[X_train.columns]

    # ------------------------------------------------------------
    # Define pipeline
    # ------------------------------------------------------------
    pipeline = Pipeline(
        [
            ("imputer", SimpleImputer(strategy="median")),
            ("scaler", StandardScaler()),
            ("model", LogisticRegression(max_iter=1000, random_state=42)),
        ]
    )

    # Train model
    pipeline.fit(X_train, y_train)

    # ------------------------------------------------------------
    # Predictions
    # ------------------------------------------------------------

    # Class predictions
    test_predictions = pipeline.predict(X_test)

    # Probability predictions
    test_probabilities = pipeline.predict_proba(X_test)[:, 1]

    # ------------------------------------------------------------
    # Store results
    # ------------------------------------------------------------

    predictions_df = pd.DataFrame(
        {"prediction": test_predictions, "probability": test_probabilities},
        index=X_test.index,
    ).sort_values(by="probability", ascending=False)

    print(predictions_df.to_csv(sep="\t"))


if __name__ == "__main__":
    main()
