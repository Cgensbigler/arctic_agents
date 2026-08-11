"""Train an explicitly scoped stability model from observed repeat-run calls."""

from __future__ import annotations

import argparse
import csv
import json
import pickle
from pathlib import Path

FEATURES = ("GC_content", "Domain_count", "Gene_count", "Repeat_density", "Synteny_conservation_score")


def load_training_rows(path: Path) -> tuple[list[list[float]], list[int]]:
    with path.open(newline="", encoding="utf-8") as handle:
        reader = csv.DictReader(handle)
        required = set(FEATURES) | {"Stability_Score"}
        missing = required - set(reader.fieldnames or [])
        if missing:
            raise ValueError(f"{path}: missing columns required for model: {', '.join(sorted(missing))}")
        features, labels = [], []
        for number, row in enumerate(reader, start=2):
            if not row["Stability_Score"]:
                continue
            try:
                score = float(row["Stability_Score"])
                values = [float(row[name]) for name in FEATURES]
            except ValueError as exc:
                raise ValueError(f"{path}:{number}: invalid numeric feature: {exc}") from exc
            features.append(values)
            labels.append(int(score >= 0.8))
    if len(set(labels)) != 2:
        raise ValueError("stability model requires observed stable and unstable calls; no one-class model was fitted")
    return features, labels


def train(input_csv: Path, model_path: Path, report_path: Path) -> dict[str, object]:
    """Fit regularized logistic regression with held-out AUC when feasible.

    p-values are intentionally not emitted: scikit-learn's penalized logistic
    regression does not provide valid inferential p-values.  Bootstrap or a
    separately specified inferential model is needed before reporting them.
    """
    try:
        from sklearn.linear_model import LogisticRegression
        from sklearn.metrics import roc_auc_score
        from sklearn.model_selection import StratifiedKFold, cross_val_predict
    except ImportError as exc:
        raise RuntimeError("scikit-learn is required; install it in the analysis environment") from exc
    x, y = load_training_rows(input_csv)
    min_class = min(y.count(0), y.count(1))
    model = LogisticRegression(max_iter=2000, random_state=0, class_weight="balanced")
    model.fit(x, y)
    auc: float | None = None
    if min_class >= 2:
        folds = min(5, min_class)
        probabilities = cross_val_predict(model, x, y, cv=StratifiedKFold(folds, shuffle=True, random_state=0), method="predict_proba")[:, 1]
        auc = float(roc_auc_score(y, probabilities))
    model_path.parent.mkdir(parents=True, exist_ok=True)
    with model_path.open("wb") as handle:
        pickle.dump({"model": model, "features": FEATURES, "label": "domain stability >= 0.80"}, handle)
    report = {
        "input": str(input_csv), "n_calls": len(y), "stable_calls": sum(y), "unstable_calls": len(y) - sum(y),
        "features": list(FEATURES), "coefficients": dict(zip(FEATURES, map(float, model.coef_[0]))),
        "cross_validated_auc": auc,
        "p_values": "not computed: penalized sklearn model has no valid p-values",
        "interpretation": "associational, limited to supplied repeat-run calls; not a biological stability claim",
    }
    report_path.parent.mkdir(parents=True, exist_ok=True)
    report_path.write_text(json.dumps(report, indent=2, sort_keys=True) + "\n", encoding="utf-8")
    return report


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--input", required=True, type=Path)
    parser.add_argument("--model", default=Path("models/stability_predictor.pkl"), type=Path)
    parser.add_argument("--report", default=Path("results/stability_model_report.txt"), type=Path)
    args = parser.parse_args()
    print(json.dumps(train(args.input, args.model, args.report), indent=2))


if __name__ == "__main__":
    main()

