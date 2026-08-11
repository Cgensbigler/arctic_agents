"""Calibration helpers that require explicitly labelled reference data."""

from __future__ import annotations

from collections.abc import Iterable


class ThresholdCalibrator:
    """Compute threshold diagnostics without inventing true negatives."""

    def youden(self, labelled_scores: Iterable[tuple[float, bool]], thresholds: Iterable[float]) -> list[dict[str, float | int]]:
        data = list(labelled_scores)
        if not data or not any(label for _, label in data) or not any(not label for _, label in data):
            raise ValueError("calibration requires labelled positive and negative reference examples")
        report = []
        for threshold in thresholds:
            tp = sum(score >= threshold and label for score, label in data)
            fn = sum(score < threshold and label for score, label in data)
            fp = sum(score >= threshold and not label for score, label in data)
            tn = sum(score < threshold and not label for score, label in data)
            sensitivity = tp / (tp + fn)
            specificity = tn / (tn + fp)
            report.append({"threshold": threshold, "tp": tp, "fn": fn, "fp": fp, "tn": tn, "sensitivity": sensitivity, "specificity": specificity, "youden": sensitivity + specificity - 1})
        return report

    @staticmethod
    def select_youden(report: list[dict[str, float | int]]) -> dict[str, float | int]:
        """Select a threshold only from an already labelled calibration report."""
        if not report:
            raise ValueError("cannot select a threshold without a labelled calibration report")
        return max(report, key=lambda row: (float(row["youden"]), -float(row["threshold"])))

    @staticmethod
    def sensitivity_only(values: Iterable[float], thresholds: Iterable[float]) -> list[dict[str, float | int | str]]:
        """Show selection-count changes when no labels exist; not calibration."""
        scores = list(values)
        return [
            {"threshold": threshold, "selected_count": sum(value >= threshold for value in scores), "total_count": len(scores), "interpretation": "sensitivity analysis only; threshold optimality is unknown without labels"}
            for threshold in thresholds
        ]
