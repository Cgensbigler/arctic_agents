"""Reference-genome BGC recovery evaluation without fabricated negatives."""

from __future__ import annotations

from typing import Any


def _value(record: Any, name: str) -> Any:
    return getattr(record, name) if hasattr(record, name) else record[name]


class ReferenceGenomeValidator:
    """Evaluate supplied predictions against a separately curated reference.

    References must be tied to the same assembly coordinate system. MIBiG
    records alone are not coordinates for an arbitrary local assembly and are
    therefore not silently downloaded or treated as ground truth here.
    """

    def __init__(self, reference_bgcs: list[Any]) -> None:
        if not reference_bgcs:
            raise ValueError("a non-empty, curated reference BGC set is required")
        self.reference_bgcs = reference_bgcs

    @staticmethod
    def interval_jaccard(left: Any, right: Any) -> float:
        if _value(left, "contig") != _value(right, "contig"):
            return 0.0
        start = max(int(_value(left, "start")), int(_value(right, "start")))
        end = min(int(_value(left, "end")), int(_value(right, "end")))
        union = max(int(_value(left, "end")), int(_value(right, "end"))) - min(int(_value(left, "start")), int(_value(right, "start")))
        return max(0, end - start) / union if union else 0.0

    def evaluate(self, predictions: list[Any], overlap_threshold: float) -> dict[str, Any]:
        if not 0 <= overlap_threshold <= 1:
            raise ValueError("overlap_threshold must be in [0, 1]")
        remaining = set(range(len(self.reference_bgcs)))
        matches: list[dict[str, Any]] = []
        unmatched_predictions: list[Any] = []
        for prediction in predictions:
            candidates = [(self.interval_jaccard(prediction, self.reference_bgcs[index]), index) for index in remaining]
            if not candidates:
                unmatched_predictions.append(prediction)
                continue
            score, index = max(candidates)
            if score >= overlap_threshold:
                remaining.remove(index)
                matches.append({"prediction_id": _value(prediction, "bgc_id"), "reference_id": _value(self.reference_bgcs[index], "bgc_id"), "interval_jaccard": score})
            else:
                unmatched_predictions.append(prediction)
        tp, fp, fn = len(matches), len(unmatched_predictions), len(remaining)
        return {
            "tp": tp, "fp": fp, "fn": fn,
            "sensitivity": tp / (tp + fn) if tp + fn else None,
            "precision": tp / (tp + fp) if tp + fp else None,
            "specificity": None,
            "specificity_note": "undefined: no independently labelled negative genomic regions were provided",
            "matches": matches,
            "unmatched_reference_ids": [_value(self.reference_bgcs[index], "bgc_id") for index in sorted(remaining)],
            "interpretation": "reference recovery evaluation for the supplied coordinate-compatible curated reference only",
        }
