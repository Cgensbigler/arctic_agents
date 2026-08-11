"""Cross-organism recovery benchmark using independently curated coordinates."""

from __future__ import annotations

from typing import Any

from ..validation.reference_genome_validation import ReferenceGenomeValidator


class CrossOrganismBenchmark:
    """Evaluate each organism separately, then summarize defined metrics."""

    def evaluate(self, predictions: dict[str, list[Any]], references: dict[str, list[Any]], overlap_threshold: float) -> dict[str, Any]:
        results: dict[str, Any] = {}
        for organism, curated in references.items():
            if not curated:
                results[organism] = {"status": "skipped", "reason": "no curated coordinate-compatible reference BGCs"}
                continue
            metrics = ReferenceGenomeValidator(curated).evaluate(predictions.get(organism, []), overlap_threshold)
            metrics["status"] = "evaluated"
            results[organism] = metrics
        evaluated = [entry for entry in results.values() if entry.get("status") == "evaluated"]
        return {"per_organism": results, "summary": {"evaluated_organisms": len(evaluated), "mean_sensitivity": sum(entry["sensitivity"] for entry in evaluated) / len(evaluated) if evaluated else None, "mean_precision": sum(entry["precision"] for entry in evaluated) / len(evaluated) if evaluated else None, "specificity": None, "specificity_note": "undefined without independently labelled negative regions"}}
