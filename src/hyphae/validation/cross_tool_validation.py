"""Cross-tool comparison reported as feature-space agreement, not validation."""

from __future__ import annotations

from typing import Any

from ..analysis.clustering import IntervalConsensusClustering


class CrossToolValidatorNonCircular:
    """Use DeepBGC+GECCO agreement without counting antiSMASH twice."""

    @staticmethod
    def deepbgc_gecco_calls(records: list[Any]) -> list[Any]:
        return [record for record in records if {str(tool).lower() for tool in getattr(record, "tools", [])} >= {"deepbgc", "gecco"}]

    @staticmethod
    def agreement_with_antismash(records: list[Any], antismash_calls: list[dict[str, Any]], overlap: float) -> dict[str, Any]:
        """Measure agreement only for the non-antiSMASH subset.

        An antiSMASH comparison shares domain/Pfam feature space and is never
        returned as an independent biological validation vote.
        """
        subset = CrossToolValidatorNonCircular.deepbgc_gecco_calls(records)
        matches = 0
        for record in subset:
            left = {"start": record.start, "end": record.end}
            if any(IntervalConsensusClustering.overlap(left, right) >= overlap for right in antismash_calls):
                matches += 1
        return {"eligible_calls": len(subset), "matching_antismash_calls": matches, "agreement": matches / len(subset) if subset else None, "interpretation": "agreement between correlated detector feature spaces; not an independent validation vote"}
