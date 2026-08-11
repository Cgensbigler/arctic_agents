"""Sensitivity reporting for uncalibrated BGC comparison thresholds.

These routines describe robustness; they do not convert inter-tool agreement
into sensitivity, specificity, or product-identity validation.
"""

from __future__ import annotations

from collections.abc import Iterable
from typing import Any


class ThresholdValidator:
    """Report changes caused by a range of explicit Jaccard cutoffs."""

    def jaccard_sensitivity(
        self, predictions: Iterable[dict[str, Any]], thresholds: tuple[float, ...] = (0.60, 0.70, 0.80, 0.90)
    ) -> list[dict[str, Any]]:
        items = list(predictions)
        previous: list[list[dict[str, Any]]] | None = None
        report: list[dict[str, Any]] = []
        for threshold in thresholds:
            clusters = self._cluster(items, threshold)
            members = {frozenset(str(x.get("id", x.get("bgc_id", ""))) for x in cluster) for cluster in clusters}
            prior_members = ({frozenset(str(x.get("id", x.get("bgc_id", ""))) for x in cluster) for cluster in previous} if previous else set())
            report.append({
                "threshold": threshold,
                "cluster_count": len(clusters),
                "changed_clusters_vs_previous": len(members.symmetric_difference(prior_members)) if previous else 0,
                "all_tool_agreement_ratio": (sum(len({str(x.get("tool", "")) for x in cluster}) >= 3 for cluster in clusters) / len(clusters)) if clusters else None,
                "interpretation": "robustness proxy only; no ground-truth accuracy estimate",
            })
            previous = clusters
        return report

    def evalue_sensitivity(
        self, hits: Iterable[dict[str, Any]], thresholds: tuple[float, ...] = (1e-5, 1e-8, 1e-10, 1e-15)
    ) -> list[dict[str, Any]]:
        """Count retained HMMER hits for supplied thresholds.

        This is deliberately a descriptive sensitivity table.  It cannot
        identify false positives without independently curated labels.
        """
        records = list(hits)
        report: list[dict[str, Any]] = []
        for threshold in thresholds:
            retained = [hit for hit in records if float(hit["evalue"]) < threshold]
            report.append({
                "evalue_threshold": threshold,
                "retained_hit_count": len(retained),
                "interpretation": "descriptive threshold sensitivity only; no false-positive rate inferred",
            })
        return report

    @staticmethod
    def _jaccard(left: set[str], right: set[str]) -> float:
        return len(left & right) / len(left | right) if left | right else 0.0

    def _cluster(self, predictions: list[dict[str, Any]], threshold: float) -> list[list[dict[str, Any]]]:
        clusters: list[list[dict[str, Any]]] = []
        for item in predictions:
            item_domains = set(map(str, item.get("domains", [])))
            for cluster in clusters:
                cluster_domains = set(map(str, cluster[0].get("domains", [])))
                if self._jaccard(item_domains, cluster_domains) >= threshold:
                    cluster.append(item)
                    break
            else:
                clusters.append([item])
        return clusters
