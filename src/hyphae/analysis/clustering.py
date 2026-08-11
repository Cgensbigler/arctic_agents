"""Order-independent interval clustering for multi-tool BGC calls.

This module reports overlap components; it does not call them globally optimal
or validate their biological correctness.
"""

from __future__ import annotations

from collections.abc import Iterable
from typing import Any


class IntervalConsensusClustering:
    """Connected components of an explicit interval-overlap graph."""

    @staticmethod
    def overlap(left: dict[str, Any], right: dict[str, Any]) -> float:
        intersection = max(0, min(int(left["end"]), int(right["end"])) - max(int(left["start"]), int(right["start"])))
        union = max(int(left["end"]), int(right["end"])) - min(int(left["start"]), int(right["start"]))
        return intersection / union if union else 0.0

    def cluster(self, predictions: Iterable[dict[str, Any]], minimum_overlap: float) -> list[list[dict[str, Any]]]:
        if not 0 <= minimum_overlap <= 1:
            raise ValueError("minimum_overlap must lie in [0, 1]")
        records = list(predictions)
        parent = list(range(len(records)))

        def find(index: int) -> int:
            while parent[index] != index:
                parent[index] = parent[parent[index]]
                index = parent[index]
            return index

        def union(left: int, right: int) -> None:
            a, b = find(left), find(right)
            if a != b:
                parent[max(a, b)] = min(a, b)

        for i, left in enumerate(records):
            for j in range(i + 1, len(records)):
                right = records[j]
                if left.get("contig") == right.get("contig") and self.overlap(left, right) >= minimum_overlap:
                    union(i, j)
        groups: dict[int, list[dict[str, Any]]] = {}
        for index, record in enumerate(records):
            groups.setdefault(find(index), []).append(record)
        return [groups[key] for key in sorted(groups)]


def weighted_median_coordinate(values: Iterable[int | float], weights: Iterable[float]) -> int:
    """Return a deterministic weighted coordinate median.

    For an exactly balanced two-value input, the midpoint is returned. Invalid
    or non-positive weights are rejected rather than silently normalized.
    """
    pairs = sorted(zip((float(value) for value in values), (float(weight) for weight in weights)), key=lambda pair: pair[0])
    if not pairs:
        raise ValueError("values cannot be empty")
    if any(weight < 0 for _, weight in pairs) or sum(weight for _, weight in pairs) <= 0:
        raise ValueError("weights must be non-negative with a positive total")
    total = sum(weight for _, weight in pairs)
    half = total / 2
    cumulative = 0.0
    for index, (value, weight) in enumerate(pairs):
        cumulative += weight
        if cumulative == half and index + 1 < len(pairs):
            return round((value + pairs[index + 1][0]) / 2)
        if cumulative > half:
            return round(value)
    return round(pairs[-1][0])
