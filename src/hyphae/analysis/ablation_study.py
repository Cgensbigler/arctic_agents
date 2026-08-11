"""Descriptive ablation summary for retained single-tool and consensus calls."""

from __future__ import annotations

from collections import Counter
from typing import Any


def summarize_ablation(single_tool: list[Any], consensus: list[Any]) -> dict[str, Any]:
    """Compare observed call sets; no accuracy implication without reference labels."""
    def summary(records: list[Any]) -> dict[str, Any]:
        return {"count": len(records), "mean_domain_count": sum(len(item.domains) for item in records) / len(records) if records else None, "class_counts": dict(Counter(item.bgc_class.value for item in records))}
    single_ids = {item.bgc_id for item in single_tool}
    consensus_ids = {item.bgc_id for item in consensus}
    return {"single_tool": summary(single_tool), "consensus": summary(consensus), "shared_ids": len(single_ids & consensus_ids), "interpretation": "descriptive ablation only; added calls are not validated true positives without external labels"}
