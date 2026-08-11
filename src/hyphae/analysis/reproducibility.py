"""Descriptive comparison of BGC calls from separately retained assemblies."""

from __future__ import annotations

from typing import Any


def compare_bgc_calls(first: list[Any], second: list[Any]) -> dict[str, Any]:
    """Greedily make one-to-one exact-domain matches and report coordinate shifts.

    The result is a measurement for supplied runs, not a claim that arbitrary
    assemblies have stable coordinates.
    """
    unmatched = set(range(len(second)))
    matches: list[dict[str, Any]] = []
    for left in first:
        left_domains = set(left.domains)
        candidates = [
            (len(left_domains & set(second[index].domains)) / len(left_domains | set(second[index].domains) or {"_"}), index)
            for index in unmatched
            if left.contig == second[index].contig
        ]
        if not candidates:
            continue
        overlap, index = max(candidates)
        if overlap != 1.0:
            continue
        right = second[index]
        unmatched.remove(index)
        matches.append({"first_bgc_id": left.bgc_id, "second_bgc_id": right.bgc_id, "domain_jaccard": overlap, "start_shift_bp": abs(left.start - right.start), "end_shift_bp": abs(left.end - right.end)})
    shifts = [entry["start_shift_bp"] for entry in matches]
    return {"matched_count": len(matches), "first_count": len(first), "second_count": len(second), "mean_start_shift_bp": (sum(shifts) / len(shifts)) if shifts else None, "max_start_shift_bp": max(shifts) if shifts else None, "matches": matches, "interpretation": "descriptive comparison of supplied retained assemblies; no general reproducibility claim"}
