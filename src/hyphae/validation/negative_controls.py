"""Housekeeping-region overlap screen, not genome-wide specificity estimation."""

from __future__ import annotations

from typing import Any


def parse_housekeeping_regions(gff_lines: list[str]) -> list[dict[str, Any]]:
    """Parse rRNA/tRNA features from already retained GFF3 text."""
    regions = []
    for line in gff_lines:
        if not line or line.startswith("#"):
            continue
        fields = line.rstrip("\n").split("\t")
        if len(fields) != 9 or fields[2].lower() not in {"rrna", "trna"}:
            continue
        regions.append({"contig": fields[0], "start": int(fields[3]), "end": int(fields[4]), "feature_type": fields[2]})
    return regions


def screen_housekeeping_overlap(bgcs: list[Any], regions: list[dict[str, Any]]) -> dict[str, Any]:
    """Flag BGC calls overlapping known housekeeping features."""
    flagged = []
    for bgc in bgcs:
        for region in regions:
            if bgc.contig != region["contig"]:
                continue
            overlap = max(0, min(bgc.end, region["end"]) - max(bgc.start, region["start"]))
            if overlap:
                flagged.append({"bgc_id": bgc.bgc_id, "feature_type": region["feature_type"], "overlap_bp": overlap})
    return {"screened_bgc_count": len(bgcs), "housekeeping_region_count": len(regions), "flagged_overlaps": flagged, "interpretation": "contamination/coordinate-conflict screen only; does not estimate genome-wide specificity"}
