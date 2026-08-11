"""Interpret precomputed ortholog hits without treating them as BGC validation."""

from __future__ import annotations

from typing import Any


DEFAULT_PARAMETERS = {
    "evalue_max": 1e-5,
    "identity_min": 0.30,
    "coverage_min": 0.50,
    "reciprocal_best_hit": True,
    "min_orf_length": 50,
}


def summarize_ortholog_hits(proteins: list[dict[str, Any]], parameters: dict[str, Any] | None = None) -> dict[str, Any]:
    """Summarize supplied, versioned ortholog-hit records.

    The caller must retain the database version and raw hit artifact. This
    helper intentionally does not query a remote database or invent hits.
    """
    parameters = {**DEFAULT_PARAMETERS, **(parameters or {})}
    eligible = [p for p in proteins if int(p.get("length", 0)) >= parameters["min_orf_length"]]
    supported = [p for p in eligible if p.get("reciprocal") is True and float(p.get("evalue", float("inf"))) <= parameters["evalue_max"] and float(p.get("identity", 0)) >= parameters["identity_min"] and float(p.get("coverage", 0)) >= parameters["coverage_min"]]
    return {"ortholog_support": len(supported) / len(eligible) if eligible else None, "eligible_proteins": len(eligible), "supported_proteins": len(supported), "parameters": parameters, "scope": "protein conservation/annotation support only; does not validate BGC boundaries, class, or pathway function"}
