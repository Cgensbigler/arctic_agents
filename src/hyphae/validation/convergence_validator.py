"""Evidence convergence with explicit dependence groups."""

from __future__ import annotations

from collections import defaultdict
from typing import Any


class ConvergenceValidator:
    """Aggregate supplied evidence without counting correlated evidence twice."""

    # antiSMASH, HMMER domain logic, and domain-overlap literature are in one
    # feature family. Curated coordinate controls and wet-lab results would be
    # different families when available.
    DEFAULT_FAMILIES = {
        "positive_control": "curated_coordinate_reference",
        "negative_control": "coordinate_conflict_screen",
        "cross_tool_antismash": "pfam_feature_space",
        "sequence_domain_logic": "pfam_feature_space",
        "literature_domain_match": "pfam_feature_space",
        "experimental_assay": "experimental",
        "entropy": "sequence_composition",
        "synteny": "sequence_homology_order",
        "codon_bias": "codon_composition",
    }

    VOTING_RULES = {"conservative": {"minimum": 6, "allow_penalties": 0}, "balanced": {"minimum": 6, "allow_penalties": 1}, "permissive": {"minimum": 5, "allow_penalties": 9}}
    DEFAULT_WEIGHTS = {"external": 1.0, "cross_tool": 1.5, "sequence": 1.0, "literature": .5, "entropy": 1.0, "kmer_rarity": 1.0, "gc_concordance": 1.0, "domain_topology": 1.0, "te_presence": .8}

    @staticmethod
    def circularity_adjustment(circularity_index: float) -> float:
        """Return cross-tool weight clamped to the predeclared [0.3, 1.5]."""
        return max(.3, min(1.5, 1.5 * (1 - float(circularity_index) / 3)))

    @staticmethod
    def partial_cross_tool_vote(agreement: bool, mean_tool_correlation: float) -> float:
        return (1.0 if agreement else 0.0) * max(0., 1 - float(mean_tool_correlation) / 3)

    @classmethod
    def aggregate_votes(cls, votes: dict[str, dict[str, int]], rule: str = "balanced", weights: dict[str, float] | None = None) -> dict[str, Any]:
        """Apply a logged 7-validator rule to explicit {-1,0,+1} votes.

        This numerical summary does not replace :meth:`aggregate`, which keeps
        correlated Pfam evidence in one independence family.
        """
        if rule not in cls.VOTING_RULES: raise ValueError(f"unknown voting rule: {rule}")
        weights = weights or cls.DEFAULT_WEIGHTS
        output=[]
        for bgc_id, row in sorted(votes.items()):
            if any(v not in (-1,0,1) for v in row.values()): raise ValueError('votes must be -1, 0, or +1')
            positives=sum(v==1 for v in row.values()); penalties=sum(v==-1 for v in row.values()); spec=cls.VOTING_RULES[rule]
            unweighted=positives>=spec['minimum'] and penalties<=spec['allow_penalties']
            denominator=sum(float(weights.get(k,1.)) for k in row); weighted=sum(float(weights.get(k,1.))*v for k,v in row.items())/denominator if denominator else 0.
            output.append({'bgc_id':bgc_id,'rule':rule,'positive_votes':positives,'penalties':penalties,'unweighted_status':'validated' if unweighted else 'not_validated','weighted_agreement':weighted,'weighted_status':'validated' if weighted>=.5 else 'not_validated','validator_contribution':{k:(1/positives if v==1 and positives else 0.) for k,v in row.items()}})
        return {'rule':rule,'weights':weights,'results':output,'note':'default weighting is exploratory and must be calibrated before being used for claims'}

    @classmethod
    def aggregate(cls, evidence: dict[str, list[dict[str, Any]]], required_families: int = 2, unstable_bgc_ids: set[str] | None = None) -> dict[str, Any]:
        """Return support status from positive, independently grouped evidence.

        Evidence entries require ``bgc_id``, ``validator``, and ``outcome``.
        Outcomes are ``support``, ``conflict``, or ``unknown``.  Unknown (for
        example no literature match) never votes either way.
        """
        by_bgc: dict[str, list[dict[str, Any]]] = defaultdict(list)
        for entries in evidence.values():
            for entry in entries:
                by_bgc[str(entry["bgc_id"])].append(entry)
        results = []
        for bgc_id, entries in sorted(by_bgc.items()):
            if bgc_id in (unstable_bgc_ids or set()):
                entries = [*entries, {"bgc_id": bgc_id, "validator": "assembly_stability", "outcome": "conflict", "note": "matched repeat-run domain set fell below the predeclared stability threshold"}]
            support = {cls.DEFAULT_FAMILIES.get(entry["validator"], entry["validator"]) for entry in entries if entry.get("outcome") == "support"}
            conflicts = [entry for entry in entries if entry.get("outcome") == "conflict"]
            status = "supported" if len(support) >= required_families and not conflicts else "conflicted" if conflicts else "insufficient_independent_evidence"
            results.append({"bgc_id": bgc_id, "status": status, "support_families": sorted(support), "conflicts": conflicts, "evidence": entries})
        return {"required_independent_families": required_families, "results": results, "interpretation": "correlated Pfam-feature validators count once; absence of a literature record is unknown, not a rejection"}
