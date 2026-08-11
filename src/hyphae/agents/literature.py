"""Cache-backed literature linking for manifest claims."""

from __future__ import annotations

from typing import TYPE_CHECKING, Any
import logging

from ..knowledge import KnowledgeBase
from ..state import Citation, RunState, RunStatePatch
from .base import Agent, AgentContext
from ..guard import validate_output
if TYPE_CHECKING:
    from ..runtime.deterministic_executor import Manifest

logger = logging.getLogger(__name__)


class LiteratureAgent(Agent):
    """Link BGC classes to public references without claiming exact matches."""

    name = "literature"
    reads = ("bgcs", "structures", "docking", "artifacts")
    writes = ("literature",)
    tools = ()

    @validate_output
    def step(self, state: RunState, ctx: AgentContext) -> RunStatePatch:
        """Use local MIBiG cache, then NCBI PubMed JSON summaries by class.

        A class-level paper is evidence that the class is studied, never
        evidence that this coordinate-backed BGC makes the cited compound.
        """
        literature: dict[str, list[Citation]] = {}
        rationales = []
        artifact_ids = {artifact.artifact_id for artifact in state.artifacts}
        organism = self._organism(state)
        kb = KnowledgeBase()
        searches: dict[str, list[dict[str, object]]] = {}
        for bgc in state.bgcs:
            evidence = [bgc.gbk_artifact_id] if bgc.gbk_artifact_id in artifact_ids else []
            local = kb.lookup_bgc(bgc.bgc_id)
            if local:
                citations = [Citation(bgc_or_compound_id=bgc.bgc_id, title=str(local.get("title") or local.get("product") or "Local MIBiG record"), doi=local.get("doi"), url=local.get("url"), year=local.get("year"), snippet="Local cache record; verify BGC identity before treating as a match.")]
                match_kind = "local cache record"
            else:
                bgc_class = bgc.bgc_class.value
                if bgc_class not in searches:
                    searches[bgc_class] = self._query_ncbi_pubmed(bgc_class, organism)
                citations = [Citation(bgc_or_compound_id=bgc.bgc_id, title=str(hit["title"]), doi=hit.get("doi"), url=str(hit["url"]), year=hit.get("year"), snippet=f"Class-level NCBI PubMed reference for {bgc_class}; not an exact BGC or chemical match.") for hit in searches[bgc_class]]
                match_kind = "NCBI PubMed class-level reference(s)"
            if citations:
                literature[bgc.bgc_id] = citations
                rationales.append(ctx.make_rationale(self.name, f"Linked {bgc.bgc_id} ({bgc.bgc_class.value}) to {len(citations)} {match_kind}; linkage is class-level unless an exact local record is explicitly identified.", evidence))
            else:
                rationale = ctx.make_rationale(self.name, f"No local MIBiG record or retrievable NCBI PubMed class-level reference for {bgc.bgc_id} ({bgc.bgc_class.value}).", evidence)
                rationale.accepted = False
                rationales.append(rationale)

        patch = RunStatePatch(literature=literature or None, rationales=rationales or None)
        self.validate_patch(patch)
        return patch

    @staticmethod
    def _query_ncbi_pubmed(bgc_class: str, organism: str) -> list[dict[str, object]]:
        """Fetch a small, auditable set of PubMed JSON records from NCBI E-utilities."""
        try:
            import requests
            terms = {
                "T1PKS": "polyketide synthase",
                "T2PKS": "polyketide synthase",
                "T3PKS": "polyketide synthase",
                "PKS-NRPS_hybrid": "polyketide nonribosomal peptide",
                "NRPS": "nonribosomal peptide synthetase",
                "NRPS-like": "nonribosomal peptide synthetase",
            }
            class_term = terms.get(bgc_class, bgc_class)
            terms_to_try = [
                f'("{organism}"[Title/Abstract]) AND ("{class_term}"[Title/Abstract])',
                f'("fungal"[Title/Abstract] OR fungi[Title/Abstract]) AND ("{class_term}"[Title/Abstract])',
            ]
            ids = []
            for term in terms_to_try:
                search = requests.get("https://eutils.ncbi.nlm.nih.gov/entrez/eutils/esearch.fcgi", params={"db": "pubmed", "term": term, "retmode": "json", "retmax": 3}, timeout=10)
                ids = search.json().get("esearchresult", {}).get("idlist", []) if search.ok else []
                if ids:
                    break
            if not ids:
                return LiteratureAgent._query_openalex(bgc_class, organism)
            summary = requests.get("https://eutils.ncbi.nlm.nih.gov/entrez/eutils/esummary.fcgi", params={"db": "pubmed", "id": ",".join(ids), "retmode": "json"}, timeout=10)
            records = summary.json().get("result", {}) if summary.ok else {}
            hits = []
            for pmid in ids:
                record = records.get(str(pmid), {})
                if record.get("title"):
                    article_ids = record.get("articleids", [])
                    doi = next((item.get("value") for item in article_ids if item.get("idtype") == "doi"), None)
                    year = int(str(record.get("pubdate", ""))[:4]) if str(record.get("pubdate", ""))[:4].isdigit() else None
                    hits.append({"title": record["title"].rstrip("."), "doi": doi, "url": f"https://pubmed.ncbi.nlm.nih.gov/{pmid}/", "year": year})
            return hits or LiteratureAgent._query_openalex(bgc_class, organism)
        except Exception as exc:
            # Network availability is not scientific evidence; absence of a
            # response is represented as an explicit no-reference rationale.
            logger.warning("NCBI PubMed query failed for %s / %s: %s", organism, bgc_class, exc)
            return LiteratureAgent._query_openalex(bgc_class, organism)

    @staticmethod
    def _query_openalex(bgc_class: str, organism: str) -> list[dict[str, object]]:
        """Public fallback when PubMed has no indexable class-level result."""
        try:
            import requests
            response = requests.get("https://api.openalex.org/works", params={"search": f"{organism} {bgc_class} antifungal", "per-page": 5}, timeout=10)
            works = response.json().get("results", []) if response.ok else []
            return [{"title": work["title"], "doi": str(work.get("doi") or "").removeprefix("https://doi.org/") or None, "url": work.get("doi") or work.get("id"), "year": work.get("publication_year")} for work in works if work.get("title")]
        except Exception as exc:
            logger.warning("OpenAlex query failed for %s / %s: %s", organism, bgc_class, exc)
            return []

    @staticmethod
    def _organism(state: RunState) -> str:
        ecosystem = state.intent.ecosystem.strip()
        return ecosystem if ecosystem and ecosystem != "arctic_cladonia" else "Aspergillus fumigatus"

    def cite(
        self,
        manifest: Manifest,
        knowledge_cache: dict[str, Any] | KnowledgeBase | None = None,
        knowledge_base: KnowledgeBase | None = None,
    ) -> Manifest:
        """Attach cache citations and flag exact ChEMBL structure matches."""
        if isinstance(knowledge_cache, KnowledgeBase):
            knowledge_base = knowledge_cache
            knowledge_cache = None
        kb = knowledge_base or KnowledgeBase()
        cache = knowledge_cache or {}
        literature = manifest.final_state.setdefault("literature", [])
        if not isinstance(literature, list):
            literature = []
            manifest.final_state["literature"] = literature
        smiles_by_rationale = self._smiles_by_rationale(manifest)
        for structure in manifest.final_state.get("structures", []):
            if hasattr(structure, "model_dump"):
                structure = structure.model_dump()
            if not isinstance(structure, dict):
                continue
            smiles = structure.get("smiles")
            chembl_hit = kb.lookup_smiles(str(smiles)) if smiles else None
            if chembl_hit:
                literature.append({
                    "claim_id": structure.get("rationale_id", structure.get("structure_id")),
                    "citations": [{
                        "source": "ChEMBL",
                        "claim": f"Compound already characterized: {chembl_hit.get('target', 'unknown target')}",
                        "relevance": 0.9,
                    }],
                    "evidence_artifact_ids": [],
                })
                structure["novelty_flag"] = "prior_art"
        for rationale in manifest.rationales:
            claim = rationale.claim
            citations = self._matches(claim, cache)
            comments: list[str] = []
            if "novel" in claim.lower():
                matching_smiles = smiles_by_rationale.get(rationale.rationale_id, [])
                if self._has_prior_art(matching_smiles, cache) or any(
                    kb.lookup_smiles(smiles) for smiles in matching_smiles
                ):
                    comments.append("This 'novel' structure has prior art")
                    rationale.accepted = False
                elif not citations:
                    citations.append({"source": "MIBiG/ChEMBL negative cache check", "pmid": None, "relevance": 0.0})
            if not citations:
                comments.append("Exploratory claim: no matching cached citation")
            rationale.critic_comments.extend(comment for comment in comments if comment not in rationale.critic_comments)
            literature.append({
                "claim_id": rationale.rationale_id,
                "citations": citations,
                "evidence_artifact_ids": list(rationale.evidence_artifact_ids),
            })
        return manifest

    @staticmethod
    def _matches(claim: str, cache: dict[str, Any]) -> list[dict[str, Any]]:
        claim_lower = claim.lower()
        citations: list[dict[str, Any]] = []
        for key, records in cache.items():
            key_lower = key.lower()
            exact = key_lower in claim_lower
            partial = any(token in claim_lower for token in key_lower.replace("_", " ").split())
            if not (exact or partial):
                continue
            for record in records if isinstance(records, list) else []:
                if not isinstance(record, dict):
                    continue
                citations.append({
                    "source": record.get("title", key),
                    "pmid": record.get("pmid"),
                    "relevance": float(record.get("bgc_relevance", record.get("relevance", 1.0 if exact else 0.5))),
                })
        return citations

    @staticmethod
    def _smiles_by_rationale(manifest: Manifest) -> dict[str, list[str]]:
        result: dict[str, list[str]] = {}
        for structure in manifest.final_state.get("structures", []):
            if hasattr(structure, "model_dump"):
                structure = structure.model_dump()
            if isinstance(structure, dict) and structure.get("rationale_id"):
                result.setdefault(str(structure["rationale_id"]), []).append(str(structure.get("smiles", "")))
        return result

    @staticmethod
    def _has_prior_art(smiles: list[str], cache: dict[str, Any]) -> bool:
        searchable = str(cache).lower()
        return any(smiles_value and smiles_value.lower() in searchable for smiles_value in smiles)
