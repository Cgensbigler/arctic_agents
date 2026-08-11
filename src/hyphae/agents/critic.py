"""Deterministic guardrail for planner output and specialist failures."""

from __future__ import annotations

from dataclasses import dataclass
from typing import TYPE_CHECKING, Any

from .planner import PlanStep
from ..state import RunState, RunStatePatch
from .base import Agent, AgentContext
from ..guard import validate_output
from ..config import PipelineConfig
from ..evals.determinism_validator import DeterminismValidator

if TYPE_CHECKING:
    from ..runtime.deterministic_executor import Manifest


@dataclass(frozen=True)
class PlanReview:
    accepted: bool
    steps: list[PlanStep]
    comments: list[str]


class CriticAgent(Agent):
    """Post-execution QC; plan review is handled separately by the coordinator."""

    REQUIRED_ORDER = ("ingestion", "assembly", "binning", "taxonomy", "bgc_discovery", "novelty", "structure", "docking", "literature", "critic", "reporter")
    name = "critic"
    reads = ("rationales", "artifacts", "structures", "docking", "docking_uninformative", "literature", "novelty")
    writes = ()
    tools = ()

    # Transparent QC expectations for the classes emitted by the current
    # HMMER baseline. These are not independent biological validation.
    DOMAIN_EXPECTATIONS = {
        "T1PKS": {"PF00109"},
        "NRPS": {"PF00501", "PF01370", "PF00668"},
        "PKS-NRPS_hybrid": {"PF00109", "PF00501", "PF01370", "PF00668"},
    }

    @validate_output
    def step(self, state: RunState, ctx: AgentContext) -> RunStatePatch:
        """Run basic post-execution integrity checks, without pretending QC is validation."""
        evidence = [artifact.artifact_id for artifact in state.artifacts if artifact.artifact_id]
        critiques = []
        failures: list[str] = []
        invalid_coordinates = 0
        missing_domains = 0
        class_domain_mismatches = 0
        for bgc in state.bgcs:
            if bgc.start >= bgc.end:
                invalid_coordinates += 1
                failures.append(f"{bgc.bgc_id} has invalid coordinates ({bgc.start} >= {bgc.end})")
            if not bgc.domains:
                missing_domains += 1
                failures.append(f"{bgc.bgc_id} has no detected domains")
            expected = self.DOMAIN_EXPECTATIONS.get(bgc.bgc_class.value)
            domains = {domain.split(".", 1)[0] for domain in bgc.domains}
            if expected and not (domains & expected):
                class_domain_mismatches += 1
                failures.append(f"{bgc.bgc_id} class/domain inconsistency: {bgc.bgc_class.value} has none of {sorted(expected)}")
        critiques.extend([
            ctx.make_rationale(self.name, f"QC coordinate validity: {len(state.bgcs) - invalid_coordinates} passed; {invalid_coordinates} failed."),
            ctx.make_rationale(self.name, f"QC domain presence: {len(state.bgcs) - missing_domains} passed; {missing_domains} failed."),
            ctx.make_rationale(self.name, f"QC domain/class consistency: {len(state.bgcs) - class_domain_mismatches} passed; {class_domain_mismatches} failed under baseline expectations."),
        ])
        for records in state.structures.values():
            for structure in records:
                if not structure.confidence_source:
                    failures.append(f"{structure.structure_id} lacks a structure-source label")
        for failure in failures:
            rationale = ctx.make_rationale(self.name, f"QC FAILURE: {failure}")
            rationale.accepted = False
            critiques.append(rationale)
        if not failures:
            critiques.append(ctx.make_rationale(self.name, f"Post-execution QC passed: {len(state.bgcs)} BGCs have valid coordinates, domains, class/domain consistency, and documented structure sources. This is an integrity check, not external validation."))
        if state.bgcs:
            ordered = sorted(state.bgcs, key=lambda bgc: (bgc.bgc_class.value, -len(set(bgc.domains)), bgc.bgc_id))
            metadata_text = "; ".join(f"{bgc.bgc_id}: {bgc.bgc_class.value}, {len(set(bgc.domains))} domains, literature={'yes' if bgc.bgc_id in state.literature else 'no'}" for bgc in ordered) or "none"
            structure_count = sum(len(items) for items in state.structures.values())
            docking_count = sum(len(items) for items in state.docking.values())
            excluded_docking = len(state.docking_uninformative)
            literature_count = sum(len(items) for items in state.literature.values())
            summary = ctx.make_rationale(
                self.name,
                f"Review completed: {len(state.bgcs)} coordinate-backed BGC candidate(s) supported by retained HMMER evidence; "
                f"{structure_count} structure metadata record(s), {docking_count} BGC-specific target metadata record(s), and "
                f"{excluded_docking} template input(s) excluded as uninformative; "
                f"{literature_count} class-level literature link(s) were produced. BGC metadata sorted by class, domain count, and literature availability: {metadata_text}. Confidence: LOW; no antifungal-likelihood ranking is available.",
                evidence,
            )
            critiques.append(summary)
        else:
            summary = ctx.make_rationale(
                self.name,
                "Review completed: no BGC candidates were available for downstream prioritization.",
            )
            summary.accepted = False
            critiques.append(summary)
        rejected_before = sum(not rationale.accepted for rationale in state.rationales)
        rejection_summary = ctx.make_rationale(self.name, f"Critic rejection report: {rejected_before} prior deferred/rejected rationale(s); {sum(not rationale.accepted for rationale in critiques)} new critic rejection(s). Reports must retain these counts and associated claims.", evidence)
        rejection_summary.accepted = True
        critiques.append(rejection_summary)
        ctx.record(rationales=critiques)
        patch = RunStatePatch(rationales=critiques or None)
        self.validate_patch(patch)
        return patch

    def review(self, manifest: Manifest) -> Manifest:
        """Validate manifest claims and retain an auditable rejection reason."""
        rejections: dict[str, int] = {}
        structures = self._records(manifest.final_state.get("structures", []))
        docking = self._records(manifest.final_state.get("docking", []))
        max_novelty = max(
            (float(record.get("novelty_score", 0.0)) for record in self._records(manifest.final_state.get("bgcs", []))),
            default=0.0,
        )
        for rationale in manifest.rationales:
            comments: list[str] = []
            artifact_ids = list(getattr(rationale, "evidence_artifact_ids", []))
            rationale_ids = list(getattr(rationale, "evidence_rationale_ids", []))
            if not artifact_ids:
                comments.append("Missing evidence")
            if not rationale_ids:
                comments.append("Dangling claim")
            related_structures = [
                record for record in structures if record.get("rationale_id") == rationale.rationale_id
            ]
            if max_novelty > 0.8 and related_structures and min(
                float(record.get("confidence", 0.0)) for record in related_structures
            ) < 0.5:
                comments.append("Novelty claim contradicted by weak inference")
            related_docking = [
                record for record in docking if record.get("rationale_id") == rationale.rationale_id
            ]
            if any(int(record.get("rank", 999999)) == 1 and self._pains(record, structures) for record in related_docking):
                comments.append("Docking rank driven by rule violation")
            confidence = self._confidence(rationale, related_structures, related_docking)
            evidence_sources = set(artifact_ids + rationale_ids)
            if confidence > 0.9 and len(evidence_sources) < 2:
                comments.append("High-confidence claim lacks two independent evidence sources")
            elif confidence < 0.5:
                comments.append("Exploratory: low-confidence claim")

            if comments:
                rationale.accepted = False
                rationale.critic_comments.extend(comment for comment in comments if comment not in rationale.critic_comments)
                for artifact_id in artifact_ids or ["global"]:
                    rejections[artifact_id] = rejections.get(artifact_id, 0) + 1
        escalations = manifest.final_state.setdefault("coordinator_escalations", [])
        for artifact_id, count in rejections.items():
            if count >= 3:
                escalations.append({"artifact_id": artifact_id, "rejections": count, "action": "review"})
        return manifest

    @staticmethod
    def _records(records: Any) -> list[dict[str, Any]]:
        out: list[dict[str, Any]] = []
        for record in records if isinstance(records, list) else []:
            if hasattr(record, "model_dump"):
                record = record.model_dump()
            if isinstance(record, dict):
                out.append(record)
        return out

    @staticmethod
    def _confidence(rationale: Any, structures: list[dict[str, Any]], docking: list[dict[str, Any]]) -> float:
        if structures:
            return max(float(record.get("confidence", 0.0)) for record in structures)
        if docking:
            return max(0.0, min(1.0, (-min(float(record.get("vina_score", 0.0)) for record in docking)) / 10))
        return 0.5

    @staticmethod
    def _pains(docking: dict[str, Any], structures: list[dict[str, Any]]) -> bool:
        compound_id = docking.get("compound_id")
        smiles = next((str(record.get("smiles", "")) for record in structures if record.get("structure_id") == compound_id), "")
        return "pains" in smiles.lower() or (len(smiles) > 120 and "N" in smiles and "O" in smiles)

    def review_plan(self, plan: list[PlanStep], available_agents: set[str]) -> PlanReview:
        names = [step.agent_name for step in plan]
        if len(names) != len(set(names)):
            return PlanReview(False, [], ["plan contains duplicate agents"])
        if any(name not in available_agents for name in names):
            return PlanReview(False, [], ["plan contains an unavailable agent"])
        positions = [names.index(name) if name in names else -1 for name in self.REQUIRED_ORDER]
        if any(position < 0 for position in positions):
            return PlanReview(False, [], ["plan omits a required pipeline stage"])
        if positions != sorted(positions):
            return PlanReview(False, [], ["plan violates required data dependencies"])
        return PlanReview(True, plan, [])


def review_and_cite(manifest: Manifest, knowledge_cache: dict[str, Any]) -> Manifest:
    """Run manifest validation before attaching cache-backed citations."""
    from .literature import LiteratureAgent

    manifest = CriticAgent().review(manifest)
    return LiteratureAgent().cite(manifest, knowledge_cache)
