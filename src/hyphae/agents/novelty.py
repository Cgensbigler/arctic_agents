"""Within-run architecture rarity metadata, independent of MIBiG."""
from __future__ import annotations

from ..state import NoveltyScore, RunState, RunStatePatch
from .base import Agent, AgentContext
from ..guard import validate_output


class NoveltyAssessmentAgent(Agent):
    """Expose within-run domain rarity; never a calibrated novelty claim.

    MIBiG is deliberately excluded here because it may be used elsewhere for
    reference/literature context. An EggNOG or population-Pfam corpus can be
    added only when its versioned artifacts are supplied.
    """
    name = "novelty"
    reads = ("bgcs", "artifacts")
    writes = ("novelty",)
    tools = ()

    @validate_output
    def step(self, state: RunState, ctx: AgentContext) -> RunStatePatch:
        scores: dict[str, NoveltyScore] = {}
        rationales = []
        known = {artifact.artifact_id for artifact in state.artifacts}
        domain_counts: dict[str, int] = {}
        for bgc in state.bgcs:
            for domain in set(bgc.domains):
                domain_counts[domain.split(".", 1)[0]] = domain_counts.get(domain.split(".", 1)[0], 0) + 1
        warning = ctx.make_rationale(
            self.name,
            "NOVELTY LIMITATION: no MIBiG-derived value is used. The only emitted value is within-run domain-architecture rarity, "
            "not a calibrated novelty probability or a cross-dataset rank. EggNOG/Pfam-population rarity is deferred until versioned reference artifacts are supplied.",
        )
        warning.accepted = False
        rationales.append(warning)
        for bgc in state.bgcs:
            unique_domains = {domain.split(".", 1)[0] for domain in bgc.domains}
            frequencies = [domain_counts[domain] / max(1, len(state.bgcs)) for domain in unique_domains]
            # 1 means the observed domains are rare *within this run*; it
            # carries no external novelty interpretation.
            score = round(1.0 - (sum(frequencies) / len(frequencies) if frequencies else 1.0), 3)
            uncertainty = 0.50
            evidence = [bgc.gbk_artifact_id] if bgc.gbk_artifact_id in known else []
            rationale = ctx.make_rationale(self.name, f"{bgc.bgc_id} has within-run domain-architecture rarity={score:.3f} across {len(unique_domains)} distinct Pfam domain(s); no external novelty or prioritisation claim is made.", evidence)
            rationale.accepted = False
            scores[bgc.bgc_id] = NoveltyScore(bgc_id=bgc.bgc_id, score=score, uncertainty=uncertainty, components={"within_run_domain_rarity": score, "distinct_domain_count": float(len(unique_domains))}, rationale_id=rationale.rationale_id)
            rationales.append(rationale)
        ctx.record(rationales=rationales)
        patch = RunStatePatch(novelty=scores or None, rationales=rationales or None)
        self.validate_patch(patch)
        return patch
