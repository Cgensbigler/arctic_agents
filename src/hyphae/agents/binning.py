"""Consensus MAG binning stage."""
from __future__ import annotations

from ..state import RunState, RunStatePatch
from .base import Agent, AgentContext
from ..guard import validate_output


class BinningAgent(Agent):
    """Requires real MetaBAT2/CONCOCT/DAS Tool and CheckM2 outputs."""
    name = "binning"
    reads = ("assemblies", "artifacts")
    writes = ("mags",)
    tools = ("binning.metabat2", "binning.concoct", "binning.das_tool", "magqc.checkm2")

    @validate_output
    def step(self, state: RunState, ctx: AgentContext) -> RunStatePatch:
        # Binners require coverage/depth inputs that are not available from a
        # FASTA alone. Preserve existing QC-passing MAGs and emit one explicit
        # escalation instead of inventing bins.
        if state.mags:
            rationale = ctx.make_rationale(self.name, f"Retained {len(state.mags)} previously recovered MAG(s); no additional depth-backed binning was required.", [a.artifact_id for a in state.artifacts if a.artifact_id])
            ctx.record(rationales=[rationale])
            return RunStatePatch(rationales=[rationale])
        evidence = [assembly.assembly_artifact_id for assembly in state.assemblies.values()]
        rationale = ctx.make_rationale(self.name, "Binning deferred: MetaBAT2/CONCOCT/DAS Tool require read-mapping depth tables in addition to assembly FASTA. Coordinator should provide depth artifacts before retrying.", evidence)
        rationale.accepted = False
        ctx.record(rationales=[rationale])
        return RunStatePatch(rationales=[rationale])
