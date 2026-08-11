"""High-level real-data coordinator facade for a complete Hyphae run."""

from __future__ import annotations

from pathlib import Path
from collections import deque
import uuid
import json
from typing import Literal

from typing import Any
import time

from .agents import CriticAgent, LiteratureAgent, ReporterAgent, StructureInferenceAgent, TargetDockingAgent
from .agents.coordinator import Coordinator as AgentCoordinator
from .data.sra_fetcher import SraFetcher
from .diagnostics import check_assembly_tool, check_bgc_discovery, check_coordinator_flow, check_fastq_files
from .tools.sra_metadata_scraper import SRAMetadataScraper
from .runner import make_run
from .state import Budget, Intent, RunStatePatch, SampleSource, TargetPathogen, apply_patch


class BayesianPrioritizer:
    """Opt-in Beta-posterior task prioritization; not pipeline validation."""
    def __init__(self, prior_alpha: float = 1.0, prior_beta: float = 1.0) -> None:
        self.alpha, self.beta = prior_alpha, prior_beta
    def update(self, evidence: list[float]) -> None:
        for value in evidence:
            if not 0 <= value <= 1: raise ValueError("evidence must lie in [0, 1]")
            self.alpha += value; self.beta += 1 - value
    @property
    def uncertainty(self) -> float:
        total=self.alpha+self.beta; return self.alpha*self.beta/(total*total*(total+1))
    def utility(self, expected_reliability: float = .5) -> float:
        return self.uncertainty * max(0., min(1., expected_reliability))
    def prioritize(self, bgc_evidence: dict[str, list[float]], convergence_votes: dict[str, int] | None = None) -> dict[str, dict[str, float | bool]]:
        result={}
        for bgc_id, values in bgc_evidence.items():
            local=BayesianPrioritizer(self.alpha,self.beta);local.update(values)
            votes=(convergence_votes or {}).get(bgc_id,0)
            result[bgc_id]={'posterior_mean':local.alpha/(local.alpha+local.beta),'posterior_variance':local.uncertainty,'expected_info_gain':local.utility(),'early_stop':votes>=6}
        return result


class AgentOrchestrator:
    """Orchestrated modular pipeline with dependency-driven scheduling.

    Execution is sequential, adapting to preconditions and evidence
    availability. It never substitutes unavailable scientific results.
    """

    def __init__(
        self,
        work_dir: str | Path,
        srr_accession: str | None = None,
        *,
        download_timeout_seconds: float = 600,
        bioproject_id: str = "PRJNA401150",
    ) -> None:
        self.work_dir = Path(work_dir)
        self.download_timeout_seconds = download_timeout_seconds
        self.bioproject_id = bioproject_id.upper()
        if srr_accession:
            self.srr_accession = srr_accession.upper()
        else:
            runs = SRAMetadataScraper().discover_bioproject_runs(self.bioproject_id)
            candidates = [
                record for record in runs
                if "aspergillus fumigatus" in str(record.get("organism", "")).lower()
                and str(record.get("library_type", "")).upper() == "PAIRED"
                and int(record.get("read_count", 0)) > 1_000_000
            ]
            if not candidates:
                raise RuntimeError(
                    f"No paired Aspergillus fumigatus run with >1M reads was found in {self.bioproject_id}"
                )
            self.srr_accession = str(min(candidates, key=lambda record: int(record["read_count"]))["accession"])

    def run(self) -> dict[str, Any]:
        self.work_dir.mkdir(parents=True, exist_ok=True)
        fetcher = SraFetcher(
            cache_dir=self.work_dir / "fastq",
            download_timeout_seconds=self.download_timeout_seconds,
        )
        metadata = fetcher.metadata_cache.get(self.srr_accession)
        if metadata is None:
            raise RuntimeError(
                f"No cached real metadata for {self.srr_accession}. "
                "Populate .hyphae_cache/sra_metadata.json with a verified HTTPS RunInfo record."
            )
        paired = str(metadata.get("library_type", "")).upper() == "PAIRED"
        # A shared, verified FASTQ cache avoids re-downloading/re-converting
        # the same multi-gigabyte real SRA run for each isolated pipeline run.
        shared_cache = Path(".hyphae_cache")
        shared_paths = [shared_cache / f"{self.srr_accession}_1.fastq"]
        if paired:
            shared_paths.append(shared_cache / f"{self.srr_accession}_2.fastq")
        if all(path.is_file() and path.stat().st_size > 0 for path in shared_paths):
            paths = [str(path) for path in shared_paths]
        else:
            fastqs = fetcher.fetch(
                self.srr_accession,
                paired=paired,
                bioproject_id=self.bioproject_id,
            )
            paths = list(fastqs) if isinstance(fastqs, tuple) else [fastqs]
        if not paths or not all(Path(path).is_file() and Path(path).stat().st_size > 0 for path in paths):
            raise RuntimeError(f"Real FASTQ acquisition did not produce usable files for {self.srr_accession}")

        organism = str(metadata.get("organism", ""))
        target = TargetPathogen.aspergillus_fumigatus if "aspergillus" in organism.lower() else TargetPathogen.candida_albicans
        intent = Intent(
            target_pathogen=target,
            ecosystem=organism or "real_sra_run",
            sample_sources=[SampleSource(
                kind="local_fastq",
                identifier=self.srr_accession,
                paired=len(paths) == 2,
                metadata={"paths": [str(path) for path in paths], "sra_metadata": metadata},
            )],
            budget=Budget(max_tokens=500_000, max_dollars=25.0, max_wall_clock_seconds=7_200),
            deterministic=True,
            notes="Real SRA run; no synthetic results permitted.",
        )
        source = intent.sample_sources[0]
        fastq_diagnostic = check_fastq_files(source)
        if not fastq_diagnostic["ok"]:
            raise RuntimeError(f"Downloaded FASTQ validation failed: {fastq_diagnostic}")
        assembly_diagnostic = check_assembly_tool()
        bgc_diagnostic = check_bgc_discovery()
        import logging
        logger = logging.getLogger("hyphae.coordinator")
        logger.info("FASTQ diagnostic: %s", fastq_diagnostic)
        logger.info("Assembly diagnostic: %s", assembly_diagnostic)
        logger.info("BGC diagnostic: %s", bgc_diagnostic)
        run, initial = make_run(self.work_dir, intent, deterministic=True)
        core_result = AgentCoordinator(run.context()).run(initial)
        state = core_result.final_state
        specialist_failures = list(core_result.failures)
        # The typed coordinator executes the complete reviewed DAG, including
        # specialist stages and critic.  Do not run them twice here.
        for agent in ():
            started = time.monotonic()
            try:
                state = apply_patch(state, agent.step(state, run.context()))
                run.context().run.executed_steps.append({
                    "tool_id": agent.name,
                    "kwargs": {},
                    "output_paths": [],
                    "duration_seconds": time.monotonic() - started,
                })
            except Exception as exc:
                specialist_failures.append(f"{agent.name}: {exc}")
                rationale = run.context().make_rationale(
                    "coordinator", f"{agent.name} failed; results deferred: {exc}"
                )
                rationale.accepted = False
                state = apply_patch(state, RunStatePatch(rationales=[rationale]))
        started = time.monotonic()
        try:
            ReporterAgent().step(state, run.context())
            run.context().run.executed_steps.append({
                "tool_id": "reporter",
                "kwargs": {},
                "output_paths": [str(self.work_dir / "report" / "summary.md"), str(self.work_dir / "report" / "run_card.json")],
                "duration_seconds": time.monotonic() - started,
            })
        except Exception as exc:
            specialist_failures.append(f"reporter: {exc}")
            raise RuntimeError(f"Reporter failed; audit report was not written: {exc}") from exc
        report_dir = self.work_dir / "report"
        candidates = [result for entries in state.docking.values() for result in entries]
        structure_count = sum(len(entries) for entries in state.structures.values())
        # Keep the concise keys for programmatic callers and the *_count keys
        # used by the documented one-command diagnostic snippet.
        return {
            "run_id": state.run_id,
            "accession": self.srr_accession,
            "organism": organism,
            "samples": len(state.samples),
            "assemblies": len(state.assemblies),
            "bgcs": len(state.bgcs),
            "sample_count": len(state.samples),
            "assembly_count": len(state.assemblies),
            "bgc_count": len(state.bgcs),
            "structure_count": structure_count,
            "docking_count": len(candidates),
            "docking_results": len(candidates),
            "deferred_rationales": sum(not rationale.accepted for rationale in state.rationales),
            "failures": specialist_failures,
            "report_dir": str(report_dir),
            "summary_path": str(report_dir / "summary.md"),
            "run_card_path": str(report_dir / "run_card.json"),
            "diagnostics": {"fastq": fastq_diagnostic, "assembly": assembly_diagnostic, "bgc_discovery": bgc_diagnostic, "flow": check_coordinator_flow(state)},
        }


# Public compatibility name retained for existing scripts and serialized docs.
Coordinator = AgentOrchestrator
