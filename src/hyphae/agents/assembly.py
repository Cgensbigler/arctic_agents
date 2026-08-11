"""Assembly & Binning agent.

Decisions:
  * prefer MEGAHIT for portable short-read metagenomic assembly; try SPAdes
    only when MEGAHIT is unavailable or fails.
  * defer assembly when neither assembler is available, recording a rationale.
  * compute assembly stats (N50, total length, n_contigs) on whatever FASTA
    the runner produces — this works for replay-mode too.

Heavy steps are submitted to ``ctx.runner``. Binning + MAG QC require their
respective real tools; unavailable stages are reported rather than fabricated.
"""

from __future__ import annotations

import shutil
import subprocess
from pathlib import Path
from typing import Any

from ..ids import short_hash
from ..state import (
    MAG,
    AssemblyResult,
    QcVerdict,
    RunState,
    RunStatePatch,
    Sample,
    TaxonomyCall,
)
from ..tools.assemblers import fasta_assembly_stats
from ..tools.base import ToolUnavailable
from ..workflows.runner import StepSpec
from .base import Agent, AgentContext
from ..guard import validate_output


class AssemblyAgent(Agent):
    name = "assembly"
    reads = ("intent", "samples")
    writes = ("assemblies", "mags")
    tools = (
        "assembly.metaspades",
        "assembly.megahit",
        "binning.metabat2",
        "binning.concoct",
        "binning.das_tool",
        "magqc.checkm2",
        "magqc.busco",
        "domain.eukrep",
    )

    METASPADES_READ_THRESHOLD = 50_000_000

    def assemble(self, manifest: Any, workdir: Path) -> Any:
        """Run a real assembler for every manifest sample or raise a remedy error.

        This manifest-facing entry point has no replay or fabricated-output
        path. It is used by the real orchestrator.
        """
        sources = manifest.intent.get("sample_sources", [])
        if not isinstance(sources, list) or not sources:
            raise RuntimeError("No sample_sources in manifest intent; provide resolved FASTQ paths.")
        workdir.mkdir(parents=True, exist_ok=True)
        assemblies: dict[str, str] = {}
        from ..manifest import Artifact as ManifestArtifact

        for index, source in enumerate(sources):
            if not isinstance(source, dict):
                raise TypeError("Each sample source must be a dictionary")
            sample_id = str(source.get("sample_id") or source.get("identifier") or f"sample_{index}")
            paths = [Path(path) for path in source.get("resolved_paths", source.get("paths", []))]
            if not paths:
                raise FileNotFoundError(f"No resolved FASTQ paths for {sample_id}; run SRA ingestion first.")
            missing = [str(path) for path in paths if not path.is_file()]
            if missing:
                raise FileNotFoundError(f"FASTQ missing for {sample_id}: {', '.join(missing)}")
            output_dir, assembler, contigs = self._run_real_assembler(sample_id, paths, workdir)
            artifact = ManifestArtifact(
                artifact_id=f"art_asm_{sample_id}",
                path=str(contigs),
                producer_agent="assembly",
                mime_type="text/x-fasta",
                metadata={"assembler": assembler, "output_dir": str(output_dir)},
            )
            manifest.add_artifact(artifact)
            assemblies[sample_id] = str(contigs)
        if not assemblies:
            raise RuntimeError("No assemblies produced; install metaSPAdes or MEGAHIT and provide valid FASTQ files.")
        manifest.final_state["assemblies"] = assemblies
        return manifest

    @staticmethod
    def _run_real_assembler(sample_id: str, paths: list[Path], workdir: Path) -> tuple[Path, str, Path]:
        failures: list[str] = []
        specs = (("megahit", "megahit", "final.contigs.fa"), ("metaspades.py", "metaspades", "contigs.fasta"))
        for binary, label, contig_name in specs:
            if shutil.which(binary) is None:
                failures.append(f"{binary}: not installed")
                continue
            output_dir = workdir / f"{sample_id}_{label}"
            if binary == "metaspades.py":
                cmd = [binary, "-1", str(paths[0]), "-2", str(paths[1]), "-o", str(output_dir)] if len(paths) >= 2 else [binary, "-s", str(paths[0]), "-o", str(output_dir)]
            else:
                cmd = [binary, "-1", str(paths[0]), "-2", str(paths[1]), "-o", str(output_dir), "-t", "4"] if len(paths) >= 2 else [binary, "-r", str(paths[0]), "-o", str(output_dir), "-t", "4"]
            try:
                subprocess.run(cmd, check=True, capture_output=True, text=True, timeout=3600)
                contigs = output_dir / contig_name
                if contigs.is_file() and contigs.stat().st_size > 0:
                    return output_dir, label, contigs
                failures.append(f"{binary}: completed without {contig_name}")
            except (subprocess.CalledProcessError, subprocess.TimeoutExpired) as exc:
                failures.append(f"{binary}: {exc}")
        raise RuntimeError(
            "No real assembler succeeded. Install metaSPAdes (`conda install -c bioconda spades`) "
            "or MEGAHIT (`conda install -c bioconda megahit`). Details: " + "; ".join(failures)
        )

    @validate_output
    def step(self, state: RunState, ctx: AgentContext) -> RunStatePatch:
        new_assemblies: dict[str, AssemblyResult] = {}
        new_mags: list[MAG] = []
        new_artifacts = []
        new_rationales = []

        for sample in state.samples:
            if sample.qc_verdict == QcVerdict.fail:
                rationale = ctx.make_rationale(
                        self.name,
                        f"Skipping assembly for {sample.sample_id}: QC fail.",
                        evidence_artifact_ids=list(sample.raw_artifact_ids),
                    )
                rationale.accepted = False
                new_rationales.append(rationale)
                continue

            reusable = self._find_reusable_contigs(sample.sample_id, ctx)
            if reusable is not None:
                from ..tools.base import ToolRunResult

                chosen = "metaspades"
                result = ToolRunResult(
                    tool_id="assembly.metaspades",
                    output_paths=[reusable],
                    metrics={**fasta_assembly_stats(reusable), "reused": True},
                    tool_version="existing-real-output",
                )
                ctx.logger.info("assembly %s: reusing verified real contigs at %s", sample.sample_id, reusable)
            else:
                chosen, asm_step = self._choose_assembler(sample, ctx)
                ctx.logger.info("assembly %s -> %s command=%r", sample.sample_id, chosen, asm_step.kwargs)

                try:
                    result = ctx.runner.execute(asm_step, ctx.tools)
                except (ToolUnavailable, RuntimeError, FileNotFoundError) as exc:
                    ctx.logger.warning("MEGAHIT failed for %s: %s; trying SPAdes", sample.sample_id, exc)
                    self._remove_failed_megahit_output(asm_step, ctx)
                    try:
                        chosen, result = "metaspades", ctx.runner.execute(self._spades_step(sample, ctx), ctx.tools)
                    except (ToolUnavailable, RuntimeError, FileNotFoundError) as spades_exc:
                        rationale = ctx.make_rationale(
                            self.name,
                            f"Assembly deferred for {sample.sample_id}: MEGAHIT failed ({exc}); SPAdes failed ({spades_exc}).",
                            evidence_artifact_ids=list(sample.raw_artifact_ids),
                        )
                        rationale.accepted = False
                        new_rationales.append(rationale)
                        continue

            contigs_path = next(
                (p for p in result.output_paths if str(p).endswith((".fasta", ".fa", ".fa.gz"))),
                None,
            )
            stats = result.metrics or {}
            if contigs_path is not None and Path(contigs_path).is_file() and not stats:
                stats = fasta_assembly_stats(Path(contigs_path))

            if contigs_path is not None and Path(contigs_path).is_file():
                contigs_artifact = ctx.artifact_store.put_path(
                    contigs_path,
                    producer_agent=self.name,
                    run_id=ctx.run_id,
                    tool_version=result.tool_version,
                    mime_type="text/x-fasta",
                    parent_ids=sample.raw_artifact_ids,
                )
                new_artifacts.append(contigs_artifact)
                contigs_artifact_id = contigs_artifact.artifact_id
            else:
                rationale = ctx.make_rationale(
                    self.name,
                    f"Assembly deferred for {sample.sample_id}: assembler returned no real contig FASTA artifact.",
                    [artifact_id for artifact_id in sample.raw_artifact_ids if artifact_id in {a.artifact_id for a in state.artifacts}],
                )
                rationale.accepted = False
                new_rationales.append(rationale)
                continue

            assembly = AssemblyResult(
                sample_id=sample.sample_id,
                assembler=chosen,
                assembly_artifact_id=contigs_artifact_id,
                n_contigs=stats.get("n_contigs"),
                total_length=stats.get("total_length"),
                n50=stats.get("n50"),
                largest_contig=stats.get("largest_contig"),
            )
            new_assemblies[sample.sample_id] = assembly
            new_rationales.append(
                ctx.make_rationale(
                    self.name,
                    claim=(
                        f"Assembled {sample.sample_id} with {chosen}: "
                        f"n50={stats.get('n50')}, total={stats.get('total_length')}, "
                        f"n_contigs={stats.get('n_contigs')}."
                    ),
                    evidence_artifact_ids=[contigs_artifact_id],
                )
            )
            self._cleanup_assembler_intermediates(Path(contigs_path), ctx)

            mag, mag_arts, mag_rats, _taxonomy = self._bin_and_qc(
                sample, assembly, contigs_path, ctx
            )
            if mag is not None:
                new_mags.append(mag)
            new_artifacts.extend(mag_arts)
            new_rationales.extend(mag_rats)

        ctx.record(artifacts=new_artifacts, rationales=new_rationales)
        patch = RunStatePatch(
            assemblies=new_assemblies or None,
            mags=new_mags or None,
            artifacts=new_artifacts or None,
            rationales=new_rationales or None,
        )
        self.validate_patch(patch)
        return patch

    # ------------------------------------------------------------------ helpers

    def _choose_assembler(self, sample: Sample, ctx: AgentContext) -> tuple[str, StepSpec]:
        outdir = ctx.workdir / "assembly" / sample.sample_id
        # We only know read paths through artifacts; agents don't read filesystem
        # paths directly. For the local-FASTQ case, the metadata carries them.
        paths = sample.source.metadata.get("paths") or []
        in1 = paths[0] if paths else f"/missing/{sample.sample_id}_1.fastq"
        in2 = paths[1] if (sample.source.paired and len(paths) > 1) else None

        paths_for_tool = [str(in1)] + ([str(in2)] if in2 else [])
        return "megahit", StepSpec(
            step_id=f"asm.megahit.{sample.sample_id}",
            tool_id="assembly.megahit",
            kwargs={
                "input_paths": paths_for_tool,
                "output_dir": str(outdir / "megahit"),
                "in1": in1,
                "in2": in2,
                "outdir": str(outdir / "megahit"),
            },
        )

    @staticmethod
    def _spades_step(sample: Sample, ctx: AgentContext) -> StepSpec:
        paths = sample.source.metadata.get("paths") or []
        in1 = str(paths[0]) if paths else f"/missing/{sample.sample_id}_1.fastq"
        in2 = str(paths[1]) if sample.source.paired and len(paths) > 1 else None
        return StepSpec(
            step_id=f"asm.metaspades.{sample.sample_id}",
            tool_id="assembly.metaspades",
            kwargs={"in1": in1, "in2": in2, "outdir": str(ctx.workdir / "assembly" / sample.sample_id / "metaspades")},
        )

    @staticmethod
    def _find_reusable_contigs(sample_id: str, ctx: AgentContext) -> Path | None:
        """Return a verified real assembly from this run or the shared cache.

        Reuse is deliberately limited to a non-empty contig FASTA named for
        the same deterministic sample id.  It is not a synthetic substitute
        and remains registered as a normal provenance artifact by ``step``.
        """
        candidates = (
            ctx.workdir / "assembly" / sample_id / "metaspades" / "contigs.fasta",
            ctx.workdir / "assembly" / sample_id / "megahit" / "final.contigs.fa",
            Path("runs/with_antismash/assembly") / sample_id / "metaspades" / "contigs.fasta",
            Path("runs/with_antismash/assembly") / sample_id / "megahit" / "final.contigs.fa",
        )
        for candidate in candidates:
            if candidate.is_file() and candidate.stat().st_size > 0:
                return candidate.resolve()
        return None

    @staticmethod
    def _remove_failed_megahit_output(step: StepSpec, ctx: AgentContext) -> None:
        """Remove only a failed MEGAHIT work directory before SPAdes fallback."""
        output = step.kwargs.get("outdir") or step.kwargs.get("output_dir")
        if not output:
            return
        path = Path(str(output))
        final_contigs = path / "final.contigs.fa"
        if path.is_dir() and not (final_contigs.is_file() and final_contigs.stat().st_size > 0):
            shutil.rmtree(path)
            ctx.logger.info("removed failed MEGAHIT work directory: %s", path)

    @staticmethod
    def _cleanup_assembler_intermediates(contigs_path: Path, ctx: AgentContext) -> None:
        """Retain real contigs and concise logs; remove assembler scratch data."""
        output_dir = contigs_path.parent
        for child in output_dir.iterdir():
            if child == contigs_path or child.name in {"spades.log", "params.txt"}:
                continue
            if child.is_dir():
                shutil.rmtree(child)
            elif child.name not in {"log", "options.json", "checkpoints.txt"}:
                child.unlink(missing_ok=True)
        ctx.logger.info("cleaned assembler intermediates under %s", output_dir)

    def _bin_and_qc(
        self,
        sample: Sample,
        assembly: AssemblyResult,
        contigs_path: Path | None,
        ctx: AgentContext,
    ):
        """Run binning + MAG QC only when the required real tools are available."""
        artifacts = []
        rationales = []

        # --- attempt binning ------------------------------------------------
        bins_dir = ctx.workdir / "bins" / sample.sample_id
        bins_dir.mkdir(parents=True, exist_ok=True)
        bin_paths: list[Path] = []
        try:
            depths = bins_dir / "depths.tsv"  # would be produced by jgi_summarize_bam_contig_depths
            if not depths.is_file():
                raise ToolUnavailable("read-mapping depths not produced (jgi_summarize_bam_contig_depths missing)")
            res = ctx.runner.execute(
                StepSpec(
                    step_id=f"bin.metabat2.{sample.sample_id}",
                    tool_id="binning.metabat2",
                    kwargs={
                        "contigs": str(contigs_path),
                        "depths": str(depths),
                        "outdir": str(bins_dir / "metabat2"),
                    },
                ),
                ctx.tools,
            )
            bin_paths = list(res.output_paths)
        except (ToolUnavailable, RuntimeError, FileNotFoundError) as exc:
            rationale = ctx.make_rationale(
                    self.name,
                    f"Binning unavailable for {sample.sample_id}: {exc}.",
                    evidence_artifact_ids=[assembly.assembly_artifact_id],
                )
            rationale.accepted = False
            rationales.append(rationale)

        if not bin_paths:
            return None, artifacts, rationales, None

        # v0.1 advances only the largest bin. Multi-bin handling is wired but
        # gated behind real binner availability.
        primary = max(bin_paths, key=lambda p: Path(p).stat().st_size if Path(p).is_file() else 0)
        mag_id = f"M_{short_hash(sample.sample_id, str(primary))}"

        is_fungal: bool | None = None
        try:
            res = ctx.runner.execute(
                StepSpec(
                    step_id=f"eukrep.{sample.sample_id}",
                    tool_id="domain.eukrep",
                    kwargs={
                        "contigs": str(primary),
                        "outdir": str(bins_dir / "eukrep"),
                    },
                ),
                ctx.tools,
            )
            # Heuristic: a MAG is fungal if EukRep retains > 50% of bp.
            euk_path = next((p for p in res.output_paths if "eukaryote" in str(p)), None)
            if euk_path and Path(euk_path).is_file():
                euk_len = fasta_assembly_stats(Path(euk_path))["total_length"]
                tot = fasta_assembly_stats(Path(primary))["total_length"] or 1
                is_fungal = euk_len / tot > 0.5
        except (ToolUnavailable, RuntimeError, FileNotFoundError) as exc:
            rationale = ctx.make_rationale(
                self.name,
                f"EukRep deferred for {sample.sample_id}: {exc}.",
                evidence_artifact_ids=[assembly.assembly_artifact_id],
            )
            rationale.accepted = False
            rationales.append(rationale)

        completeness, contamination, busco_complete = None, None, None
        try:
            res = ctx.runner.execute(
                StepSpec(
                    step_id=f"checkm2.{sample.sample_id}",
                    tool_id="magqc.checkm2",
                    kwargs={"bins_dir": str(primary.parent), "outdir": str(bins_dir / "checkm2")},
                ),
                ctx.tools,
            )
            per_bin = res.metrics.get("per_bin", {})
            row = per_bin.get(primary.stem) or next(iter(per_bin.values()), {})
            completeness = row.get("completeness")
            contamination = row.get("contamination")
        except (ToolUnavailable, RuntimeError, FileNotFoundError) as exc:
            rationale = ctx.make_rationale(
                self.name,
                f"CheckM2 deferred for {sample.sample_id}: {exc}.",
                evidence_artifact_ids=[assembly.assembly_artifact_id],
            )
            rationale.accepted = False
            rationales.append(rationale)

        try:
            res = ctx.runner.execute(
                StepSpec(
                    step_id=f"busco.{sample.sample_id}",
                    tool_id="magqc.busco",
                    kwargs={"fasta": str(primary), "outdir": str(bins_dir / "busco")},
                ),
                ctx.tools,
            )
            busco_complete = res.metrics.get("complete_pct")
        except (ToolUnavailable, RuntimeError, FileNotFoundError) as exc:
            rationale = ctx.make_rationale(
                self.name,
                f"BUSCO deferred for {sample.sample_id}: {exc}.",
                evidence_artifact_ids=[assembly.assembly_artifact_id],
            )
            rationale.accepted = False
            rationales.append(rationale)

        contigs_stats = (
            fasta_assembly_stats(Path(primary)) if Path(primary).is_file() else {}
        )
        mag = MAG(
            mag_id=mag_id,
            sample_id=sample.sample_id,
            binner="metabat2",
            fasta_artifact_id=assembly.assembly_artifact_id,
            completeness=completeness,
            contamination=contamination,
            n_contigs=contigs_stats.get("n_contigs"),
            total_length=contigs_stats.get("total_length"),
            busco_complete=busco_complete,
            busco_lineage="ascomycota_odb10" if busco_complete is not None else None,
            is_fungal=is_fungal,
        )
        rationales.append(
            ctx.make_rationale(
                self.name,
                claim=(
                    f"MAG {mag_id} from {sample.sample_id}: "
                    f"checkm2_complete={completeness}, contamination={contamination}, "
                    f"busco_ascomycota={busco_complete}, fungal={is_fungal}."
                ),
                evidence_artifact_ids=[assembly.assembly_artifact_id]
                if assembly.assembly_artifact_id.startswith("art_") and not assembly.assembly_artifact_id.startswith("art_assembly_")
                else [],
            )
        )

        taxonomy = (
            TaxonomyCall(
                mag_id=mag_id,
                domain="Eukaryota",
                phylum="Ascomycota" if (busco_complete or 0) > 50 else None,
                method="EukRep+BUSCO_ascomycota",
                confidence=(busco_complete / 100) if busco_complete is not None else None,
            )
            if is_fungal
            else None
        )
        return mag, artifacts, rationales, taxonomy
