"""Human-readable and machine-readable reporting for a completed manifest."""

from __future__ import annotations

import json
import re
from collections import Counter
from pathlib import Path
from typing import TYPE_CHECKING, Any

from ..state import RunState, RunStatePatch
from .base import Agent, AgentContext
from ..guard import validate_output

if TYPE_CHECKING:
    from ..runtime.deterministic_executor import Manifest


class ReporterAgent(Agent):
    """Render coordinate/domain metadata for experimental triage."""

    name = "reporter"
    reads = ("structures", "docking", "docking_uninformative", "literature", "novelty", "rationales", "artifacts")
    writes = ()
    tools = ()

    @validate_output
    def step(self, state: RunState, ctx: AgentContext) -> RunStatePatch:
        """Write an audit report from typed state without adding scientific claims."""
        allowed_sources = {"ESM-2_ColabFold", "esm2", "swiss_model_threaded", "external_calibration", "mibig_homolog", "bgc_class_template", "deferred_esm2_unavailable", "deferred_esm2_failed"}
        allowed_methods = {"vina", "diffdock", "physicochemical", "physicochemical_descriptors"}
        for structures in (*state.structures.values(), *state.structures_uninformative.values()):
            for structure in structures:
                if structure.confidence_source not in allowed_sources:
                    raise ValueError(f"Structure {structure.structure_id} has ambiguous confidence_source")
        for results in state.docking.values():
            for result in results:
                if result.method not in allowed_methods:
                    raise ValueError(f"Docking {result.structure_id}/{result.target_name} has ambiguous method")
        report_dir = ctx.workdir / "report"
        report_dir.mkdir(parents=True, exist_ok=True)
        accepted = [r for r in state.rationales if r.accepted]
        deferred = [r for r in state.rationales if not r.accepted]
        docking = [result for results in state.docking.values() for result in results]
        docking.sort(key=lambda result: (result.target_name, result.structure_id))
        structure_bgc = {item.structure_id: item.bgc_id for items in (*state.structures.values(), *state.structures_uninformative.values()) for item in items}
        skipped_template_inputs = len(state.docking_uninformative)
        candidate_lines = ["## Structure-associated descriptor metadata", "", "Descriptor records are grouped by structure source. They are not docking scores, affinities, or antifungal-likelihood ranks.", f"{skipped_template_inputs} class/domain-template input(s) were segregated and not converted into pseudo-docking records.", ""]
        if docking:
            candidate_lines.extend(["| BGC | Structure | Structure source | Target label | MW | Method | Caveat |", "|---|---|---|---|---:|---|---|"])
            candidate_lines.extend(
                f"| {structure_bgc.get(result.structure_id, 'unknown')} | {result.structure_id} | {result.structure_confidence_source or 'unknown'} | {result.target_name} | {result.descriptors.get('mw', 0):.1f} | {result.method} | {result.caveat or ''} |"
                for result in docking
            )
        else:
            candidate_lines.append("No target-compatibility metadata was produced.")

        sample_lines = ["## Samples", "", "| Sample | Source | Reads | QC verdict |", "|---|---|---:|---|"]
        if state.samples:
            for sample in state.samples:
                sample_lines.append(
                    f"| {sample.sample_id} | {sample.source.kind}:{sample.source.identifier} | "
                    f"{sample.n_reads if sample.n_reads is not None else 'unknown'} | {sample.qc_verdict.value} |"
                )
        else:
            sample_lines.append("| — | No samples ingested | — | — |")

        assembly_lines = ["## Assemblies", "", "| Sample | Assembler | Contigs | Total bp | N50 | Artifact |", "|---|---|---:|---:|---:|---|"]
        if state.assemblies:
            for sample_id, assembly in sorted(state.assemblies.items()):
                assembly_lines.append(
                    f"| {sample_id} | {assembly.assembler} | {assembly.n_contigs or 'unknown'} | "
                    f"{assembly.total_length or 'unknown'} | {assembly.n50 or 'unknown'} | {assembly.assembly_artifact_id} |"
                )
        else:
            assembly_lines.append("| — | No completed assembly | — | — | — | — |")

        bgc_lines = [
            "## Biosynthetic gene-cluster candidates", "",
            "These are domain-supported candidates from retained detector evidence, not chemically characterized compounds.", "",
            "| BGC | Source | Contig | Coordinates | Class | Pfam domains | Confidence | Detector | Evidence artifact |",
            "|---|---|---|---|---|---|---:|---|---|",
        ]
        if state.bgcs:
            for bgc in state.bgcs:
                coords = f"{bgc.start}-{bgc.end}"
                bgc_lines.append(
                    f"| {bgc.bgc_id} | {bgc.mag_id} | {bgc.contig} | {coords} | {bgc.bgc_class.value} | "
                    f"{', '.join(bgc.domains) or 'none'} | {bgc.confidence if bgc.confidence is not None else 'unknown'} | "
                    f"{', '.join(bgc.tools) or 'unknown'} | {bgc.gbk_artifact_id or 'none'} |"
                )
        else:
            bgc_lines.append("| — | No BGC candidates detected | — | — | — | — | — | — | — |")

        structure_lines = ["## Structure inference", ""]
        structures = [item for items in (*state.structures.values(), *state.structures_uninformative.values()) for item in items]
        if structures:
            structure_lines.extend(["| Structure | BGC | SMILES if externally evidenced | Confidence source | Method | Caveat |", "|---|---|---|---|---|---|"])
            structure_lines.extend(
                f"| {item.structure_id} | {item.bgc_id} | `{item.smiles}` | {item.confidence_source} | {item.method} | {item.notes or ''} |" for item in structures
            )
        else:
            structure_lines.append("No domain-templated structures were generated.")

        literature_lines = ["## Literature linkage", ""]
        citations = [(bgc_id, citation) for bgc_id, records in state.literature.items() for citation in records]
        specific_citations = [(bgc_id, citation) for bgc_id, citation in citations if not (citation.snippet or "").startswith("Class-level")]
        background_citations = [(bgc_id, citation) for bgc_id, citation in citations if (citation.snippet or "").startswith("Class-level")]
        literature_lines.append(f"BGC-specific/local records: {len(specific_citations)}. Class-level background records: {len(background_citations)}. Background records are not evidence for a particular BGC.")
        literature_lines.append("")
        if citations:
            literature_lines.extend(["### BGC-specific or local-cache records", "", "| BGC or compound | Reference | DOI / URL |", "|---|---|---|"])
            for bgc_id, citation in specific_citations:
                link = citation.doi or citation.url or "local cache record"
                literature_lines.append(f"| {bgc_id} | {citation.title} | {link} |")
            if not specific_citations:
                literature_lines.append("| — | No BGC-specific/local record | — |")
            literature_lines.extend(["", "### Class-level background", "", "| BGC class context | Reference | DOI / URL |", "|---|---|---|"])
            for bgc_id, citation in background_citations:
                link = citation.doi or citation.url or "local cache record"
                literature_lines.append(f"| {bgc_id} | {citation.title} | {link} |")
        else:
            literature_lines.append("No local or retrievable NCBI class-level references were registered.")

        audit_lines = ["## Audit trail", ""]
        for rationale in state.rationales:
            status = "accepted" if rationale.accepted else "deferred/rejected"
            evidence = ", ".join(rationale.evidence_artifact_ids) or "none"
            audit_lines.append(f"- **{status}** `{rationale.producer_agent}` — {rationale.claim} (artifacts: {evidence})")

        summary = [
            "# Hyphae audit summary", "",
            "This report records computational provenance only. BGCs are sorted by class, domain count, and literature availability for triage; they are not ranked by antifungal likelihood.", "",
            "## Run overview", "",
            f"- Samples: {len(state.samples)}",
            f"- Assemblies: {len(state.assemblies)}",
            f"- BGC candidates: {len(state.bgcs)}",
            f"- Structure predictions: {len(structures)}",
            f"- BGC-specific docking/descriptor results: {len(docking)}",
            f"- Template inputs excluded as uninformative: {skipped_template_inputs}",
            f"- Literature links: {len(citations)}",
            f"- Accepted rationales: {len(accepted)}",
            f"- Deferred rationales: {len(deferred)}",
            "",
            *sample_lines, "", *assembly_lines, "", *bgc_lines, "", *structure_lines, "", *candidate_lines,
            "", *literature_lines, "", *audit_lines, "",
        ]
        (report_dir / "summary.md").write_text("\n".join(summary))
        mandatory = "This pipeline detected biosynthetic gene clusters with real coordinates and HMMER domain annotations. NOT VALIDATED: class-level structure templates, antifungal-likelihood ranking, class-level PubMed associations, or docking predictions. SUITABLE FOR: experimental triage (literature review plus sequencing). NOT SUITABLE FOR: predicting which BGCs produce antifungals. All recommendations require NMR/MS and microbiology assays."
        dossier_dir = report_dir / "per_bgc"
        dossier_dir.mkdir(exist_ok=True)
        by_structure = {item.bgc_id: item for item in structures}
        by_docking = {result.structure_id: [] for result in docking}
        for result in docking:
            by_docking.setdefault(result.structure_id, []).append(result)
        for bgc in state.bgcs:
            structure = by_structure.get(bgc.bgc_id)
            results = by_docking.get(structure.structure_id, []) if structure else []
            refs = state.literature.get(bgc.bgc_id, [])
            lines = [f"# {bgc.bgc_id}", "", "## Provenance", f"- HMMER/GBK artifact: {bgc.gbk_artifact_id or 'not retained'}", f"- Coordinates: {bgc.contig}:{bgc.start}-{bgc.end}", "", "## Structure", structure.model_dump_json(indent=2) if structure else "No structure candidate emitted.", "", "## Target prioritisation"]
            lines.extend([f"- {result.target_name}: {result.compatibility or 'not assessed'} compatibility ({result.method}); MW={result.descriptors.get('mw', 'N/A')}" for result in results] or ["No target-compatibility metadata emitted."])
            lines.extend(["", "## Literature", *([f"- {ref.title} — {ref.doi or ref.url or 'no persistent link'}" for ref in refs] or ["No literature link emitted."]), "", "## Limitation", mandatory, ""])
            (dossier_dir / f"{re.sub(r'[^A-Za-z0-9_.-]+', '_', bgc.bgc_id)}.md").write_text("\n".join(lines))
        (report_dir / "whitepaper.md").write_text("# Hyphae discovery run\n\n## Methods\nDomain-supported BGC discovery, evidence-limited template inference, and transparent target prioritisation were used.\n\n## Limitations\n" + mandatory + "\n")
        tiers = {"tier1_esm2_vina": 0, "tier2_swiss_model": 0, "tier3_pfam_template": 0, "tier4_class_template": 0, "tier5_no_structure": 0}
        for bgc in state.bgcs:
            struct = by_structure.get(bgc.bgc_id)
            if not struct: tiers["tier5_no_structure"] += 1
            elif struct.confidence_source in {"esm2", "ESM-2_ColabFold"}: tiers["tier1_esm2_vina"] += 1
            elif struct.confidence_source == "swiss_model_threaded": tiers["tier2_swiss_model"] += 1
            elif struct.confidence_source == "pfam_domain_template": tiers["tier3_pfam_template"] += 1
            else: tiers["tier4_class_template"] += 1
        (report_dir / "docking_tiers.md").write_text("# Evidence tiers\n\n" + "\n".join(f"- {name}: {count}" for name, count in tiers.items()) + "\n\nTier labels indicate structure provenance, not biological likelihood or validation.\n")
        (report_dir / "rationale_audit.txt").write_text("\n".join(f"{r.rationale_id}\t{'accepted' if r.accepted else 'deferred'}\t{r.producer_agent}\t{','.join(r.evidence_artifact_ids)}" for r in state.rationales) + "\n")
        run = getattr(ctx, "run", None)
        executed_steps = list(getattr(run, "executed_steps", []))
        if not any(step.get("tool_id") == self.name for step in executed_steps if isinstance(step, dict)):
            executed_steps.append({"tool_id": self.name, "kwargs": {}, "output_paths": [str(report_dir / "summary.md"), str(report_dir / "run_card.json")]})
        (report_dir / "run_card.json").write_text(json.dumps({
            "run_id": state.run_id,
            "intent": state.intent.model_dump(mode="json"),
            "agents_run": executed_steps,
            "final_state_summary": {
                "samples": len(state.samples), "assemblies": len(state.assemblies), "bgcs": len(state.bgcs),
                "structures": len(structures), "informative_structures": sum(len(items) for items in state.structures.values()), "docking": len(docking), "literature": len(citations),
                "accepted_rationales": len(accepted), "deferred_rationales": len(deferred),
            },
            "bgcs_detected": len(state.bgcs),
            "structures_exported": len(structures),
            "structures_note": "Only externally evidenced homolog SMILES are retained; class templates carry no SMILES and are not per-BGC predictions.",
            "ranking": "REMOVED - no validated ranking available",
            "note": "BGC detection is deterministic and reproducible. All other outputs are class-level or untested.",
            "bgcs": [bgc.model_dump(mode="json") for bgc in state.bgcs],
            "structures": [
                {**s.model_dump(mode="json"),
                 "domains": next((bgc.domains for bgc in state.bgcs if bgc.bgc_id == s.bgc_id), []) or []}
                for structures_list in (*state.structures.values(), *state.structures_uninformative.values()) for s in structures_list
            ],
            "docking": [d.model_dump(mode="json") for docking_list in state.docking.values() for d in docking_list],
            "docking_uninformative": sorted(state.docking_uninformative),
            "literature": [c.model_dump(mode="json") for citations_list in state.literature.values() for c in citations_list],
            "novelty": {bgc_id: (score.model_dump(mode="json") if hasattr(score, "model_dump") else score) for bgc_id, score in state.novelty.items()},
            "target_compatibility_metadata": [result.model_dump(mode="json") for result in docking],
        }, indent=2) + "\n")
        patch = RunStatePatch()
        self.validate_patch(patch)
        return patch

    def generate_report(self, manifest: Manifest, output_dir: Path) -> None:
        output_dir = Path(output_dir)
        output_dir.mkdir(parents=True, exist_ok=True)
        candidates = self._rank_candidates(manifest)
        self._write_summary(output_dir, candidates)
        self._write_dossiers(manifest, output_dir)
        self._write_whitepaper(manifest, output_dir, candidates)
        self._write_run_card(manifest, output_dir, candidates)

    def _rank_candidates(self, manifest: Manifest) -> list[dict[str, Any]]:
        """Legacy manifest output intentionally has no candidate ranking.

        The manifest route lacks validated activity labels, so returning a
        ranked list would launder class-template metadata into a claim.
        """
        return []

    def _write_summary(self, output_dir: Path, candidates: list[dict[str, Any]]) -> None:
        lines = ["# Antifungal Candidates - Summary", ""]
        for index, candidate in enumerate(candidates[:10], start=1):
            structure, bgc, docking = candidate["structure"], candidate["bgc"], candidate["docking"]
            lines.extend([
                f"## Rank {index}: {structure.get('smiles', '')}",
                f"- Source BGC: {bgc.get('bgc_id', bgc.get('id', 'unknown'))}",
                f"- Novelty: {candidate['novelty']:.2f}",
                f"- Top target: {docking.get('target', 'unknown')} (score={float(docking.get('vina_score', 0)):.1f})",
                f"- Confidence: {float(structure.get('confidence', 0)):.2f}",
                "",
            ])
        if not candidates:
            lines.extend(["No docked candidates were available for ranking.", ""])
        (output_dir / "summary.md").write_text("\n".join(lines))

    def _write_dossiers(self, manifest: Manifest, output_dir: Path) -> None:
        dossier_dir = output_dir / "per_bgc"
        dossier_dir.mkdir(exist_ok=True)
        structures = [self._as_dict(record) for record in manifest.final_state.get("structures", [])]
        for raw_bgc in manifest.final_state.get("bgcs", []):
            bgc = self._as_dict(raw_bgc)
            bgc_id = str(bgc.get("bgc_id", bgc.get("id", "unknown_bgc")))
            domains = ", ".join(str(domain) for domain in bgc.get("domains", []))
            lines = [
                f"# BGC: {bgc_id}",
                f"Type: {bgc.get('tool', bgc.get('type', bgc.get('bgc_class', 'unknown')))}",
                f"Domains: {domains}",
                f"Source MAG: {bgc.get('source_mag', bgc.get('mag_id', 'unknown'))}",
                f"Confidence: {float(bgc.get('confidence', 0)):.2f}",
                f"GCF candidate: {bgc.get('gcf_candidate', 'unknown')}",
                "",
            ]
            for structure in structures:
                if structure.get("bgc_id") != bgc_id:
                    continue
                lines.extend([
                    f"### Structure {structure.get('structure_id', 'unknown')}",
                    f"SMILES: {structure.get('smiles', '')}",
                    f"Confidence: {float(structure.get('confidence', 0)):.2f}",
                    "",
                ])
            filename = re.sub(r"[^A-Za-z0-9_.-]+", "_", bgc_id)
            (dossier_dir / f"{filename}.md").write_text("\n".join(lines))

    def _write_whitepaper(self, manifest: Manifest, output_dir: Path, candidates: list[dict[str, Any]]) -> None:
        final = manifest.final_state
        accepted = [self._as_dict(rationale) for rationale in manifest.rationales if rationale.accepted]
        budget = self._budget(manifest)
        top_smiles = candidates[0]["structure"].get("smiles", "") if candidates else "None"
        whitepaper = f"""# Antifungal Natural Product Discovery Run

## Summary
Analyzed {len(final.get('samples', []))} samples, assembled {len(final.get('assemblies', {}))} MAGs, found {len(final.get('bgcs', []))} BGCs.

## Top Candidates
{top_smiles}

## Methodology
All docking results are for ranking purposes only, not validation. Structures were inferred from BGC domain logic.

## Rationales
{json.dumps(accepted, indent=2, default=str)}

## Budget Summary
Total tokens: {budget['tokens']}
Total dollars: {budget['dollars']:.2f}
Wall-clock: {budget['wall_clock_seconds']:.1f}s
"""
        (output_dir / "whitepaper.md").write_text(whitepaper)

    def _write_run_card(self, manifest: Manifest, output_dir: Path, candidates: list[dict[str, Any]]) -> None:
        bgcs = [self._as_dict(record) for record in manifest.final_state.get("bgcs", [])]
        budget = self._budget(manifest)
        # Extract literature citations
        literature = []
        for bgc_id, citations in manifest.final_state.get("literature", {}).items():
            if isinstance(citations, list):
                literature.extend([c.model_dump(mode="json") if hasattr(c, "model_dump") else c for c in citations])

        run_card = {
            "run_id": manifest.run_id,
            "intent": self._jsonable(getattr(manifest, "intent", None)),
            "candidate_count": len(candidates),
            "literature": literature,
            "top_candidates": [
                {
                    "rank": index,
                    "smiles": candidate["structure"].get("smiles", ""),
                    "novelty": candidate["novelty"],
                    "top_target": candidate["docking"].get("target"),
                    "vina_score": candidate["docking"].get("vina_score"),
                }
                for index, candidate in enumerate(candidates[:10], start=1)
            ],
            "bgc_summary": {
                "total": len(bgcs),
                "by_type": dict(sorted(Counter(
                    str(bgc.get("tool", bgc.get("type", bgc.get("bgc_class", "unknown")))) for bgc in bgcs
                ).items())),
                "novel_count": sum("orphan" in str(bgc.get("gcf_candidate", "")).lower() for bgc in bgcs),
            },
            "budget": budget,
        }
        (output_dir / "run_card.json").write_text(json.dumps(run_card, indent=2, default=str) + "\n")

    @staticmethod
    def _as_dict(value: Any) -> dict[str, Any]:
        if hasattr(value, "model_dump"):
            return value.model_dump()
        return dict(value) if isinstance(value, dict) else {}

    @staticmethod
    def _get(value: Any, *keys: str) -> Any:
        record = ReporterAgent._as_dict(value)
        return next((record[key] for key in keys if key in record), "")

    @staticmethod
    def _jsonable(value: Any) -> Any:
        return value.model_dump() if hasattr(value, "model_dump") else value

    @staticmethod
    def _budget(manifest: Manifest) -> dict[str, float | int]:
        entries = manifest.budget_entries
        return {
            "tokens": sum(entry.tokens for entry in entries),
            "dollars": sum(entry.dollars for entry in entries),
            "wall_clock_seconds": sum(entry.wall_clock_seconds for entry in entries),
        }


def generate_report(manifest: Manifest, output_dir: Path = Path("report")) -> None:
    """Generate the report directory for a completed manifest."""
    ReporterAgent().generate_report(manifest, output_dir)
