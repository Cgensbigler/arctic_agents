"""Real BGC candidate detection with Prodigal and HMMER/Pfam."""

from __future__ import annotations

import logging
import os
import subprocess
import tempfile
from pathlib import Path

from ..ids import short_hash
from ..state import BGC, BGCClass, RunState, RunStatePatch
from .base import Agent, AgentContext
from ..guard import validate_output

logger = logging.getLogger(__name__)

# Pfam accessions used as a conservative domain-level BGC screen.  A HMMER
# hit is evidence of a biosynthetic enzyme, not proof of a complete cluster.
_DOMAIN_TO_CLASS = {
    "PF00109": BGCClass.t1pks,  # beta-ketoacyl synthase
    "PF00501": BGCClass.nrps,  # AMP-binding / adenylation
    "PF00550": BGCClass.t1pks,  # phosphopantetheine attachment / ACP family
    "PF00668": BGCClass.nrps,  # condensation
    "PF01370": BGCClass.nrps,  # peptide synthetase-related
    "PF02801": BGCClass.t1pks,  # ketosynthase C-terminal
    "PF00081": BGCClass.terpene,
    "PF03882": BGCClass.indole,
}


class BGCDiscoveryAgent(Agent):
    name = "bgc_discovery"
    reads = ("mags", "assemblies", "taxonomy", "artifacts")
    writes = ("bgcs",)
    tools = ("bgc.antismash",)

    @validate_output
    def step(self, state: RunState, ctx: AgentContext) -> RunStatePatch:
        new_bgcs: list[BGC] = []
        new_artifacts = []
        new_rationales = []
        artifacts_by_id = {artifact.artifact_id: artifact for artifact in state.artifacts}
        targets: list[tuple[str, Path, str]] = []

        for mag in state.mags:
            if mag.is_fungal is False:
                continue
            artifact = artifacts_by_id.get(mag.fasta_artifact_id)
            if artifact:
                fasta = self._resolve(artifact, ctx)
                if fasta and fasta.is_file():
                    targets.append((mag.mag_id, fasta, artifact.artifact_id))

        # A real unbinned assembly is an acceptable HMMER input.  The explicit
        # assembly: prefix prevents presenting it as a MAG.
        if not targets:
            for sample_id, assembly in state.assemblies.items():
                artifact = artifacts_by_id.get(assembly.assembly_artifact_id)
                if artifact is None:
                    continue
                fasta = self._resolve(artifact, ctx)
                if fasta and fasta.is_file():
                    targets.append((f"assembly:{sample_id}", fasta, artifact.artifact_id))

        for source_id, fasta_path, parent_artifact_id in targets:
            logger.info("BGC detection with Prodigal/HMMER: %s (%s)", source_id, fasta_path)
            output_dir = ctx.workdir / "bgc" / source_id.replace(":", "_")
            try:
                bgc_records, evidence_path = self._detect_bgcs(fasta_path, source_id, output_dir)
                evidence = ctx.artifact_store.put_path(
                    evidence_path,
                    producer_agent=self.name,
                    run_id=ctx.run_id,
                    parent_ids=[parent_artifact_id],
                    mime_type="text/tab-separated-values",
                    metadata={"detector": "prodigal+hmmer", "pfam": str(self._pfam_path())},
                )
                new_artifacts.append(evidence)
                # ``BGC`` has a single artifact-provenance field.  The
                # retained HMMER table is the real, coordinate-bearing
                # evidence for these calls, so retain that link for every
                # candidate rather than leaving downstream stages unable to
                # audit the domain assignment.
                new_bgcs.extend(
                    BGC(**(record | {"gbk_artifact_id": evidence.artifact_id, "tool_sources": list(record.get("tools", [])), "tool_confidence": {tool: float(record.get("confidence", 0.0)) for tool in record.get("tools", [])}}))
                    for record in bgc_records
                )
                new_rationales.append(ctx.make_rationale(
                    self.name,
                    f"Prodigal/HMMER found {len(bgc_records)} coordinate-backed BGC candidate(s) in {source_id}.",
                    evidence_artifact_ids=[evidence.artifact_id],
                ))
            except (FileNotFoundError, RuntimeError, subprocess.TimeoutExpired, subprocess.CalledProcessError) as exc:
                logger.error("BGC detection failed for %s: %s", source_id, exc)
                rationale = ctx.make_rationale(
                    self.name,
                    f"BGC detection deferred for {source_id}: {exc}",
                    evidence_artifact_ids=[parent_artifact_id],
                )
                rationale.accepted = False
                new_rationales.append(rationale)

        ctx.record(artifacts=new_artifacts, rationales=new_rationales)
        patch = RunStatePatch(
            bgcs=new_bgcs or None,
            artifacts=new_artifacts or None,
            rationales=new_rationales or None,
        )
        self.validate_patch(patch)
        return patch

    @staticmethod
    def coordinate_overlap(first: tuple[int, int], second: tuple[int, int]) -> float:
        """Coordinate Jaccard used when two real tool outputs are available."""
        intersection = max(0, min(first[1], second[1]) - max(first[0], second[0]))
        union = max(first[1], second[1]) - min(first[0], second[0])
        return intersection / union if union else 0.0

    @staticmethod
    def _resolve(artifact, ctx: AgentContext) -> Path | None:
        try:
            return ctx.artifact_store.resolve(artifact)
        except (OSError, ValueError):
            return None

    @staticmethod
    def _pfam_path() -> Path:
        configured = os.environ.get("HYPHAE_PFAM_HMM")
        return Path(configured) if configured else Path.home() / ".hyphae_data" / "Pfam-A.hmm"

    def _detect_bgcs(
        self, fasta_path: Path, source_id: str, output_dir: Path
    ) -> tuple[list[dict], Path]:
        """Call Prodigal then HMMER, retaining coordinate-backed final evidence."""
        if not fasta_path.is_file() or fasta_path.stat().st_size == 0:
            raise FileNotFoundError(f"Assembly FASTA is missing or empty: {fasta_path}")
        pfam = self._pfam_path()
        if not pfam.is_file():
            raise FileNotFoundError(f"Pfam-A HMM database is missing: {pfam}")
        output_dir.mkdir(parents=True, exist_ok=True)
        proteins = output_dir / "prodigal_proteins.faa"
        domains = output_dir / "pfam_domains.tblout"
        subprocess.run(
            ["prodigal", "-i", str(fasta_path), "-a", str(proteins), "-p", "meta", "-q"],
            check=True, capture_output=True, text=True, timeout=600,
        )
        if not proteins.is_file() or proteins.stat().st_size == 0:
            raise RuntimeError("Prodigal produced no protein FASTA")
        protein_locations = self._prodigal_locations(proteins)
        if not protein_locations:
            raise RuntimeError("Prodigal protein headers did not contain usable coordinates")
        try:
            with tempfile.TemporaryDirectory(prefix="hyphae_bgc_profiles_") as profile_dir_name:
                profile_dir = Path(profile_dir_name)
                keys = profile_dir / "biosynthetic_pfam_accessions.txt"
                keys.write_text("\n".join(self._selected_profile_accessions(pfam)) + "\n")
                profiles = profile_dir / "biosynthetic_profiles.hmm"
                with profiles.open("w") as handle:
                    subprocess.run(
                        ["hmmfetch", "-f", str(pfam), str(keys)],
                        check=True, stdout=handle, stderr=subprocess.PIPE, text=True, timeout=120,
                    )
                subprocess.run(
                    ["hmmpress", "-f", str(profiles)],
                    check=True, capture_output=True, text=True, timeout=120,
                )
                subprocess.run(
                    ["hmmsearch", "--tblout", str(domains), "-E", "0.01", str(profiles), str(proteins)],
                    check=True, capture_output=True, text=True, timeout=900,
                )
        finally:
            # The selected-domain table is the final evidence.  Predicted
            # proteins are reproducible from the retained contigs and do not
            # need to consume disk space after HMMER completes.
            proteins.unlink(missing_ok=True)
        if not domains.is_file():
            raise RuntimeError("HMMER produced no domain table")
        return self._parse_hmmer_table(domains, protein_locations, source_id), domains

    @staticmethod
    def _selected_profile_accessions(pfam: Path) -> list[str]:
        """Resolve installed Pfam accession versions for the required models."""
        wanted = set(_DOMAIN_TO_CLASS)
        found: dict[str, str] = {}
        with pfam.open(errors="replace") as handle:
            for line in handle:
                if not line.startswith("ACC"):
                    continue
                accession = line.split()[1]
                base = accession.split(".", 1)[0]
                if base in wanted:
                    found[base] = accession
                    if len(found) == len(wanted):
                        break
        missing = sorted(wanted - set(found))
        if missing:
            raise RuntimeError(f"Pfam database lacks required biosynthetic profiles: {', '.join(missing)}")
        return [found[accession] for accession in sorted(found)]

    @staticmethod
    def _prodigal_locations(fasta_path: Path) -> dict[str, tuple[str, int, int]]:
        """Read Prodigal's deterministic ``# start # end`` protein headers."""
        locations: dict[str, tuple[str, int, int]] = {}
        with fasta_path.open(errors="replace") as handle:
            for line in handle:
                if not line.startswith(">"):
                    continue
                fields = line[1:].strip().split(" # ")
                if len(fields) < 3:
                    continue
                protein_id = fields[0].split()[0]
                try:
                    start, end = int(fields[1]), int(fields[2])
                except ValueError:
                    continue
                # Prodigal appends _1, _2, ... to its source contig name.
                contig = protein_id.rsplit("_", 1)[0]
                locations[protein_id] = (contig, min(start, end), max(start, end))
        return locations

    def _parse_hmmer_table(
        self,
        domain_table: Path,
        protein_locations: dict[str, tuple[str, int, int]],
        source_id: str,
    ) -> list[dict]:
        # HMMER tblout: target protein is field 0; query name is field 2 and
        # the stable Pfam accession is field 3.
        by_contig: dict[str, list[tuple[int, int, str, BGCClass]]] = {}
        with domain_table.open(errors="replace") as handle:
            for line in handle:
                if not line.strip() or line.startswith("#"):
                    continue
                fields = line.split()
                if len(fields) < 4:
                    continue
                protein_id, pfam = fields[0], fields[3].split(".", 1)[0]
                location = protein_locations.get(protein_id)
                bgc_class = _DOMAIN_TO_CLASS.get(pfam)
                if location is None or bgc_class is None:
                    continue
                contig, start, end = location
                by_contig.setdefault(contig, []).append((start, end, pfam, bgc_class))

        candidates: list[dict] = []
        for index, (contig, hits) in enumerate(sorted(by_contig.items())):
            domains = sorted({hit[2] for hit in hits})
            if len(domains) < 2:
                continue
            classes = {hit[3] for hit in hits}
            bgc_class = BGCClass.pks_nrps_hybrid if {BGCClass.t1pks, BGCClass.nrps} <= classes else sorted(classes, key=str)[0]
            candidates.append({
                "bgc_id": f"BGC_{short_hash(source_id, contig, str(min(hit[0] for hit in hits)))}",
                "mag_id": source_id,
                "contig": contig,
                "start": min(hit[0] for hit in hits),
                "end": max(hit[1] for hit in hits),
                "bgc_class": bgc_class,
                "product": None,
                "domains": domains,
                "tools": ["prodigal", "hmmer"],
                "confidence": min(0.95, 0.55 + 0.1 * len(domains)),
                "edge_truncated": False,
            })
        return candidates
