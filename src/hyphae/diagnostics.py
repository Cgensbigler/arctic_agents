"""Real-input diagnostics for explaining Hyphae pipeline readiness."""

from __future__ import annotations

import gzip
import os
import shutil
from pathlib import Path
from typing import Any


def check_fastq_files(sample_source: Any) -> dict[str, Any]:
    """Validate declared local FASTQ paths without reading the whole dataset."""
    if isinstance(sample_source, dict):
        metadata = sample_source.get("metadata", {})
    else:
        metadata = getattr(sample_source, "metadata", {})
    paths = metadata.get("paths", []) if isinstance(metadata, dict) else []
    details: list[dict[str, Any]] = []
    for value in paths:
        path = Path(value)
        item: dict[str, Any] = {"path": str(path), "exists": path.is_file(), "bytes": path.stat().st_size if path.is_file() else 0}
        if item["exists"] and item["bytes"] > 0:
            try:
                opener = gzip.open if path.suffix == ".gz" else open
                with opener(path, "rt", errors="replace") as handle:
                    lines = [handle.readline().rstrip("\n") for _ in range(4)]
                item["valid_fastq_record"] = bool(lines[0].startswith("@") and lines[2].startswith("+") and lines[1] and len(lines[1]) == len(lines[3]))
            except OSError as exc:
                item["error"] = str(exc)
                item["valid_fastq_record"] = False
        else:
            item["valid_fastq_record"] = False
        details.append(item)
    return {"ok": bool(details) and all(item["valid_fastq_record"] for item in details), "files": details}


def check_assembly_tool() -> dict[str, Any]:
    """Report real assembler availability; no artificial read set is created."""
    tools = {name: shutil.which(name) for name in ("megahit", "metaspades.py")}
    return {"ok": any(tools.values()), "tools": tools, "note": "availability-only; no synthetic assembly probe is run"}


def check_bgc_discovery() -> dict[str, Any]:
    """Report configured real antiSMASH/HMMER detector paths."""
    pfam = os.environ.get("HYPHAE_PFAM_HMM", "")
    # Match BGCDiscoveryAgent's offline default when no shell environment
    # variable was exported.
    pfam_path = Path(pfam) if pfam else Path.home() / ".hyphae_data" / "Pfam-A.hmm"
    tools = {name: shutil.which(name) for name in ("antismash", "hmmscan", "prodigal")}
    hmmer_ready = bool(tools["hmmscan"] and tools["prodigal"] and pfam_path.is_file())
    return {"ok": bool(tools["antismash"] or hmmer_ready), "tools": tools, "pfam_hmm": str(pfam_path), "hmmer_ready": hmmer_ready}


def check_coordinator_flow(state: Any) -> dict[str, int]:
    """Summarize real typed-state progression without making scientific claims."""
    return {"samples": len(state.samples), "assemblies": len(state.assemblies), "bgcs": len(state.bgcs), "artifacts": len(state.artifacts), "rationales": len(state.rationales)}


def run_all_diagnostics(sample_source: Any | None = None, state: Any | None = None) -> dict[str, Any]:
    """Return all non-destructive readiness checks in one machine-readable report."""
    result: dict[str, Any] = {"assembly": check_assembly_tool(), "bgc_discovery": check_bgc_discovery()}
    if sample_source is not None:
        result["fastq"] = check_fastq_files(sample_source)
    if state is not None:
        result["flow"] = check_coordinator_flow(state)
    return result
