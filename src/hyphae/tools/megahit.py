"""Megahit assembler wrapper."""

import subprocess
from pathlib import Path
from typing import Any
from .base import Tool, ToolRunResult


class MegahitTool(Tool):
    """MEGAHIT wrapper that returns only real assembly output."""

    def __init__(self) -> None:
        self.tool_id = "assembly.megahit"
        self._version = "v1.2.9"

    @property
    def version(self) -> str:
        return self._version

    def is_available(self) -> bool:
        try:
            return subprocess.run(["megahit", "--version"], capture_output=True, timeout=5).returncode == 0
        except (FileNotFoundError, subprocess.TimeoutExpired):
            return False

    def run(self, **kwargs: Any) -> ToolRunResult:
        input_paths = [str(path) for path in kwargs.get("input_paths", [])]
        output_dir = kwargs.get("output_dir", "megahit_out")
        threads = kwargs.get("threads", 4)

        out = Path(output_dir)
        # MEGAHIT itself creates the output directory and exits non-zero when
        # it already exists.  Creating it here made every first invocation
        # fail on installations that enforce that contract.
        out.parent.mkdir(parents=True, exist_ok=True)
        if out.exists():
            existing_contigs = out / "final.contigs.fa"
            if existing_contigs.is_file() and existing_contigs.stat().st_size > 0:
                return ToolRunResult(
                    tool_id=self.tool_id,
                    output_paths=[existing_contigs],
                    metrics={"source": "real", "reused": True},
                    tool_version=self.version,
                )
            raise RuntimeError(
                f"MEGAHIT output directory already exists: {out}. "
                "Use a new run workdir or remove this incomplete prior assembly before retrying."
            )
        if not input_paths:
            raise ValueError("MEGAHIT requires at least one FASTQ input path")

        # Do this before creating an expensive assembly subprocess.  A missing
        # mate otherwise becomes an opaque MEGAHIT exit status 1.
        read1 = Path(input_paths[0])
        read2 = Path(input_paths[1]) if len(input_paths) >= 2 else None
        if (
            not read1.is_file()
            or read1.stat().st_size == 0
            or (read2 is not None and (not read2.is_file() or read2.stat().st_size == 0))
        ):
            raise RuntimeError(
                "MEGAHIT input missing: "
                f"{read1} or {read2 if read2 is not None else '<single-end input>'} "
                "does not exist or is empty. Check the SRA fetcher output."
            )

        contig_path = out / "final.contigs.fa"
        cmd = (
            ["megahit", "-1", input_paths[0], "-2", input_paths[1], "-o", str(out), "-t", str(threads)]
            if len(input_paths) >= 2
            else ["megahit", "-r", input_paths[0], "-o", str(out), "-t", str(threads)]
        )
        try:
            version = subprocess.run(["megahit", "--version"], capture_output=True, timeout=5, check=False)
            if version.returncode != 0:
                raise FileNotFoundError("MEGAHIT binary not functional")
            subprocess.run(cmd, check=True, stdout=subprocess.PIPE, stderr=subprocess.PIPE, timeout=3600)
        except subprocess.CalledProcessError as exc:
            detail = exc.stderr.decode(errors="replace") if isinstance(exc.stderr, bytes) else str(exc.stderr or "")
            raise RuntimeError(
                f"MEGAHIT failed (exit {exc.returncode}): {detail.strip()[-1000:] or 'no stderr output'}"
            ) from exc
        except (FileNotFoundError, subprocess.TimeoutExpired) as exc:
            raise RuntimeError(
                "MEGAHIT failed. Install it with `conda install -c bioconda megahit` "
                f"and verify input FASTQs. Cause: {exc}"
            ) from exc
        if not contig_path.is_file() or contig_path.stat().st_size == 0:
            raise RuntimeError("MEGAHIT completed without final.contigs.fa")

        return ToolRunResult(
            tool_id=self.tool_id,
            output_paths=[contig_path],
            metrics={"source": "real"},
            tool_version=self.version,
        )
