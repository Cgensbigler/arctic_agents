"""Metadata-only NCBI SRA RunInfo lookup utilities."""

from __future__ import annotations

import csv
import io
import json
import time
from pathlib import Path
from typing import Any
from urllib.parse import urlencode
from urllib.request import urlopen

from .cache_manager import CacheManager


class SRAMetadataScraper:
    """Resolve real run metadata through NCBI E-Utilities without downloading reads."""

    esearch_url = "https://eutils.ncbi.nlm.nih.gov/entrez/eutils/esearch.fcgi"
    efetch_url = "https://eutils.ncbi.nlm.nih.gov/entrez/eutils/efetch.fcgi"

    def __init__(self, cache_dir: str | Path = ".hyphae_cache", timeout_seconds: float = 20) -> None:
        self.cache = CacheManager(cache_dir)
        self.timeout_seconds = timeout_seconds

    def fetch(self, accession: str) -> dict[str, Any]:
        """Fetch one run's real RunInfo record, using only validated local cache entries."""
        accession = accession.strip().upper()
        if self.cache.has_metadata(accession):
            cached = self.cache.load_metadata(accession)
            self._validate(cached, accession)
            return cached
        identifiers = self._search(accession, limit=1)
        if not identifiers:
            raise LookupError(f"NCBI SRA returned no record for {accession}")
        metadata = self._metadata_from_sra_id(identifiers[0])
        # An SRX BioProject/experiment query may resolve to an SRR run. Cache by
        # its actual run accession, not a guessed caller-provided identifier.
        self.cache.save_metadata(metadata["accession"], metadata)
        return metadata

    def first_run_for_bioproject(self, bioproject: str) -> dict[str, Any]:
        """Return the first actual SRR/ERR/DRR record linked to a BioProject."""
        project = bioproject.strip().upper()
        if not project.startswith("PRJNA"):
            raise ValueError("BioProject must be an NCBI PRJNA identifier")
        identifiers = self._search(f"{project}[BioProject]", limit=20)
        for identifier in identifiers:
            metadata = self._metadata_from_sra_id(identifier)
            accession = str(metadata["accession"])
            if accession.startswith(("SRR", "ERR", "DRR")):
                self.cache.save_metadata(accession, metadata)
                return metadata
        raise LookupError(f"NCBI SRA returned no run accession for BioProject {project}")

    def discover_bioproject_runs(self, bioproject_id: str) -> list[dict[str, Any]]:
        """Discover and cache all real run records linked to a BioProject.

        Requests are paced below NCBI's unauthenticated E-Utilities limit and
        individual transient RunInfo failures do not discard other runs.
        """
        project = bioproject_id.strip().upper()
        if not project.startswith("PRJNA"):
            raise ValueError("BioProject must be an NCBI PRJNA identifier")
        identifiers = self._search(f"{project}[BioProject]", limit=10_000)
        records: list[dict[str, Any]] = []
        failures: list[str] = []
        for index, identifier in enumerate(identifiers):
            if index:
                time.sleep(0.34)
            try:
                metadata = self._metadata_from_sra_id(identifier)
                self.cache.save_metadata(str(metadata["accession"]), metadata)
                records.append(metadata)
            except (RuntimeError, LookupError, ValueError) as exc:
                failures.append(f"{identifier}: {exc}")
        if not records:
            detail = "; ".join(failures[:3]) or "no SRA records returned"
            raise LookupError(f"NCBI SRA returned no usable runs for {project}: {detail}")
        return records

    def _search(self, term: str, limit: int) -> list[str]:
        query = urlencode({"db": "sra", "term": term, "retmax": max(1, limit), "retmode": "json"})
        try:
            payload = json.loads(self._entrez_text(f"{self.esearch_url}?{query}", f"search for {term}"))
        except OSError as exc:
            raise RuntimeError(f"NCBI SRA search failed for {term}: {exc}") from exc
        return [str(identifier) for identifier in payload.get("esearchresult", {}).get("idlist", [])]

    def _metadata_from_sra_id(self, sra_id: str) -> dict[str, Any]:
        query = urlencode({"db": "sra", "id": sra_id, "rettype": "runinfo", "retmode": "text"})
        try:
            rows = list(csv.DictReader(io.StringIO(self._entrez_text(
                f"{self.efetch_url}?{query}", f"RunInfo fetch for SRA id {sra_id}"
            ))))
        except OSError as exc:
            raise RuntimeError(f"NCBI RunInfo fetch failed for SRA id {sra_id}: {exc}") from exc
        if not rows:
            raise LookupError(f"NCBI returned no RunInfo rows for SRA id {sra_id}")
        return self._normalise(rows[0])

    def _entrez_text(self, url: str, operation: str) -> str:
        """Read an E-Utilities response with bounded transient-error retries."""
        last_error: OSError | None = None
        for attempt in range(3):
            try:
                with urlopen(url, timeout=self.timeout_seconds) as response:
                    return response.read().decode("utf-8")
            except OSError as exc:
                last_error = exc
                if attempt < 2:
                    time.sleep(2**attempt)
        raise OSError(f"NCBI {operation} failed after 3 attempts: {last_error}")

    @staticmethod
    def _normalise(row: dict[str, str]) -> dict[str, Any]:
        accession = (row.get("Run") or "").strip().upper()
        organism = (row.get("ScientificName") or row.get("Organism") or "").strip()
        read_count = row.get("spots") or row.get("spots_with_mates")
        base_count = row.get("bases") or "0"
        if not accession.startswith(("SRR", "ERR", "DRR")):
            raise ValueError(f"RunInfo row has no supported run accession: {accession!r}")
        if not organism or not read_count:
            raise ValueError(f"RunInfo for {accession} lacks organism or read count")
        try:
            reads, bases = int(read_count), int(base_count)
        except ValueError as exc:
            raise ValueError(f"RunInfo for {accession} has invalid count fields") from exc
        metadata = {
            "accession": accession,
            "library_type": (row.get("LibraryLayout") or "SINGLE").upper(),
            "read_count": reads,
            "base_count": bases,
            "organism": organism,
            "download_urls_https": [url.replace("ftp://", "https://", 1) for url in (row.get("download_path") or "").split(";") if url],
        }
        SRAMetadataScraper._validate(metadata, accession)
        return metadata

    @staticmethod
    def _validate(metadata: dict[str, Any], accession: str) -> None:
        if metadata.get("accession") != accession or not metadata.get("organism"):
            raise ValueError(f"Invalid cached metadata for {accession}")
        if not isinstance(metadata.get("read_count"), int) or metadata["read_count"] <= 0:
            raise ValueError(f"Invalid cached read_count for {accession}")
