"""Cached, real SRA FASTQ acquisition."""

from __future__ import annotations

import gzip
import json
import shutil
import subprocess
from pathlib import Path
from typing import TypeAlias
from urllib.parse import urlencode
from urllib.request import urlopen

FastqPaths: TypeAlias = tuple[str, str] | str


class SraFetcher:
    """Fetch FASTQ files from NCBI SRA via toolkit or public metadata APIs."""

    def __init__(
        self,
        cache_dir: str = ".hyphae_cache/fastq",
        *,
        download_timeout_seconds: float = 600,
        ftp_timeout_seconds: float = 300,
        threads: int = 4,
        metadata_cache_path: str | Path = ".hyphae_cache/sra_metadata.json",
    ) -> None:
        self.cache_dir = Path(cache_dir)
        self.cache_dir.mkdir(parents=True, exist_ok=True)
        self.download_timeout_seconds = download_timeout_seconds
        self.ftp_timeout_seconds = ftp_timeout_seconds
        self.threads = max(1, int(threads))
        self.metadata_cache_path = Path(metadata_cache_path)
        self.sra_cache_dir = self.metadata_cache_path.parent
        self.metadata_cache = self._load_metadata_cache()
        self.esearch_url = "https://eutils.ncbi.nlm.nih.gov/entrez/eutils/esearch.fcgi"
        self.efetch_url = "https://eutils.ncbi.nlm.nih.gov/entrez/eutils/efetch.fcgi"

    def fetch(
        self, sra_accession: str, paired: bool = True, *, bioproject_id: str | None = None
    ) -> FastqPaths:
        """Fetch cached or real FASTQ files, raising with remediation on failure."""
        cached_r1 = self.cache_dir / f"{sra_accession}_1.fastq"
        cached_r2 = self.cache_dir / f"{sra_accession}_2.fastq"
        if cached_r1.is_file() and (not paired or cached_r2.is_file()):
            return (str(cached_r1), str(cached_r2)) if paired else str(cached_r1)
        
        global_cache_r1 = self.metadata_cache_path.parent / f"{sra_accession}_1.fastq"
        global_cache_r2 = self.metadata_cache_path.parent / f"{sra_accession}_2.fastq"
        if global_cache_r1.is_file() and (not paired or global_cache_r2.is_file()):
            return (str(global_cache_r1), str(global_cache_r2)) if paired else str(global_cache_r1)
        
        metadata = self.metadata_cache.get(sra_accession)
        if metadata is None:
            # Refresh only from NCBI's real RunInfo service; no guessed cache
            # record is ever created on a miss.
            from ..tools.sra_metadata_scraper import SRAMetadataScraper

            scraper = SRAMetadataScraper(self.metadata_cache_path.parent)
            if bioproject_id:
                discovered = scraper.discover_bioproject_runs(bioproject_id)
                metadata = next(
                    (record for record in discovered if record.get("accession") == sra_accession), None
                )
                if metadata is None:
                    raise LookupError(f"{sra_accession} was not found in BioProject {bioproject_id}")
            else:
                metadata = scraper.fetch(sra_accession)
            self.metadata_cache = self._load_metadata_cache()
        if metadata and metadata.get("download_urls_https"):
            return self._fetch_cached_https_sra(sra_accession, paired, metadata)
        failures: list[str] = []
        # fasterq-dump is substantially faster and is the preferred toolkit route.
        if self._has_fasterq_dump():
            try:
                return self._fetch_with_fasterq_dump(sra_accession, paired)
            except subprocess.TimeoutExpired:
                failures.append(f"fasterq-dump timed out after {self.download_timeout_seconds:g}s")
            except subprocess.CalledProcessError as exc:
                failures.append(f"fasterq-dump exited {exc.returncode}: {self._stderr(exc)}")
            except RuntimeError as exc:
                failures.append(f"fasterq-dump produced no usable FASTQ: {exc}")
        if self._has_fastq_dump():
            try:
                return self._fetch_with_sra_toolkit(sra_accession, paired)
            except subprocess.TimeoutExpired:
                failures.append(f"fastq-dump timed out after {self.download_timeout_seconds:g}s")
            except subprocess.CalledProcessError as exc:
                failures.append(f"fastq-dump exited {exc.returncode}: {self._stderr(exc)}")
            except RuntimeError as exc:
                failures.append(f"fastq-dump produced no usable FASTQ: {exc}")
        try:
            return self._fetch_from_ftp(sra_accession, paired)
        except subprocess.TimeoutExpired:
            failures.append(f"ENA FTP transfer timed out after {self.ftp_timeout_seconds:g}s")
        except subprocess.CalledProcessError as exc:
            failures.append(f"ENA FTP transfer exited {exc.returncode}: {self._stderr(exc)}")
        except Exception as exc:
            failures.append(f"ENA FTP resolution/download failed: {exc}")
        detail = "; ".join(failures) or "no SRA toolkit binary was found and ENA failed"
        raise RuntimeError(f"Could not fetch {sra_accession}: {detail}")

    def _load_metadata_cache(self) -> dict[str, dict[str, object]]:
        """Load only structurally valid metadata records; never invent cache data."""
        if not self.metadata_cache_path.is_file():
            return {}
        try:
            data = json.loads(self.metadata_cache_path.read_text())
        except (OSError, json.JSONDecodeError) as exc:
            raise RuntimeError(f"Invalid SRA metadata cache {self.metadata_cache_path}: {exc}") from exc
        if not isinstance(data, dict):
            raise RuntimeError(f"Invalid SRA metadata cache {self.metadata_cache_path}: expected an object")
        return {str(key): value for key, value in data.items() if isinstance(value, dict)}

    def _fetch_cached_https_sra(
        self, accession: str, paired: bool, metadata: dict[str, object]
    ) -> FastqPaths:
        """Download a cached HTTPS SRA payload, then convert it locally.

        This path deliberately does not retry accession-based toolkit network
        retrieval: the URL is supplied by real cached metadata and is the
        authoritative download route for the run.
        """
        urls = metadata.get("download_urls_https")
        if not isinstance(urls, list) or not urls or not all(isinstance(url, str) and url.startswith("https://") for url in urls):
            raise RuntimeError(f"Cached metadata for {accession} has no valid HTTPS download URL")
        self.sra_cache_dir.mkdir(parents=True, exist_ok=True)
        local_sra = self.sra_cache_dir / f"{accession}.sra"
        if not local_sra.is_file() or local_sra.stat().st_size == 0:
            url = urls[0]
            try:
                subprocess.run(
                    ["curl", "-fL", "--retry", "2", "--output", str(local_sra), url],
                    check=True, capture_output=True, text=True, timeout=self.download_timeout_seconds,
                )
            except subprocess.TimeoutExpired as exc:
                raise RuntimeError(f"Cached HTTPS download for {accession} timed out after {self.download_timeout_seconds:g}s") from exc
            except FileNotFoundError as exc:
                raise RuntimeError("curl is required for cached HTTPS SRA downloads") from exc
            except subprocess.CalledProcessError as exc:
                raise RuntimeError(f"Cached HTTPS download for {accession} failed: {self._stderr(exc)}") from exc
        if not local_sra.is_file() or local_sra.stat().st_size == 0:
            raise RuntimeError(f"Cached HTTPS download for {accession} did not create a non-empty local SRA file")
        if not self._has_fasterq_dump():
            raise RuntimeError("fasterq-dump is required to convert cached local SRA files")
        cmd = [
            "fasterq-dump",
            "--split-files",
            "--outdir",
            str(self.cache_dir),
            "--threads",
            str(self.threads),
            str(local_sra),
        ]
        try:
            subprocess.run(cmd, check=True, capture_output=True, text=True, timeout=self.download_timeout_seconds)
        except subprocess.TimeoutExpired as exc:
            raise RuntimeError(f"Local fasterq-dump conversion for {accession} timed out after {self.download_timeout_seconds:g}s") from exc
        except subprocess.CalledProcessError as exc:
            raise RuntimeError(f"Local fasterq-dump conversion for {accession} failed: {self._stderr(exc)}") from exc
        return self._normalise_fasterq_output(accession, paired, local_sra)

    def _normalise_fasterq_output(
        self, accession: str, paired: bool, local_sra: Path
    ) -> FastqPaths:
        """Normalise local SRA conversion names to the public fetch contract.

        ``fasterq-dump`` normally derives names from the input basename.  The
        normalisation makes that contract explicit, including for SRA files
        whose filename came from a cached URL rather than a run accession.
        Only files associated with this conversion are considered; unrelated
        cache entries are never renamed.
        """
        stem = local_sra.stem
        expected_r1 = self.cache_dir / f"{accession}_1.fastq"
        expected_r2 = self.cache_dir / f"{accession}_2.fastq"
        expected_single = self.cache_dir / f"{accession}.fastq"

        if paired:
            sources = (
                self.cache_dir / f"{stem}_1.fastq",
                self.cache_dir / f"{stem}_2.fastq",
            )
            destinations = (expected_r1, expected_r2)
            for source, destination in zip(sources, destinations, strict=True):
                if source != destination:
                    if not source.is_file() or source.stat().st_size == 0:
                        raise RuntimeError(
                            f"fasterq-dump did not create a non-empty paired FASTQ for {accession}: {source}"
                        )
                    source.replace(destination)
            return self._result_paths(accession, paired=True)

        source = self.cache_dir / f"{stem}.fastq"
        if source != expected_single:
            if not source.is_file() or source.stat().st_size == 0:
                raise RuntimeError(
                    f"fasterq-dump did not create a non-empty single-end FASTQ for {accession}: {source}"
                )
            source.replace(expected_single)
        return self._result_paths(accession, paired=False)

    @staticmethod
    def _stderr(exc: subprocess.CalledProcessError) -> str:
        stderr = exc.stderr.decode(errors="replace") if isinstance(exc.stderr, bytes) else str(exc.stderr or "")
        return stderr.strip()[-500:] or "no stderr"

    @staticmethod
    def _available(binary: str) -> bool:
        try:
            result = subprocess.run(
                [binary, "--version"], capture_output=True, text=True, timeout=5, check=False
            )
            return result.returncode == 0
        except (FileNotFoundError, subprocess.TimeoutExpired):
            return False

    def _has_fastq_dump(self) -> bool:
        return self._available("fastq-dump")

    def _has_fasterq_dump(self) -> bool:
        return self._available("fasterq-dump")

    def _fetch_with_sra_toolkit(self, accession: str, paired: bool) -> FastqPaths:
        cmd = ["fastq-dump", "--outdir", str(self.cache_dir)]
        if paired:
            cmd.append("--split-files")
        cmd.append(accession)
        subprocess.run(cmd, check=True, capture_output=True, text=True, timeout=self.download_timeout_seconds)
        return self._result_paths(accession, paired)

    def _fetch_with_fasterq_dump(self, accession: str, paired: bool) -> FastqPaths:
        cmd = ["fasterq-dump", "--outdir", str(self.cache_dir)]
        if paired:
            cmd.append("--split-files")
        cmd.append(accession)
        subprocess.run(cmd, check=True, capture_output=True, text=True, timeout=self.download_timeout_seconds)
        return self._result_paths(accession, paired)

    def _result_paths(self, accession: str, paired: bool) -> FastqPaths:
        r1 = self.cache_dir / f"{accession}_1.fastq"
        r2 = self.cache_dir / f"{accession}_2.fastq"
        single = self.cache_dir / f"{accession}.fastq"
        if paired and r1.is_file() and r2.is_file():
            return str(r1), str(r2)
        if not paired and (single.is_file() or r1.is_file()):
            return str(single if single.is_file() else r1)
        raise RuntimeError(f"SRA toolkit did not create expected FASTQ files for {accession}")

    def _fetch_from_ftp(self, accession: str, paired: bool) -> FastqPaths:
        """Resolve accession with E-utilities, then download the EBI FASTQ path."""
        params = urlencode({"db": "sra", "term": accession, "retmax": 1, "retmode": "json"})
        with urlopen(f"{self.esearch_url}?{params}", timeout=10) as response:
            search = json.loads(response.read().decode())
        ids = search.get("esearchresult", {}).get("idlist", [])
        if not ids:
            raise ValueError(f"SRA accession {accession} not found")
        fetch_params = urlencode({"db": "sra", "id": ids[0], "rettype": "runinfo", "retmode": "json"})
        # Validate that the run remains resolvable even though the file layout
        # is derived from the accession and hosted by ENA.
        with urlopen(f"{self.efetch_url}?{fetch_params}", timeout=10) as response:
            response.read()
        return self._download_from_ftp(self._build_ftp_path(accession), accession, paired)

    @staticmethod
    def _build_ftp_path(accession: str) -> str:
        """Build the common ENA FASTQ directory URL for an SRR/ERR/DRR run."""
        return f"ftp://ftp.sra.ebi.ac.uk/vol1/fastq/{accession[:6]}/{accession}/"

    def _download_from_ftp(self, ftp_path: str, accession: str, paired: bool) -> FastqPaths:
        paths = [(f"{accession}_1.fastq.gz", self.cache_dir / f"{accession}_1.fastq")]
        if paired:
            paths.append((f"{accession}_2.fastq.gz", self.cache_dir / f"{accession}_2.fastq"))
        for remote_name, destination in paths:
            compressed = destination.with_suffix(destination.suffix + ".gz")
            subprocess.run(
                ["curl", "-fLsS", ftp_path + remote_name, "-o", str(compressed)],
                check=True,
                capture_output=True,
                text=True,
                timeout=self.ftp_timeout_seconds,
            )
            with gzip.open(compressed, "rb") as source, destination.open("wb") as target:
                shutil.copyfileobj(source, target)
            compressed.unlink(missing_ok=True)
        return self._result_paths(accession, paired)
