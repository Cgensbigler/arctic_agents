"""Versioned MIBiG-export ingestion, without guessed REST API contracts."""

from __future__ import annotations

import hashlib
import json
from pathlib import Path
from typing import Any


class MibigFungalDataset:
    """Read a user-supplied MIBiG export and retain its provenance.

    MIBiG exports provide valuable product and literature context. They become
    a benchmark only when entries include coordinates in the *same reference
    assembly* as the predictions; otherwise this class refuses evaluation.
    """

    @staticmethod
    def load(path: str | Path) -> dict[str, Any]:
        source = Path(path)
        raw = source.read_bytes()
        data = json.loads(raw)
        records = data.get("records", data) if isinstance(data, (dict, list)) else None
        if not isinstance(records, list):
            raise ValueError("MIBiG export must be a JSON list or an object with a records list")
        fungal = [record for record in records if "fung" in str(record.get("kingdom", record.get("organism", ""))).lower()]
        return {"records": fungal, "provenance": {"source_path": str(source), "sha256": hashlib.sha256(raw).hexdigest(), "record_count": len(records), "fungal_record_count": len(fungal), "release": data.get("release") if isinstance(data, dict) else None}}

    @staticmethod
    def coordinate_compatible(records: list[dict[str, Any]], assembly_accession: str) -> list[dict[str, Any]]:
        """Return only entries explicitly tied to the requested assembly."""
        return [record for record in records if str(record.get("assembly_accession", "")) == assembly_accession and all(key in record for key in ("contig", "start", "end"))]
