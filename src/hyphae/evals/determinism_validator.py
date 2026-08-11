"""Static reproducibility prerequisites; this validator never re-runs a pipeline."""
from __future__ import annotations
import ast
from pathlib import Path
from typing import Any


class DeterminismValidator:
    def validate(self, config: Any, src_dir: str | Path = "src/hyphae") -> dict[str, bool]:
        required_db = ("mibig_version", "pdb_release_date", "ncbi_taxdump_date", "pfam_version")
        required_tools = ("antismash_version", "metaspades_version", "checkm2_version", "busco_version")
        unsafe = False
        for path in Path(src_dir).rglob("*.py"):
            try:
                tree = ast.parse(path.read_text())
            except (OSError, SyntaxError):
                unsafe = True; continue
            for node in ast.walk(tree):
                if isinstance(node, ast.Call) and isinstance(node.func, ast.Attribute) and node.func.attr in {"Thread", "Process"}:
                    unsafe = True
        return {"seed_configured": getattr(config, "seed", None) is not None, "external_dbs_versioned": all(getattr(config, key, None) for key in required_db), "tools_versioned": all(getattr(config, key, None) for key in required_tools), "no_unsafe_operations": not unsafe}
