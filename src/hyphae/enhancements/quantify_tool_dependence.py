"""Measure observed BGC-tool feature overlap; never substitute assumed values."""
from __future__ import annotations
import argparse
import itertools
from pathlib import Path
from .common import read_csv, write_csv

SOURCES = {
    "antiSMASH": "Blin et al., antiSMASH 6.0, Nucleic Acids Research (2021), doi:10.1093/nar/gkab335; rule-based detection.",
    "DeepBGC": "Hannigan et al., Bioinformatics (2019), doi:10.1093/bioinformatics/btz654; Pfam-domain sequences are model inputs.",
    "GECCO": "Cziszter et al., Bioinformatics (2024), doi:10.1093/bioinformatics/btae054; CRF model using domain features. GECCO documentation describes MIBiG positives and masked proGenomes negatives.",
}

def domains_by_tool(path: Path) -> dict[str, set[str]]:
    rows = read_csv(path, ("tool", "domain"))
    result: dict[str, set[str]] = {}
    for row in rows:
        result.setdefault(row["tool"], set()).add(row["domain"])
    if len(result) < 2:
        raise ValueError("at least two tools with observed domain exports are required")
    return result

def analyze(path: Path, output: Path, report: Path) -> list[dict[str, object]]:
    sets = domains_by_tool(path)
    rows: list[dict[str, object]] = []
    for left, right in itertools.combinations(sorted(sets), 2):
        union = sets[left] | sets[right]
        rows.append({"tool_a": left, "tool_b": right, "domains_a": len(sets[left]), "domains_b": len(sets[right]), "shared_domains": len(sets[left] & sets[right]), "jaccard": len(sets[left] & sets[right]) / len(union) if union else None})
    write_csv(output, rows, ["tool_a", "tool_b", "domains_a", "domains_b", "shared_domains", "jaccard"])
    provenance = "\n".join(f"- {tool}: {citation}" for tool, citation in SOURCES.items())
    report.parent.mkdir(parents=True, exist_ok=True)
    report.write_text("# Tool feature-space dependence\n\n" + provenance + "\n\n"
        "The matrix is calculated from the supplied per-tool domain export. It measures shared feature space, not independent biological validation. No fixed overlap percentage or training-data fraction is inferred from this report.\n", encoding="utf-8")
    return rows

def main() -> None:
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--features", type=Path, required=True, help="CSV: tool,domain (one observed domain per row)")
    p.add_argument("--output", type=Path, default=Path("results/tool_feature_overlap.csv"))
    p.add_argument("--report", type=Path, default=Path("results/tool_dependence_report.txt"))
    a = p.parse_args(); analyze(a.features, a.output, a.report); print(f"wrote {a.output}")
if __name__ == "__main__": main()

