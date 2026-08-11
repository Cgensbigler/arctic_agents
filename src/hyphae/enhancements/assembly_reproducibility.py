"""Calculate BGC domain stability from independently retained tool calls.

This module deliberately does not emulate metaSPAdes, antiSMASH, DeepBGC, or
GECCO.  It consumes their exported calls after real executions, preserving a
clear boundary between observed data and analysis.
"""

from __future__ import annotations

import argparse
import csv
import hashlib
import json
from collections import defaultdict
from pathlib import Path
from typing import Iterable

REQUIRED_COLUMNS = {
    "run_id", "assembler", "tool", "bgc_id", "contig", "start", "end", "domain_set"
}


def _domains(value: str) -> frozenset[str]:
    """Decode a JSON array or a semi-colon-separated domain field."""
    value = (value or "").strip()
    if not value:
        return frozenset()
    if value.startswith("["):
        decoded = json.loads(value)
        if not isinstance(decoded, list) or not all(isinstance(item, str) for item in decoded):
            raise ValueError("domain_set JSON must be an array of strings")
        return frozenset(decoded)
    return frozenset(item.strip() for item in value.split(";") if item.strip())


def load_calls(path: Path) -> list[dict[str, object]]:
    """Load raw calls and verify the minimum reproducibility provenance."""
    with path.open(newline="", encoding="utf-8") as handle:
        reader = csv.DictReader(handle)
        missing = REQUIRED_COLUMNS - set(reader.fieldnames or [])
        if missing:
            raise ValueError(f"{path}: missing required columns: {', '.join(sorted(missing))}")
        calls: list[dict[str, object]] = []
        for number, row in enumerate(reader, start=2):
            try:
                calls.append(
                    {
                        **row,
                        "start": int(row["start"]),
                        "end": int(row["end"]),
                        "domains": _domains(row["domain_set"]),
                    }
                )
            except (TypeError, ValueError, json.JSONDecodeError) as exc:
                raise ValueError(f"{path}:{number}: invalid call row: {exc}") from exc
    if not calls:
        raise ValueError(f"{path}: no calls; no stability estimate is possible")
    return calls


def _jaccard(left: frozenset[str], right: frozenset[str]) -> float:
    union = left | right
    return len(left & right) / len(union) if union else 1.0


def _reciprocal_overlap(left: dict[str, object], right: dict[str, object]) -> float:
    """Return the smaller fraction of either interval covered by the overlap."""
    overlap = max(0, min(int(left["end"]), int(right["end"])) - max(int(left["start"]), int(right["start"])))
    left_length = max(1, int(left["end"]) - int(left["start"]))
    right_length = max(1, int(right["end"]) - int(right["start"]))
    return min(overlap / left_length, overlap / right_length)


def compare_replicates(calls: Iterable[dict[str, object]]) -> list[dict[str, object]]:
    """Greedily one-to-one match calls within assembler/tool replicate pairs.

    Calls are matched only when their reference-anchored intervals overlap by
    at least 50% reciprocally on the same contig, then by maximum domain
    Jaccard.  Domain architecture by itself is not a valid identity key:
    common PKS/NRPS domains would otherwise create false matches.  A missing
    counterpart has a stability score of 0, making absence visible instead of
    silently dropping it.  A single run has no estimate and is emitted as
    ``not_estimable``.
    """
    grouped: dict[tuple[str, str], dict[str, list[dict[str, object]]]] = defaultdict(lambda: defaultdict(list))
    for call in calls:
        grouped[(str(call["assembler"]), str(call["tool"]))][str(call["run_id"])].append(call)

    result: list[dict[str, object]] = []
    for (assembler, tool), runs in sorted(grouped.items()):
        run_ids = sorted(runs)
        if len(run_ids) < 2:
            for call in runs[run_ids[0]]:
                result.append(_output(call, tool, assembler, None, "not_estimable", None))
            continue
        for left_id, right_id in zip(run_ids, run_ids[1:]):
            right_unused = set(range(len(runs[right_id])))
            for left in runs[left_id]:
                candidates = []
                for index in right_unused:
                    right = runs[right_id][index]
                    if left["contig"] != right["contig"]:
                        continue
                    if _reciprocal_overlap(left, right) < 0.5:
                        continue
                    score = _jaccard(left["domains"], right["domains"])
                    distance = abs(int(left["start"]) - int(right["start"])) + abs(int(left["end"]) - int(right["end"]))
                    candidates.append((score, -distance, index))
                if not candidates:
                    result.append(_output(left, tool, assembler, 0.0, "unmatched", right_id))
                    continue
                score, _, index = max(candidates)
                right_unused.remove(index)
                result.append(_output(left, tool, assembler, score, "matched", right_id))
            for index in sorted(right_unused):
                result.append(_output(runs[right_id][index], tool, assembler, 0.0, "unmatched", left_id))
    return result


def _output(call: dict[str, object], tool: str, assembler: str, score: float | None, status: str, compared: str | None) -> dict[str, object]:
    domains = sorted(call["domains"])
    return {
        "BGC_ID": call["bgc_id"],
        "Tool": tool,
        "Assembler": assembler,
        "Run_ID": call["run_id"],
        "Compared_Run_ID": compared or "",
        "Domain_Set": ";".join(domains),
        "Domain_Set_SHA256": hashlib.sha256("\0".join(domains).encode()).hexdigest(),
        "Stability_Score": "" if score is None else f"{score:.6f}",
        "Match_Status": status,
    }


def write_csv(rows: list[dict[str, object]], output: Path) -> None:
    output.parent.mkdir(parents=True, exist_ok=True)
    fields = ["BGC_ID", "Tool", "Assembler", "Run_ID", "Compared_Run_ID", "Domain_Set", "Domain_Set_SHA256", "Stability_Score", "Match_Status"]
    with output.open("w", newline="", encoding="utf-8") as handle:
        writer = csv.DictWriter(handle, fieldnames=fields)
        writer.writeheader()
        writer.writerows(rows)


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--calls", required=True, type=Path, help="CSV exported from independently run callers")
    parser.add_argument("--output", default=Path("results/assembly_reproducibility.csv"), type=Path)
    args = parser.parse_args()
    write_csv(compare_replicates(load_calls(args.calls)), args.output)
    print(f"wrote {args.output}")


if __name__ == "__main__":
    main()
