#!/usr/bin/env python3
"""Evaluate precomputed predictions against a versioned curated benchmark.

This script intentionally does not download databases or run antiSMASH: those
steps must be performed separately with pinned versions and retained outputs.
"""

from __future__ import annotations

import argparse
import json
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).parents[1] / "src"))

from hyphae.analysis.cross_organism_benchmark import CrossOrganismBenchmark


def main() -> None:
    parser = argparse.ArgumentParser()
    parser.add_argument("--predictions", required=True, type=Path, help="JSON mapping organism to coordinate-bearing BGC records")
    parser.add_argument("--references", required=True, type=Path, help="JSON mapping organism to independently curated coordinate-bearing BGC records")
    parser.add_argument("--overlap", type=float, default=0.7)
    parser.add_argument("--output", required=True, type=Path)
    args = parser.parse_args()
    result = CrossOrganismBenchmark().evaluate(json.loads(args.predictions.read_text()), json.loads(args.references.read_text()), args.overlap)
    args.output.write_text(json.dumps(result, indent=2) + "\n")


if __name__ == "__main__":
    main()
