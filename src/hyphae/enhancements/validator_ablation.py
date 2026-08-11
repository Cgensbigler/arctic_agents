"""Ablate validators against explicit, coordinate-linked reference labels."""
from __future__ import annotations
import argparse
from pathlib import Path
from .common import as_bool, read_csv, write_csv

VALIDATORS = ("V1_MIBiG", "V2_CrossTool", "V3_Domain", "V4_Literature", "V5_Assembly")

def run(matrix: Path, output: Path) -> list[dict[str, object]]:
    rows = read_csv(matrix, ("bgc_id", "is_known_bgc", *VALIDATORS))
    parsed = [{**r, "known": as_bool(r["is_known_bgc"]), **{v: int(as_bool(r[v])) for v in VALIDATORS}} for r in rows]
    configurations = [("all", VALIDATORS), *((f"without_{v}", tuple(x for x in VALIDATORS if x != v)) for v in VALIDATORS)]
    out = []
    for name, keep in configurations:
        # Same fraction of available votes: a 5-validator 3/5 rule becomes 2.4/4.
        threshold = 3 * len(keep) / len(VALIDATORS)
        decisions = [sum(r[v] for v in keep) >= threshold for r in parsed]
        positives = [decision for r, decision in zip(parsed, decisions) if r["known"]]
        negatives = [decision for r, decision in zip(parsed, decisions) if not r["known"]]
        out.append({"config": name, "validators": "+".join(keep), "threshold": threshold, "validated_count": sum(decisions), "mean_votes": sum(sum(r[v] for v in keep) for r in parsed) / len(parsed), "sensitivity": sum(positives) / len(positives) if positives else "", "false_positive_rate": sum(negatives) / len(negatives) if negatives else "", "label_note": "known labels must be coordinate-linked curated references; unlabeled calls are not assumed false"})
    write_csv(output, out, list(out[0])); return out

def main() -> None:
    p=argparse.ArgumentParser(description=__doc__); p.add_argument("--matrix", type=Path, required=True); p.add_argument("--output", type=Path, default=Path("results/validator_ablation.csv")); a=p.parse_args(); run(a.matrix,a.output); print(f"wrote {a.output}")
if __name__ == "__main__": main()

