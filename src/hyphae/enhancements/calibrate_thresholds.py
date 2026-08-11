"""Choose thresholds only from coordinate-linked labelled calls."""
from __future__ import annotations
import argparse
from pathlib import Path
from .common import as_bool, read_csv, write_csv

def run(input_path: Path, output: Path) -> list[dict[str, object]]:
    rows = read_csv(input_path, ("organism", "vote_count", "is_known_bgc"))
    groups: dict[str,list[dict[str,str]]] = {}
    for r in rows: groups.setdefault(r["organism"], []).append(r)
    result=[]
    for organism, group in sorted(groups.items()):
        labels=[as_bool(r["is_known_bgc"]) for r in group]
        if not any(labels): raise ValueError(f"{organism}: no known coordinate-linked BGC labels")
        candidates=[]
        for threshold in (1,1.5,2,2.5,3,3.5,4):
            predicted=[float(r["vote_count"]) >= threshold for r in group]
            positives=[p for p,y in zip(predicted,labels) if y]; negatives=[p for p,y in zip(predicted,labels) if not y]
            sensitivity=sum(positives)/len(positives); fpr=sum(negatives)/len(negatives) if negatives else None
            utility=sensitivity-0.1*fpr if fpr is not None else None
            candidates.append((utility,threshold,sensitivity,fpr))
        viable=[c for c in candidates if c[0] is not None]
        if not viable: raise ValueError(f"{organism}: no labelled negatives; FPR and optimum are not estimable")
        utility, threshold, sensitivity, fpr=max(viable)
        result.append({"organism":organism,"optimal_threshold":threshold,"sensitivity":sensitivity,"false_positive_rate":fpr,"utility":utility,"rationale":"maximized predeclared sensitivity - 0.1*FPR on supplied coordinate-linked labels"})
    write_csv(output,result,list(result[0])); return result
def main()->None:
    p=argparse.ArgumentParser(description=__doc__);p.add_argument("--input",type=Path,required=True);p.add_argument("--output",type=Path,default=Path("results/organism_calibration.csv"));a=p.parse_args();run(a.input,a.output);print(f"wrote {a.output}")
if __name__=="__main__":main()
