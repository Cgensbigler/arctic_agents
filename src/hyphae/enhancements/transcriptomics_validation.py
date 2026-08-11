"""Evaluate BGC co-expression from supplied normalized expression matrices."""
from __future__ import annotations
import argparse, csv, math, random
from pathlib import Path
from .common import read_csv, write_csv

def _corr(a:list[float], b:list[float])->float:
    ma=sum(a)/len(a); mb=sum(b)/len(b); da=[x-ma for x in a]; db=[x-mb for x in b]
    denom=math.sqrt(sum(x*x for x in da)*sum(x*x for x in db)); return sum(x*y for x,y in zip(da,db))/denom if denom else 0.0

def run(membership:Path, expression:Path, output:Path, permutations:int=1000)->list[dict[str,object]]:
    members=read_csv(membership,("bgc_id","gene_id")); expr=read_csv(expression,("gene_id",))
    samples=[c for c in expr[0] if c != "gene_id"]
    if len(samples)<3: raise ValueError("expression matrix needs at least three normalized samples")
    values={r["gene_id"]:[float(r[c]) for c in samples] for r in expr}
    bgcs:dict[str,list[str]]={}
    for r in members:
        if r["gene_id"] in values: bgcs.setdefault(r["bgc_id"],[]).append(r["gene_id"])
    rng=random.Random(0); universe=list(values); out=[]
    for bgc, genes in sorted(bgcs.items()):
        if len(genes)<2: out.append({"BGC_ID":bgc,"coexpression_score":"","permutation_pvalue":"","status":"not_estimable_fewer_than_two_expression_matched_genes"});continue
        pairs=[_corr(values[a],values[b]) for i,a in enumerate(genes) for b in genes[i+1:]]; observed=sum(pairs)/len(pairs)
        null=[]
        for _ in range(permutations):
            selected=rng.sample(universe,len(genes)); scores=[_corr(values[a],values[b]) for i,a in enumerate(selected) for b in selected[i+1:]]; null.append(sum(scores)/len(scores))
        p=(1+sum(x>=observed for x in null))/(permutations+1)
        out.append({"BGC_ID":bgc,"coexpression_score":observed,"permutation_pvalue":p,"status":"observed_normalized_expression"})
    write_csv(output,out,["BGC_ID","coexpression_score","permutation_pvalue","status"]); return out
def main()->None:
    p=argparse.ArgumentParser(description=__doc__);p.add_argument("--membership",type=Path,required=True);p.add_argument("--expression",type=Path,required=True);p.add_argument("--output",type=Path,default=Path("results/transcriptomics_validation.csv"));p.add_argument("--permutations",type=int,default=1000);a=p.parse_args();run(a.membership,a.expression,a.output,a.permutations);print(f"wrote {a.output}")
if __name__=="__main__":main()

