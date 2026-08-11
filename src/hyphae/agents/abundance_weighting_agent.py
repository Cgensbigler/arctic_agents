"""Metagenomic coverage metadata; not a functional-activity inference."""
from __future__ import annotations
from statistics import mean
def abundance_votes(coverage:dict[str,list[float]])->list[dict[str,object]]:
 values={k:mean(v) for k,v in coverage.items() if v}
 if not values:return []
 ordered=sorted(values.values());q25=ordered[int(.25*(len(ordered)-1))];q75=ordered[int(.75*(len(ordered)-1))]
 return [{'bgc_id':k,'mean_coverage':v,'abundance_percentile':sum(x<=v for x in ordered)/len(ordered),'vote':1 if v>q75 else -1 if v<q25 and sum(x==0 for x in coverage[k])>len(coverage[k])/2 else 0,'note':'coverage is abundance metadata, not evidence of BGC function'} for k,v in values.items()]
