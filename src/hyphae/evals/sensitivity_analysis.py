"""Grid sensitivity table from supplied precomputed validator evidence."""
from __future__ import annotations
from itertools import product
def grid(rows:list[dict[str,object]], vote_thresholds=(2,3,4), stability_thresholds=(.7,.75,.8,.9))->list[dict[str,object]]:
    out=[]
    for votes,stable in product(vote_thresholds,stability_thresholds):
        decisions=[float(r['vote_count'])>=votes and float(r['assembly_stability'])>=stable for r in rows]
        out.append({'vote_threshold':votes,'stability_threshold':stable,'validated_rate':sum(decisions)/len(decisions) if decisions else None,'baseline':votes==3 and stable==.8})
    return out
def elasticity(table:list[dict[str,object]])->dict[str,float|None]:
    by_vote={};by_stability={}
    for r in table:by_vote.setdefault(r['vote_threshold'],[]).append(r['validated_rate']);by_stability.setdefault(r['stability_threshold'],[]).append(r['validated_rate'])
    span=lambda d:max(map(lambda x:max(x)-min(x),d.values())) if d else None
    return {'vote_threshold_range':span(by_vote),'stability_threshold_range':span(by_stability)}
