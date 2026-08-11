"""Specificity calculations from an explicitly curated negative-region manifest."""
from __future__ import annotations
def specificity(rows:list[dict[str,object]])->list[dict[str,object]]:
    groups={}
    for r in rows:
        if r.get('known_negative') is not True:raise ValueError('all rows must be curated known negative regions')
        groups.setdefault((r['organism'],r['tool']),[]).append(r)
    out=[]
    for (organism,tool),x in sorted(groups.items()):
        fp=sum(bool(r.get('detected')) for r in x);tn=len(x)-fp
        out.append({'organism':organism,'tool':tool,'true_negatives':tn,'false_positives':fp,'specificity':tn/len(x),'note':'specificity is scoped to the supplied negative manifest, not genome-wide'})
    return out
