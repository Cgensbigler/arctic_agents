"""Decompose cross-tool agreement into feature, coordinate, and class signals."""
from __future__ import annotations
def compare(left:dict[str,object],right:dict[str,object])->dict[str,object]:
 ld,rd=set(left.get('domains',[])),set(right.get('domains',[]));jd=len(ld&rd)/len(ld|rd) if ld|rd else 0
 inter=max(0,min(int(left['end']),int(right['end']))-max(int(left['start']),int(right['start'])));union=max(int(left['end']),int(right['end']))-min(int(left['start']),int(right['start']));jc=inter/union if union else 0
 ci=jd/(jc+.01)
 return {'domain_jaccard':jd,'coordinate_jaccard':jc,'product_match':left.get('product_class')==right.get('product_class'),'circularity_index':ci,'inflated':ci>1.5,'cross_tool_weight':max(.3,min(1.5,1.5*(1-ci/3)))}
