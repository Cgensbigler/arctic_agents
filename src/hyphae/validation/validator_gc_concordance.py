"""GC concordance from externally computed syntenic ortholog blocks."""
from __future__ import annotations
def validate(query_gc:float, ortholog_gcs:list[float])->dict[str,object]:
 if not ortholog_gcs: raise ValueError('ortholog GC values required')
 variance=sum((query_gc-x)**2 for x in ortholog_gcs)/len(ortholog_gcs)*100
 return {'gc_variance_percent_squared':variance,'ortholog_matches':len(ortholog_gcs),'vote':1 if variance<5 else 0 if variance<=10 else -1,'explanation':'requires sequence-based orthology and synteny evidence'}
