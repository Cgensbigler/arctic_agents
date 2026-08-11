"""Synteny vote from precomputed sequence-homology and gene-order evidence."""
from __future__ import annotations
def validate(species_rows:list[dict[str,object]], denominator:int|None=None)->dict[str,object]:
    n=denominator or len({str(r['species']) for r in species_rows})
    if not n:raise ValueError('orthology evidence required')
    conserved=sum(bool(r.get('synteny_preserved')) and int(r.get('ortholog_gene_count',0))>=3 and float(r.get('identity',0))>=.7 for r in species_rows)
    score=conserved/n
    return {'synteny_conservation':score,'species_count':n,'vote':1 if score>.5 else -1 if score<.1 else 0,'note':'requires sequence-homology and gene-order calls; no RefSeq search is fabricated'}
