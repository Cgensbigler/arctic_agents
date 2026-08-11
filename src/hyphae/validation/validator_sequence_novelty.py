"""Nucleotide-composition validator; entropy is an exploratory signal only."""
from __future__ import annotations
from math import log2
def shannon_entropy(sequence:str)->float:
    seq=''.join(sequence.upper().split()); bases=[b for b in seq if b in 'ACGT']
    if not bases:raise ValueError('no unambiguous nucleotides')
    return -sum((bases.count(b)/len(bases))*log2(bases.count(b)/len(bases)) for b in 'ACGT' if bases.count(b))
def validate(sequence:str,genome_entropies:list[float])->dict[str,object]:
    if not genome_entropies:raise ValueError('genome-wide entropy distribution required')
    h=shannon_entropy(sequence);rank=sum(x<=h for x in genome_entropies)/len(genome_entropies)
    return {'entropy':h,'percentile':rank,'vote':1 if rank>.75 else -1 if rank<.25 else 0,'note':'composition outlier; does not establish horizontal transfer'}
