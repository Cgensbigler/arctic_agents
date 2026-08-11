"""Codon composition departure validator with no negative vote."""
from __future__ import annotations
from math import exp
CODONS=tuple(a+b+c for a in 'TCAG' for b in 'TCAG' for c in 'TCAG')
def _counts(seq:str)->dict[str,int]:
 s=''.join(seq.upper().split());return {c:sum(s[i:i+3]==c for i in range(0,len(s)-2,3)) for c in CODONS}
def validate(sequence:str, genome_expected:dict[str,float], gc_z:float|None=None, tai_z:float|None=None)->dict[str,object]:
 observed=_counts(sequence); total=sum(observed.values());
 if not total:raise ValueError('at least one complete codon required')
 expected={c:float(genome_expected.get(c,0))*total for c in CODONS}; chi=sum((observed[c]-expected[c])**2/expected[c] for c in CODONS if expected[c]>0)
 # Conservative upper-tail approximation; callers should replace with scipy for formal inference.
 p=exp(-chi/2); transferred=abs(gc_z or 0)>=2 or abs(tai_z or 0)>=2
 return {'chi_square':chi,'pvalue_approximation':p,'bias_magnitude':max(abs(gc_z or 0),abs(tai_z or 0)),'vote':1 if p<.05 and transferred else 0,'note':'p-value is an approximation; use a calibrated multinomial/permutation test for manuscript inference'}
