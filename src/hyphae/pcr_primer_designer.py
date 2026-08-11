"""Transparent PCR-primer candidate generator; wet-lab validation remains required."""
from __future__ import annotations
from dataclasses import dataclass

def _tm(sequence:str)->float: return 2*(sequence.count("A")+sequence.count("T"))+4*(sequence.count("G")+sequence.count("C"))
def _rc(sequence:str)->str: return sequence.translate(str.maketrans("ACGT","TGCA"))[::-1]
@dataclass(frozen=True)
class PrimerPair: forward:str; reverse:str; forward_tm:float; reverse_tm:float; product_size:int
def design_primers(sequence:str, product_min:int=300, product_max:int=500)->PrimerPair:
    seq="".join(sequence.upper().split())
    if set(seq)-set("ACGT") or len(seq)<product_min+40: raise ValueError("sequence must be unambiguous A/C/G/T and long enough")
    candidates=[]
    for start in range(0,min(150,len(seq)-20)):
        primer=seq[start:start+20];gc=(primer.count("G")+primer.count("C"))/20;tm=_tm(primer)
        if .4<=gc<=.6 and 58<=tm<=62: candidates.append((start,primer,tm))
    for fstart,forward,ftm in candidates:
        for rstart in range(fstart+product_min-20,min(fstart+product_max-20,len(seq)-20)):
            reverse=_rc(seq[rstart:rstart+20]);rtm=_tm(reverse)
            gc=(reverse.count("G")+reverse.count("C"))/20
            if .4<=gc<=.6 and 58<=rtm<=62: return PrimerPair(forward,reverse,ftm,rtm,rstart+20-fstart)
    raise ValueError("no simple heuristic primer pair met constraints; use Primer3 and specificity screening")
