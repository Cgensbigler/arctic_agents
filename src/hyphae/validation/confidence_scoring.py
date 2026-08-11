"""Multi-dimensional confidence metadata, not a probability of biological truth."""
from __future__ import annotations
DEFAULT={'agreement':.4,'diversity':.3,'robustness':.2,'novelty':.05,'literature':.05}
def score(votes:dict[str,float],instability:float,high_novelty:bool,mibig_matches:int,weights:dict[str,float]|None=None)->dict[str,object]:
 weights=weights or DEFAULT;positive=sum(v>0 for v in votes.values());orthogonal=('entropy','kmer_rarity','gc_concordance','domain_topology','te_presence')
 vector={'agreement_strength':positive/9,'feature_space_diversity':sum(votes.get(k,0)>0 for k in orthogonal)/5,'assembly_robustness':max(0,1-instability),'novelty_premium':.1 if high_novelty else 0,'literature_backing':.1 if mibig_matches else 0}
 final=sum(weights[k]*vector[{'agreement':'agreement_strength','diversity':'feature_space_diversity','robustness':'assembly_robustness','novelty':'novelty_premium','literature':'literature_backing'}[k]] for k in weights)
 return {'vector':vector,'final_confidence':final,'weights':weights,'note':'aggregation is prioritization metadata; MIBiG context is not a validation vote'}
